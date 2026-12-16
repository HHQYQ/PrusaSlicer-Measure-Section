///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "MeshFaceEdit.hpp"
#include "IntersectionPoints.hpp"
#include "Triangulation.hpp"

#include <Eigen/SVD>
#include <algorithm>
#include <map>
#include <set>
#include <tuple>
#include <unordered_map>

namespace Slic3r::MeshFaceEdit {
namespace {

using Faces = std::vector<stl_triangle_vertex_indices>;
using Loops = std::vector<std::vector<BoundaryEdge>>;
constexpr double parallel = 1. - 1e-6;

Loops ordered_loops(const std::vector<BoundaryEdge> &edges, std::vector<int> &next_table)
{
    for (const auto &e : edges)
        next_table[e.from] = -1;
    for (size_t i = 0; i < edges.size(); ++i) {
        if (next_table[edges[i].from] != -1) {
            for (const auto &e : edges)
                next_table[e.from] = -1;
            return {};
        }
        next_table[edges[i].from] = int(i);
    }
    Loops loops;
    for (size_t i = 0; i < edges.size(); ++i) {
        const int start = edges[i].from;
        if (next_table[start] < 0)
            continue;
        int vertex = start;
        auto &loop = loops.emplace_back();
        do {
            const int idx = next_table[vertex];
            if (idx < 0) {
                for (const auto &e : edges)
                    next_table[e.from] = -1;
                return {};
            }
            next_table[vertex] = -1;
            const auto &edge = edges[idx];
            loop.push_back(edge);
            vertex = edge.to;
        } while (vertex != start);
        if (loop.size() < 3) {
            for (const auto &e : edges)
                next_table[e.from] = -1;
            return {};
        }
    }
    return loops;
}

double signed_area(const std::vector<BoundaryEdge> &loop, const std::vector<Vec3> &verts, const Vec3 &normal)
{
    const Vec3 &origin = verts[loop.front().from];
    double area = 0.;
    for (const auto &edge : loop)
        area += (verts[edge.from] - origin).cross(verts[edge.to] - origin).dot(normal);
    return area / 2.;
}

// A straight seam may have tessellation points. Only junctions with another patch are corners.
bool seam_corner(const MeshEdgeFinish::Analysis &a, int patch, const std::vector<BoundaryEdge> &loop, size_t i)
{
    const auto &edge = loop[i];
    const int outside = a.face_patch[edge.outside];
    if (a.face_patch[loop[(i + loop.size() - 1) % loop.size()].outside] != outside)
        return true;
    return std::any_of(a.incident[edge.from].begin(), a.incident[edge.from].end(), [&](int face) {
        return a.face_patch[face] != patch && a.face_patch[face] != outside;
    });
}

struct Ring {
    Vec3 center;
    double radius;
};

std::optional<Ring> circle(const std::vector<BoundaryEdge> &loop, const std::vector<Vec3> &verts, double tol)
{
    if (loop.size() < 8)
        return std::nullopt;
    const Vec3 a = verts[loop.front().from];
    Vec3 u = Vec3::Zero(), v = Vec3::Zero();
    for (const auto &edge : loop)
        if ((verts[edge.from] - a).squaredNorm() > u.squaredNorm())
            u = verts[edge.from] - a;
    for (const auto &edge : loop)
        if (u.cross(verts[edge.from] - a).squaredNorm() > u.cross(v).squaredNorm())
            v = verts[edge.from] - a;
    const Vec3 w = u.cross(v);
    if (w.norm() <= tol * std::max(u.norm(), v.norm()))
        return std::nullopt;
    const Vec3 center = a + (u.squaredNorm() * v.cross(w) + v.squaredNorm() * w.cross(u)) / (2. * w.squaredNorm());
    const double radius = (a - center).norm();
    const double allowed = std::max(4. * tol, .002 * radius);
    if (radius <= 4. * tol)
        return std::nullopt;
    for (const auto &edge : loop)
        if (std::abs((verts[edge.from] - center).norm() - radius) > allowed ||
            (verts[edge.from] - verts[edge.to]).norm() > radius)
            return std::nullopt;
    return Ring{center, radius};
}

Vec3 radial(const Vec3 &point, const Vec3 &center, const Vec3 &axis)
{
    const Vec3 offset = point - center;
    return offset - offset.dot(axis) * axis;
}

bool wall(const MeshEdgeFinish::Analysis &a, int f, const Vec3 &center, const Vec3 &axis)
{
    const Vec3 &n = a.patch_normals[a.face_patch[f]];
    const Vec3 across = n - n.dot(axis) * axis;
    if (across.norm() < 1e-3)
        return false;
    for (int vertex : a.mesh.indices[f]) {
        const Vec3 r = radial(a.mesh.vertices[vertex], center, axis);
        if (r.norm() <= a.tolerance || across.dot(r) > -.8 * across.norm() * r.norm())
            return false;
    }
    return true;
}

std::optional<Ring> coaxial(const std::vector<BoundaryEdge> &loop, const MeshEdgeFinish::Analysis &a,
    const Vec3 &center, const Vec3 &axis)
{
    auto ring = circle(loop, a.mesh.vertices, a.tolerance);
    if (ring && radial(ring->center, center, axis).norm() <= std::max(4. * a.tolerance, .002 * ring->radius))
        return ring;
    return std::nullopt;
}

bool internal_cap(const Analysis &data, int patch, const Vec3 &center, const Vec3 &axis)
{
    const auto &a = *data.geometry;
    const auto &loops = data.patches[patch].loops;
    if (loops.empty() || loops.size() > 2)
        return false;
    bool outer = false;
    for (const auto &loop : loops) {
        if (!coaxial(loop, a, center, axis))
            return false;
        if (signed_area(loop, a.mesh.vertices, a.patch_normals[patch]) > 0.) {
            if (outer || !std::all_of(loop.begin(), loop.end(), [&](const BoundaryEdge &e) { return wall(a, e.outside, center, axis); }))
                return false;
            outer = true;
        }
    }
    return outer;
}

struct HoleTrace {
    std::vector<char> included;
    std::vector<int8_t> cap;
    std::vector<int> faces, tested_caps;
};

std::shared_ptr<Hole> trace_hole(const Analysis &data, const Ring &ring, const Vec3 &axis, int seed, int required_wall,
    HoleTrace &trace, const Cancelled &cancelled)
{
    const auto &a = *data.geometry;
    // Each candidate has a different axis or center. Reset only its predecessor's visited entries.
    auto &[included, cap, faces, tested_caps] = trace;
    if (included.empty()) {
        included.resize(a.mesh.indices.size(), false);
        cap.resize(a.patch_normals.size(), -1);
    }
    for (int face : faces)
        included[face] = false;
    for (int patch : tested_caps)
        cap[patch] = -1;
    faces.clear();
    tested_caps.clear();
    faces.push_back(seed);
    included[seed] = true;
    for (size_t i = 0; i < faces.size(); ++i) {
        if (i % 256 == 0 && cancelled())
            return {};
        for (int f : a.face_neighbors[faces[i]]) {
            if (included[f])
                continue;
            const int patch = a.face_patch[f];
            bool add;
            if (std::abs(a.patch_normals[patch].dot(axis)) >= parallel) {
                if (cap[patch] == -1) {
                    cap[patch] = internal_cap(data, patch, ring.center, axis);
                    tested_caps.push_back(patch);
                }
                add = cap[patch] > 0;
            } else {
                add = wall(a, f, ring.center, axis);
            }
            if (add) {
                included[f] = true;
                faces.push_back(f);
            }
        }
    }
    if (!included[required_wall])
        return {};

    std::set<int> openings, planar;
    std::vector<int> wall_faces;
    std::vector<std::pair<double, double>> profile;
    for (int f : faces) {
        const int patch = a.face_patch[f];
        if (cap[patch] > 0) {
            planar.insert(patch);
        } else {
            wall_faces.push_back(f);
            for (int id : a.mesh.indices[f]) {
                const Vec3 &p = a.mesh.vertices[id];
                profile.emplace_back((p - ring.center).dot(axis), radial(p, ring.center, axis).norm());
            }
        }
        for (int neighbor : a.face_neighbors[f])
            if (!included[neighbor])
                openings.insert(a.face_patch[neighbor]);
    }
    if (openings.empty() || openings.size() > 2 || profile.empty())
        return {};
    std::vector<std::pair<double, double>> shoulders;
    for (int patch : planar)
        if (data.patches[patch].loops.size() == 2)
            for (const auto &loop : data.patches[patch].loops)
                if (const auto boundary = coaxial(loop, a, ring.center, axis))
                    shoulders.emplace_back((boundary->center - ring.center).dot(axis), boundary->radius);
    std::sort(profile.begin(), profile.end());
    for (size_t i = 0; i < profile.size();) {
        const auto [height, radius] = profile[i++];
        while (i < profile.size() && profile[i].first - height <= 4. * a.tolerance) {
            const double current = profile[i].second;
            if (std::abs(current - radius) > std::max(4. * a.tolerance, .002 * radius) &&
                std::none_of(shoulders.begin(), shoulders.end(), [&](const auto &s) {
                    return std::abs(s.first - height) <= 4. * a.tolerance &&
                        std::abs(s.second - current) <= std::max(4. * a.tolerance, .002 * current);
                }))
                return {};
            ++i;
        }
    }
    for (int patch : openings) {
        if (std::abs(a.patch_normals[patch].dot(axis)) < parallel)
            return {};
        int entries = 0;
        for (const auto &loop : data.patches[patch].loops) {
            const int count = int(std::count_if(loop.begin(), loop.end(), [&](const BoundaryEdge &e) { return included[e.outside]; }));
            if (count == 0)
                continue;
            const auto boundary = coaxial(loop, a, ring.center, axis);
            if (count != int(loop.size()) || !boundary || signed_area(loop, a.mesh.vertices, a.patch_normals[patch]) >= 0.)
                return {};
            ++entries;
        }
        if (entries != 1)
            return {};
    }
    // Connect equal-radius vertices across each cylindrical wall, but keep
    // separate steps of the same diameter independent. A cone has separate rims.
    std::unordered_map<int, int> parents;
    std::unordered_map<int, double> radii;
    const auto root = [&](int vertex) {
        while (parents.at(vertex) != vertex) {
            parents.at(vertex) = parents.at(parents.at(vertex));
            vertex = parents.at(vertex);
        }
        return vertex;
    };
    for (int face : wall_faces) {
        const auto &t = a.mesh.indices[face];
        for (int id : t)
            if (parents.emplace(id, id).second)
                radii.emplace(id, radial(a.mesh.vertices[id], ring.center, axis).norm());
        for (int i = 0; i < 3; ++i) {
            const int v = t[i], w = t[(i + 1) % 3];
            if (std::abs(radii.at(v) - radii.at(w)) <= std::max(4. * a.tolerance, .002 * radii.at(v)))
                parents.at(root(v)) = root(w);
        }
    }
    std::map<int, std::vector<int>> groups;
    for (const auto &[vertex, parent] : parents)
        groups[root(vertex)].push_back(vertex);
    struct Stage { double diameter, depth; std::vector<int> vertices; };
    std::vector<Stage> stages;
    for (auto &[representative, vertices] : groups) {
        std::sort(vertices.begin(), vertices.end());
        double radius = 0., depth = 0.;
        for (int vertex : vertices) {
            radius += radii.at(vertex);
            depth += (a.mesh.vertices[vertex] - ring.center).dot(axis);
        }
        stages.push_back({2. * radius / vertices.size(), depth / vertices.size(), std::move(vertices)});
    }
    std::sort(stages.begin(), stages.end(), [](const Stage &x, const Stage &y) {
        return std::tie(x.diameter, x.depth) < std::tie(y.diameter, y.depth);
    });
    auto hole = std::make_shared<Hole>();
    hole->center = ring.center;
    hole->axis = axis;
    hole->faces = std::move(faces);
    for (auto &stage : stages) {
        hole->diameters.push_back(stage.diameter);
        hole->diameter_vertices.push_back(std::move(stage.vertices));
    }
    hole->openings.assign(openings.begin(), openings.end());
    hole->planar_patches.assign(planar.begin(), planar.end());
    return hole;
}

bool triangulate_patch(const Patch &patch, const std::vector<Vec3> &verts, const Vec3 &normal, Faces &output)
{
    if (patch.loops.empty())
        return false;
    const Vec3 u = normal.unitOrthogonal();
    const Vec3 v = normal.cross(u);
    const Vec3 origin = verts[patch.loops.front().front().from];
    Points points;
    Lines lines;
    Triangulation::HalfEdges edges;
    std::vector<int> ids;
    std::set<std::pair<coord_t, coord_t>> unique;
    int outer = 0;
    for (const auto &loop : patch.loops) {
        const uint32_t start = uint32_t(points.size());
        const uint32_t count = uint32_t(loop.size());
        if (signed_area(loop, verts, normal) > 0.)
            ++outer;
        for (uint32_t i = 0; i < count; ++i) {
            const Vec3 p = verts[loop[i].from] - origin;
            const Vec2d projected(p.dot(u), p.dot(v));
            const double limit = double(std::numeric_limits<coord_t>::max()) * SCALING_FACTOR / 4.;
            if (!projected.allFinite() || projected.cwiseAbs().maxCoeff() >= limit)
                return false;
            points.push_back(Point::new_scale(projected));
            const auto &q = points.back();
            if (!unique.emplace(q.x(), q.y()).second)
                return false;
            ids.push_back(loop[i].from);
            edges.emplace_back(start + i, start + (i + 1) % count);
        }
    }
    if (outer != 1)
        return false;
    for (const auto &[from, to] : edges)
        lines.emplace_back(points[from], points[to]);
    if (!get_intersections(lines).empty())
        return false;
    std::sort(edges.begin(), edges.end());
    const auto faces = Triangulation::triangulate(points, edges);
    if (faces.empty())
        return false;
    for (const auto &f : faces)
        output.emplace_back(ids[f[0]], ids[f[1]], ids[f[2]]);
    return true;
}

Vec3 point_on_patch(const MeshEdgeFinish::Analysis &a, const Patch &patch)
{
    return a.mesh.vertices[a.mesh.indices[patch.faces.front()][0]];
}

// A convex exterior bevel can outgrow its old end junctions. Trim the
// original solid by the requested plane when the old loops no longer fit.
bool trim_exterior_bevel(const Analysis &data, const Request &request, std::vector<Vec3> &verts,
    Faces &faces, const Cancelled &cancelled)
{
    const auto &a = *data.geometry;
    const int selected = request.patches.front();
    const auto &patch = data.patches[selected];
    const Vec3 &normal = a.patch_normals[selected];
    const auto axis = offset_direction(data, selected, request.offset_axis);
    if (!axis || patch.loops.size() != 1)
        return false;
    const double shift = normal.dot(*axis) * request.value;
    const double epsilon = std::max(1e-9, .01 * a.tolerance);
    if (shift >= -epsilon)
        return false;
    std::set<int> supports;
    for (const auto &edge : patch.loops.front()) {
        const int neighbor = a.face_patch[edge.outside];
        const double alignment = normal.dot(a.patch_normals[neighbor]);
        if (alignment > .1 && alignment < .995)
            supports.insert(neighbor);
    }
    if (supports.size() < 2)
        return false;

    const auto origin = point_on_patch(a, patch);
    std::vector<double> distances;
    distances.reserve(a.mesh.vertices.size());
    for (const Vec3 &vertex : a.mesh.vertices) {
        const double height = normal.dot(vertex - origin);
        if (height > a.tolerance)
            return false; // This is not a supporting plane of the whole solid.
        const double distance = height - shift;
        distances.push_back(std::abs(distance) <= epsilon ? 0. : distance);
    }
    // Do not cut through an existing hole rim.
    for (size_t i = 0; i < data.patches.size(); ++i) {
        const auto &loops = data.patches[i].loops;
        if (loops.size() < 2)
            continue;
        for (const auto &loop : loops)
            if (signed_area(loop, a.mesh.vertices, a.patch_normals[i]) < 0. &&
                std::any_of(loop.begin(), loop.end(), [&](const BoundaryEdge &edge) { return distances[edge.from] >= 0.; }))
                return false;
    }

    std::vector<char> cut(a.mesh.indices.size(), false);
    size_t cut_count = 0;
    for (size_t face = 0; face < a.mesh.indices.size(); ++face) {
        const auto &triangle = a.mesh.indices[face];
        if (distances[triangle[0]] > 0. || distances[triangle[1]] > 0. || distances[triangle[2]] > 0.) {
            if (normal.dot(a.patch_normals[a.face_patch[face]]) < -.01)
                return false; // Cutting into an opposing exterior face is outside this operation.
            cut[face] = true;
            ++cut_count;
        } else if (distances[triangle[0]] == 0. && distances[triangle[1]] == 0. && distances[triangle[2]] == 0.) {
            return false;
        }
    }
    std::vector<int> region{patch.faces.front()};
    if (!cut[region.front()])
        return false;
    cut[region.front()] = false;
    for (size_t i = 0; i < region.size(); ++i)
        for (int neighbor : a.face_neighbors[region[i]])
            if (cut[neighbor]) {
                cut[neighbor] = false;
                region.push_back(neighbor);
            }
    if (region.size() != cut_count || cancelled())
        return false;

    verts = a.mesh.vertices;
    for (size_t i = 0; i < distances.size(); ++i)
        if (distances[i] == 0.)
            verts[i] += normal * (shift - normal.dot(verts[i] - origin));
    faces.clear();
    faces.reserve(a.mesh.indices.size());
    std::map<std::pair<int, int>, int> crossings;
    std::set<std::pair<int, int>> boundary;
    const auto cross = [&](int from, int to) {
        if (distances[from] == 0.)
            return from;
        if (distances[to] == 0.)
            return to;
        const auto [found, inserted] = crossings.try_emplace(std::minmax(from, to), int(verts.size()));
        if (inserted) {
            const double t = distances[from] / (distances[from] - distances[to]);
            const Vec3 point = verts[from] + t * (verts[to] - verts[from]);
            verts.push_back(point);
        }
        return found->second;
    };
    const auto on_plane = [&](int vertex) {
        return size_t(vertex) >= distances.size() || distances[vertex] == 0.;
    };
    for (size_t i = 0; i < a.mesh.indices.size(); ++i) {
        if (i % 1024 == 0 && cancelled())
            return false;
        const auto &triangle = a.mesh.indices[i];
        std::array<int, 4> kept{};
        int count = 0;
        for (int edge = 0; edge < 3; ++edge) {
            const int from = triangle[edge], to = triangle[(edge + 1) % 3];
            if (distances[from] <= 0.)
                kept[count++] = from;
            if ((distances[from] < 0. && distances[to] > 0.) ||
                (distances[from] > 0. && distances[to] < 0.))
                kept[count++] = cross(from, to);
        }
        if (count < 3)
            continue;
        for (int v = 1; v + 1 < count; ++v)
            faces.emplace_back(kept[0], kept[v], kept[v + 1]);
        for (int v = 0; v < count; ++v) {
            const int from = kept[v], to = kept[(v + 1) % count];
            if (on_plane(from) && on_plane(to) && !boundary.erase({to, from}) &&
                !boundary.emplace(from, to).second)
                return false;
        }
    }
    std::vector<BoundaryEdge> cap_edges;
    cap_edges.reserve(boundary.size());
    for (const auto &[from, to] : boundary)
        cap_edges.push_back({to, from, -1});
    std::vector<int> next_table(verts.size(), -1);
    Patch cap;
    cap.loops = ordered_loops(cap_edges, next_table);
    return cap.loops.size() == 1 && triangulate_patch(cap, verts, normal, faces);
}

Error change_plane(const Analysis &data, const Request &r, std::vector<Vec3> &verts, std::set<int> &rebuild)
{
    const auto &a = *data.geometry;
    const int selected = r.patches.front();
    const auto &patch = data.patches[selected];
    if (patch.loops.empty())
        return Error::Selection;
    const Vec3 normal = a.patch_normals[selected];
    Vec3 next = normal;
    Vec3 point = point_on_patch(a, patch);
    if (r.operation == Operation::Align) {
        if (r.reference_patch < 0 || r.reference_patch == selected || r.value < 0. ||
            std::abs(normal.dot(a.patch_normals[r.reference_patch])) < parallel)
            return Error::Reference;
        const Vec3 ref = point_on_patch(a, data.patches[r.reference_patch]);
        const bool negative = normal.dot(point - ref) < 0.;
        point = ref + normal * ((negative != r.opposite) ? -r.value : r.value);
    } else if (r.operation == Operation::Rotate) {
        if (!r.edge)
            return Error::Reference;
        const auto [from, to] = *r.edge;
        const bool on_boundary = std::any_of(patch.loops.begin(), patch.loops.end(), [&](const auto &loop) {
            return std::any_of(loop.begin(), loop.end(), [&](const BoundaryEdge &e) {
                return (e.from == from && e.to == to) || (e.to == from && e.from == to);
            });
        });
        const Vec3 edge_vec = verts[to] - verts[from];
        if (!on_boundary || std::abs(r.value) >= 180. || edge_vec.norm() <= a.tolerance)
            return Error::Reference;
        point = verts[from];
        next = Eigen::AngleAxisd(r.value * PI / 180., edge_vec.normalized()) * normal;
        if (patch.loops.size() > 1 && next.cross(normal).norm() > 1e-8)
            return Error::RoundOpening;
    } else {
        const auto direction = offset_direction(data, selected, r.offset_axis);
        if (!direction)
            return Error::OffsetDirection;
        point += normal * (normal.dot(*direction) * r.value);
    }

    std::map<int, Vec3> carried;
    if (r.operation != Operation::Rotate) {
        const double distance = normal.dot(point - point_on_patch(a, patch));
        for (const auto &[bevel, backing] : attached_chamfers(data, selected)) {
            const Vec3 &side = a.patch_normals[backing];
            const double tilt = normal.dot(side);
            const Vec3 advance = distance * (normal - tilt * side) / (1. - tilt * tilt);
            carried.emplace(bevel, advance);
        }
    }
    std::vector<int> vertices;
    const auto collect = [&](int patch_id) {
        for (int f : data.patches[patch_id].faces)
            for (int id : a.mesh.indices[f])
                vertices.push_back(id);
    };
    collect(selected);
    for (const auto &[bevel, advance] : carried)
        collect(bevel);
    std::sort(vertices.begin(), vertices.end());
    vertices.erase(std::unique(vertices.begin(), vertices.end()), vertices.end());
    std::vector<int> supports;
    for (int id : vertices) {
        const Vec3 start = verts[id];
        supports.clear();
        for (int f : a.incident[id])
            if (std::find(supports.begin(), supports.end(), a.face_patch[f]) == supports.end())
                supports.push_back(a.face_patch[f]);
        const auto plane_normal = [&](int support) -> const Vec3 & {
            return support == selected ? next : a.patch_normals[support];
        };
        const auto shift = [&](int support) {
            const auto it = carried.find(support);
            return support == selected ? next.dot(point - start) :
                it == carried.end() ? 0. : a.patch_normals[support].dot(it->second);
        };
        if (supports.size() == 1) {
            if (supports.front() == selected)
                verts[id] += next * shift(selected);
            else
                verts[id] += carried.at(supports.front());
            continue;
        }
        Eigen::Matrix3d system = Eigen::Matrix3d::Zero();
        Vec3 rhs = Vec3::Zero();
        for (int support : supports) {
            const Vec3 &n = plane_normal(support);
            system += n * n.transpose();
            rhs += shift(support) * n;
        }
        Eigen::JacobiSVD<Eigen::Matrix3d> solve(system, Eigen::ComputeFullU | Eigen::ComputeFullV);
        solve.setThreshold(1e-10);
        const Vec3 delta = solve.solve(rhs);
        if (!delta.allFinite())
            return Error::Boundary;
        for (int support : supports)
            if (std::abs(plane_normal(support).dot(delta) - shift(support)) > 2. * a.tolerance)
                return r.operation == Operation::Offset ? Error::OffsetSupport : Error::Boundary;
        verts[id] = start + delta;
    }
    // Keep tessellation points in order as the corner intersections slide along
    // a straight seam. Solving these points independently only sets their
    // position across the seam and can move a corner past a seam subdivision.
    const auto update_seams = [&](int patch_id) {
        for (const auto &loop : data.patches[patch_id].loops) {
            const size_t count = loop.size();
            size_t first = 0;
            while (first < count && !seam_corner(a, patch_id, loop, first))
                ++first;
            if (first == count)
                continue;
            for (size_t start = first, finish = first + 1; finish <= first + count; ++finish) {
                if (!seam_corner(a, patch_id, loop, finish % count))
                    continue;
                const int from = loop[start % count].from, to = loop[finish % count].from;
                const Vec3 segment = a.mesh.vertices[to] - a.mesh.vertices[from];
                if (finish > start + 1 && segment.squaredNorm() > a.tolerance * a.tolerance) {
                    for (size_t at = start + 1; at < finish; ++at) {
                        const int id = loop[at % count].from;
                        const double t = (a.mesh.vertices[id] - a.mesh.vertices[from]).dot(segment) / segment.squaredNorm();
                        verts[id] = verts[from] + t * (verts[to] - verts[from]);
                    }
                }
                start = finish;
            }
        }
    };
    update_seams(selected);
    if (r.operation != Operation::Rotate) {
        for (const auto &[bevel, shift] : carried)
            update_seams(bevel);
    }
    // A large move can cross a shoulder or invert a neighboring triangle before
    // the whole-mesh validation sees an intersection.
    for (int id : vertices) {
        for (int f : a.incident[id]) {
            const auto &t = a.mesh.indices[f];
            const Vec3 &n = a.face_patch[f] == selected ? next : a.patch_normals[a.face_patch[f]];
            if ((verts[t[1]] - verts[t[0]]).cross(verts[t[2]] - verts[t[0]]).dot(n) <= 0.) {
                if (r.operation != Operation::Offset)
                    return Error::Boundary;
                // A valid moved boundary may cross old internal diagonals.
                rebuild.insert(a.face_patch[f]);
            }
        }
    }
    return Error::None;
}

Error move_feature(const Analysis &data, const Request &r, std::vector<Vec3> &verts, std::set<int> &rebuild)
{
    const auto &a = *data.geometry;
    const std::set<int> patches(r.patches.begin(), r.patches.end());
    const auto frame = feature_frame(data, r.patches);
    if (!frame)
        return Error::Selection;
    std::set<int> vertices;
    for (int patch : patches)
        for (int face : data.patches[patch].faces)
            for (int id : a.mesh.indices[face])
                vertices.insert(id);
    const Vec3 &n = frame->normal;
    Vec3 direction = r.direction;
    if (r.edge)
        direction = verts[(*r.edge)[1]] - verts[(*r.edge)[0]];
    direction -= direction.dot(n) * n;
    const double dir_norm = direction.norm();
    if (std::abs(r.value) > a.tolerance && dir_norm <= a.tolerance)
        return Error::Reference;
    const Vec3 shift = dir_norm > a.tolerance ? Vec3(r.value * (direction / dir_norm)) : Vec3::Zero();
    const Eigen::AngleAxisd rotation(r.feature_angle * PI / 180., n);
    for (int id : vertices) {
        for (int f : a.incident[id])
            if (!patches.count(a.face_patch[f]) && a.face_patch[f] != frame->base)
                return Error::Boundary;
        verts[id] = frame->center + rotation * (verts[id] - frame->center) + shift;
    }
    rebuild.insert(frame->base);
    return Error::None;
}

Error change_hole(const Analysis &data, const Request &r, std::vector<Vec3> &verts, std::set<int> &rebuild)
{
    const auto &a = *data.geometry;
    if (!r.hole)
        return Error::Selection;
    const Hole &hole = *r.hole;
    const Vec3 &axis = hole.axis;
    Vec3 shift = Vec3::Zero();
    std::vector<std::pair<int, double>> vertices;
    if (r.operation == Operation::Diameter) {
        if (r.diameter_index >= hole.diameter_vertices.size() ||
            (!r.diameter_targets.empty() && r.diameter_targets.size() != hole.diameters.size()))
            return Error::Selection;
        for (size_t i = 0; i < hole.diameters.size(); ++i) {
            const double target = !r.diameter_targets.empty() ? r.diameter_targets[i] :
                i == r.diameter_index ? r.value : hole.diameters[i];
            if (!std::isfinite(target) || target <= 2. * a.tolerance)
                return Error::InvalidSize;
            const double delta = .5 * (target - hole.diameters[i]);
            if (std::abs(delta) > a.tolerance)
                for (int id : hole.diameter_vertices[i])
                    vertices.emplace_back(id, delta);
        }
    } else {
        const auto displacement = hole_displacement(data, r);
        if (!displacement)
            return Error::Reference;
        shift = *displacement;
        for (const auto &stage : hole.diameter_vertices)
            for (int id : stage)
                vertices.emplace_back(id, 0.);
    }
    std::set<int> planar(hole.openings.begin(), hole.openings.end());
    planar.insert(hole.planar_patches.begin(), hole.planar_patches.end());
    for (const auto &[id, delta] : vertices) {
        const Vec3 out = radial(verts[id], hole.center, axis);
        if (out.norm() + delta <= a.tolerance)
            return Error::InvalidSize;
        verts[id] += shift + delta * out.normalized();
        for (int f : a.incident[id])
            if (planar.count(a.face_patch[f]))
                rebuild.insert(a.face_patch[f]);
    }
    return Error::None;
}

} // namespace

std::vector<std::pair<int, int>> attached_chamfers(const Analysis &data, int patch_id)
{
    const auto &a = *data.geometry;
    const auto &patch = data.patches[patch_id];
    const Vec3 &normal = a.patch_normals[patch_id];
    const double height = normal.dot(point_on_patch(a, patch));
    const double tolerance = 4. * a.tolerance;
    const auto relative_height = [&](int id) { return normal.dot(a.mesh.vertices[id]) - height; };
    std::set<int> candidates;
    for (const auto &loop : patch.loops)
        if (signed_area(loop, a.mesh.vertices, normal) > 0.)
            for (const auto &edge : loop)
                candidates.insert(a.face_patch[edge.outside]);

    std::vector<std::pair<int, int>> result;
    for (int candidate : candidates) {
        const Vec3 &bevel = a.patch_normals[candidate];
        const double tilt = normal.dot(bevel);
        const auto &loops = data.patches[candidate].loops;
        if (tilt <= .1 || tilt >= .995 || loops.size() != 1)
            continue;
        double bottom = 0.;
        for (const auto &edge : loops.front())
            bottom = std::min(bottom, relative_height(edge.from));
        if (bottom >= -tolerance)
            continue;
        const auto lower = [&](int id) { return std::abs(relative_height(id) - bottom) <= tolerance; };
        const auto upper = [&](int id) { return std::abs(relative_height(id)) <= tolerance; };
        int backing = -1;
        bool complete = true;
        const auto &loop = loops.front();
        for (size_t i = 0; i < loop.size(); ++i) {
            const auto &edge = loop[i];
            if (!upper(edge.from) && !lower(edge.from) && seam_corner(a, candidate, loop, i)) {
                complete = false;
                break;
            }
            if (upper(edge.from) && upper(edge.to) && a.face_patch[edge.outside] != patch_id) {
                complete = false;
                break;
            }
            if (lower(edge.from) && lower(edge.to)) {
                const int neighbor = a.face_patch[edge.outside];
                if (backing >= 0 && backing != neighbor) {
                    complete = false;
                    break;
                }
                backing = neighbor;
            }
        }
        if (!complete || backing < 0)
            continue;
        const Vec3 &side = a.patch_normals[backing];
        const double side_tilt = normal.dot(side);
        if (std::abs(side_tilt) >= .5 || side.dot(bevel) <= .1 ||
            std::abs(bevel.dot(normal.cross(side))) > 1e-4)
            continue;
        // The backing has to continue below the bevel, otherwise a sloping
        // side terminating on the bottom face would be mistaken for a chamfer.
        bool continues = false;
        for (const auto &loop : data.patches[backing].loops)
            for (const auto &edge : loop)
                if (relative_height(edge.from) < bottom - tolerance)
                    continues = true;
        if (continues)
            result.emplace_back(candidate, backing);
    }
    return result;
}

std::optional<FeatureFrame> feature_frame(const Analysis &data, const std::vector<int> &patches)
{
    if (patches.empty())
        return std::nullopt;
    const auto &a = *data.geometry;
    const std::set<int> selected(patches.begin(), patches.end());
    std::set<int> remaining = selected, seam;
    remaining.erase(patches.front());
    std::vector<int> connected{patches.front()};
    int base = -1;
    for (size_t i = 0; i < connected.size(); ++i)
        for (const auto &loop : data.patches[connected[i]].loops)
            for (const auto &edge : loop) {
                const int neighbor = a.face_patch[edge.outside];
                if (remaining.erase(neighbor))
                    connected.push_back(neighbor);
                else if (!selected.count(neighbor)) {
                    if (base >= 0 && base != neighbor)
                        return std::nullopt;
                    base = neighbor;
                    seam.insert(edge.from);
                    seam.insert(edge.to);
                }
            }
    if (!remaining.empty() || base < 0 || seam.empty())
        return std::nullopt;
    Vec3 center = Vec3::Zero();
    for (int id : seam)
        center += a.mesh.vertices[id];
    center /= double(seam.size());
    return FeatureFrame{base, center, a.patch_normals[base]};
}

std::optional<Vec3> offset_direction(const Analysis &data, int patch, OffsetAxis axis)
{
    const auto &a = *data.geometry;
    if (patch < 0 || patch >= int(a.patch_normals.size()))
        return std::nullopt;
    const Vec3 &normal = a.patch_normals[patch];
    if (axis == OffsetAxis::Normal)
        return normal;
    const int coordinate = int(axis) - 1;
    if (coordinate < 0 || coordinate >= 3)
        return std::nullopt;
    const Vec3 direction = (a.from_work.inverse() * Vec3::Unit(coordinate)).normalized();
    if (std::abs(normal.dot(direction)) < 1e-6)
        return std::nullopt;
    return direction;
}

std::optional<Vec3> hole_displacement(const Analysis &data, const Request &r)
{
    if (!r.hole || !std::isfinite(r.value))
        return std::nullopt;
    const auto &a = *data.geometry;
    const auto &axis = r.hole->axis;
    if (r.edge) {
        const auto [from, to] = *r.edge;
        const Vec3 join = a.mesh.vertices[to] - a.mesh.vertices[from];
        const Vec3 along = join - join.dot(axis) * axis;
        if (r.value < 0. || along.norm() <= a.tolerance || std::abs(join.normalized().dot(axis)) > 1e-5)
            return std::nullopt;
        const Vec3 perpendicular = axis.cross(along.normalized());
        const double before = perpendicular.dot(r.hole->center - a.mesh.vertices[from]);
        const double target = (before < 0. ? -1. : 1.) * (r.opposite ? -r.value : r.value);
        return Vec3((target - before) * perpendicular);
    }
    const Vec3 direction = r.direction - r.direction.dot(axis) * axis;
    if (direction.norm() <= a.tolerance)
        return std::nullopt;
    return Vec3(r.value * direction.normalized());
}

std::shared_ptr<Analysis> analyze(const indexed_triangle_set &mesh, const Eigen::Matrix3d &linear, const Cancelled &cancelled)
{
    auto geometry = MeshEdgeFinish::analyze(mesh, linear, cancelled, false);
    if (!geometry || cancelled())
        return {};
    auto data = std::make_shared<Analysis>();
    data->geometry = geometry;
    if (!geometry->validation_cache)
        geometry->validation_cache = MeshEdgeFinish::make_mesh_validation_cache();
    data->validation_cache = geometry->validation_cache;
    data->patches.resize(geometry->patch_normals.size());
    std::vector<std::vector<BoundaryEdge>> edges(data->patches.size());
    for (int f = 0; f < int(geometry->mesh.indices.size()); ++f) {
        if (f % 1024 == 0 && cancelled())
            return {};
        const int patch = geometry->face_patch[f];
        data->patches[patch].faces.push_back(f);
        const auto &t = geometry->mesh.indices[f];
        for (int slot = 0; slot < 3; ++slot) {
            const int outside = geometry->face_neighbors[f][slot];
            if (geometry->face_patch[outside] != patch)
                edges[patch].push_back({t[slot], t[(slot + 1) % 3], outside});
        }
    }
    std::vector<int> next_table(geometry->mesh.vertices.size(), -1);
    for (size_t i = 0; i < edges.size(); ++i) {
        if (i % 128 == 0 && cancelled())
            return {};
        auto &loops = data->patches[i].loops;
        loops = ordered_loops(edges[i], next_table);
        if (loops.size() < 2)
            continue;
        const auto &axis = geometry->patch_normals[i];
        for (const auto &loop : loops) {
            if (signed_area(loop, geometry->mesh.vertices, axis) >= 0.)
                continue;
            const auto rim = circle(loop, geometry->mesh.vertices, geometry->tolerance);
            if (rim && wall(*geometry, loop.front().outside, rim->center, axis))
                data->hole_rims.push_back({rim->center, rim->radius, int(i), loop.front().outside});
        }
    }
    return data;
}

std::shared_ptr<Hole> find_hole(const Analysis &data, int face, const Cancelled &cancelled)
{
    const auto &a = *data.geometry;
    if (face < 0 || face >= int(a.mesh.indices.size()))
        return {};
    HoleTrace trace;
    // Keep the patch and loop order stable when a through-hole has two entrances.
    for (const HoleRim &rim : data.hole_rims) {
        if (cancelled())
            return {};
        const auto &axis = a.patch_normals[rim.patch];
        if (!wall(a, face, rim.center, axis))
            continue;
        if (auto hole = trace_hole(data, {rim.center, rim.radius}, axis, face, rim.wall_face, trace, cancelled))
            return hole;
    }
    return {};
}

Result edit(const Analysis &data, const Request &request, const Cancelled &cancelled)
{
    const auto &a = *data.geometry;
    if (!std::isfinite(request.value) || !std::isfinite(request.feature_angle))
        return {{}, Error::InvalidSize};
    if (request.reference_patch >= int(data.patches.size()) ||
        std::any_of(request.patches.begin(), request.patches.end(), [&](int p) { return p < 0 || p >= int(data.patches.size()); }))
        return {{}, Error::Selection};
    if (request.edge)
        for (int i : *request.edge)
            if (i < 0 || i >= int(a.mesh.vertices.size()))
                return {{}, Error::Reference};
    if (cancelled())
        return {{}, Error::Cancelled};

    auto verts = a.mesh.vertices;
    std::set<int> rebuild;
    Error error;
    switch (request.operation) {
    case Operation::Diameter:
    case Operation::MoveHole:
        error = change_hole(data, request, verts, rebuild);
        break;
    case Operation::Translate:
        error = request.patches.empty() ? Error::Selection : move_feature(data, request, verts, rebuild);
        break;
    default:
        error = request.patches.size() == 1 ? change_plane(data, request, verts, rebuild) : Error::Selection;
        break;
    }
    if (error != Error::None)
        return {{}, error};

    Faces faces;
    bool trimmed_bevel = false;
    if (!rebuild.empty()) {
        faces.reserve(a.mesh.indices.size());
        for (size_t i = 0; i < a.mesh.indices.size(); ++i)
            if (!rebuild.count(a.face_patch[i]))
                faces.push_back(a.mesh.indices[i]);
        for (int patch : rebuild) {
            if (triangulate_patch(data.patches[patch], verts, a.patch_normals[patch], faces))
                continue;
            if (request.operation != Operation::Offset)
                return {{}, Error::Boundary};
            if (!trim_exterior_bevel(data, request, verts, faces, cancelled))
                return {{}, cancelled() ? Error::Cancelled : Error::OffsetBoundary};
            trimmed_bevel = true;
            break;
        }
    }
    if (cancelled())
        return {{}, Error::Cancelled};

    const size_t orig_vcount = a.original_vertices.size();
    const Eigen::Matrix3d to_work = a.from_work.inverse();
    const double tol_sq = a.tolerance * a.tolerance;
    std::vector<char> vert_changed(verts.size(), false);
    std::vector<size_t> moved_orig_verts;
    for (size_t id = 0; id < verts.size(); ++id) {
        if (id >= orig_vcount || verts[id] != a.mesh.vertices[id]) {
            vert_changed[id] = true;
            if (id < orig_vcount)
                moved_orig_verts.push_back(id);
        }
    }

    auto to_stored_vertex = [&](size_t id, Vec3f &stored) -> Error {
        if (!vert_changed[id]) {
            stored = a.original_vertices[id];
            return Error::None;
        }
        const Vec3 p = a.local_origin + a.from_work * verts[id];
        stored = p.cast<float>();
        if (!stored.allFinite())
            return Error::InvalidMesh;
        if ((to_work * (stored.cast<double>() - a.local_origin) - verts[id]).squaredNorm() > tol_sq)
            return Error::Precision;
        return Error::None;
    };

    // Fast path: topology unchanged and all source vertices referenced.
    // Avoids full-mesh index remapping and preserves unmodified float coordinates bit-exactly.
    if (rebuild.empty() && a.all_vertices_used) {
        indexed_triangle_set mesh;
        mesh.vertices = a.original_vertices;
        mesh.indices = a.mesh.indices;
        for (size_t id : moved_orig_verts) {
            const Error err = to_stored_vertex(id, mesh.vertices[id]);
            if (err != Error::None)
                return {{}, err};
        }
        std::vector<char> excluded_faces(a.mesh.indices.size(), false);
        std::vector<size_t> changed_faces;
        for (size_t id : moved_orig_verts) {
            for (int f : a.incident[id]) {
                if (!excluded_faces[f]) {
                    excluded_faces[f] = true;
                    changed_faces.push_back(size_t(f));
                }
            }
        }
        const bool valid = MeshEdgeFinish::valid_edited_mesh_incremental(
            mesh, a, changed_faces, excluded_faces, nullptr, true, data.validation_cache.get());
        if (!valid)
            return {{}, request.operation == Operation::Offset ? Error::OffsetIntersection : Error::Boundary};
        if (cancelled())
            return {{}, Error::Cancelled};
        return {std::move(mesh), Error::None};
    }

    indexed_triangle_set mesh;
    const Faces &output = rebuild.empty() ? a.mesh.indices : faces;
    mesh.indices.reserve(output.size());
    mesh.vertices.reserve(verts.size());
    std::vector<int> remap(verts.size(), -1);
    for (auto f : output) {
        for (int &id : f) {
            int &index = remap[id];
            if (index == -1) {
                Vec3f stored;
                const Error err = to_stored_vertex(size_t(id), stored);
                if (err != Error::None)
                    return {{}, err};
                index = int(mesh.vertices.size());
                mesh.vertices.push_back(stored);
            }
            id = index;
        }
        mesh.indices.push_back(f);
    }

    bool valid = false;
    if (!trimmed_bevel && !rebuild.empty()) {
        std::vector<char> excluded_source(a.mesh.indices.size(), false);
        std::vector<size_t> changed_output;
        size_t out_idx = 0;
        for (size_t i = 0; i < a.mesh.indices.size(); ++i) {
            if (rebuild.count(a.face_patch[i])) {
                excluded_source[i] = true;
            } else {
                const auto &t = a.mesh.indices[i];
                if (vert_changed[t[0]] || vert_changed[t[1]] || vert_changed[t[2]]) {
                    excluded_source[i] = true;
                    changed_output.push_back(out_idx);
                }
                ++out_idx;
            }
        }
        while (out_idx < mesh.indices.size())
            changed_output.push_back(out_idx++);
        valid = MeshEdgeFinish::valid_edited_mesh_incremental(
            mesh, a, changed_output, excluded_source, &remap, false, data.validation_cache.get());
    } else {
        valid = MeshEdgeFinish::valid_edited_mesh(mesh, a.euler, data.validation_cache.get());
    }
    if (!valid)
        return {{}, request.operation == Operation::Offset ? Error::OffsetIntersection : Error::Boundary};
    if (cancelled())
        return {{}, Error::Cancelled};
    return {std::move(mesh), Error::None};
}

} // namespace Slic3r::MeshFaceEdit
