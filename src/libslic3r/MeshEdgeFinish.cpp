///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "MeshEdgeFinishCutter.hpp"
#include "StepTopology.hpp"

#include <Eigen/LU>
#include <Eigen/SVD>
#include <tbb/blocked_range.h>
#include <tbb/parallel_reduce.h>
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <map>
#include <set>
#include <unordered_map>
#include <unordered_set>

namespace Slic3r::MeshEdgeFinish {
namespace {

constexpr double pi = 3.14159265358979323846;
constexpr double plane_angle = 0.999962; // cos(0.5 degrees)
using Vec2 = Eigen::Vector2d;
using Neighbors = std::vector<std::array<int, 3>>;
using Borders = std::vector<std::vector<Segment>>;

double signed_volume(const Surface &mesh)
{
    double volume = 0.;
    for (const auto &f : mesh.indices)
        volume += mesh.vertices[f[0]].dot(mesh.vertices[f[1]].cross(mesh.vertices[f[2]]));
    return volume / 6.;
}

bool topology(const Surface &mesh, Neighbors &neighbors, FlatAdjacency &incident, int64_t &euler, bool &all_vertices_used)
{
    const int num_faces = int(mesh.indices.size());
    const int num_verts = int(mesh.vertices.size());
    incident.offsets.assign(size_t(num_verts) + 1, 0);
    std::vector<int> bucket_offsets(size_t(num_verts) + 1, 0);
    for (int f = 0; f < num_faces; ++f) {
        const auto &v = mesh.indices[f];
        if (v[0] < 0 || v[1] < 0 || v[2] < 0 || v[0] >= num_verts || v[1] >= num_verts || v[2] >= num_verts ||
            v[0] == v[1] || v[1] == v[2] || v[2] == v[0])
            return false;
        ++incident.offsets[v[0] + 1];
        ++incident.offsets[v[1] + 1];
        ++incident.offsets[v[2] + 1];
        ++bucket_offsets[std::min(v[0], v[1]) + 1];
        ++bucket_offsets[std::min(v[1], v[2]) + 1];
        ++bucket_offsets[std::min(v[2], v[0]) + 1];
    }
    int64_t used_vertices = 0;
    for (int i = 1; i <= num_verts; ++i) {
        if (incident.offsets[i] > 0)
            ++used_vertices;
        incident.offsets[i] += incident.offsets[i - 1];
        bucket_offsets[i] += bucket_offsets[i - 1];
    }
    all_vertices_used = (used_vertices == num_verts);

    struct HalfEdgeEntry {
        int hi;
        int face;
        uint8_t slot;
        uint8_t forward;
    };
    incident.data.resize(size_t(num_faces) * 3);
    std::vector<HalfEdgeEntry> buckets(size_t(num_faces) * 3);
    std::vector<int> inc_cursor = incident.offsets;
    std::vector<int> bkt_cursor = bucket_offsets;
    for (int f = 0; f < num_faces; ++f) {
        const auto &v = mesh.indices[f];
        for (int i = 0; i < 3; ++i) {
            const int a = v[i], b = v[(i + 1) % 3];
            incident.data[inc_cursor[a]++] = f;
            const int lo = std::min(a, b), hi = std::max(a, b);
            buckets[bkt_cursor[lo]++] = {hi, f, uint8_t(i), uint8_t(a == lo)};
        }
    }

    neighbors.assign(num_faces, {{-1, -1, -1}});
    int64_t num_edges = 0;
    for (int u = 0; u < num_verts; ++u) {
        const int begin = bucket_offsets[u], end = bucket_offsets[u + 1];
        const int count = end - begin;
        if (count == 0)
            continue;
        if ((count & 1) != 0)
            return false;
        HalfEdgeEntry *span = buckets.data() + begin;
        if (count <= 24) {
            for (int i = 0; i < count; ++i) {
                if (span[i].hi < 0)
                    continue;
                int match = -1;
                for (int j = i + 1; j < count; ++j) {
                    if (span[j].hi == span[i].hi) {
                        if (match >= 0 || span[j].forward == span[i].forward)
                            return false;
                        match = j;
                    }
                }
                if (match < 0)
                    return false;
                neighbors[span[i].face][span[i].slot] = span[match].face;
                neighbors[span[match].face][span[match].slot] = span[i].face;
                span[match].hi = -1;
                ++num_edges;
            }
        } else {
            std::sort(span, span + count, [](const HalfEdgeEntry &x, const HalfEdgeEntry &y) { return x.hi < y.hi; });
            for (int i = 0; i < count; i += 2) {
                if (span[i].hi != span[i + 1].hi || span[i].forward == span[i + 1].forward ||
                    (i + 2 < count && span[i + 2].hi == span[i].hi))
                    return false;
                neighbors[span[i].face][span[i].slot] = span[i + 1].face;
                neighbors[span[i + 1].face][span[i + 1].slot] = span[i].face;
                ++num_edges;
            }
        }
    }

    std::vector<int> queue;
    queue.reserve(num_faces);
    queue.push_back(0);
    std::vector<uint8_t> seen(num_faces, 0);
    seen[0] = 1;
    for (size_t i = 0; i < queue.size(); ++i)
        for (int next : neighbors[queue[i]])
            if (!seen[next]) {
                seen[next] = 1;
                queue.push_back(next);
            }
    if (int(queue.size()) != num_faces)
        return false;

    // On a closed edge-manifold surface, the link of every vertex decomposes into
    // disjoint cycles. Walking the unique successor around vertex visits the full
    // incident fan iff the vertex is manifold.
    for (int vertex = 0; vertex < num_verts; ++vertex) {
        const auto fan = incident[vertex];
        if (fan.empty())
            continue;
        const int start_face = fan.front();
        int cur = start_face;
        size_t steps = 0;
        do {
            const auto &f = mesh.indices[cur];
            const int slot = f[0] == vertex ? 2 : (f[1] == vertex ? 0 : 1);
            cur = neighbors[cur][slot];
            ++steps;
        } while (cur != start_face && steps <= fan.size());
        if (cur != start_face || steps != fan.size())
            return false; // disconnected fans sharing a vertex
    }
    euler = used_vertices - num_edges + int64_t(num_faces);
    return true;
}

bool planar_patches(Analysis &out, const Neighbors &neighbors, Borders *borders, const Cancelled &cancelled)
{
    const auto &mesh = out.mesh;
    std::vector<Vec3> normals;
    normals.reserve(mesh.indices.size());
    for (const auto &f : mesh.indices) {
        const Vec3 cross = (mesh.vertices[f[1]] - mesh.vertices[f[0]]).cross(mesh.vertices[f[2]] - mesh.vertices[f[0]]);
        if (!cross.allFinite() || cross.squaredNorm() == 0.)
            return false;
        normals.push_back(cross.normalized());
    }
    out.face_patch.assign(mesh.indices.size(), -1);
    std::vector<int> queue;
    for (int f = 0; f < int(mesh.indices.size()); ++f) {
        if (out.face_patch[f] != -1)
            continue;
        if (cancelled())
            return false;
        const int patch = int(out.patch_normals.size());
        const Vec3 &normal = normals[f];
        const Vec3 &origin = mesh.vertices[mesh.indices[f][0]];
        const uint32_t seed_fid = out.step_topology ? out.step_topology->face_id_for_triangle(size_t(f)) : kInvalidStepFaceId;
        const OCCTFaceTopology *seed_ft = out.step_topology ? out.step_topology->face_for_triangle(size_t(f)) : nullptr;
        Vec3 patch_normal = normal;
        if (seed_ft && seed_ft->kind == OCCTSurfaceKind::Plane) {
            const Vec3 cad_n(seed_ft->axis[0], seed_ft->axis[1], seed_ft->axis[2]);
            if (cad_n.norm() > 1e-12 && cad_n.normalized().dot(normal) > 0.99)
                patch_normal = cad_n.normalized();
        }
        out.patch_normals.push_back(patch_normal);
        queue.assign(1, f);
        out.face_patch[f] = patch;
        for (size_t i = 0; i < queue.size(); ++i)
            for (int n : neighbors[queue[i]]) {
                if (out.face_patch[n] != -1 || normals[n].dot(normal) < plane_angle)
                    continue;
                if (out.step_topology) {
                    const uint32_t nb_fid = out.step_topology->face_id_for_triangle(size_t(n));
                    const OCCTFaceTopology *nb_ft = out.step_topology->face_for_triangle(size_t(n));
                    const bool seed_is_plane = seed_ft && seed_ft->kind == OCCTSurfaceKind::Plane;
                    const bool nb_is_plane   = nb_ft && nb_ft->kind == OCCTSurfaceKind::Plane;
                    if (seed_is_plane != nb_is_plane)
                        continue;
                    if (seed_is_plane && nb_is_plane && seed_fid != nb_fid)
                        continue;
                    const bool seed_is_curved = seed_ft && (seed_ft->kind == OCCTSurfaceKind::Cylinder || seed_ft->kind == OCCTSurfaceKind::Cone);
                    const bool nb_is_curved   = nb_ft && (nb_ft->kind == OCCTSurfaceKind::Cylinder || nb_ft->kind == OCCTSurfaceKind::Cone);
                    if (seed_is_plane && nb_is_curved)
                        continue;
                    if (seed_is_curved && nb_is_plane)
                        continue;
                }
                const auto &ids = mesh.indices[n];
                if (std::abs(normal.dot(mesh.vertices[ids[0]] - origin)) <= out.tolerance &&
                    std::abs(normal.dot(mesh.vertices[ids[1]] - origin)) <= out.tolerance &&
                    std::abs(normal.dot(mesh.vertices[ids[2]] - origin)) <= out.tolerance) {
                    out.face_patch[n] = patch;
                    queue.push_back(n);
                }
            }
    }
    if (borders) {
        borders->resize(out.patch_normals.size());
        for (int face = 0; face < int(mesh.indices.size()); ++face)
            for (int slot = 0; slot < 3; ++slot) {
                const int other = neighbors[face][slot], patch = out.face_patch[face];
                if (out.face_patch[other] != patch)
                    (*borders)[patch].push_back({mesh.indices[face][slot], mesh.indices[face][(slot + 1) % 3], face, other});
            }
    }
    return true;
}

Borders build_borders(const Analysis &out)
{
    Borders borders(out.patch_normals.size());
    for (int face = 0; face < int(out.mesh.indices.size()); ++face)
        for (int slot = 0; slot < 3; ++slot) {
            const int other = out.face_neighbors[face][slot], patch = out.face_patch[face];
            if (out.face_patch[other] != patch)
                borders[patch].push_back({out.mesh.indices[face][slot], out.mesh.indices[face][(slot + 1) % 3], face, other});
        }
    return borders;
}

void finalize_edges(Analysis &out)
{
    if (out.mesh.vertices.empty())
        return;
    Vec3 lower = out.mesh.vertices.front(), upper = lower;
    for (const Vec3 &p : out.mesh.vertices) {
        lower = lower.cwiseMin(p);
        upper = upper.cwiseMax(p);
    }
    const double extent = (upper - lower).norm();
    for (Edge &edge : out.edges)
        edge.retreat = std::min(edge.retreat, extent);
    out.facet_segments.assign(out.mesh.indices.size(), {});
    for (size_t i = 0; i < out.edges.size(); ++i)
        for (size_t j = 0; j < out.edges[i].segments.size(); ++j) {
            const Segment &s = out.edges[i].segments[j];
            for (int f : {s.face, s.other_face}) {
                out.facet_segments[f].emplace_back(i, j);
                for (int next : out.face_neighbors[f])
                    out.facet_segments[next].emplace_back(i, j);
            }
        }
}

// Distance to the first boundary in a support plane, across a strip swept
// perpendicular to the edge. Subsequent 3D validation also checks its corners.
double strip_limit(const Analysis &a, const std::vector<Segment> &border, int from, int to, const Vec3 &side,
    const std::vector<int> &excluded)
{
    const Vec3 origin = a.mesh.vertices[from];
    const Vec3 axis = (a.mesh.vertices[to] - origin).normalized();
    const double length = (a.mesh.vertices[to] - origin).norm();
    const double eps = a.tolerance;
    double best = std::numeric_limits<double>::infinity();
    for (const Segment &s : border) {
        if (std::find(excluded.begin(), excluded.end(), a.face_patch[s.other_face]) != excluded.end())
            continue;
        const Vec3 u = a.mesh.vertices[s.from] - origin, v = a.mesh.vertices[s.to] - origin;
        const double x = u.dot(axis), y = v.dot(axis), du = u.dot(side), dv = v.dot(side);
        if (std::max(x, y) < eps || std::min(x, y) > length - eps || std::max(du, dv) <= eps)
            continue;
        double lo = 0., hi = 1.;
        if (std::abs(y - x) > eps) {
            const double t0 = (eps - x) / (y - x), t1 = (length - eps - x) / (y - x);
            lo = std::max(lo, std::min(t0, t1));
            hi = std::min(hi, std::max(t0, t1));
        }
        if (lo <= hi) {
            const double d_lo = du + lo * (dv - du);
            const double d_hi = du + hi * (dv - du);
            if (std::max(d_lo, d_hi) <= eps)
                continue;
            best = std::min(best, std::max(0., std::min(d_lo, d_hi)));
        }
    }
    return best;
}

void recognize_rim(Analysis &a, const Borders &borders, int patch, const std::vector<Segment> &loop,
    std::vector<bool> &curved)
{
    const Vec3 normal = a.patch_normals[patch];
    const Vec3 origin = a.mesh.vertices[loop.front().from];

    // Check if every adjacent wall face in this closed loop belongs to a coaxial analytical STEP cylinder.
    bool step_cyl_ok = false;
    Vec3 step_center = Vec3::Zero();
    double step_radius = 0.;
    bool step_internal = false;
    if (a.step_topology && loop.size() >= 8) {
        const OCCTFaceTopology *ft0 = a.step_topology->face_for_triangle(size_t(loop.front().other_face));
        if (ft0 && ft0->kind == OCCTSurfaceKind::Cylinder && ft0->radius > a.tolerance) {
            const Vec3 ax0(ft0->axis[0], ft0->axis[1], ft0->axis[2]);
            const double ax0_n = ax0.norm();
            if (ax0_n > 1e-12 && std::abs((ax0 / ax0_n).dot(normal)) > 1. - 1e-4) {
                const Vec3 ax_u = ax0 / ax0_n;
                const Vec3 orig0(ft0->origin[0], ft0->origin[1], ft0->origin[2]);
                const double t_plane = normal.dot(origin - orig0) / normal.dot(ax_u);
                const Vec3 proj_c = orig0 + t_plane * ax_u;
                const double r0 = ft0->radius;
                const double tol_match = std::max(1e-3, 1e-4 * r0);
                bool all_match = true;
                for (const Segment &s : loop) {
                    const OCCTFaceTopology *ft = a.step_topology->face_for_triangle(size_t(s.other_face));
                    if (!ft || ft->kind != OCCTSurfaceKind::Cylinder || ft->is_internal != ft0->is_internal ||
                        std::abs(ft->radius - r0) > tol_match) {
                        all_match = false;
                        break;
                    }
                    const Vec3 axi(ft->axis[0], ft->axis[1], ft->axis[2]);
                    if (axi.norm() <= 1e-12 || std::abs(axi.normalized().dot(ax_u)) <= 1. - 1e-4) {
                        all_match = false;
                        break;
                    }
                    const Vec3 oi(ft->origin[0], ft->origin[1], ft->origin[2]);
                    const Vec3 d = oi - proj_c;
                    if ((d - d.dot(ax_u) * ax_u).norm() > tol_match) {
                        all_match = false;
                        break;
                    }
                }
                if (all_match) {
                    step_cyl_ok = true;
                    step_center = proj_c;
                    step_radius = r0;
                    step_internal = ft0->is_internal;
                }
            }
        }
    }

    const size_t min_sides = step_cyl_ok ? 8u : 24u;
    if (loop.size() < min_sides)
        return;

    std::vector<int> corners;
    Vec3 area = Vec3::Zero();
    for (size_t i = 0; i < loop.size(); ++i) {
        const Vec3 p = a.mesh.vertices[loop[i].from];
        const Vec3 u = p - a.mesh.vertices[loop[(i + loop.size() - 1) % loop.size()].from];
        const Vec3 v = a.mesh.vertices[loop[i].to] - p;
        const double u_len = u.norm(), v_len = v.norm();
        // Use turn angle instead of distance scaled by part tolerance so fine CAD holes stay intact.
        if (u_len > 0. && v_len > 0. && (u.dot(v) <= 0. || u.cross(v).norm() > 1e-4 * u_len * v_len))
            corners.push_back(loop[i].from);
        area += (p - origin).cross(a.mesh.vertices[loop[i].to] - origin);
    }
    if (corners.size() < min_sides || std::abs(area.dot(normal)) <= a.tolerance * a.tolerance)
        return;
    const bool inner = area.dot(normal) < 0.;
    if (step_cyl_ok && inner != step_internal)
        step_cyl_ok = false;
    if (!step_cyl_ok && corners.size() < 24)
        return;

    Vec3 fit_center = Vec3::Zero();
    double radius = 0.;
    if (step_cyl_ok) {
        fit_center = step_center;
        radius = step_radius;
    } else {
        const Vec3 x = (a.mesh.vertices[corners[1]] - a.mesh.vertices[corners[0]]).normalized();
        const Vec3 y = normal.cross(x).normalized();
        std::vector<Vec2> xy;
        Vec2 mean = Vec2::Zero();
        for (int i : corners) {
            const Vec3 p = a.mesh.vertices[i] - origin;
            xy.emplace_back(p.dot(x), p.dot(y));
            mean += xy.back();
        }
        mean /= double(xy.size());
        Eigen::Matrix2d fit = Eigen::Matrix2d::Zero();
        Vec2 rhs = Vec2::Zero();
        for (const Vec2 &p : xy) {
            const Vec2 q = p - mean;
            fit += q * q.transpose();
            rhs += q.squaredNorm() * q;
        }
        if (fit.determinant() <= 0.)
            return;
        const Vec2 c = mean + 0.5 * (fit.inverse() * rhs);
        for (const Vec2 &p : xy)
            radius += (p - c).norm();
        radius /= xy.size();
        if (!std::isfinite(radius) || radius <= a.tolerance)
            return;
        fit_center = origin + c.x() * x + c.y() * y;
    }

    const Vec3 x_dir = (a.mesh.vertices[corners[0]] - fit_center).normalized();
    const Vec3 y_dir = normal.cross(x_dir).normalized();
    const double max_step = step_cyl_ok ? (pi / 3. + 0.05) : (pi / 12. + 1e-5);
    const double rad_tol  = step_cyl_ok ? std::max(4. * a.tolerance, 0.005 * radius) : std::max(3. * a.tolerance, 0.002 * radius);
    const double sum_tol  = step_cyl_ok ? 1e-3 : 1e-5;
    double angle_sum = 0.;
    for (size_t i = 0; i < corners.size(); ++i) {
        const Vec3 du3 = a.mesh.vertices[corners[i]] - fit_center;
        const Vec3 dv3 = a.mesh.vertices[corners[(i + 1) % corners.size()]] - fit_center;
        const Vec2 u(du3.dot(x_dir), du3.dot(y_dir));
        const Vec2 v(dv3.dot(x_dir), dv3.dot(y_dir));
        const double angle = std::atan2((inner ? -1. : 1.) * (u.x() * v.y() - u.y() * v.x()), u.dot(v));
        if (std::abs(u.norm() - radius) > rad_tol || angle <= 0. || angle > max_step)
            return;
        angle_sum += angle;
    }
    if (std::abs(angle_sum - 2. * pi) > sum_tol)
        return;

    Edge e;
    e.kind = Kind::Rim;
    e.outer_rim = !inner;
    e.normal = normal;
    e.center = fit_center;
    e.corners = std::move(corners);
    e.patches.push_back(patch);
    std::unordered_set<int> walls;
    const double axial_tol = std::max(a.tolerance / std::max(radius, 1.), 1e-3);
    e.retreat = e.depth = std::numeric_limits<double>::infinity();
    for (const Segment &s : loop) {
        const int wall = a.face_patch[s.other_face];
        const Vec3 &wall_normal = a.patch_normals[wall];
        const Vec3 p = a.mesh.vertices[s.from];
        if (std::abs(wall_normal.dot(normal)) > axial_tol ||
            (inner ? 1. : -1.) * wall_normal.dot(e.center - p) <= a.tolerance)
            return;
        if (walls.insert(wall).second)
            e.patches.push_back(wall);
    }
    // On perforated plates each chord tests every boundary on the supporting
    // plane. Reduce independent strips without changing edge order or sampling.
    using Range = tbb::blocked_range<size_t>;
    const auto clearance = [&](const Range &range, double best) {
        for (size_t i = range.begin(); i < range.end(); ++i) {
            const Segment &s = loop[i];
            const Vec3 &p = a.mesh.vertices[s.from];
            const Vec3 inward = normal.cross(a.mesh.vertices[s.to] - p).normalized();
            best = std::min(best, strip_limit(a, borders[patch], s.from, s.to, inward, {}));
            if (!inner)
                best = std::min(best, inward.dot(e.center - p));
        }
        return best;
    };
    const Range range(0, loop.size(), 16);
    e.retreat = loop.size() * borders[patch].size() < 100000 ?
        clearance(range, e.retreat) : tbb::parallel_reduce(range, e.retreat, clearance,
            [](double x, double y) { return std::min(x, y); });
    // Staggered cylinder tessellations split a wall along diagonals. Follow
    // the connected axial patches and measure only their exposed boundary.
    for (size_t i = 1; i < e.patches.size(); ++i) {
        for (const Segment &s : borders[e.patches[i]]) {
            const int next = a.face_patch[s.other_face];
            if (next == patch || walls.count(next))
                continue;
            const Vec3 &n = a.patch_normals[next];
            const Vec3 p = a.mesh.vertices[s.from] - e.center;
            if (std::abs(n.dot(normal)) <= axial_tol &&
                (inner ? -1. : 1.) * n.dot(p) > a.tolerance &&
                std::all_of(borders[next].begin(), borders[next].end(), [&](const Segment &b) {
                    const Vec3 v = a.mesh.vertices[b.from] - e.center;
                    return std::abs(v.cross(normal).norm() - radius) <= rad_tol;
                })) {
                walls.insert(next);
                e.patches.push_back(next);
                continue;
            }
            e.depth = std::min({e.depth, -normal.dot(p), normal.dot(e.center - a.mesh.vertices[s.to])});
        }
    }
    for (size_t i = 1; i < e.patches.size(); ++i)
        curved[e.patches[i]] = true;
    if (std::isfinite(e.depth) && e.depth > a.tolerance && e.retreat > a.tolerance) {
        e.segments = loop;
        a.edges.push_back(std::move(e));
    }
}

void rims(Analysis &out, const Borders &borders, std::vector<bool> &curved, const Cancelled &cancelled)
{
    const size_t min_boundary = out.step_topology ? 8u : 24u;
    for (int patch = 0; patch < int(borders.size()); ++patch) {
        if (cancelled())
            return;
        const auto &boundary = borders[patch];
        if (boundary.size() < min_boundary)
            continue;
        std::map<int, int> next;
        for (int i = 0; i < int(boundary.size()); ++i) {
            auto [it, unique] = next.emplace(boundary[i].from, i);
            if (!unique)
                it->second = -1;
        }
        std::vector<bool> used(boundary.size(), false);
        for (int i = 0; i < int(boundary.size()); ++i) {
            if (used[i])
                continue;
            std::vector<Segment> loop;
            int current = i;
            do {
                used[current] = true;
                const Segment &s = boundary[current];
                loop.push_back(s);
                const auto it = next.find(s.to);
                current = it == next.end() ? -1 : it->second;
            } while (current >= 0 && !used[current]);
            if (current == i)
                recognize_rim(out, borders, patch, loop, curved);
        }
    }
}

void straight_edges(Analysis &out, const Borders &borders, const FlatAdjacency &incident,
    const std::vector<bool> &curved, const Cancelled &cancelled)
{
    const auto &v = out.mesh.vertices;
    for (int p = 0; p < int(borders.size()); ++p) {
        if (cancelled())
            return;
        if (curved[p])
            continue;
        std::map<int, std::vector<Segment>> groups;
        const Vec3 &n = out.patch_normals[p];
        for (const Segment &s : borders[p]) {
            const int other = out.face_patch[s.other_face];
            if (other <= p || curved[other] || std::abs(n.dot(out.patch_normals[other])) >= plane_angle)
                continue;
            const auto &f = out.mesh.indices[s.other_face];
            for (int k = 0; k < 3; ++k) {
                const int i = f[k];
                if (i != s.from && i != s.to && n.dot(v[i] - v[s.from]) < -out.tolerance)
                    groups[other].push_back(s);
            }
        }
        for (const auto &[q, segments] : groups) {
            const Vec3 &m = out.patch_normals[q];
            std::map<int, std::vector<size_t>> at;
            for (size_t i = 0; i < segments.size(); ++i) {
                at[segments[i].from].push_back(i);
                at[segments[i].to].push_back(i);
            }
            std::vector<bool> used(segments.size(), false);
            for (const auto &[start, hits] : at) {
                if (hits.size() != 1 || used[hits.front()])
                    continue;
                Edge e;
                e.patches = {p, q};
                int end = start;
                do {
                    const auto &options = at.at(end);
                    const auto next = std::find_if(options.begin(), options.end(), [&](size_t i) { return !used[i]; });
                    if (next == options.end())
                        break;
                    used[*next] = true;
                    Segment s = segments[*next];
                    if (s.from != end)
                        std::swap(s.from, s.to);
                    e.segments.push_back(s);
                    end = s.to;
                } while (at.at(end).size() == 2);
                if (end == start || at.at(end).size() != 1)
                    continue;
                const Vec3 direction = (v[end] - v[start]).normalized();
                if ((v[end] - v[start]).norm() <= out.tolerance ||
                    std::any_of(e.segments.begin(), e.segments.end(), [&](const Segment &s) {
                        return (v[s.from] - v[start]).cross(direction).norm() > out.tolerance;
                    }))
                    continue;
                e.corners = {start, end};
                e.side_a = (-m + n * n.dot(m)).normalized();
                e.side_b = (-n + m * m.dot(n)).normalized();
                e.angle = std::acos(std::clamp(e.side_a.dot(e.side_b), -1., 1.));
                for (size_t i = 0; i < 2; ++i) {
                    std::set<int> ends;
                    for (int face : incident[e.corners[i]]) {
                        const int id = out.face_patch[face];
                        if (id != p && id != q)
                            ends.insert(id);
                    }
                    if (ends.size() == 1 &&
                        (i == 0 ? -1. : 1.) * out.patch_normals[*ends.begin()].dot(direction) > 0.01)
                        e.end_patches[i] = *ends.begin();
                }
                if (e.end_patches[0] < 0 || e.end_patches[1] < 0)
                    continue;
                const auto [cap_a, cap_b] = e.end_patches;
                e.retreat = std::min(strip_limit(out, borders[p], start, end, e.side_a, {q, cap_a, cap_b}),
                    strip_limit(out, borders[q], start, end, e.side_b, {p, cap_a, cap_b}));
                if (e.retreat <= out.tolerance)
                    continue;
                e.patches.insert(e.patches.end(), {cap_a, cap_b});
                out.edges.push_back(std::move(e));
            }
        }
    }
}

int arc_segments(double radius, double angle)
{
    // Reserve some of the 0.02 mm budget for seam and output rounding.
    const double half_step = 2. * std::asin(std::sqrt(std::min(1., 0.008 / radius)));
    return std::max(3, int(std::ceil(angle / (2. * half_step))));
}

void join_rings(Surface &mesh, int count, int first_fan_corner = 0, bool annular = false, bool centered = false)
{
    const int rings = int(mesh.vertices.size()) / count;
    for (int i = 0; i < (annular ? rings : rings - 1); ++i)
        for (int j = 0; j < count; ++j) {
            const int next = (j + 1) % count, k = i * count;
            const int other = ((i + 1) % rings) * count;
            mesh.indices.emplace_back(k + j, k + next, other + next);
            mesh.indices.emplace_back(k + j, other + next, other + j);
        }
    const int end = (rings - 1) * count;
    // A fan from a rim vertex can fold over short, nearly collinear STL edges.
    if (centered) {
        for (int base : {0, end}) {
            Vec3 center = Vec3::Zero();
            for (int j = 0; j < count; ++j)
                center += mesh.vertices[base + j];
            const int hub = int(mesh.vertices.size());
            mesh.vertices.push_back(center / count);
            for (int j = 0; j < count; ++j) {
                const int a = base + j, b = base + (j + 1) % count;
                mesh.indices.emplace_back(hub, base == 0 ? b : a, base == 0 ? a : b);
            }
        }
    } else for (int j = 1; !annular && j < count - 1; ++j) {
        const int i0 = first_fan_corner, i1 = (i0 + j) % count, i2 = (i0 + j + 1) % count;
        mesh.indices.emplace_back(i0, i2, i1);
        mesh.indices.emplace_back(end + i0, end + i1, end + i2);
    }
    if (signed_volume(mesh) < 0.)
        for (auto &f : mesh.indices)
            std::swap(f[1], f[2]);
}

} // namespace

std::shared_ptr<Analysis> analyze(const indexed_triangle_set &mesh, const Eigen::Matrix3d &linear,
    const Cancelled &cancelled, bool find_edges, const StepTopology *step_topo, bool find_rims)
{
    if (mesh.indices.size() < 4 || mesh.vertices.size() < 4 || !linear.allFinite() || linear.determinant() == 0.)
        return {};
    auto out = std::make_shared<Analysis>();
    out->local_origin = mesh.vertices.front().cast<double>();
    // Strip the rigid part of the transform before building exact planes.
    // Transforming a coplanar STL into world space first can introduce slivers.
    const Eigen::Matrix3d gram = linear.transpose() * linear;
    if (!gram.allFinite())
        return {};
    Eigen::Matrix3d metric = gram.diagonal().cwiseSqrt().asDiagonal();
    const Eigen::Matrix3d diagonal = gram.diagonal().asDiagonal();
    if ((gram - diagonal).norm() > 32. * std::numeric_limits<double>::epsilon() * diagonal.norm()) {
        const Eigen::JacobiSVD<Eigen::Matrix3d> svd(linear, Eigen::ComputeFullV);
        metric = svd.matrixV() * svd.singularValues().asDiagonal() * svd.matrixV().transpose();
    }
    out->from_work = metric.inverse();
    if (!out->from_work.allFinite())
        return {};
    out->mirrored = linear.determinant() < 0.;
    out->original_vertices = mesh.vertices;
    out->mesh.indices = mesh.indices;
    out->mesh.vertices.reserve(mesh.vertices.size());
    Vec3 lower = Vec3::Zero(), upper = Vec3::Zero();
    for (const stl_vertex &v : mesh.vertices) {
        const Vec3 p = metric * (v.cast<double>() - out->local_origin);
        if (!p.allFinite())
            return {};
        lower = lower.cwiseMin(p);
        upper = upper.cwiseMax(p);
        out->mesh.vertices.push_back(p);
    }
    out->tolerance = std::max(1e-5, (upper - lower).norm() * 8. * std::numeric_limits<float>::epsilon());
    if (!std::isfinite(out->tolerance))
        return {};
    if (step_topo && step_topo->matches_mesh(mesh)) {
        Eigen::Transform<double, 3, Eigen::Affine> to_work = Eigen::Transform<double, 3, Eigen::Affine>::Identity();
        to_work.linear() = metric;
        to_work.translation() = -metric * out->local_origin;
        out->step_topology = step_topo->clone_with_transformed_faces(to_work, false);
    }
    Neighbors neighbors;
    FlatAdjacency incident;
    Borders borders;
    if (!topology(out->mesh, neighbors, incident, out->euler, out->all_vertices_used) || signed_volume(out->mesh) <= 0. ||
        !planar_patches(*out, neighbors, find_edges ? &borders : nullptr, cancelled))
        return {};
    out->face_neighbors = std::move(neighbors);
    out->incident = std::move(incident);
    if (!find_edges)
        return out;
    std::vector<bool> curved(borders.size(), false);
    if (find_rims) {
        rims(*out, borders, curved, cancelled);
        if (cancelled())
            return {};
        out->rims_extracted = true;
    }
    straight_edges(*out, borders, out->incident, curved, cancelled);
    if (cancelled())
        return {};
    finalize_edges(*out);
    return out;
}

std::shared_ptr<Analysis> with_rims(const Analysis &base, const Cancelled &cancelled)
{
    auto out = std::make_shared<Analysis>(base);
    if (out->rims_extracted)
        return out;
    if (out->face_neighbors.size() != out->mesh.indices.size() || out->face_patch.size() != out->mesh.indices.size())
        return {};
    const Borders borders = build_borders(*out);
    std::vector<bool> curved(borders.size(), false);
    const size_t existing_count = out->edges.size();
    rims(*out, borders, curved, cancelled);
    if (cancelled())
        return {};
    std::vector<Edge> filtered;
    filtered.reserve(out->edges.size());
    for (size_t i = 0; i < out->edges.size(); ++i) {
        Edge &e = out->edges[i];
        if (i < existing_count && e.kind == Kind::Straight && e.patches.size() >= 2 &&
            (curved[e.patches[0]] || curved[e.patches[1]]))
            continue;
        filtered.push_back(std::move(e));
    }
    out->edges = std::move(filtered);
    out->rims_extracted = true;
    finalize_edges(*out);
    return out;
}

static int joint_support_plane(const Edge &a, const Edge &b, int vertex)
{
    if (&a == &b || a.kind != Kind::Straight || b.kind != Kind::Straight)
        return -1;
    const auto end_a = std::find(a.corners.begin(), a.corners.end(), vertex);
    const auto end_b = std::find(b.corners.begin(), b.corners.end(), vertex);
    if (end_a == a.corners.end() || end_b == b.corners.end())
        return -1;
    const int cap_a = a.end_patches[end_a - a.corners.begin()];
    const int cap_b = b.end_patches[end_b - b.corners.begin()];
    for (int i = 0; i < 2; ++i)
        for (int j = 0; j < 2; ++j)
            if (a.patches[i] == b.patches[j] && a.patches[1 - i] == cap_b && b.patches[1 - j] == cap_a)
                return a.patches[i];
    return -1;
}

Limits limits(const Analysis &a, const std::vector<size_t> &edges, Operation operation)
{
    Limits result;
    std::map<int, size_t> used;
    int joint_plane = -1;
    if (edges.empty())
        result.error = Error::NoEdges;
    for (size_t i = 0; i < edges.size(); ++i) {
        const size_t id = edges[i];
        const Edge &edge = a.edges.at(id);
        for (const Segment &s : edge.segments)
            for (int vertex : {s.from, s.to})
                if (const auto it = used.find(vertex); it != used.end()) {
                    const int plane = joint_support_plane(edge, a.edges[it->second], vertex);
                    if (plane < 0 || (joint_plane >= 0 && joint_plane != plane))
                        return {0., id, Error::Adjacent, it->second};
                    joint_plane = plane;
                    result.planar_joints.emplace_back(it->second, id);
                }
        for (const Segment &s : edge.segments) {
            used.emplace(s.from, id);
            used.emplace(s.to, id);
        }
        std::optional<size_t> other_edge;
        double max_size = edge.retreat - a.tolerance;
        if (edge.kind == Kind::Straight && operation == Operation::Fillet)
            max_size *= std::tan(0.5 * edge.angle);
        if (edge.kind == Kind::Rim) {
            max_size = std::min(max_size, edge.depth - 5. * a.tolerance);
            for (size_t j = 0; j < i; ++j) {
                const Edge &other = a.edges.at(edges[j]);
                if (other.kind != Kind::Rim || other.normal.dot(edge.normal) > -plane_angle)
                    continue;
                const Vec3 delta = other.center - edge.center;
                if (delta.cross(edge.normal).norm() > 3. * a.tolerance)
                    continue;
                const bool same_bore = std::any_of(edge.patches.begin() + 1, edge.patches.end(), [&](int patch) {
                    return std::find(other.patches.begin() + 1, other.patches.end(), patch) != other.patches.end();
                });
                const double pair_limit = 0.5 * std::abs(delta.dot(edge.normal)) - a.tolerance;
                if (same_bore && pair_limit < max_size) {
                    max_size = pair_limit;
                    other_edge = edges[j];
                }
            }
        }
        if (max_size < result.maximum) {
            result.maximum = max_size;
            result.limiting_edge = id;
            result.other_edge = other_edge;
        }
    }
    return result;
}

bool points_span_edge(const Analysis &a, size_t id, const std::vector<Vec3> &points)
{
    const Edge &edge = a.edges.at(id);
    if (edge.kind == Kind::Straight) {
        const double length = (a.mesh.vertices[edge.corners[1]] - a.mesh.vertices[edge.corners[0]]).norm();
        return points.size() == 2 && (points[0] - points[1]).norm() >= std::max(4. * a.tolerance, 0.10 * length);
    }
    if (points.size() != 3)
        return false;
    double largest = 0.;
    for (size_t i = 0; i < points.size(); ++i) {
        const Vec3 u = (points[i] - edge.center).normalized();
        const Vec3 v = (points[(i + 1) % points.size()] - edge.center).normalized();
        const double angle = std::acos(std::clamp(u.dot(v), -1., 1.));
        if (angle < pi / 12.)
            return false;
        largest = std::max(largest, angle);
    }
    return largest >= pi / 3.;
}

Surface make_cutter(const Analysis &a, size_t id, Operation operation, double size,
    std::pair<size_t, size_t> &profile_faces)
{
    return make_cutter(a, id, operation, size, profile_faces, false);
}

Surface make_cutter(const Analysis &a, size_t id, Operation operation, double size,
    std::pair<size_t, size_t> &profile_faces, bool extend_bore)
{
    const Edge &edge = a.edges.at(id);
    const bool fillet = operation == Operation::Fillet;
    const double pad = 4. * a.tolerance;
    Surface result;
    if (edge.kind == Kind::Rim) {
        const int count = int(edge.corners.size());
        std::vector<Vec3> offset;
        bool radial = fillet;
        for (int i = 0; i < count; ++i) {
            const Vec3 &p = a.mesh.vertices[edge.corners[i]];
            const Vec3 before = edge.normal.cross(p - a.mesh.vertices[edge.corners[(i + count - 1) % count]]).normalized();
            const Vec3 after = edge.normal.cross(a.mesh.vertices[edge.corners[(i + 1) % count]] - p).normalized();
            offset.push_back((before + after) / (1. + before.dot(after)));
            if (radial) {
                const Vec3 direction = (edge.outer_rim ? -1. : 1.) * (p - edge.center).normalized();
                radial = size * (1. - std::min(direction.dot(before), direction.dot(after))) <= a.tolerance;
            }
        }
        // Avoid amplifying STL quantization in the bisectors of tiny chords.
        // Keep exact miter offsets for coarse polygons outside the setback tolerance.
        if (radial)
            for (int i = 0; i < count; ++i)
                offset[i] = (edge.outer_rim ? -1. : 1.) * (a.mesh.vertices[edge.corners[i]] - edge.center).normalized();
        // Keep the measured bore polygon at the tangency seam.
        auto append = [&](double depth, double retreat) {
            for (int i = 0; i < count; ++i)
                result.vertices.push_back(a.mesh.vertices[edge.corners[i]] - depth * edge.normal + retreat * offset[i]);
        };
        if (extend_bore && !fillet && !edge.outer_rim) {
            // Extend the same 45-degree profile past both supporting faces.
            // Rings exactly on the mouth and wall can leave sliver triangles
            // when the Boolean intersections are rounded back to STL floats.
            append(-pad, size + pad);
            append(size + pad, -pad);
            join_rings(result, count, 0, false, true);
            profile_faces = {0, 2 * size_t(count)};
            return result;
        }
        const int n = fillet ? arc_segments(size, 0.5 * pi) : 1;
        if (extend_bore && fillet && !edge.outer_rim && n >= 2) {
            // Extend the first and last fillet chords past the mouth face and bore wall
            // so neither cutter ring sits tangentially on the supporting faces. The
            // extended chords pass exactly through (0, size) and (size, 0), preserving
            // the fillet radius while eliminating sub-tolerance tangent slivers.
            const double dt = 0.5 * pi / n;
            const double d1 = size * (1. - std::cos(dt)), r1 = size * (1. - std::sin(dt));
            const double alpha = pad / d1;
            append(-pad, size + alpha * (size - r1));
            for (int i = 1; i < n; ++i) {
                const double t = 0.5 * pi * i / n;
                append(size * (1. - std::cos(t)), size * (1. - std::sin(t)));
            }
            const double tl = 0.5 * pi * (n - 1) / n;
            const double dl = size * (1. - std::cos(tl)), rl = size * (1. - std::sin(tl));
            const double beta = pad / rl;
            append(size + beta * (size - dl), -pad);
            join_rings(result, count, 0, false, true);
            profile_faces = {0, 2 * size_t(count) * size_t(n)};
            return result;
        }
        append(-pad, size);
        for (int i = 0; i < n; ++i) {
            const double t = 0.5 * pi * i / n;
            append(size * (1. - std::cos(t)), size * (1. - std::sin(t)));
        }
        append(size, 0.);
        append(size + pad, -pad);
        // Close outside the wall so the cutter never removes the cylinder core.
        if (edge.outer_rim)
            append(-pad, -pad);
        join_rings(result, count, 0, edge.outer_rim, !edge.outer_rim);
        profile_faces = {2 * size_t(count), 2 * size_t(count) * (n + 1)};
    } else {
        const Vec3 normal_a = a.patch_normals[edge.patches[0]], normal_b = a.patch_normals[edge.patches[1]];
        const double setback = fillet ? size / std::tan(0.5 * edge.angle) : size;
        const Vec3 p = setback * edge.side_a, q = setback * edge.side_b;
        std::vector<Vec3> profile{p};
        if (fillet) {
            const Vec3 center = (edge.side_a + edge.side_b).normalized() * (size / std::sin(0.5 * edge.angle));
            const Vec3 u = (p - center).normalized(), v = (q - center).normalized();
            const double angle = pi - edge.angle;
            const int n = arc_segments(size, angle);
            for (int i = 1; i < n; ++i) {
                const double t = angle * i / n;
                profile.push_back(center + (size / std::sin(angle)) * (std::sin(angle - t) * u + std::sin(t) * v));
            }
        }
        profile.push_back(q);
        profile_faces = {0, 2 * (profile.size() - 1)};
        profile.push_back(q + pad * normal_b);
        const int cap_corner = int(profile.size());
        profile.push_back(pad * (normal_a + normal_b).normalized());
        profile.push_back(p + pad * normal_a);
        const Vec3 start = a.mesh.vertices[edge.corners[0]], end = a.mesh.vertices[edge.corners[1]];
        const Vec3 axis = (end - start).normalized(), cap_a = a.patch_normals[edge.end_patches[0]],
            cap_b = a.patch_normals[edge.end_patches[1]];
        for (const Vec3 &c : profile)
            result.vertices.push_back(start + c + ((pad - c.dot(cap_a)) / axis.dot(cap_a)) * axis);
        for (size_t i = 0; i < profile.size(); ++i) {
            const Vec3 &c = profile[i];
            const Vec3 last = end + c + ((pad - c.dot(cap_b)) / axis.dot(cap_b)) * axis;
            if ((last - result.vertices[i]).dot(axis) <= a.tolerance)
                return {};
            result.vertices.push_back(last);
        }
        join_rings(result, int(profile.size()), cap_corner);
    }
    return result;
}

Surface make_rectangular_perimeter_cutter(const Analysis &a, const std::vector<size_t> &ids,
    Operation operation, double size, std::pair<size_t, size_t> &profile_faces)
{
    if (ids.size() != 4)
        return {};
    const Edge &first = a.edges[ids.front()];
    int shared_patch = -1;
    for (size_t i = 0; i < 2; ++i) {
        const int patch = first.patches[i];
        if (std::all_of(ids.begin(), ids.end(), [&](size_t id) {
            const Edge &e = a.edges[id];
            return e.kind == Kind::Straight && (e.patches[0] == patch || e.patches[1] == patch) &&
                std::abs(e.angle - pi / 2.) < 1e-10;
        }))
            shared_patch = patch;
    }
    if (shared_patch < 0)
        return {};
    const Vec3 normal = a.patch_normals[shared_patch], origin = a.mesh.vertices[first.corners.front()];
    const Vec3 u = (a.mesh.vertices[first.corners.back()] - origin).normalized(), v = normal.cross(u).normalized();
    const double precision = std::min(1e-7, a.tolerance / 32.);
    if (std::abs(u.dot(normal)) > 1e-10)
        return {};
    std::array<Eigen::Vector2d, 8> points;
    Eigen::Vector2d lo = Eigen::Vector2d::Zero(), hi = Eigen::Vector2d::Zero();
    for (size_t i = 0; i < ids.size(); ++i)
        for (size_t end = 0; end < 2; ++end) {
            const Vec3 p = a.mesh.vertices[a.edges[ids[i]].corners[end]] - origin;
            if (std::abs(p.dot(normal)) > precision)
                return {};
            auto &projected = points[2 * i + end];
            projected = Eigen::Vector2d(u.dot(p), v.dot(p));
            lo = lo.cwiseMin(projected);
            hi = hi.cwiseMax(projected);
        }
    if ((hi - lo).minCoeff() <= 2. * size + a.tolerance)
        return {};
    std::array<bool, 4> found{};
    for (size_t i = 0; i < points.size(); i += 2)
        for (int axis = 0; axis < 2; ++axis) {
            const auto &p = points[i], &q = points[i + 1];
            const int other = 1 - axis;
            if (std::abs(std::abs(p[other] - q[other]) - (hi[other] - lo[other])) > precision)
                continue;
            for (int side = 0; side < 2; ++side) {
                const double boundary = side == 0 ? lo[axis] : hi[axis];
                if (std::abs(p[axis] - boundary) <= precision && std::abs(q[axis] - boundary) <= precision)
                    found[2 * axis + side] = true;
            }
        }
    if (std::find(found.begin(), found.end(), false) != found.end())
        return {};
    const Vec3 rect_center = origin + 0.5 * (lo.x() + hi.x()) * u + 0.5 * (lo.y() + hi.y()) * v;
    for (size_t id : ids) {
        const Edge &e = a.edges[id];
        const Vec3 &in_plane_side = (e.patches[0] == shared_patch) ? e.side_a : e.side_b;
        if (in_plane_side.dot(rect_center - a.mesh.vertices[e.corners[0]]) <= 0.)
            return {};
    }

    Surface result;
    auto add_ring = [&](double depth, double inset) {
        const int start = int(result.vertices.size());
        const Vec3 base = origin - depth * normal;
        const std::array<Eigen::Vector2d, 4> corners = {Eigen::Vector2d(lo.x() + inset, lo.y() + inset),
            Eigen::Vector2d(hi.x() - inset, lo.y() + inset), Eigen::Vector2d(hi.x() - inset, hi.y() - inset),
            Eigen::Vector2d(lo.x() + inset, hi.y() - inset)};
        for (const Eigen::Vector2d &p : corners)
            result.vertices.emplace_back(base + p.x() * u + p.y() * v);
        return start;
    };
    auto join = [&](int start, int end) {
        for (int i = 0; i < 4; ++i) {
            const int next = (i + 1) % 4;
            result.indices.emplace_back(start + i, start + next, end + next);
            result.indices.emplace_back(start + i, end + next, end + i);
        }
    };
    const double pad = 4. * a.tolerance;
    const int outer_top = add_ring(-pad, -pad), top = add_ring(-pad, size);
    int previous = add_ring(0., size);
    join(outer_top, top);
    join(top, previous);
    profile_faces.first = result.indices.size();
    const int n = operation == Operation::Fillet ? arc_segments(size, pi / 2.) : 1;
    for (int i = 1; i <= n; ++i) {
        const double t = (pi / 2.) * i / n;
        const int current = add_ring(i == n ? size : size * (1. - std::cos(t)), i == n ? 0. : size * (1. - std::sin(t)));
        join(previous, current);
        previous = current;
    }
    profile_faces.second = result.indices.size();
    const int bottom = add_ring(size + pad, -pad / 2.), outer_bottom = add_ring(size + pad, -pad);
    join(previous, bottom);
    join(bottom, outer_bottom);
    join(outer_bottom, outer_top);
    return result;
}

namespace {

struct PatchBoundaryHalfEdge {
    int face;
    int slot;
    int from;
    int to;
    int other_face;
};

uint64_t undirected_vertex_pair_key(int a, int b)
{
    const uint32_t lo = static_cast<uint32_t>(std::min(a, b));
    const uint32_t hi = static_cast<uint32_t>(std::max(a, b));
    return (static_cast<uint64_t>(lo) << 32) | static_cast<uint64_t>(hi);
}

bool is_inner_polygonal_circle(const Analysis &a, int patch, const std::vector<PatchBoundaryHalfEdge> &loop, bool strict_24_gon)
{
    if (strict_24_gon && loop.size() < 24)
        return false;
    if (loop.size() < 8)
        return false;
    const Vec3 &normal = a.patch_normals[patch];
    std::vector<int> corners;
    corners.reserve(loop.size());
    for (size_t i = 0; i < loop.size(); ++i) {
        const Vec3 &p = a.mesh.vertices[loop[i].from];
        const Vec3 u = p - a.mesh.vertices[loop[(i + loop.size() - 1) % loop.size()].from];
        const Vec3 v = a.mesh.vertices[loop[i].to] - p;
        const double un = u.norm(), vn = v.norm();
        if (u.dot(v) <= 0. || u.cross(v).norm() > 1e-4 * un * vn)
            corners.push_back(loop[i].from);
    }
    const size_t min_corners = strict_24_gon ? 24 : 8;
    if (corners.size() < min_corners)
        return false;

    const Vec3 &origin = a.mesh.vertices[corners[0]];
    const Vec3 dx = a.mesh.vertices[corners[1]] - origin;
    if (dx.norm() <= a.tolerance)
        return false;
    const Vec3 x = (dx - dx.dot(normal) * normal).normalized();
    if (!x.allFinite() || x.squaredNorm() < 0.5)
        return false;
    const Vec3 y = normal.cross(x).normalized();

    std::vector<Vec2> xy;
    xy.reserve(corners.size());
    Vec2 mean = Vec2::Zero();
    for (int vi : corners) {
        const Vec3 p = a.mesh.vertices[vi] - origin;
        xy.emplace_back(p.dot(x), p.dot(y));
        mean += xy.back();
    }
    mean /= double(xy.size());
    Eigen::Matrix2d fit = Eigen::Matrix2d::Zero();
    Vec2 rhs = Vec2::Zero();
    for (const Vec2 &p : xy) {
        const Vec2 q = p - mean;
        fit += q * q.transpose();
        rhs += q.squaredNorm() * q;
    }
    if (fit.determinant() <= 0.)
        return false;
    const Vec2 c = mean + 0.5 * (fit.inverse() * rhs);
    if (!c.allFinite())
        return false;
    double radius = 0.;
    for (const Vec2 &p : xy)
        radius += (p - c).norm();
    radius /= double(xy.size());
    if (!std::isfinite(radius) || radius <= a.tolerance)
        return false;

    const double rad_tol = strict_24_gon ? std::max(3. * a.tolerance, 0.002 * radius)
                                         : std::max(4. * a.tolerance, 0.005 * radius);
    const double max_step = strict_24_gon ? (pi / 12. + 1e-5) : (pi / 4. + 0.05);
    const double sum_tol = strict_24_gon ? 1e-5 : 1e-3;
    double angle_sum = 0.;
    for (size_t i = 0; i < xy.size(); ++i) {
        const Vec2 u = xy[i] - c, v = xy[(i + 1) % xy.size()] - c;
        // Inner hole loop winds clockwise around outward patch normal.
        const double angle = std::atan2(-(u.x() * v.y() - u.y() * v.x()), u.dot(v));
        if (std::abs(u.norm() - radius) > rad_tol || angle <= 0. || angle > max_step)
            return false;
        if (!strict_24_gon && (v - u).norm() > 1.5 * radius)
            return false;
        angle_sum += angle;
    }
    if (std::abs(angle_sum - 2. * pi) > sum_tol)
        return false;

    const Vec3 center3d = origin + c.x() * x + c.y() * y;
    for (const auto &s : loop) {
        if (s.other_face < 0)
            return false;
        const int wall = a.face_patch[s.other_face];
        if (wall < 0 || wall >= int(a.patch_normals.size()))
            return false;
        const Vec3 &wall_normal = a.patch_normals[wall];
        const Vec3 &p = a.mesh.vertices[s.from];
        if (strict_24_gon) {
            if (std::abs(wall_normal.dot(normal)) > std::max(a.tolerance / std::max(radius, 1.), 1e-3) ||
                wall_normal.dot(center3d - p) <= a.tolerance)
                return false;
        } else {
            const Vec3 radial_wall = wall_normal - wall_normal.dot(normal) * normal;
            if (radial_wall.norm() <= 1e-3 || radial_wall.dot(center3d - p) <= a.tolerance)
                return false;
        }
    }
    return true;
}

} // namespace

BedContactSelection analyze_bed_contact_edges(const Analysis &analysis,
    const Eigen::Transform<double, 3, Eigen::Affine> &world_pose)
{
    BedContactSelection result;
    const size_t num_verts = analysis.mesh.vertices.size();
    const size_t num_faces = analysis.mesh.indices.size();
    if (num_verts < 4 || num_faces < 4 ||
        analysis.face_patch.size() != num_faces ||
        analysis.face_neighbors.size() != num_faces ||
        !world_pose.matrix().allFinite() ||
        std::abs(world_pose.linear().determinant()) <= 0.) {
        result.status = BedContactStatus::NoFlatBedFace;
        return result;
    }

    // analysis.mesh is ALREADY in scaled metric workspace: work = metric * (local - local_origin).
    // Map workspace point w to world via world_pose * (local_origin + from_work * w) so scale is never applied twice.
    const Vec3 world_origin = world_pose * analysis.local_origin;
    const Eigen::Matrix3d to_world = world_pose.linear() * analysis.from_work;
    if (!world_origin.allFinite() || !to_world.allFinite() || std::abs(to_world.determinant()) <= 0.) {
        result.status = BedContactStatus::NoFlatBedFace;
        return result;
    }

    std::vector<double> world_z(num_verts, 0.);
    double min_z = std::numeric_limits<double>::infinity();
    const bool filter_unused = !analysis.all_vertices_used && analysis.incident.size() == num_verts;
    for (size_t v = 0; v < num_verts; ++v) {
        const double z = world_origin.z() + to_world.row(2).dot(analysis.mesh.vertices[v]);
        if (!std::isfinite(z)) {
            result.status = BedContactStatus::NoFlatBedFace;
            return result;
        }
        world_z[v] = z;
        if (!filter_unused || !analysis.incident[v].empty())
            min_z = std::min(min_z, z);
    }
    if (!std::isfinite(min_z)) {
        result.status = BedContactStatus::NoFlatBedFace;
        return result;
    }
    result.world_min_z = min_z;

    const double bed_tol = std::max(0.02, 4. * analysis.tolerance);
    if (min_z > bed_tol) {
        result.status = BedContactStatus::FloatingAboveBed;
        return result;
    }
    if (min_z < -bed_tol) {
        result.status = BedContactStatus::SinkingBelowBed;
        return result;
    }

    // True outward normal in world space for any invertible linear part (including mirrored det < 0
    // and non-uniform scaling): (p_world - p0_world)^T (J^{-T} n_work) == (p_work - p0_work)^T n_work.
    const Eigen::Matrix3d normal_to_world = to_world.inverse().transpose();
    if (!normal_to_world.allFinite()) {
        result.status = BedContactStatus::NoFlatBedFace;
        return result;
    }

    const double cos_half_deg = std::cos(0.5 * pi / 180.);
    const int num_patches = int(analysis.patch_normals.size());
    const size_t patch_count = static_cast<size_t>(num_patches);
    std::vector<uint8_t> patch_normal_ok(patch_count, 0);
    for (int p = 0; p < num_patches; ++p) {
        const Vec3 nw = normal_to_world * analysis.patch_normals[p];
        const double n_len = nw.norm();
        if (std::isfinite(n_len) && n_len > 0. && (-nw.z() / n_len) >= cos_half_deg)
            patch_normal_ok[p] = 1;
    }

    std::vector<std::vector<PatchBoundaryHalfEdge>> patch_borders(patch_count);
    std::vector<uint8_t> patch_boundary_z_failed(patch_count, 0);
    for (int f = 0; f < int(num_faces); ++f) {
        const int p = analysis.face_patch[f];
        if (p < 0 || p >= num_patches || !patch_normal_ok[p] || patch_boundary_z_failed[p])
            continue;
        const auto &tri = analysis.mesh.indices[f];
        for (int slot = 0; slot < 3; ++slot) {
            const int other = analysis.face_neighbors[f][slot];
            if (other < 0 || analysis.face_patch[other] != p) {
                const int u = tri[slot], v = tri[(slot + 1) % 3];
                if (std::abs(world_z[u]) > bed_tol || std::abs(world_z[v]) > bed_tol) {
                    patch_boundary_z_failed[p] = 1;
                    patch_borders[p].clear();
                    break;
                }
                patch_borders[p].push_back({f, slot, u, v, other});
            }
        }
    }

    std::vector<uint8_t> is_bed_patch(patch_count, 0);
    for (int p = 0; p < num_patches; ++p) {
        if (patch_normal_ok[p] && !patch_boundary_z_failed[p] && !patch_borders[p].empty()) {
            is_bed_patch[p] = 1;
            result.bed_patches.push_back(p);
        }
    }
    if (result.bed_patches.empty()) {
        result.status = BedContactStatus::NoFlatBedFace;
        return result;
    }

    // Index recognized edges touching each bed patch by (patch, undirected segment vertex pair).
    std::unordered_map<int, std::unordered_map<uint64_t, size_t>> rim_by_patch_seg;
    std::unordered_map<int, std::unordered_map<uint64_t, size_t>> straight_by_patch_seg;
    for (size_t eid = 0; eid < analysis.edges.size(); ++eid) {
        const Edge &e = analysis.edges[eid];
        if (e.kind == Kind::Rim) {
            if (!e.patches.empty()) {
                const int rp = e.patches.front();
                if (rp >= 0 && rp < num_patches && is_bed_patch[rp]) {
                    auto &lut = rim_by_patch_seg[rp];
                    for (const Segment &s : e.segments)
                        lut.emplace(undirected_vertex_pair_key(s.from, s.to), eid);
                }
            }
        } else if (e.kind == Kind::Straight && e.patches.size() >= 2) {
            const int p0 = e.patches[0], p1 = e.patches[1];
            const bool b0 = (p0 >= 0 && p0 < num_patches && is_bed_patch[p0]);
            const bool b1 = (p1 >= 0 && p1 < num_patches && is_bed_patch[p1]);
            if (b0 && !b1) {
                auto &lut = straight_by_patch_seg[p0];
                for (const Segment &s : e.segments)
                    lut.emplace(undirected_vertex_pair_key(s.from, s.to), eid);
            } else if (b1 && !b0) {
                auto &lut = straight_by_patch_seg[p1];
                for (const Segment &s : e.segments)
                    lut.emplace(undirected_vertex_pair_key(s.from, s.to), eid);
            }
        }
    }

    std::set<size_t> outer_set, inner_straight_set, rim_set, zero_limit_edges_counted;

    for (int p : result.bed_patches) {
        const auto &b_list = patch_borders[p];
        std::unordered_map<uint64_t, size_t> he_to_idx;
        he_to_idx.reserve(b_list.size() * 2);
        for (size_t i = 0; i < b_list.size(); ++i)
            he_to_idx.emplace(uint64_t(uint32_t(b_list[i].face)) * 3ull + uint64_t(b_list[i].slot), i);

        auto next_boundary_he = [&](size_t idx) -> int {
            int cf = b_list[idx].face;
            int cs = b_list[idx].slot;
            const int v = b_list[idx].to;
            const size_t max_steps = (analysis.incident.size() == num_verts)
                ? (analysis.incident[v].size() + 1) : (num_faces + 1);
            for (size_t step = 0; step < max_steps; ++step) {
                const int exit_slot = (cs + 1) % 3;
                const int nbr = analysis.face_neighbors[cf][exit_slot];
                if (nbr < 0 || analysis.face_patch[nbr] != p) {
                    const auto it = he_to_idx.find(uint64_t(uint32_t(cf)) * 3ull + uint64_t(exit_slot));
                    return it != he_to_idx.end() ? int(it->second) : -1;
                }
                const auto &ntri = analysis.mesh.indices[nbr];
                int enter_slot = -1;
                for (int s = 0; s < 3; ++s)
                    if (ntri[(s + 1) % 3] == v) {
                        enter_slot = s;
                        break;
                    }
                if (enter_slot < 0)
                    break;
                cf = nbr;
                cs = enter_slot;
            }
            return -1;
        };

        std::vector<uint8_t> visited(b_list.size(), 0);
        const auto rim_lut_it = rim_by_patch_seg.find(p);
        const auto straight_lut_it = straight_by_patch_seg.find(p);

        for (size_t start = 0; start < b_list.size(); ++start) {
            if (visited[start])
                continue;
            std::vector<PatchBoundaryHalfEdge> loop;
            int cur = int(start);
            while (cur >= 0 && !visited[size_t(cur)]) {
                visited[size_t(cur)] = 1;
                loop.push_back(b_list[size_t(cur)]);
                cur = next_boundary_he(size_t(cur));
            }
            if (cur != int(start) || loop.size() < 3)
                continue;

            const Vec3 &patch_normal = analysis.patch_normals[p];
            const Vec3 &loop_origin = analysis.mesh.vertices[loop.front().from];
            Vec3 area_vec = Vec3::Zero();
            for (const auto &s : loop)
                area_vec += (analysis.mesh.vertices[s.from] - loop_origin)
                                .cross(analysis.mesh.vertices[s.to] - loop_origin);
            const double signed_area2 = area_vec.dot(patch_normal);
            if (std::abs(signed_area2) <= analysis.tolerance * analysis.tolerance)
                continue;

            if (signed_area2 > 0.) {
                // Outer contour loop of bed patch p.
                if (straight_lut_it != straight_by_patch_seg.end()) {
                    const auto &slut = straight_lut_it->second;
                    std::set<size_t> loop_edges;
                    for (const auto &s : loop) {
                        const auto it = slut.find(undirected_vertex_pair_key(s.from, s.to));
                        if (it != slut.end())
                            loop_edges.insert(it->second);
                    }
                    for (size_t eid : loop_edges) {
                        const Edge &e = analysis.edges[eid];
                        const bool corners_on_bed = std::all_of(e.corners.begin(), e.corners.end(), [&](int c) {
                            return c >= 0 && size_t(c) < num_verts && std::abs(world_z[c]) <= bed_tol;
                        });
                        if (!corners_on_bed)
                            continue;
                        if (e.retreat - analysis.tolerance > analysis.tolerance) {
                            outer_set.insert(eid);
                        } else if (zero_limit_edges_counted.insert(eid).second) {
                            ++result.skipped.count_limit_zero;
                        }
                    }
                }
            } else {
                // Inner hole / cutout loop of bed patch p (2D signed area < 0).
                std::optional<size_t> matched_rim;
                if (rim_lut_it != rim_by_patch_seg.end()) {
                    const auto &rlut = rim_lut_it->second;
                    for (const auto &s : loop) {
                        const auto it = rlut.find(undirected_vertex_pair_key(s.from, s.to));
                        if (it != rlut.end()) {
                            matched_rim = it->second;
                            break;
                        }
                    }
                }
                if (matched_rim) {
                    const size_t eid = *matched_rim;
                    const Edge &e = analysis.edges[eid];
                    const double usable = std::min(e.retreat - analysis.tolerance, e.depth - 5. * analysis.tolerance);
                    if (usable > analysis.tolerance) {
                        rim_set.insert(eid);
                    } else if (zero_limit_edges_counted.insert(eid).second) {
                        ++result.skipped.count_limit_zero;
                    }
                    continue;
                }

                // Collect any selectable straight edges on this inner cutout loop (NEVER in outer_contour_edges).
                if (straight_lut_it != straight_by_patch_seg.end()) {
                    const auto &slut = straight_lut_it->second;
                    std::set<size_t> loop_straight_edges;
                    for (const auto &s : loop) {
                        const auto it = slut.find(undirected_vertex_pair_key(s.from, s.to));
                        if (it != slut.end())
                            loop_straight_edges.insert(it->second);
                    }
                    for (size_t eid : loop_straight_edges) {
                        const Edge &e = analysis.edges[eid];
                        const bool corners_on_bed = std::all_of(e.corners.begin(), e.corners.end(), [&](int c) {
                            return c >= 0 && size_t(c) < num_verts && std::abs(world_z[c]) <= bed_tol;
                        });
                        if (!corners_on_bed)
                            continue;
                        if (e.retreat - analysis.tolerance > analysis.tolerance) {
                            inner_straight_set.insert(eid);
                        } else if (zero_limit_edges_counted.insert(eid).second) {
                            ++result.skipped.count_limit_zero;
                        }
                    }
                }

                if (is_inner_polygonal_circle(analysis, p, loop, true)) {
                    // Passed 24+-gon rim geometry, so it was skipped only due to zero depth/retreat clearance.
                    ++result.skipped.count_limit_zero;
                } else if (is_inner_polygonal_circle(analysis, p, loop, false)) {
                    ++result.skipped.count_coarse_circle;
                } else {
                    ++result.skipped.count_non_circular;
                }
            }
        }
    }

    // Strict guarantee: inner cutout straight edges are never mixed into outer_contour_edges.
    for (size_t eid : inner_straight_set)
        outer_set.erase(eid);

    result.outer_contour_edges.assign(outer_set.begin(), outer_set.end());
    result.inner_cutout_straight_edges.assign(inner_straight_set.begin(), inner_straight_set.end());
    result.inner_hole_rims.assign(rim_set.begin(), rim_set.end());
    result.status = BedContactStatus::Ok;
    return result;
}

} // namespace Slic3r::MeshEdgeFinish
