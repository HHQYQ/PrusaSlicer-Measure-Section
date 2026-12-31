///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "MeshFaceEdit.hpp"
#include "ChamferOffsetLimits.hpp"
#include "GeometryRecognition.hpp"
#include "StepTopology.hpp"
#include "AABBTreeIndirect.hpp"
#include "Point.hpp"
#include "libslic3r.h"

#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_with_info_2.h>
#include <CGAL/intersections.h>
#include <CGAL/spatial_sort.h>

#include <Eigen/SVD>
#include <algorithm>
#include <cmath>
#include <limits>
#include <map>
#include <numeric>
#include <set>
#include <tuple>
#include <unordered_map>
#include <unordered_set>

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
    Vec3 center = Vec3::Zero();
    double radius = 0.;
    uint16_t gon_sides = 0;
};

// Extract true polygon corners from a closed loop, filtering CGAL chord-interior Steiner
// vertices and sub-tolerance corner micro-splits while guaranteeing that every skipped
// original loop vertex lies strictly on the straight chord between its flanking corners.
std::vector<int> extract_loop_corners(const std::vector<BoundaryEdge> &loop, const std::vector<Vec3> &verts, double tol)
{
    const size_t m = loop.size();
    if (m < 3)
        return {};

    const double chord_tol = 2.5 * tol;
    const double micro_tol = 8. * tol;
    const double inf = std::numeric_limits<double>::infinity();

    auto removal_cost = [&](size_t prev_idx, size_t curr_idx, size_t next_idx) -> double {
        if (prev_idx == curr_idx || curr_idx == next_idx || prev_idx == next_idx)
            return inf;
        const Vec3 &a = verts[loop[prev_idx].from];
        const Vec3 &b = verts[loop[curr_idx].from];
        const Vec3 &c = verts[loop[next_idx].from];
        const Vec3 u = b - a;
        const Vec3 v = c - b;
        const double un = u.norm();
        const double vn = v.norm();
        const bool is_micro = (un <= micro_tol || vn <= micro_tol);
        if (!is_micro) {
            if (u.dot(v) <= 0. || u.cross(v).norm() > 1.5 * tol * std::max(un, vn))
                return inf;
        }

        const Vec3 ac = c - a;
        const double len_sq = ac.squaredNorm();
        double max_dev = 0.;
        if (len_sq <= chord_tol * chord_tol) {
            for (size_t idx = (prev_idx + 1) % m; idx != next_idx; idx = (idx + 1) % m) {
                const double d = (verts[loop[idx].from] - a).norm();
                if (d > chord_tol)
                    return inf;
                max_dev = std::max(max_dev, d);
            }
            return max_dev;
        }

        const double len = std::sqrt(len_sq);
        const double s_eps = chord_tol / len;
        double prev_s = 0.;
        for (size_t idx = (prev_idx + 1) % m; idx != next_idx; idx = (idx + 1) % m) {
            const Vec3 aq = verts[loop[idx].from] - a;
            const double s = aq.dot(ac) / len_sq;
            if (s < -s_eps || s > 1. + s_eps || s + s_eps < prev_s)
                return inf;
            const double clamped = std::clamp(s, 0., 1.);
            prev_s = std::max(prev_s, clamped);
            const double dev = (aq - clamped * ac).norm();
            if (dev > chord_tol)
                return inf;
            max_dev = std::max(max_dev, dev);
        }
        return max_dev;
    };

    std::vector<size_t> prev(m), next(m);
    std::vector<char> alive(m, true);
    std::vector<double> cost(m, inf);
    for (size_t i = 0; i < m; ++i) {
        prev[i] = (i + m - 1) % m;
        next[i] = (i + 1) % m;
    }
    for (size_t i = 0; i < m; ++i)
        cost[i] = removal_cost(prev[i], i, next[i]);

    size_t remaining = m;
    while (remaining > 3) {
        size_t best = m;
        double best_cost = inf;
        for (size_t i = 0; i < m; ++i) {
            if (alive[i] && cost[i] < best_cost) {
                best_cost = cost[i];
                best = i;
            }
        }
        if (best == m || !std::isfinite(best_cost))
            break;
        alive[best] = false;
        --remaining;
        const size_t p = prev[best];
        const size_t nx = next[best];
        next[p] = nx;
        prev[nx] = p;
        if (remaining > 3) {
            cost[p] = removal_cost(prev[p], p, next[p]);
            cost[nx] = removal_cost(prev[nx], nx, next[nx]);
        }
    }

    std::vector<int> corners;
    corners.reserve(remaining);
    size_t start = 0;
    while (start < m && !alive[start])
        ++start;
    if (start == m)
        return {};
    size_t cur = start;
    do {
        corners.push_back(loop[cur].from);
        cur = next[cur];
    } while (cur != start && corners.size() <= m);
    return corners;
}

std::optional<Ring> fit_circle_on_corners(const std::vector<int> &corners, const std::vector<Vec3> &verts,
    double tol, size_t min_corners, double rel_radial_tol)
{
    if (corners.size() < min_corners)
        return std::nullopt;
    const Vec3 a0 = verts[corners.front()];
    Vec3 u = Vec3::Zero(), v = Vec3::Zero();
    for (int id : corners)
        if ((verts[id] - a0).squaredNorm() > u.squaredNorm())
            u = verts[id] - a0;
    for (int id : corners)
        if (u.cross(verts[id] - a0).squaredNorm() > u.cross(v).squaredNorm())
            v = verts[id] - a0;
    const Vec3 w = u.cross(v);
    if (w.norm() <= tol * std::max(u.norm(), v.norm()))
        return std::nullopt;

    const Vec3 plane_n = w.normalized();
    const Vec3 x_axis = u.normalized();
    const Vec3 y_axis = plane_n.cross(x_axis).normalized();

    std::vector<Vec3> pts;
    pts.reserve(corners.size());
    std::vector<Eigen::Vector2d> xy;
    xy.reserve(corners.size());
    double z_mean = 0.;
    std::vector<double> zs;
    zs.reserve(corners.size());
    for (int id : corners) {
        pts.push_back(verts[id]);
        const Vec3 d = verts[id] - a0;
        const double z = d.dot(plane_n);
        zs.push_back(z);
        z_mean += z;
        xy.emplace_back(d.dot(x_axis), d.dot(y_axis));
    }
    z_mean /= double(corners.size());
    for (double z : zs)
        if (std::abs(z - z_mean) > 4. * tol)
            return std::nullopt;

    const auto fit = GeometryRecognition::fit_circle_pca_2d(pts, &plane_n);
    if (!fit || !std::isfinite(fit->radius) || fit->radius <= 4. * tol)
        return std::nullopt;

    const double radius = fit->radius;
    const Vec3 center = a0 + z_mean * plane_n +
        (fit->center - a0).dot(x_axis) * x_axis +
        (fit->center - a0).dot(y_axis) * y_axis;
    const Eigen::Vector2d c2((center - a0).dot(x_axis), (center - a0).dot(y_axis));

    double area2 = 0.;
    for (size_t i = 0; i < xy.size(); ++i) {
        const Eigen::Vector2d p = xy[i] - c2;
        const Eigen::Vector2d q = xy[(i + 1) % xy.size()] - c2;
        area2 += p.x() * q.y() - p.y() * q.x();
    }
    if (std::abs(area2) <= tol * tol)
        return std::nullopt;
    const double sign = area2 > 0. ? 1. : -1.;

    const double allowed = std::max(4. * tol, rel_radial_tol * radius);
    double angle_sum = 0.;
    for (size_t i = 0; i < corners.size(); ++i) {
        const Vec3 &p = verts[corners[i]];
        const Vec3 &q = verts[corners[(i + 1) % corners.size()]];
        if (std::abs((p - center).norm() - radius) > allowed ||
            (p - q).norm() > radius + allowed)
            return std::nullopt;
        const Eigen::Vector2d ru = xy[i] - c2;
        const Eigen::Vector2d rv = xy[(i + 1) % xy.size()] - c2;
        const double ang = std::atan2(sign * (ru.x() * rv.y() - ru.y() * rv.x()), ru.dot(rv));
        if (ang <= 0.)
            return std::nullopt;
        angle_sum += ang;
    }
    if (std::abs(angle_sum - 2. * PI) > 1e-3)
        return std::nullopt;

    const uint16_t gon = uint16_t(std::min<size_t>(corners.size(), std::numeric_limits<uint16_t>::max()));
    return Ring{center, radius, gon};
}

std::optional<Ring> circle(const std::vector<BoundaryEdge> &loop, const std::vector<Vec3> &verts, double tol)
{
    if (loop.size() < 8)
        return std::nullopt;
    const std::vector<int> corners = extract_loop_corners(loop, verts, tol);
    return fit_circle_on_corners(corners, verts, tol, 8, .002);
}

Vec3 radial(const Vec3 &point, const Vec3 &center, const Vec3 &axis)
{
    const Vec3 offset = point - center;
    return offset - offset.dot(axis) * axis;
}

bool strict_wall(const MeshEdgeFinish::Analysis &a, int f, const Vec3 &center, const Vec3 &axis)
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

bool is_conical_apex_face(const MeshEdgeFinish::Analysis &a, int f, const Vec3 &center, const Vec3 &axis)
{
    const Vec3 &n = a.patch_normals[a.face_patch[f]];
    const double n_ax = n.dot(axis);
    if (std::abs(n_ax) >= parallel || std::abs(n_ax) <= 1e-3)
        return false;
    const Vec3 across = n - n_ax * axis;
    const double across_norm = across.norm();
    if (across_norm < 1e-3)
        return false;
    int apex_count = 0;
    double h_apex = 0., h_off = 0.;
    for (int vid : a.mesh.indices[f]) {
        const Vec3 &p = a.mesh.vertices[vid];
        const double h = (p - center).dot(axis);
        const Vec3 r = radial(p, center, axis);
        const double rn = r.norm();
        if (rn <= 4. * a.tolerance) {
            ++apex_count;
            h_apex = h;
        } else {
            if (across.dot(r) > -.8 * across_norm * rn)
                return false;
            h_off += h;
        }
    }
    if (apex_count != 1)
        return false;
    h_off *= 0.5;
    return n_ax * (h_off - h_apex) > 0. && std::abs(h_off - h_apex) > 4. * a.tolerance;
}

bool is_axial_sliver_shape(const MeshEdgeFinish::Analysis &a, int f, const Vec3 &center, const Vec3 &axis)
{
    const auto &t = a.mesh.indices[f];
    const Vec3 &p0 = a.mesh.vertices[t[0]];
    const Vec3 &p1 = a.mesh.vertices[t[1]];
    const Vec3 &p2 = a.mesh.vertices[t[2]];
    for (const Vec3 *p : {&p0, &p1, &p2})
        if (radial(*p, center, axis).norm() <= a.tolerance)
            return false;
    const double h0 = (p0 - center).dot(axis);
    const double h1 = (p1 - center).dot(axis);
    const double h2 = (p2 - center).dot(axis);
    if (std::max({h0, h1, h2}) - std::min({h0, h1, h2}) <= 4. * a.tolerance)
        return false;
    const double e0 = (p1 - p0).norm();
    const double e1 = (p2 - p1).norm();
    const double e2 = (p0 - p2).norm();
    const double min_e = std::min({e0, e1, e2});
    const double max_e = std::max({e0, e1, e2});
    if (min_e > 4. * a.tolerance || max_e <= 8. * a.tolerance)
        return false;
    return (p1 - p0).cross(p2 - p0).norm() <= 4. * a.tolerance * max_e;
}

bool is_horiz_seam_sliver_shape(const MeshEdgeFinish::Analysis &a, int f, const Vec3 &center, const Vec3 &axis)
{
    const auto &t = a.mesh.indices[f];
    const Vec3 &p0 = a.mesh.vertices[t[0]];
    const Vec3 &p1 = a.mesh.vertices[t[1]];
    const Vec3 &p2 = a.mesh.vertices[t[2]];
    const double h0 = (p0 - center).dot(axis);
    const double h1 = (p1 - center).dot(axis);
    const double h2 = (p2 - center).dot(axis);
    if (std::max({h0, h1, h2}) - std::min({h0, h1, h2}) > 4. * a.tolerance)
        return false;
    const double r0 = radial(p0, center, axis).norm();
    const double r1 = radial(p1, center, axis).norm();
    const double r2 = radial(p2, center, axis).norm();
    const double r_min = std::min({r0, r1, r2});
    const double r_max = std::max({r0, r1, r2});
    if (r_min <= a.tolerance)
        return false;
    const double ring_tol = std::max(4. * a.tolerance, 0.003 * r_max);
    if (r_max - r_min > ring_tol)
        return false;
    const double max_e = std::max({(p1 - p0).norm(), (p2 - p1).norm(), (p0 - p2).norm()});
    return max_e <= 1e-12 || (p1 - p0).cross(p2 - p0).norm() <= ring_tol * max_e;
}

// CGAL boolean chamfering/filleting or CAD tessellation can emit zero-height chord
// micro-triangles trapped strictly inside a circular wall seam (e.g., cylinder/fillet
// tangent rings). Accept them only when every external neighbor is a valid wall face.
bool is_horiz_seam_sliver(const MeshEdgeFinish::Analysis &a, int f, const Vec3 &center, const Vec3 &axis)
{
    if (!is_horiz_seam_sliver_shape(a, f, center, axis))
        return false;
    std::array<int, 8> visited{};
    int vcount = 0;
    visited[vcount++] = f;
    int wall_hits = 0;
    for (int qi = 0; qi < vcount; ++qi) {
        const int cur = visited[qi];
        for (int slot = 0; slot < 3; ++slot) {
            const int nb = a.face_neighbors[cur][slot];
            if (std::find(visited.begin(), visited.begin() + vcount, nb) != visited.begin() + vcount)
                continue;
            if (strict_wall(a, nb, center, axis) || is_axial_sliver_shape(a, nb, center, axis)) {
                ++wall_hits;
            } else if (vcount < int(visited.size()) && is_horiz_seam_sliver_shape(a, nb, center, axis)) {
                visited[vcount++] = nb;
            } else {
                return false;
            }
        }
    }
    return wall_hits >= 2;
}

// CGAL boolean chamfering can emit razor-thin float-quantized needle triangles (short edge ~ 1 ULP)
// spanning between two valid wall/bevel triangles; accept them iff their long edges connect to strict wall faces.
bool wall(const MeshEdgeFinish::Analysis &a, int f, const Vec3 &center, const Vec3 &axis)
{
    if (strict_wall(a, f, center, axis))
        return true;
    if (is_horiz_seam_sliver(a, f, center, axis))
        return true;
    if (!is_axial_sliver_shape(a, f, center, axis))
        return false;

    std::array<int, 8> visited{};
    int vcount = 0;
    visited[vcount++] = f;
    int strict_hits = 0;
    for (int qi = 0; qi < vcount && strict_hits < 2; ++qi) {
        const int cur = visited[qi];
        const auto &ct = a.mesh.indices[cur];
        for (int slot = 0; slot < 3; ++slot) {
            const Vec3 &pa = a.mesh.vertices[ct[slot]];
            const Vec3 &pb = a.mesh.vertices[ct[(slot + 1) % 3]];
            if ((pb - pa).norm() <= 4. * a.tolerance)
                continue;
            const int nb = a.face_neighbors[cur][slot];
            if (strict_wall(a, nb, center, axis)) {
                ++strict_hits;
            } else if (vcount < int(visited.size()) &&
                       std::find(visited.begin(), visited.begin() + vcount, nb) == visited.begin() + vcount &&
                       is_axial_sliver_shape(a, nb, center, axis)) {
                visited[vcount++] = nb;
            } else {
                return false;
            }
        }
    }
    return strict_hits >= 2;
}

int best_loop_outside_face(const std::vector<BoundaryEdge> &loop, const std::vector<Vec3> &verts)
{
    int best_face = loop.front().outside;
    double best_len_sq = -1.;
    for (const auto &e : loop) {
        const double len_sq = (verts[e.to] - verts[e.from]).squaredNorm();
        if (len_sq > best_len_sq) {
            best_len_sq = len_sq;
            best_face = e.outside;
        }
    }
    return best_face;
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

int compare_segment_lists_for_canonical_entrance(const std::vector<HoleSegmentSpec> &a,
    const std::vector<HoleSegmentSpec> &b, double tol)
{
    const size_t n = std::min(a.size(), b.size());
    for (size_t i = 0; i < n; ++i) {
        if (std::abs(a[i].d_start - b[i].d_start) > tol)
            return a[i].d_start > b[i].d_start ? 1 : -1;
        if (std::abs(a[i].d_end - b[i].d_end) > tol)
            return a[i].d_end > b[i].d_end ? 1 : -1;
        if (a[i].kind != b[i].kind)
            return int(a[i].kind) < int(b[i].kind) ? 1 : -1;
        if (std::abs(a[i].axial_len - b[i].axial_len) > tol)
            return a[i].axial_len < b[i].axial_len ? 1 : -1;
    }
    if (a.size() != b.size())
        return a.size() > b.size() ? 1 : -1;
    return 0;
}

bool positive_canonical_axis_sign(const Vec3 &axis)
{
    int dom = 0;
    if (std::abs(axis.y()) > std::abs(axis[dom]) + 1e-12)
        dom = 1;
    if (std::abs(axis.z()) > std::abs(axis[dom]) + 1e-12)
        dom = 2;
    return axis[dom] >= 0.;
}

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
                add = cap[patch] > 0 || is_horiz_seam_sliver(a, f, ring.center, axis);
            } else {
                add = wall(a, f, ring.center, axis) || is_conical_apex_face(a, f, ring.center, axis);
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
    std::vector<int> wall_faces, apex_faces;
    for (int f : faces) {
        const int patch = a.face_patch[f];
        if (cap[patch] > 0)
            planar.insert(patch);
        else if (is_conical_apex_face(a, f, ring.center, axis))
            apex_faces.push_back(f);
        else
            wall_faces.push_back(f);
        for (int neighbor : a.face_neighbors[f])
            if (!included[neighbor])
                openings.insert(a.face_patch[neighbor]);
    }
    if (openings.empty() || openings.size() > 2 || wall_faces.empty())
        return {};

    std::vector<std::pair<int, Ring>> opening_rings;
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
            opening_rings.emplace_back(patch, *boundary);
            ++entries;
        }
        if (entries != 1)
            return {};
    }

    struct ShoulderSpec {
        int patch = -1;
        double h = 0.;
        double r_a = 0.;
        double r_b = 0.;
        uint16_t min_gon = 0;
        bool matched = false;
    };
    struct BlindCapSpec {
        int patch = -1;
        double h = 0.;
        double r = 0.;
        uint16_t gon = 0;
    };
    std::vector<ShoulderSpec> shoulders;
    std::vector<BlindCapSpec> blind_caps;
    for (int patch : planar) {
        const auto &loops = data.patches[patch].loops;
        if (loops.size() == 1) {
            const auto b0 = coaxial(loops[0], a, ring.center, axis);
            if (!b0)
                return {};
            blind_caps.push_back({patch, (b0->center - ring.center).dot(axis), b0->radius, b0->gon_sides});
        } else if (loops.size() == 2) {
            const auto b0 = coaxial(loops[0], a, ring.center, axis);
            const auto b1 = coaxial(loops[1], a, ring.center, axis);
            if (!b0 || !b1)
                return {};
            const double h0 = (b0->center - ring.center).dot(axis);
            const double h1 = (b1->center - ring.center).dot(axis);
            if (std::abs(h0 - h1) > 4. * a.tolerance)
                return {};
            shoulders.push_back({patch, 0.5 * (h0 + h1), b0->radius, b1->radius, std::min(b0->gon_sides, b1->gon_sides), false});
        } else {
            return {};
        }
    }
    if ((openings.size() == 2 && (!blind_caps.empty() || !apex_faces.empty())) ||
        (openings.size() == 1 && (blind_caps.size() + (apex_faces.empty() ? 0 : 1) != 1)))
        return {};

    // Partition wall_faces into axial revolution bands across horizontal slope creases.
    std::unordered_map<int, size_t> wall_index;
    wall_index.reserve(wall_faces.size());
    std::vector<char> wall_sliver(wall_faces.size(), false);
    std::vector<char> wall_horiz_sliver(wall_faces.size(), false);
    for (size_t i = 0; i < wall_faces.size(); ++i) {
        wall_index.emplace(wall_faces[i], i);
        wall_sliver[i] = is_axial_sliver_shape(a, wall_faces[i], ring.center, axis);
        const auto &t = a.mesh.indices[wall_faces[i]];
        const double h0 = (a.mesh.vertices[t[0]] - ring.center).dot(axis);
        const double h1 = (a.mesh.vertices[t[1]] - ring.center).dot(axis);
        const double h2 = (a.mesh.vertices[t[2]] - ring.center).dot(axis);
        wall_horiz_sliver[i] = (std::max({h0, h1, h2}) - std::min({h0, h1, h2}) <= 4. * a.tolerance);
    }

    auto can_merge_band_edge = [&](size_t i1, size_t i2, int u, int v) -> bool {
        if (wall_horiz_sliver[i1] || wall_horiz_sliver[i2])
            return false;
        const Vec3 &pu = a.mesh.vertices[u];
        const Vec3 &pv = a.mesh.vertices[v];
        if (wall_sliver[i1] || wall_sliver[i2])
            return (pv - pu).norm() > 4. * a.tolerance;

        // Every face on a single coaxial revolution band shares the same axial slope
        // angle (atan2(n·axis, |n×axis|)), independent of azimuth and seam waviness.
        const Vec3 &n1 = a.patch_normals[a.face_patch[wall_faces[i1]]];
        const Vec3 &n2 = a.patch_normals[a.face_patch[wall_faces[i2]]];
        const double z1 = n1.dot(axis), z2 = n2.dot(axis);
        const double r1 = n1.cross(axis).norm(), r2 = n2.cross(axis).norm();
        return std::abs(z1 * r2 - z2 * r1) <= 0.005;
    };

    std::vector<int> band_of_wall(wall_faces.size(), -1);
    std::vector<std::vector<int>> raw_bands;
    std::vector<size_t> bfs;
    for (size_t seed_i = 0; seed_i < wall_faces.size(); ++seed_i) {
        if (band_of_wall[seed_i] != -1 || wall_horiz_sliver[seed_i])
            continue;
        const int band_id = int(raw_bands.size());
        auto &bfaces = raw_bands.emplace_back();
        band_of_wall[seed_i] = band_id;
        bfs.assign(1, seed_i);
        for (size_t qi = 0; qi < bfs.size(); ++qi) {
            const size_t cur_i = bfs[qi];
            const int cf = wall_faces[cur_i];
            bfaces.push_back(cf);
            const auto &ct = a.mesh.indices[cf];
            for (int slot = 0; slot < 3; ++slot) {
                const int nb = a.face_neighbors[cf][slot];
                const auto it = wall_index.find(nb);
                if (it == wall_index.end() || band_of_wall[it->second] != -1)
                    continue;
                if (can_merge_band_edge(cur_i, it->second, ct[slot], ct[(slot + 1) % 3])) {
                    band_of_wall[it->second] = band_id;
                    bfs.push_back(it->second);
                }
            }
        }
    }
    // Absorb zero-height seam chord slivers (e.g. CAD tangent-seam micro-triangles) into
    // the adjacent revolution band sharing the most edges (tie-break by shared edge length).
    for (int pass = 0; pass < 4; ++pass) {
        bool progressed = false;
        for (size_t i = 0; i < wall_faces.size(); ++i) {
            if (band_of_wall[i] != -1)
                continue;
            const int f = wall_faces[i];
            const auto &t = a.mesh.indices[f];
            std::array<int, 3> nb_band{-1, -1, -1};
            std::array<double, 3> nb_len{0., 0., 0.};
            for (int slot = 0; slot < 3; ++slot) {
                const int nb = a.face_neighbors[f][slot];
                const auto it = wall_index.find(nb);
                if (it != wall_index.end() && band_of_wall[it->second] >= 0) {
                    nb_band[slot] = band_of_wall[it->second];
                    nb_len[slot] = (a.mesh.vertices[t[(slot + 1) % 3]] - a.mesh.vertices[t[slot]]).norm();
                }
            }
            int best_b = -1;
            int best_cnt = 0;
            double best_len = -1.;
            for (int slot = 0; slot < 3; ++slot) {
                const int cand = nb_band[slot];
                if (cand < 0)
                    continue;
                int cnt = 0;
                double sum_len = 0.;
                for (int k = 0; k < 3; ++k) {
                    if (nb_band[k] == cand) {
                        ++cnt;
                        sum_len += nb_len[k];
                    }
                }
                if (cnt > best_cnt || (cnt == best_cnt && sum_len > best_len)) {
                    best_b = cand;
                    best_cnt = cnt;
                    best_len = sum_len;
                }
            }
            if (best_b >= 0) {
                band_of_wall[i] = best_b;
                raw_bands[size_t(best_b)].push_back(f);
                progressed = true;
            }
        }
        if (!progressed)
            break;
    }
    if (raw_bands.empty() || std::any_of(band_of_wall.begin(), band_of_wall.end(), [](int b) { return b < 0; }))
        return {};

    auto coaxial_band_loop = [&](const std::vector<BoundaryEdge> &loop, double &h_mean, double &h_spread) -> std::optional<Ring> {
        if (loop.size() < 8)
            return std::nullopt;
        double h_sum = 0.;
        double h_min = std::numeric_limits<double>::infinity();
        double h_max = -std::numeric_limits<double>::infinity();
        for (const auto &e : loop) {
            const double h = (a.mesh.vertices[e.from] - ring.center).dot(axis);
            h_sum += h;
            h_min = std::min(h_min, h);
            h_max = std::max(h_max, h);
        }
        h_mean = h_sum / double(loop.size());
        h_spread = std::max(h_max - h_mean, h_mean - h_min);

        std::vector<Vec3> proj_verts;
        proj_verts.reserve(loop.size());
        std::vector<BoundaryEdge> local_loop;
        local_loop.reserve(loop.size());
        for (size_t i = 0; i < loop.size(); ++i) {
            const Vec3 &p = a.mesh.vertices[loop[i].from];
            const double dh = (p - ring.center).dot(axis) - h_mean;
            proj_verts.push_back(p - dh * axis);
            local_loop.push_back({int(i), int((i + 1) % loop.size()), loop[i].outside});
        }
        auto fitted = circle(local_loop, proj_verts, a.tolerance);
        if (fitted && radial(fitted->center, ring.center, axis).norm() <= std::max(4. * a.tolerance, .002 * fitted->radius))
            return fitted;
        return std::nullopt;
    };

    struct WallBand {
        std::vector<int> faces;
        Ring ring_lo;
        Ring ring_hi;
        double h_lo = 0.;
        double h_hi = 0.;
        double seam_tol = 0.;
        size_t stage_lo = 0;
        size_t stage_hi = 0;
    };

    std::vector<int> next_table(a.mesh.vertices.size(), -1);
    std::vector<WallBand> bands;
    bands.reserve(raw_bands.size());
    for (int b = 0; b < int(raw_bands.size()); ++b) {
        std::vector<BoundaryEdge> bedges;
        for (int f : raw_bands[b]) {
            const auto &t = a.mesh.indices[f];
            for (int slot = 0; slot < 3; ++slot) {
                const int nb = a.face_neighbors[f][slot];
                const auto it = wall_index.find(nb);
                if (it == wall_index.end() || band_of_wall[it->second] != b)
                    bedges.push_back({t[slot], t[(slot + 1) % 3], nb});
            }
        }
        const Loops bloops = ordered_loops(bedges, next_table);
        if (bloops.size() != 2)
            return {};
        double h0 = 0., h1 = 0., sp0 = 0., sp1 = 0.;
        const auto r0 = coaxial_band_loop(bloops[0], h0, sp0);
        const auto r1 = coaxial_band_loop(bloops[1], h1, sp1);
        if (!r0 || !r1)
            return {};

        WallBand wb;
        wb.faces = std::move(raw_bands[b]);
        double sp_lo = 0., sp_hi = 0.;
        if (h0 <= h1) {
            wb.ring_lo = *r0;
            wb.ring_hi = *r1;
            wb.h_lo = h0;
            wb.h_hi = h1;
            sp_lo = sp0;
            sp_hi = sp1;
        } else {
            wb.ring_lo = *r1;
            wb.ring_hi = *r0;
            wb.h_lo = h1;
            wb.h_hi = h0;
            sp_lo = sp1;
            sp_hi = sp0;
        }
        const double dh = wb.h_hi - wb.h_lo;
        if (dh <= 4. * a.tolerance)
            return {};
        wb.seam_tol = std::max(4. * a.tolerance, std::min(0.01, 0.15 * dh));
        if (sp_lo > wb.seam_tol || sp_hi > wb.seam_tol)
            return {};

        const double r_lo = wb.ring_lo.radius;
        const double r_hi = wb.ring_hi.radius;
        const double c_lo = std::cos(PI / double(std::max<uint16_t>(8, wb.ring_lo.gon_sides)));
        const double c_hi = std::cos(PI / double(std::max<uint16_t>(8, wb.ring_hi.gon_sides)));
        const double c_min = std::min(c_lo, c_hi);
        const double m0 = (r_hi - r_lo) / dh;
        const double m1 = (r_hi * c_hi - r_lo * c_lo) / dh;
        const double m2 = (r_hi * c_hi - r_lo) / dh;
        const double m3 = (r_hi - r_lo * c_lo) / dh;
        const double slope_pad = 0.04 + (8. * a.tolerance + 2. * (sp_lo + sp_hi) * std::abs(m0)) / dh;
        const double s_min = std::min({m0, m1, m2, m3}) - slope_pad;
        const double s_max = std::max({m0, m1, m2, m3}) + slope_pad;
        const double cone_tol = std::max(4. * a.tolerance, .003 * std::max(r_lo, r_hi));

        for (int f : wb.faces) {
            const size_t wi = wall_index.at(f);
            if (!wall_sliver[wi] && !wall_horiz_sliver[wi]) {
                const Vec3 &nf = a.patch_normals[a.face_patch[f]];
                const double n_ax = nf.dot(axis);
                const double n_rad = (nf - n_ax * axis).norm();
                if (n_rad < 1e-3)
                    return {};
                const double slope = n_ax / n_rad;
                if (slope < s_min || slope > s_max)
                    return {};
            }
            for (int vid : a.mesh.indices[f]) {
                const Vec3 &p = a.mesh.vertices[vid];
                const double hv = (p - ring.center).dot(axis);
                if (hv < wb.h_lo - wb.seam_tol || hv > wb.h_hi + wb.seam_tol)
                    return {};
                const double tv = std::clamp((hv - wb.h_lo) / dh, 0., 1.);
                const double r_ref = (1. - tv) * r_lo + tv * r_hi;
                const double rv = radial(p, ring.center, axis).norm();
                if (rv < r_ref * c_min - cone_tol || rv > r_ref + cone_tol)
                    return {};
            }
        }
        bands.push_back(std::move(wb));
    }

    std::sort(bands.begin(), bands.end(), [](const WallBand &x, const WallBand &y) {
        return (x.h_lo + x.h_hi) < (y.h_lo + y.h_hi);
    });

    // Verify axial chain connectivity across consecutive wall bands, shoulders, openings, and blind caps.
    std::vector<int> shoulder_before_band(bands.size(), -1);
    for (size_t b = 1; b < bands.size(); ++b) {
        const double join_tol = std::max(bands[b].seam_tol, bands[b - 1].seam_tol);
        if (std::abs(bands[b].h_lo - bands[b - 1].h_hi) > join_tol)
            return {};
        const double r_prev = bands[b - 1].ring_hi.radius;
        const double r_curr = bands[b].ring_lo.radius;
        int sh_idx = -1;
        for (size_t s = 0; s < shoulders.size(); ++s) {
            if (shoulders[s].matched || std::abs(shoulders[s].h - bands[b].h_lo) > join_tol)
                continue;
            const double tol_a = std::max(4. * a.tolerance, .003 * std::max(r_prev, r_curr));
            if ((std::abs(shoulders[s].r_a - r_prev) <= tol_a && std::abs(shoulders[s].r_b - r_curr) <= tol_a) ||
                (std::abs(shoulders[s].r_b - r_prev) <= tol_a && std::abs(shoulders[s].r_a - r_curr) <= tol_a)) {
                shoulders[s].matched = true;
                sh_idx = int(s);
                break;
            }
        }
        shoulder_before_band[b] = sh_idx;
        if (sh_idx < 0 && std::abs(r_prev - r_curr) > std::max(4. * a.tolerance, .003 * std::max(r_prev, r_curr)))
            return {};
    }
    if (std::any_of(shoulders.begin(), shoulders.end(), [](const ShoulderSpec &s) { return !s.matched; }))
        return {};

    struct ConicalCapSpec {
        Ring base_ring;
        double h_base = 0.;
        double h_apex = 0.;
        double seam_tol = 0.;
        uint16_t gon = 0;
        std::vector<int> apex_verts;
    };
    std::optional<ConicalCapSpec> conical_cap;
    if (!apex_faces.empty()) {
        std::unordered_set<int> apex_set(apex_faces.begin(), apex_faces.end());
        std::vector<BoundaryEdge> abedges;
        for (int f : apex_faces) {
            const auto &t = a.mesh.indices[f];
            for (int slot = 0; slot < 3; ++slot) {
                const int nb = a.face_neighbors[f][slot];
                if (!apex_set.count(nb))
                    abedges.push_back({t[slot], t[(slot + 1) % 3], nb});
            }
        }
        const Loops aloops = ordered_loops(abedges, next_table);
        if (aloops.size() != 1)
            return {};
        double h_base = 0., sp_base = 0.;
        const auto br = coaxial_band_loop(aloops[0], h_base, sp_base);
        if (!br)
            return {};

        double h_apex_sum = 0.;
        size_t apex_cnt = 0;
        std::vector<int> apex_verts;
        for (int f : apex_faces) {
            for (int vid : a.mesh.indices[f]) {
                const Vec3 &p = a.mesh.vertices[vid];
                if (radial(p, ring.center, axis).norm() <= 4. * a.tolerance) {
                    h_apex_sum += (p - ring.center).dot(axis);
                    ++apex_cnt;
                    apex_verts.push_back(vid);
                }
            }
        }
        if (apex_cnt == 0)
            return {};
        std::sort(apex_verts.begin(), apex_verts.end());
        apex_verts.erase(std::unique(apex_verts.begin(), apex_verts.end()), apex_verts.end());
        const double h_apex = h_apex_sum / double(apex_cnt);
        const double dh = std::abs(h_base - h_apex);
        if (dh <= 4. * a.tolerance)
            return {};
        const double cap_seam_tol = std::max(4. * a.tolerance, std::min(0.01, 0.15 * dh));
        if (sp_base > cap_seam_tol)
            return {};
        for (int vid : apex_verts)
            if (std::abs((a.mesh.vertices[vid] - ring.center).dot(axis) - h_apex) > 4. * a.tolerance)
                return {};

        const double r_base = br->radius;
        const double c_base = std::cos(PI / double(std::max<uint16_t>(8, br->gon_sides)));
        const double m0 = (h_base > h_apex) ? (r_base / dh) : (-r_base / dh);
        const double m1 = m0 * c_base;
        const double slope_pad = 0.04 + (8. * a.tolerance + 2. * sp_base * std::abs(m0)) / dh;
        const double s_min = std::min(m0, m1) - slope_pad;
        const double s_max = std::max(m0, m1) + slope_pad;
        const double cone_tol = std::max(4. * a.tolerance, .003 * r_base);
        const double h_min_cap = std::min(h_base, h_apex);
        const double h_max_cap = std::max(h_base, h_apex);

        for (int f : apex_faces) {
            const Vec3 &nf = a.patch_normals[a.face_patch[f]];
            const double n_ax = nf.dot(axis);
            const double n_rad = (nf - n_ax * axis).norm();
            if (n_rad < 1e-3)
                return {};
            const double slope = n_ax / n_rad;
            if (slope < s_min || slope > s_max)
                return {};
            for (int vid : a.mesh.indices[f]) {
                const Vec3 &p = a.mesh.vertices[vid];
                const double hv = (p - ring.center).dot(axis);
                if (hv < h_min_cap - cap_seam_tol || hv > h_max_cap + cap_seam_tol)
                    return {};
                const double tv = std::clamp(std::abs(hv - h_apex) / dh, 0., 1.);
                const double r_ref = tv * r_base;
                const double rv = radial(p, ring.center, axis).norm();
                if (rv < r_ref * c_base - cone_tol || rv > r_ref + cone_tol)
                    return {};
            }
        }
        conical_cap = ConicalCapSpec{*br, h_base, h_apex, cap_seam_tol, br->gon_sides, std::move(apex_verts)};
    }

    bool flat_cap_at_lo = false, flat_cap_at_hi = false;
    bool conical_at_lo = false, conical_at_hi = false;
    if (!blind_caps.empty()) {
        const auto &bc = blind_caps.front();
        const double r_tol_lo = std::max(4. * a.tolerance, .003 * bands.front().ring_lo.radius);
        const double r_tol_hi = std::max(4. * a.tolerance, .003 * bands.back().ring_hi.radius);
        if (std::abs(bc.h - bands.front().h_lo) <= bands.front().seam_tol &&
            std::abs(bc.r - bands.front().ring_lo.radius) <= r_tol_lo)
            flat_cap_at_lo = true;
        else if (std::abs(bc.h - bands.back().h_hi) <= bands.back().seam_tol &&
                 std::abs(bc.r - bands.back().ring_hi.radius) <= r_tol_hi)
            flat_cap_at_hi = true;
        else
            return {};
    }
    if (conical_cap) {
        const double tol_lo = std::max(bands.front().seam_tol, conical_cap->seam_tol);
        const double tol_hi = std::max(bands.back().seam_tol, conical_cap->seam_tol);
        const double r_tol_lo = std::max(4. * a.tolerance, .003 * bands.front().ring_lo.radius);
        const double r_tol_hi = std::max(4. * a.tolerance, .003 * bands.back().ring_hi.radius);
        if (conical_cap->h_apex < conical_cap->h_base &&
            std::abs(conical_cap->h_base - bands.front().h_lo) <= tol_lo &&
            std::abs(conical_cap->base_ring.radius - bands.front().ring_lo.radius) <= r_tol_lo)
            conical_at_lo = true;
        else if (conical_cap->h_apex > conical_cap->h_base &&
                 std::abs(conical_cap->h_base - bands.back().h_hi) <= tol_hi &&
                 std::abs(conical_cap->base_ring.radius - bands.back().ring_hi.radius) <= r_tol_hi)
            conical_at_hi = true;
        else
            return {};
    }
    const bool cap_at_lo = flat_cap_at_lo || conical_at_lo;
    const bool cap_at_hi = flat_cap_at_hi || conical_at_hi;
    bool open_at_lo = false, open_at_hi = false;
    for (const auto &[op_patch, op_ring] : opening_rings) {
        const double ho = (op_ring.center - ring.center).dot(axis);
        if (std::abs(ho - bands.front().h_lo) <= 4. * a.tolerance)
            open_at_lo = true;
        else if (std::abs(ho - bands.back().h_hi) <= 4. * a.tolerance)
            open_at_hi = true;
        else
            return {};
    }
    if ((!open_at_lo && !cap_at_lo) || (!open_at_hi && !cap_at_hi) || (open_at_lo == cap_at_lo) || (open_at_hi == cap_at_hi))
        return {};

    // Refine transverse hole center by averaging all fitted coaxial ring centers.
    Vec3 perp_sum = Vec3::Zero();
    size_t ring_count = 0;
    uint16_t min_gon = std::numeric_limits<uint16_t>::max();
    for (const auto &wb : bands) {
        perp_sum += radial(wb.ring_lo.center, ring.center, axis);
        perp_sum += radial(wb.ring_hi.center, ring.center, axis);
        ring_count += 2;
        min_gon = std::min({min_gon, wb.ring_lo.gon_sides, wb.ring_hi.gon_sides});
    }
    for (const auto &sh : shoulders)
        min_gon = std::min(min_gon, sh.min_gon);
    for (const auto &bc : blind_caps)
        min_gon = std::min(min_gon, bc.gon);
    if (conical_cap) {
        perp_sum += radial(conical_cap->base_ring.center, ring.center, axis);
        ++ring_count;
        min_gon = std::min(min_gon, conical_cap->gon);
    }
    const Vec3 refined_center = ring.center + (ring_count > 0 ? Vec3(perp_sum / double(ring_count)) : Vec3::Zero());

    // Group connected constant-radius rings into diameter stages; conical frustums have distinct end stages.
    size_t num_raw_stages = 0;
    auto is_cylinder_band = [&](const WallBand &wb) {
        const double dr = std::abs(wb.ring_hi.radius - wb.ring_lo.radius);
        return dr <= std::max(4. * a.tolerance, std::min(.002 * std::max(wb.ring_lo.radius, wb.ring_hi.radius),
                                                        .005 * (wb.h_hi - wb.h_lo)));
    };
    for (size_t b = 0; b < bands.size(); ++b) {
        if (b == 0 || shoulder_before_band[b] >= 0)
            bands[b].stage_lo = num_raw_stages++;
        else
            bands[b].stage_lo = bands[b - 1].stage_hi;

        if (is_cylinder_band(bands[b]))
            bands[b].stage_hi = bands[b].stage_lo;
        else
            bands[b].stage_hi = num_raw_stages++;
    }

    std::vector<double> raw_r_sum(num_raw_stages, 0.), raw_h_sum(num_raw_stages, 0.);
    std::vector<size_t> raw_cnt(num_raw_stages, 0);
    for (const auto &wb : bands) {
        raw_r_sum[wb.stage_lo] += wb.ring_lo.radius;
        raw_h_sum[wb.stage_lo] += wb.h_lo;
        ++raw_cnt[wb.stage_lo];
        raw_r_sum[wb.stage_hi] += wb.ring_hi.radius;
        raw_h_sum[wb.stage_hi] += wb.h_hi;
        ++raw_cnt[wb.stage_hi];
    }
    std::vector<double> raw_radius(num_raw_stages, 0.), raw_height(num_raw_stages, 0.);
    for (size_t s = 0; s < num_raw_stages; ++s) {
        raw_radius[s] = raw_r_sum[s] / double(raw_cnt[s]);
        raw_height[s] = raw_h_sum[s] / double(raw_cnt[s]);
    }

    // Build directional axial HoleSegmentSpec lists from the hi entrance (+axis) and lo entrance (-axis).
    auto build_segments = [&](bool from_hi) {
        std::vector<HoleSegmentSpec> segs;
        auto push_seg = [&](const HoleSegmentSpec &seg) {
            if (seg.kind == HoleSegmentKind::Cylinder && !segs.empty() &&
                segs.back().kind == HoleSegmentKind::Cylinder &&
                std::abs(segs.back().d_end - seg.d_start) <= 4. * a.tolerance) {
                segs.back().axial_len += seg.axial_len;
                return;
            }
            segs.push_back(seg);
        };
        if (from_hi) {
            for (int b = int(bands.size()) - 1; b >= 0; --b) {
                const auto &wb = bands[b];
                const double len = wb.h_hi - wb.h_lo;
                if (wb.stage_lo == wb.stage_hi) {
                    const double d = 2. * raw_radius[wb.stage_lo];
                    push_seg({HoleSegmentKind::Cylinder, d, d, len, 0.});
                } else {
                    const double d_in = 2. * raw_radius[wb.stage_hi];
                    const double d_out = 2. * raw_radius[wb.stage_lo];
                    const double ang = std::atan2(0.5 * std::abs(d_in - d_out), len);
                    push_seg({HoleSegmentKind::ConicalBevel, d_in, d_out, len, ang});
                }
                if (b > 0 && shoulder_before_band[b] >= 0) {
                    const double d_in = 2. * raw_radius[bands[b].stage_lo];
                    const double d_out = 2. * raw_radius[bands[b - 1].stage_hi];
                    push_seg({HoleSegmentKind::PlanarShoulder, d_in, d_out, 0., 0.5 * PI});
                }
            }
            if (flat_cap_at_lo)
                push_seg({HoleSegmentKind::FlatBottomCap, 2. * raw_radius[bands.front().stage_lo], 0., 0., 0.5 * PI});
            else if (conical_at_lo) {
                const double d_in = 2. * raw_radius[bands.front().stage_lo];
                const double tip_len = std::abs(bands.front().h_lo - conical_cap->h_apex);
                push_seg({HoleSegmentKind::ConicalBevel, d_in, 0., tip_len, std::atan2(0.5 * d_in, tip_len)});
            }
        } else {
            for (size_t b = 0; b < bands.size(); ++b) {
                const auto &wb = bands[b];
                const double len = wb.h_hi - wb.h_lo;
                if (wb.stage_lo == wb.stage_hi) {
                    const double d = 2. * raw_radius[wb.stage_lo];
                    push_seg({HoleSegmentKind::Cylinder, d, d, len, 0.});
                } else {
                    const double d_in = 2. * raw_radius[wb.stage_lo];
                    const double d_out = 2. * raw_radius[wb.stage_hi];
                    const double ang = std::atan2(0.5 * std::abs(d_in - d_out), len);
                    push_seg({HoleSegmentKind::ConicalBevel, d_in, d_out, len, ang});
                }
                if (b + 1 < bands.size() && shoulder_before_band[b + 1] >= 0) {
                    const double d_in = 2. * raw_radius[bands[b].stage_hi];
                    const double d_out = 2. * raw_radius[bands[b + 1].stage_lo];
                    push_seg({HoleSegmentKind::PlanarShoulder, d_in, d_out, 0., 0.5 * PI});
                }
            }
            if (flat_cap_at_hi)
                push_seg({HoleSegmentKind::FlatBottomCap, 2. * raw_radius[bands.back().stage_hi], 0., 0., 0.5 * PI});
            else if (conical_at_hi) {
                const double d_in = 2. * raw_radius[bands.back().stage_hi];
                const double tip_len = std::abs(conical_cap->h_apex - bands.back().h_hi);
                push_seg({HoleSegmentKind::ConicalBevel, d_in, 0., tip_len, std::atan2(0.5 * d_in, tip_len)});
            }
        }
        return segs;
    };

    // Outward normal of the opening at h_hi points along +axis; opening at h_lo points along -axis.
    // Verify sign against actual opening patch normal so mirrored/unusual patches stay exact.
    Vec3 hi_outward = axis;
    for (const auto &[op_patch, op_ring] : opening_rings) {
        const double ho = (op_ring.center - ring.center).dot(axis);
        if (std::abs(ho - bands.back().h_hi) <= 4. * a.tolerance) {
            hi_outward = a.patch_normals[op_patch].dot(axis) >= 0. ? axis : -axis;
            break;
        }
        if (std::abs(ho - bands.front().h_lo) <= 4. * a.tolerance) {
            hi_outward = a.patch_normals[op_patch].dot(axis) <= 0. ? axis : -axis;
            break;
        }
    }

    bool use_hi = true;
    std::vector<HoleSegmentSpec> chosen_segments;
    if (openings.size() == 1) {
        use_hi = open_at_hi;
        chosen_segments = build_segments(use_hi);
    } else {
        auto segs_hi = build_segments(true);
        auto segs_lo = build_segments(false);
        const int cmp = compare_segment_lists_for_canonical_entrance(segs_hi, segs_lo, 4. * a.tolerance);
        if (cmp > 0)
            use_hi = true;
        else if (cmp < 0)
            use_hi = false;
        else
            use_hi = positive_canonical_axis_sign(hi_outward);
        chosen_segments = use_hi ? std::move(segs_hi) : std::move(segs_lo);
    }
    const Vec3 oriented_axis = use_hi ? hi_outward : -hi_outward;

    struct StageOrder {
        size_t raw_id;
        double diameter;
        double depth;
    };
    std::vector<StageOrder> order(num_raw_stages);
    for (size_t s = 0; s < num_raw_stages; ++s) {
        const double depth_along_oriented = (use_hi ? 1. : -1.) * raw_height[s];
        order[s] = {s, 2. * raw_radius[s], depth_along_oriented};
    }
    std::sort(order.begin(), order.end(), [](const StageOrder &x, const StageOrder &y) {
        return std::tie(x.diameter, x.depth) < std::tie(y.diameter, y.depth);
    });
    std::vector<size_t> raw_to_sorted(num_raw_stages, 0);
    std::vector<double> sorted_radius(num_raw_stages, 0.);
    for (size_t i = 0; i < num_raw_stages; ++i) {
        raw_to_sorted[order[i].raw_id] = i;
        sorted_radius[i] = 0.5 * order[i].diameter;
    }

    std::map<int, VertexRadialWeight> weight_map;
    for (const auto &wb : bands) {
        const size_t st_lo = raw_to_sorted[wb.stage_lo];
        const size_t st_hi = raw_to_sorted[wb.stage_hi];
        const double dh = wb.h_hi - wb.h_lo;
        for (int f : wb.faces) {
            for (int vid : a.mesh.indices[f]) {
                const double hv = (a.mesh.vertices[vid] - ring.center).dot(axis);
                if (st_lo == st_hi) {
                    weight_map[vid] = {vid, st_lo, st_lo, 0., sorted_radius[st_lo]};
                } else if (std::abs(hv - wb.h_lo) <= 4. * a.tolerance) {
                    weight_map[vid] = {vid, st_lo, st_lo, 0., sorted_radius[st_lo]};
                } else if (std::abs(hv - wb.h_hi) <= 4. * a.tolerance) {
                    weight_map[vid] = {vid, st_hi, st_hi, 0., sorted_radius[st_hi]};
                } else {
                    const double tv = std::clamp((hv - wb.h_lo) / dh, 0., 1.);
                    const double r_ref = (1. - tv) * sorted_radius[st_lo] + tv * sorted_radius[st_hi];
                    weight_map.try_emplace(vid, VertexRadialWeight{vid, st_lo, st_hi, tv, r_ref});
                }
            }
        }
    }

    if (conical_cap) {
        for (int vid : conical_cap->apex_verts)
            weight_map.try_emplace(vid, VertexRadialWeight{vid, 0, 0, 0., 0.});
    }

    auto hole = std::make_shared<Hole>();
    hole->center = refined_center;
    hole->axis = oriented_axis;
    hole->faces = faces; // Keep the visited list for the next trace reset.
    hole->diameters.resize(num_raw_stages);
    for (size_t i = 0; i < num_raw_stages; ++i)
        hole->diameters[i] = order[i].diameter;
    hole->vertex_weights.reserve(weight_map.size());
    for (const auto &[vid, w] : weight_map)
        hole->vertex_weights.push_back(w);
    hole->openings.assign(openings.begin(), openings.end());
    hole->planar_patches.assign(planar.begin(), planar.end());

    hole->profile.opening_count = uint8_t(openings.size());
    hole->profile.has_exact_cad = false;
    hole->profile.min_gon_sides = min_gon == std::numeric_limits<uint16_t>::max() ? 0 : min_gon;
    const double h_lo_all = conical_at_lo ? conical_cap->h_apex : bands.front().h_lo;
    const double h_hi_all = conical_at_hi ? conical_cap->h_apex : bands.back().h_hi;
    hole->profile.total_depth = h_hi_all - h_lo_all;
    hole->profile.oriented_axis = oriented_axis;
    hole->profile.segments = std::move(chosen_segments);

    // Refine analytical diameters, axis, and cone semi-angles when every wall face carries matching STEP topology.
    if (a.step_topology && !wall_faces.empty()) {
        bool all_cad_ok = true;
        Vec3 cad_axis = Vec3::Zero();
        Vec3 cad_origin = Vec3::Zero();
        bool have_cad_ref = false;
        for (int wf : wall_faces) {
            const OCCTFaceTopology *ft = a.step_topology->face_for_triangle(size_t(wf));
            if (!ft || !ft->is_internal ||
                (ft->kind != OCCTSurfaceKind::Cylinder && ft->kind != OCCTSurfaceKind::Cone)) {
                all_cad_ok = false;
                break;
            }
            const Vec3 fax(ft->axis[0], ft->axis[1], ft->axis[2]);
            const double fax_n = fax.norm();
            if (fax_n <= 1e-12 || std::abs((fax / fax_n).dot(oriented_axis)) < 1. - 1e-4) {
                all_cad_ok = false;
                break;
            }
            const Vec3 fu = fax / fax_n;
            if (!have_cad_ref) {
                cad_axis = fu.dot(oriented_axis) >= 0. ? fu : -fu;
                cad_origin = Vec3(ft->origin[0], ft->origin[1], ft->origin[2]);
                have_cad_ref = true;
            } else {
                const Vec3 d = Vec3(ft->origin[0], ft->origin[1], ft->origin[2]) - cad_origin;
                if ((d - d.dot(cad_axis) * cad_axis).norm() > std::max(1e-3, 1e-4 * std::max(1., ft->radius))) {
                    all_cad_ok = false;
                    break;
                }
            }
        }
        if (all_cad_ok && have_cad_ref) {
            hole->profile.has_exact_cad = true;
            hole->axis = cad_axis;
            hole->profile.oriented_axis = cad_axis;
            hole->center = cad_origin + cad_axis * cad_axis.dot(refined_center - cad_origin);

            // Refine each band's cylinder diameter & cone semi-angle from its face topology.
            std::vector<double> cad_stage_r(num_raw_stages, 0.);
            std::vector<size_t> cad_stage_cnt(num_raw_stages, 0);
            for (const auto &wb : bands) {
                if (wb.faces.empty())
                    continue;
                const OCCTFaceTopology *ft = a.step_topology->face_for_triangle(size_t(wb.faces.front()));
                if (!ft)
                    continue;
                if (ft->kind == OCCTSurfaceKind::Cylinder && ft->radius > 0.) {
                    cad_stage_r[wb.stage_lo] += ft->radius;
                    ++cad_stage_cnt[wb.stage_lo];
                    if (wb.stage_hi != wb.stage_lo) {
                        cad_stage_r[wb.stage_hi] += ft->radius;
                        ++cad_stage_cnt[wb.stage_hi];
                    }
                }
            }
            for (size_t s = 0; s < num_raw_stages; ++s) {
                if (cad_stage_cnt[s] > 0)
                    raw_radius[s] = cad_stage_r[s] / double(cad_stage_cnt[s]);
            }
            for (size_t i = 0; i < num_raw_stages; ++i)
                hole->diameters[i] = 2. * raw_radius[order[i].raw_id];
            // Rebuild segment diameters using exact CAD cylinder radii while preserving axial lengths.
            auto refined_segs = build_segments(use_hi);
            if (refined_segs.size() == hole->profile.segments.size()) {
                for (size_t si = 0; si < refined_segs.size(); ++si) {
                    if (refined_segs[si].kind == HoleSegmentKind::ConicalBevel) {
                        // Find matching conical band's analytical semi-angle if unique.
                        for (const auto &wb : bands) {
                            if (wb.stage_lo == wb.stage_hi || wb.faces.empty())
                                continue;
                            const OCCTFaceTopology *ft = a.step_topology->face_for_triangle(size_t(wb.faces.front()));
                            if (ft && ft->kind == OCCTSurfaceKind::Cone && ft->semi_angle > 0. &&
                                std::abs(ft->semi_angle - refined_segs[si].semi_angle) < 0.05) {
                                refined_segs[si].semi_angle = ft->semi_angle;
                                break;
                            }
                        }
                    }
                }
                hole->profile.segments = std::move(refined_segs);
            }
        }
    }
    return hole;
}

bool triangulate_patch(const Patch &patch, const std::vector<Vec3> &verts, const Vec3 &normal, Faces &output)
{
    if (patch.loops.empty())
        return false;

    using K      = CGAL::Exact_predicates_inexact_constructions_kernel;
    using Vb     = CGAL::Triangulation_vertex_base_with_info_2<uint32_t, K>;
    using Fb     = CGAL::Constrained_triangulation_face_base_2<K>;
    using Tds    = CGAL::Triangulation_data_structure_2<Vb, Fb>;
    using CDT    = CGAL::Constrained_Delaunay_triangulation_2<K, Tds, CGAL::Exact_predicates_tag>;
    using Point2 = K::Point_2;
    using Seg2   = K::Segment_2;

    const Vec3 u = normal.unitOrthogonal();
    const Vec3 v = normal.cross(u);
    const Vec3 origin = verts[patch.loops.front().front().from];

    std::vector<Point2> pts2;
    std::vector<Vec2d> raw2;
    std::vector<std::pair<uint32_t, uint32_t>> edges;
    std::vector<std::vector<uint32_t>> loop_edge_ids(patch.loops.size());
    std::vector<int> ids;
    std::set<std::pair<double, double>> unique_xy;
    int outer_idx = -1;

    for (size_t li = 0; li < patch.loops.size(); ++li) {
        const auto &loop = patch.loops[li];
        if (loop.size() < 3)
            return false;
        const uint32_t start = uint32_t(pts2.size());
        const uint32_t count = uint32_t(loop.size());
        const double area = signed_area(loop, verts, normal);
        if (std::abs(area) <= 1e-24)
            return false;
        if (area > 0.) {
            if (outer_idx >= 0)
                return false;
            outer_idx = int(li);
        }
        loop_edge_ids[li].reserve(count);
        for (uint32_t i = 0; i < count; ++i) {
            const Vec3 p = verts[loop[i].from] - origin;
            const Vec2d projected(p.dot(u), p.dot(v));
            if (!projected.allFinite())
                return false;
            if (!unique_xy.emplace(projected.x(), projected.y()).second)
                return false;
            raw2.push_back(projected);
            pts2.emplace_back(projected.x(), projected.y());
            ids.push_back(loop[i].from);
            loop_edge_ids[li].push_back(uint32_t(edges.size()));
            edges.emplace_back(start + i, start + (i + 1) % count);
        }
    }
    if (outer_idx < 0 || edges.empty())
        return false;

    auto segs_intersect = [&](size_t i, size_t j) {
        const auto &ei = edges[i], &ej = edges[j];
        if (ei.first == ej.first || ei.first == ej.second || ei.second == ej.first || ei.second == ej.second) {
            if (ei.second == ej.first && ei.first != ej.second &&
                CGAL::orientation(pts2[ei.first], pts2[ei.second], pts2[ej.second]) == CGAL::COLLINEAR)
                return (raw2[ei.second] - raw2[ei.first]).dot(raw2[ej.second] - raw2[ei.second]) <= 0.;
            if (ej.second == ei.first && ej.first != ei.second &&
                CGAL::orientation(pts2[ej.first], pts2[ej.second], pts2[ei.second]) == CGAL::COLLINEAR)
                return (raw2[ej.second] - raw2[ej.first]).dot(raw2[ei.second] - raw2[ej.second]) <= 0.;
            return false;
        }
        return CGAL::do_intersect(Seg2(pts2[ei.first], pts2[ei.second]), Seg2(pts2[ej.first], pts2[ej.second]));
    };

    if (edges.size() <= 96) {
        std::vector<Eigen::AlignedBox<double, 2>> boxes(edges.size());
        for (size_t i = 0; i < edges.size(); ++i) {
            const Vec2d &a = raw2[edges[i].first], &b = raw2[edges[i].second];
            boxes[i] = Eigen::AlignedBox<double, 2>(a.cwiseMin(b), a.cwiseMax(b));
        }
        for (size_t i = 0; i < edges.size(); ++i)
            for (size_t j = i + 1; j < edges.size(); ++j)
                if (boxes[i].intersects(boxes[j]) && segs_intersect(i, j))
                    return false;
    } else {
        using Tree2D = AABBTreeIndirect::Tree<2, double>;
        struct SegItem {
            size_t id;
            Eigen::AlignedBox<double, 2> bounds;
            size_t idx() const { return id; }
            Vec2d centroid() const { return bounds.center(); }
            const Eigen::AlignedBox<double, 2> &bbox() const { return bounds; }
        };
        std::vector<SegItem> items(edges.size());
        for (size_t i = 0; i < edges.size(); ++i) {
            const Vec2d &a = raw2[edges[i].first], &b = raw2[edges[i].second];
            items[i] = {i, Eigen::AlignedBox<double, 2>(a.cwiseMin(b), a.cwiseMax(b))};
        }
        Tree2D tree;
        tree.build(std::move(items));
        bool clean = true;
        for (size_t i = 0; i < edges.size() && clean; ++i) {
            const Vec2d &a = raw2[edges[i].first], &b = raw2[edges[i].second];
            const Eigen::AlignedBox<double, 2> box(a.cwiseMin(b), a.cwiseMax(b));
            AABBTreeIndirect::traverse(tree, AABBTreeIndirect::intersecting(box),
                [&](const Tree2D::Node &node) {
                    if (node.idx > i && segs_intersect(i, node.idx)) {
                        clean = false;
                        return false;
                    }
                    return true;
                });
        }
        if (!clean)
            return false;
    }

    if (patch.loops.size() > 1) {
        auto point_in_loop = [&](uint32_t q_idx, const std::vector<uint32_t> &leids) {
            const Point2 &q = pts2[q_idx];
            bool inside = false;
            for (uint32_t eid : leids) {
                const Point2 &a = pts2[edges[eid].first];
                const Point2 &b = pts2[edges[eid].second];
                if ((a.y() > q.y()) != (b.y() > q.y())) {
                    const auto ori = (b.y() > a.y()) ? CGAL::orientation(a, b, q) : CGAL::orientation(b, a, q);
                    if (ori == CGAL::POSITIVE)
                        inside = !inside;
                }
            }
            return inside;
        };
        for (size_t li = 0; li < patch.loops.size(); ++li) {
            const uint32_t sample = edges[loop_edge_ids[li].front()].first;
            for (size_t lj = 0; lj < patch.loops.size(); ++lj) {
                if (li == lj)
                    continue;
                const bool inside = point_in_loop(sample, loop_edge_ids[lj]);
                const bool expected = (int(li) != outer_idx && int(lj) == outer_idx);
                if (inside != expected)
                    return false;
            }
        }
    }

    CDT cdt;
    {
        std::vector<CDT::Vertex_handle> vh(pts2.size());
        using PointWithOrd = std::pair<Point2, uint32_t>;
        using SearchTrait = CGAL::Spatial_sort_traits_adapter_2<K, CGAL::First_of_pair_property_map<PointWithOrd>>;
        std::vector<PointWithOrd> sorted_pts;
        sorted_pts.reserve(pts2.size());
        for (uint32_t i = 0; i < uint32_t(pts2.size()); ++i)
            sorted_pts.emplace_back(pts2[i], i);
        SearchTrait st;
        CGAL::spatial_sort(sorted_pts.begin(), sorted_pts.end(), st);
        CDT::Face_handle hint;
        for (const auto &item : sorted_pts) {
            auto h = cdt.insert(item.first, hint);
            h->info() = item.second;
            vh[item.second] = h;
            hint = h->face();
        }
        for (const auto &e : edges) {
            if (vh[e.first] == vh[e.second])
                return false;
            cdt.insert_constraint(vh[e.first], vh[e.second]);
        }
    }
    if (cdt.number_of_vertices() != pts2.size())
        return false;

    std::sort(edges.begin(), edges.end());
    std::map<CDT::Face_handle, int8_t> domain;
    std::vector<CDT::Face_handle> queue;
    auto mark = [&](CDT::Face_handle fh, int8_t val) -> bool {
        auto [it, inserted] = domain.emplace(fh, val);
        if (!inserted)
            return it->second == val;
        queue.push_back(fh);
        return true;
    };
    if (!mark(cdt.infinite_face(), 0))
        return false;

    for (auto fit = cdt.finite_faces_begin(); fit != cdt.finite_faces_end(); ++fit) {
        CDT::Face_handle fh = fit;
        for (int i = 0; i < 3; ++i) {
            if (!fh->is_constrained(i))
                continue;
            const uint32_t a_id = fh->vertex((i + 1) % 3)->info();
            const uint32_t b_id = fh->vertex((i + 2) % 3)->info();
            const auto fwd = std::make_pair(a_id, b_id);
            const auto rev = std::make_pair(b_id, a_id);
            if (std::binary_search(edges.begin(), edges.end(), fwd)) {
                if (!mark(fh, 1))
                    return false;
            } else if (std::binary_search(edges.begin(), edges.end(), rev)) {
                if (!mark(fh, 0))
                    return false;
            }
        }
    }

    for (size_t qi = 0; qi < queue.size(); ++qi) {
        const CDT::Face_handle fh = queue[qi];
        const int8_t state = domain.at(fh);
        for (int i = 0; i < 3; ++i) {
            if (fh->is_constrained(i))
                continue;
            const CDT::Face_handle nh = fh->neighbor(i);
            if (!mark(nh, state))
                return false;
        }
    }

    const size_t before = output.size();
    for (auto fit = cdt.finite_faces_begin(); fit != cdt.finite_faces_end(); ++fit) {
        const auto it = domain.find(fit);
        if (it != domain.end() && it->second == 1)
            output.emplace_back(ids[fit->vertex(0)->info()], ids[fit->vertex(1)->info()], ids[fit->vertex(2)->info()]);
    }
    return output.size() > before;
}

Vec3 point_on_patch(const MeshEdgeFinish::Analysis &a, const Patch &patch)
{
    return a.mesh.vertices[a.mesh.indices[patch.faces.front()][0]];
}

Vec3 to_local_point(const MeshEdgeFinish::Analysis &a, const Vec3 &work_pt)
{
    return a.local_origin + a.from_work * work_pt;
}

Vec3 to_local_dir(const MeshEdgeFinish::Analysis &a, const Vec3 &work_dir)
{
    const Vec3 d = a.from_work * work_dir;
    const double n = d.norm();
    return n > 0. ? Vec3(d / n) : work_dir;
}

Vec3 to_local_normal(const Eigen::Matrix3d &to_work, const Vec3 &work_normal)
{
    const Vec3 n = to_work.transpose() * work_normal;
    const double len = n.norm();
    return len > 0. ? Vec3(n / len) : work_normal;
}

// A convex exterior bevel can outgrow its old end junctions. Trim the
// original solid by the requested plane when the old loops no longer fit.
bool trim_exterior_bevel(const Analysis &data, const Request &request, std::vector<Vec3> &verts,
    Faces &faces, std::vector<uint32_t> &source_facets, const Cancelled &cancelled)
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
    source_facets.clear();
    faces.reserve(a.mesh.indices.size());
    source_facets.reserve(a.mesh.indices.size());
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
        for (int v = 1; v + 1 < count; ++v) {
            faces.emplace_back(kept[0], kept[v], kept[v + 1]);
            source_facets.push_back(uint32_t(i));
        }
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
    if (cap.loops.size() != 1 || !triangulate_patch(cap, verts, normal, faces))
        return false;
    const uint32_t rep_facet = uint32_t(patch.faces.front());
    source_facets.resize(faces.size(), rep_facet);
    return true;
}

Error change_plane(const Analysis &data, const Request &r, std::vector<Vec3> &verts, std::set<int> &rebuild,
    std::vector<EditedPlaneMap> &edited_planes)
{
    const auto &a = *data.geometry;
    const Eigen::Matrix3d to_work = a.from_work.inverse();
    const int selected = r.patches.front();
    const auto &patch = data.patches[selected];
    if (patch.loops.empty())
        return Error::Selection;
    const Vec3 normal = a.patch_normals[selected];
    Vec3 next = normal;
    const Vec3 old_point = point_on_patch(a, patch);
    Vec3 point = old_point;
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
    if (r.follow_chamfers && r.operation != Operation::Rotate) {
        const double distance = normal.dot(point - old_point);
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

    const Vec3 new_point_work = r.operation == Operation::Rotate
        ? Vec3(point + Eigen::AngleAxisd(r.value * PI / 180., (a.mesh.vertices[(*r.edge)[1]] - a.mesh.vertices[(*r.edge)[0]]).normalized()) * (old_point - point))
        : Vec3(old_point + normal * normal.dot(point - old_point));
    edited_planes.push_back({selected, to_local_point(a, old_point), to_local_normal(to_work, normal),
        to_local_point(a, new_point_work), to_local_normal(to_work, next)});
    for (const auto &[bevel, advance] : carried) {
        const Vec3 b_old = point_on_patch(a, data.patches[bevel]);
        const Vec3 b_norm = a.patch_normals[bevel];
        edited_planes.push_back({bevel, to_local_point(a, b_old), to_local_normal(to_work, b_norm),
            to_local_point(a, b_old + advance), to_local_normal(to_work, b_norm)});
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

Error move_feature(const Analysis &data, const Request &r, std::vector<Vec3> &verts, std::set<int> &rebuild,
    std::vector<EditedPlaneMap> &edited_planes)
{
    const auto &a = *data.geometry;
    const Eigen::Matrix3d to_work = a.from_work.inverse();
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
    for (int patch : patches) {
        const Vec3 old_orig = point_on_patch(a, data.patches[patch]);
        const Vec3 old_norm = a.patch_normals[patch];
        const Vec3 new_orig = frame->center + rotation * (old_orig - frame->center) + shift;
        const Vec3 new_norm = rotation * old_norm;
        edited_planes.push_back({patch, to_local_point(a, old_orig), to_local_normal(to_work, old_norm),
            to_local_point(a, new_orig), to_local_normal(to_work, new_norm)});
    }
    rebuild.insert(frame->base);
    return Error::None;
}

std::optional<Vec3> hole_displacement_for(const Analysis &data, const Request &r, const Hole &hole)
{
    if (!std::isfinite(r.value))
        return std::nullopt;
    const auto &a = *data.geometry;
    const auto &axis = hole.axis;
    if (r.edge) {
        const auto [from, to] = *r.edge;
        const Vec3 join = a.mesh.vertices[to] - a.mesh.vertices[from];
        const Vec3 along = join - join.dot(axis) * axis;
        if (r.value < 0. || along.norm() <= a.tolerance || std::abs(join.normalized().dot(axis)) > 1e-5)
            return std::nullopt;
        const Vec3 perpendicular = axis.cross(along.normalized());
        const double before = perpendicular.dot(hole.center - a.mesh.vertices[from]);
        const double target = (before < 0. ? -1. : 1.) * (r.opposite ? -r.value : r.value);
        return Vec3((target - before) * perpendicular);
    }
    const Vec3 direction = r.direction - r.direction.dot(axis) * axis;
    if (direction.norm() <= a.tolerance)
        return std::nullopt;
    return Vec3(r.value * direction.normalized());
}

Error change_hole(const Analysis &data, const Request &r, std::vector<Vec3> &verts, std::set<int> &rebuild,
    std::vector<EditedHoleMap> &edited_holes)
{
    const auto &a = *data.geometry;
    std::vector<std::shared_ptr<const Hole>> targets;
    if (r.use_batch_targets) {
        if (r.target_holes.empty())
            return Error::Selection;
        for (const auto &h : r.target_holes)
            if (!h)
                return Error::Selection;
        targets = r.target_holes;
    } else {
        if (!r.hole)
            return Error::Selection;
        targets.push_back(r.hole);
    }

    std::vector<int> moved_owner(verts.size(), -1);
    edited_holes.reserve(targets.size());

    for (size_t hi = 0; hi < targets.size(); ++hi) {
        const Hole &hole = *targets[hi];
        const size_t num_stages = hole.diameters.size();
        if (num_stages == 0 || hole.vertex_weights.empty())
            return Error::Selection;

        const Vec3 &axis = hole.axis;
        Vec3 shift = Vec3::Zero();
        std::vector<double> new_diameters = hole.diameters;
        std::vector<double> stage_delta_r(num_stages, 0.);

        if (r.operation == Operation::Diameter) {
            if (r.diameter_mode == DiameterEditMode::DeltaOffset) {
                if (!r.diameter_deltas.empty() && r.diameter_deltas.size() != num_stages)
                    return Error::Selection;
                for (size_t i = 0; i < num_stages; ++i) {
                    const double d_delta = !r.diameter_deltas.empty() ? r.diameter_deltas[i] : r.value;
                    if (!std::isfinite(d_delta))
                        return Error::InvalidSize;
                    new_diameters[i] = hole.diameters[i] + d_delta;
                    if (!std::isfinite(new_diameters[i]) || new_diameters[i] <= 2. * a.tolerance)
                        return Error::InvalidSize;
                    stage_delta_r[i] = 0.5 * d_delta;
                }
            } else {
                if (r.diameter_targets.empty() && r.diameter_index >= num_stages)
                    return Error::Selection;
                if (!r.diameter_targets.empty() && r.diameter_targets.size() != num_stages)
                    return Error::Selection;
                for (size_t i = 0; i < num_stages; ++i) {
                    const double target = !r.diameter_targets.empty() ? r.diameter_targets[i] :
                        (i == r.diameter_index ? r.value : hole.diameters[i]);
                    if (!std::isfinite(target) || target <= 2. * a.tolerance)
                        return Error::InvalidSize;
                    new_diameters[i] = target;
                    stage_delta_r[i] = 0.5 * (target - hole.diameters[i]);
                }
            }
        } else {
            const auto displacement = hole_displacement_for(data, r, hole);
            if (!displacement)
                return Error::Reference;
            shift = *displacement;
        }

        std::set<int> planar(hole.openings.begin(), hole.openings.end());
        planar.insert(hole.planar_patches.begin(), hole.planar_patches.end());

        for (const VertexRadialWeight &w : hole.vertex_weights) {
            if (w.vertex < 0 || size_t(w.vertex) >= verts.size() ||
                w.stage_a >= num_stages || w.stage_b >= num_stages)
                return Error::Selection;

            if (moved_owner[w.vertex] != -1)
                return Error::Boundary; // Two holes share a vertex (or duplicate target hole).
            moved_owner[w.vertex] = int(hi);

            if (w.r_ref <= a.tolerance) {
                verts[w.vertex] = a.mesh.vertices[w.vertex] + shift;
                continue;
            }
            const double delta_r = (1. - w.t) * stage_delta_r[w.stage_a] + w.t * stage_delta_r[w.stage_b];
            if (r.operation == Operation::Diameter && std::abs(delta_r) <= a.tolerance)
                continue;

            const Vec3 out = radial(a.mesh.vertices[w.vertex], hole.center, axis);
            const double out_norm = out.norm();
            const double r_ref = w.r_ref > a.tolerance ? w.r_ref : out_norm;
            if (r_ref + delta_r <= a.tolerance || out_norm * ((r_ref + delta_r) / r_ref) <= a.tolerance)
                return Error::InvalidSize;

            verts[w.vertex] = a.mesh.vertices[w.vertex] + shift + (delta_r / r_ref) * out;
            for (int f : a.incident[w.vertex])
                if (planar.count(a.face_patch[f]))
                    rebuild.insert(a.face_patch[f]);
        }

        const Vec3 local_axis = to_local_dir(a, hole.profile.segments.empty() ? hole.axis : hole.profile.oriented_axis);
        edited_holes.push_back({
            to_local_point(a, hole.center),
            local_axis,
            to_local_point(a, hole.center + shift),
            local_axis,
            hole.diameters,
            std::move(new_diameters)
        });
    }
    return Error::None;
}

// If moving sub-tolerance CGAL micro-edges rounds two edge-connected vertices to the exact
// same float32 position, weld those zero-length edges when the 2-manifold link condition holds.
bool weld_coincident_float_edges(indexed_triangle_set &mesh, std::vector<uint32_t> &source_facets)
{
    bool has_zero_edge = false;
    for (const auto &t : mesh.indices) {
        if (mesh.vertices[t[0]] == mesh.vertices[t[1]] ||
            mesh.vertices[t[1]] == mesh.vertices[t[2]] ||
            mesh.vertices[t[2]] == mesh.vertices[t[0]]) {
            has_zero_edge = true;
            break;
        }
    }
    if (!has_zero_edge)
        return false;

    std::vector<std::vector<int>> vfaces(mesh.vertices.size());
    for (int f = 0; f < int(mesh.indices.size()); ++f)
        for (int k = 0; k < 3; ++k)
            vfaces[mesh.indices[f][k]].push_back(f);

    std::vector<char> face_dead(mesh.indices.size(), false);
    bool collapsed_any = false;
    bool progress = true;
    while (progress) {
        progress = false;
        for (int f = 0; f < int(mesh.indices.size()); ++f) {
            if (face_dead[f])
                continue;
            const auto &t = mesh.indices[f];
            int u = -1, v = -1;
            for (int k = 0; k < 3; ++k) {
                const int a = t[k], b = t[(k + 1) % 3];
                if (a != b && mesh.vertices[a] == mesh.vertices[b]) {
                    u = std::min(a, b);
                    v = std::max(a, b);
                    break;
                }
            }
            if (u < 0)
                continue;

            std::set<int> n_u, n_v;
            std::vector<int> shared_faces;
            for (int uf : vfaces[u]) {
                if (face_dead[uf])
                    continue;
                const auto &ut = mesh.indices[uf];
                bool has_v = false;
                for (int id : ut) {
                    if (id == v)
                        has_v = true;
                    else if (id != u)
                        n_u.insert(id);
                }
                if (has_v)
                    shared_faces.push_back(uf);
            }
            for (int vf : vfaces[v]) {
                if (face_dead[vf])
                    continue;
                for (int id : mesh.indices[vf])
                    if (id != u && id != v)
                        n_v.insert(id);
            }
            if (shared_faces.size() != 2)
                continue;
            size_t common = 0;
            for (int nb : n_u)
                if (n_v.count(nb))
                    ++common;
            if (common != 2)
                continue;

            for (int sf : shared_faces)
                face_dead[sf] = true;
            for (int vf : vfaces[v]) {
                if (face_dead[vf])
                    continue;
                auto &vt = mesh.indices[vf];
                for (int k = 0; k < 3; ++k)
                    if (vt[k] == v)
                        vt[k] = u;
                vfaces[u].push_back(vf);
            }
            vfaces[v].clear();
            collapsed_any = true;
            progress = true;
        }
    }

    if (!collapsed_any)
        return false;

    Faces new_indices;
    std::vector<uint32_t> new_sources;
    new_indices.reserve(mesh.indices.size());
    new_sources.reserve(source_facets.size());
    std::vector<int> remap(mesh.vertices.size(), -1);
    std::vector<stl_vertex> new_verts;
    new_verts.reserve(mesh.vertices.size());

    for (size_t f = 0; f < mesh.indices.size(); ++f) {
        if (face_dead[f])
            continue;
        auto tri = mesh.indices[f];
        if (tri[0] == tri[1] || tri[1] == tri[2] || tri[2] == tri[0])
            continue;
        for (int &id : tri) {
            if (remap[id] == -1) {
                remap[id] = int(new_verts.size());
                new_verts.push_back(mesh.vertices[id]);
            }
            id = remap[id];
        }
        new_indices.push_back(tri);
        if (f < source_facets.size())
            new_sources.push_back(source_facets[f]);
    }
    mesh.vertices = std::move(new_verts);
    mesh.indices = std::move(new_indices);
    source_facets = std::move(new_sources);
    return true;
}

bool workspace_triangles_non_degenerate(const indexed_triangle_set &mesh, const Eigen::Matrix3d &to_work,
    const std::vector<size_t> *subset)
{
    if (mesh.vertices.empty() || mesh.indices.empty())
        return false;
    const Vec3 origin = mesh.vertices.front().cast<double>();
    auto valid_tri = [&](const stl_triangle_vertex_indices &t) {
        const Vec3 w0 = to_work * (mesh.vertices[t[0]].cast<double>() - origin);
        const Vec3 w1 = to_work * (mesh.vertices[t[1]].cast<double>() - origin);
        const Vec3 w2 = to_work * (mesh.vertices[t[2]].cast<double>() - origin);
        const Vec3 cr = (w1 - w0).cross(w2 - w0);
        return cr.allFinite() && cr.squaredNorm() > 0.;
    };
    if (subset) {
        for (size_t f : *subset)
            if (!valid_tri(mesh.indices[f]))
                return false;
    } else {
        for (const auto &t : mesh.indices)
            if (!valid_tri(t))
                return false;
    }
    return true;
}

bool segments_match_directional(const std::vector<HoleSegmentSpec> &a, const std::vector<HoleSegmentSpec> &b,
    double cand_tol, double depth_tol, double angle_tol, bool reversed)
{
    if (a.size() != b.size())
        return false;
    const size_t n = a.size();
    for (size_t i = 0; i < n; ++i) {
        const HoleSegmentSpec &sa = a[i];
        const HoleSegmentSpec &sb = reversed ? b[n - 1 - i] : b[i];
        if (sa.kind != sb.kind)
            return false;
        const double sb_start = reversed ? sb.d_end : sb.d_start;
        const double sb_end   = reversed ? sb.d_start : sb.d_end;
        if (std::abs(sa.d_start - sb_start) > cand_tol ||
            std::abs(sa.d_end - sb_end) > cand_tol ||
            std::abs(sa.axial_len - sb.axial_len) > depth_tol ||
            std::abs(sa.semi_angle - sb.semi_angle) > angle_tol)
            return false;
    }
    return true;
}

bool same_hole_identity(const MeshEdgeFinish::Analysis &a, const Hole &x, const Hole &y)
{
    if (&x == &y)
        return true;
    if (!x.faces.empty() && !y.faces.empty()) {
        const int target = x.faces.front();
        if (std::find(y.faces.begin(), y.faces.end(), target) != y.faces.end())
            return true;
    }
    if (std::abs(x.axis.dot(y.axis)) < parallel)
        return false;
    return radial(x.center, y.center, y.axis).norm() <= 4. * a.tolerance &&
        std::abs((x.center - y.center).dot(y.axis)) <= std::max(1., x.profile.total_depth + y.profile.total_depth);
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

// Clip the five supporting planar boundaries instead of cutting through every
// triangle of a dense fan. Fall back to the general boolean for non-local cuts.
std::optional<MeshEdgeFinish::Result> chamfer_planar_loop(const MeshEdgeFinish::Analysis &a,
    const std::vector<size_t> &ids, double size, const Cancelled &cancelled)
{
    std::map<int, std::vector<BoundaryEdge>> borders;
    std::set<int> seam;
    for (size_t id : ids) {
        const auto &edge = a.edges[id];
        if (edge.kind != MeshEdgeFinish::Kind::Straight)
            return {};
        for (int p : edge.patches)
            borders[p];
        for (const auto &s : edge.segments) {
            seam.insert(s.from);
            seam.insert(s.to);
        }
    }
    if (ids.size() < 3 || borders.size() != ids.size() + 1)
        return {};
    MeshEdgeFinish::Result out;
    auto &mesh = out.mesh;
    for (size_t f = 0; f < a.mesh.indices.size(); ++f) {
        const int p = a.face_patch[f];
        const auto &t = a.mesh.indices[f];
        auto it = borders.find(p);
        if (it == borders.end()) {
            mesh.indices.push_back(t);
            out.source_facets.push_back(uint32_t(f));
            continue;
        }
        for (int k = 0; k < 3; ++k) {
            const int neighbor = a.face_neighbors[f][k];
            if (a.face_patch[neighbor] != p)
                it->second.push_back({t[k], t[(k+1)%3], neighbor});
        }
    }
    out.cut_faces.resize(mesh.indices.size(), false);
    struct Side { Patch patch; Vec3 normal; uint32_t source; };
    std::vector<Side> sides;
    auto points = a.mesh.vertices;
    std::vector<int> next(points.size(), -1);
    for (const auto &[p, boundary] : borders) {
        Patch patch;
        patch.loops = ordered_loops(boundary, next);
        if (patch.loops.empty())
            return {};
        sides.push_back({std::move(patch), a.patch_normals[p], uint32_t(std::find(a.face_patch.begin(), a.face_patch.end(), p) - a.face_patch.begin())});
    }
    for (size_t id : ids) {
        if (cancelled())
            return {};
        const auto &edge = a.edges[id];
        const Vec3 n = (a.patch_normals[edge.patches[0]] + a.patch_normals[edge.patches[1]]).normalized();
        const double offset = n.dot(a.mesh.vertices[edge.corners.front()] + size * edge.side_a);
        std::vector<double> dist;
        for (size_t i = 0; i < points.size(); ++i) {
            const double d = n.dot(points[i]) - offset;
            if (i < a.mesh.vertices.size() && d > -a.tolerance && !seam.count(int(i)))
                return {};
            dist.push_back(std::abs(d) < a.tolerance ? 0. : d);
        }
        std::map<std::pair<int,int>, int> crossings;
        std::vector<BoundaryEdge> cap;
        for (Side &side : sides)
            for (auto &loop : side.patch.loops) {
                std::vector<int> kept;
                int enter = -1, leave = -1;
                for (const auto &s : loop) {
                    const int u = s.from, v = s.to;
                    if (dist[u] <= 0.)
                        kept.push_back(u);
                    if ((dist[u] > 0.) == (dist[v] > 0.))
                        continue;
                    int &cut = dist[u] > 0. ? enter : leave;
                    if (cut != -1)
                        return {};
                    if (dist[u] == 0. || dist[v] == 0.)
                        cut = dist[u] == 0. ? u : v;
                    else {
                        const auto [it, added] = crossings.emplace(std::minmax(u,v), int(points.size()));
                        if (added) {
                            const Vec3 point = points[u] + (points[v] - points[u]) * (dist[u] / (dist[u] - dist[v]));
                            points.push_back(point);
                        }
                        kept.push_back(cut = it->second);
                    }
                }
                if (kept.size() < 3)
                    return {};
                if (enter != -1 && enter != leave)
                    cap.push_back({enter, leave, -1});
                loop.clear();
                for (size_t i = 0; i < kept.size(); ++i)
                    loop.push_back({kept[i], kept[(i+1)%kept.size()], -1});
            }
        next.resize(points.size(), -1);
        Patch patch;
        patch.loops = ordered_loops(cap, next);
        if (patch.loops.size() != 1)
            return {};
        sides.push_back({std::move(patch), n, UINT32_MAX});
    }
    for (const Side &side : sides) {
        if (cancelled() || !triangulate_patch(side.patch, points, side.normal, mesh.indices))
            return {};
        out.cut_faces.resize(mesh.indices.size(), side.source == UINT32_MAX);
        out.source_facets.resize(mesh.indices.size(), side.source);
    }
    std::vector<int> remap(points.size(), -1);
    for (auto &t : mesh.indices)
        for (int &i : t) {
            if (remap[i] < 0) {
                remap[i] = int(mesh.vertices.size());
                mesh.vertices.push_back(size_t(i) < a.original_vertices.size() ? a.original_vertices[i] :
                    stl_vertex((a.local_origin + a.from_work * points[i]).cast<float>()));
            }
            i = remap[i];
        }
    if (!MeshEdgeFinish::valid_edited_mesh(mesh, a.euler))
        return {};
    return out;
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

// Project the two supporting faces onto the chamfer normal. Outward motion
// stops at their intersection, inward motion before a support or hole is lost.
std::optional<std::pair<double, double>> chamfer_offset_limits(const Analysis &data, int patch, OffsetAxis axis)
{
    const auto direction = offset_direction(data, patch, axis);
    if (!direction || data.patches[patch].loops.size() != 1)
        return std::nullopt;
    const auto &a = *data.geometry;
    const Vec3 &n = a.patch_normals[patch];
    const Vec3 origin = point_on_patch(a, data.patches[patch]);
    const double margin = 4. * a.tolerance;
    std::set<int> neighbors;
    for (const auto &edge : data.patches[patch].loops.front()) {
        const int id = a.face_patch[edge.outside];
        const double dot = n.dot(a.patch_normals[id]);
        if (dot > .1 && dot < .995)
            neighbors.insert(id);
    }
    std::optional<std::pair<double, double>> result;
    for (int i : neighbors) {
        for (int j : neighbors) {
            if (i >= j)
                continue;
            const Vec3 &u = a.patch_normals[i], &v = a.patch_normals[j];
            const double c = u.dot(v);
            if (std::abs(c) >= .5 || std::abs(n.dot(u.cross(v))) > 1e-4)
                continue;
            const double x = (n.dot(u) - c * n.dot(v)) / (1. - c * c);
            const double y = n.dot(v) - c * x;
            if (x <= 0. || y <= 0.)
                continue;
            double high = x * u.dot(point_on_patch(a, data.patches[i]) - origin)
                        + y * v.dot(point_on_patch(a, data.patches[j]) - origin);
            double low = -std::numeric_limits<double>::infinity();
            for (int id : {i, j}) {
                for (const auto &loop : data.patches[id].loops) {
                    const bool hole = signed_area(loop, a.mesh.vertices, a.patch_normals[id]) < 0.;
                    double bound = hole ? -std::numeric_limits<double>::infinity() : 0.;
                    for (const auto &edge : loop) {
                        const double h = n.dot(a.mesh.vertices[edge.from] - origin);
                        bound = hole ? std::max(bound, h) : std::min(bound, h);
                    }
                    low = std::max(low, bound);
                }
            }
            if (low >= -margin || high <= margin)
                continue;
            const double scale = n.dot(*direction);
            low = (low + margin) / scale;
            high = (high - margin) / scale;
            if (scale < 0.)
                std::swap(low, high);
            // A cap surrounded by bevels can have multiple independent
            // support pairs. Do not constrain it as a single chamfer.
            if (result)
                return std::nullopt;
            result = std::make_pair(low, high);
        }
    }
    return result;
}

std::optional<Vec3> hole_displacement(const Analysis &data, const Request &r)
{
    const Hole *target = nullptr;
    if (r.use_batch_targets) {
        if (!r.target_holes.empty() && r.target_holes.front())
            target = r.target_holes.front().get();
    } else if (r.hole) {
        target = r.hole.get();
    }
    if (!target)
        return std::nullopt;
    return hole_displacement_for(data, r, *target);
}

std::shared_ptr<Analysis> analyze(const indexed_triangle_set &mesh, const Eigen::Matrix3d &linear, const Cancelled &cancelled,
    const StepTopology *step_topo)
{
    auto geometry = MeshEdgeFinish::analyze(mesh, linear, cancelled, false, step_topo);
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
            auto rim = circle(loop, geometry->mesh.vertices, geometry->tolerance);
            if (!rim && geometry->step_topology) {
                // Allow coarse STEP CAD hole loops (>= 5 segments) whose wall faces are coaxial internal cylinders/cones.
                const std::vector<int> corners = extract_loop_corners(loop, geometry->mesh.vertices, geometry->tolerance);
                if (corners.size() >= 5) {
                    const OCCTFaceTopology *ft0 = geometry->step_topology->face_for_triangle(size_t(loop.front().outside));
                    if (ft0 && ft0->is_internal &&
                        (ft0->kind == OCCTSurfaceKind::Cylinder || ft0->kind == OCCTSurfaceKind::Cone)) {
                        const Vec3 ax0(ft0->axis[0], ft0->axis[1], ft0->axis[2]);
                        if (ax0.norm() > 1e-12 && std::abs(ax0.normalized().dot(axis)) > 1. - 1e-4) {
                            const Vec3 ax_u = ax0.normalized();
                            const Vec3 orig0(ft0->origin[0], ft0->origin[1], ft0->origin[2]);
                            const Vec3 p0 = geometry->mesh.vertices[size_t(loop.front().from)];
                            const double t_pl = axis.dot(p0 - orig0) / axis.dot(ax_u);
                            const Vec3 proj_c = orig0 + t_pl * ax_u;
                            const double r_expected = ft0->kind == OCCTSurfaceKind::Cylinder
                                ? ft0->radius
                                : (ft0->radius + t_pl * std::tan(ft0->semi_angle));
                            bool all_ok = r_expected > 4. * geometry->tolerance;
                            for (const auto &be : loop) {
                                const OCCTFaceTopology *ft = geometry->step_topology->face_for_triangle(size_t(be.outside));
                                if (!ft || !ft->is_internal ||
                                    (ft->kind != OCCTSurfaceKind::Cylinder && ft->kind != OCCTSurfaceKind::Cone)) {
                                    all_ok = false;
                                    break;
                                }
                                const Vec3 axi(ft->axis[0], ft->axis[1], ft->axis[2]);
                                if (axi.norm() <= 1e-12 || std::abs(axi.normalized().dot(ax_u)) <= 1. - 1e-4) {
                                    all_ok = false;
                                    break;
                                }
                                const Vec3 pv = geometry->mesh.vertices[size_t(be.from)];
                                const double rv = (pv - proj_c - (pv - proj_c).dot(axis) * axis).norm();
                                if (std::abs(rv - r_expected) > std::max(4. * geometry->tolerance, 1e-3 * r_expected)) {
                                    all_ok = false;
                                    break;
                                }
                            }
                            if (all_ok)
                                rim = Ring{proj_c, r_expected, uint16_t(corners.size())};
                        }
                    }
                }
            }
            if (!rim)
                continue;
            const int wall_face = best_loop_outside_face(loop, geometry->mesh.vertices);
            if (wall(*geometry, wall_face, rim->center, axis))
                data->hole_rims.push_back({rim->center, rim->radius, int(i), wall_face, rim->gon_sides});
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
        if (!wall(a, face, rim.center, axis) && !is_conical_apex_face(a, face, rim.center, axis))
            continue;
        if (auto hole = trace_hole(data, {rim.center, rim.radius, rim.gon_sides}, axis, face, rim.wall_face, trace, cancelled))
            return hole;
    }
    return {};
}

std::vector<std::shared_ptr<Hole>> find_all_holes(const Analysis &data, const Cancelled &cancelled,
    SkippedHoleInfo *skipped)
{
    if (skipped)
        *skipped = {};
    const auto &a = *data.geometry;
    std::vector<std::shared_ptr<Hole>> holes;
    std::vector<char> claimed_face(a.mesh.indices.size(), false);
    std::vector<char> internal_planar(data.patches.size(), false);
    HoleTrace trace;

    for (const HoleRim &rim : data.hole_rims) {
        if (cancelled())
            return {};
        if (rim.wall_face >= 0 && rim.wall_face < int(claimed_face.size()) && claimed_face[rim.wall_face])
            continue;
        const auto &axis = a.patch_normals[rim.patch];
        auto hole = trace_hole(data, {rim.center, rim.radius, rim.gon_sides}, axis, rim.wall_face, rim.wall_face, trace, cancelled);
        if (!hole)
            continue;
        if (std::any_of(hole->faces.begin(), hole->faces.end(), [&](int f) { return claimed_face[f]; }))
            continue;
        for (int f : hole->faces)
            claimed_face[f] = true;
        for (int p : hole->planar_patches)
            if (p >= 0 && p < int(internal_planar.size()))
                internal_planar[p] = true;
        holes.push_back(std::move(hole));
    }

    if (skipped) {
        for (size_t p = 0; p < data.patches.size(); ++p) {
            if (cancelled())
                return {};
            if (internal_planar[p])
                continue;
            const auto &loops = data.patches[p].loops;
            if (loops.size() < 2)
                continue;
            const Vec3 &normal = a.patch_normals[p];
            for (const auto &loop : loops) {
                if (signed_area(loop, a.mesh.vertices, normal) >= 0.)
                    continue;
                if (std::all_of(loop.begin(), loop.end(), [&](const BoundaryEdge &e) { return claimed_face[e.outside]; }))
                    continue;
                const std::vector<int> corners = extract_loop_corners(loop, a.mesh.vertices, a.tolerance);
                if (corners.size() >= 5 && corners.size() < 8) {
                    if (const auto coarse_ring = fit_circle_on_corners(corners, a.mesh.vertices, a.tolerance, 5, .02)) {
                        const int wf = best_loop_outside_face(loop, a.mesh.vertices);
                        if (wall(a, wf, coarse_ring->center, normal)) {
                            ++skipped->coarse_polygon_openings;
                            continue;
                        }
                    }
                }
                ++skipped->non_closed_or_irregular;
            }
        }
    }
    return holes;
}

std::vector<std::shared_ptr<Hole>> match_same_spec_holes(const Analysis &data,
    const std::vector<std::shared_ptr<Hole>> &all_holes, const Hole &reference, HoleMatchScope scope)
{
    const auto &a = *data.geometry;
    std::vector<std::shared_ptr<Hole>> matched;
    if (scope == HoleMatchScope::Single) {
        for (const auto &h : all_holes)
            if (h && same_hole_identity(a, *h, reference)) {
                matched.push_back(h);
                break;
            }
        return matched;
    }

    const HoleProfile &ref = reference.profile;
    const double cand_tol = ref.has_exact_cad ? 1e-4 : std::min(0.05, std::max(0.015, 4. * a.tolerance));
    const double depth_tol = std::max(0.02, 4. * a.tolerance);
    const double angle_tol = 0.02;

    for (const auto &h : all_holes) {
        if (!h)
            continue;
        if (same_hole_identity(a, *h, reference)) {
            matched.push_back(h);
            continue;
        }
        const HoleProfile &cand = h->profile;
        if (cand.opening_count != ref.opening_count ||
            cand.segments.size() != ref.segments.size() ||
            std::abs(cand.total_depth - ref.total_depth) > depth_tol)
            continue;

        bool ok = false;
        if (scope == HoleMatchScope::ParallelSameSpec) {
            const double dot = cand.oriented_axis.dot(ref.oriented_axis);
            if (dot >= parallel)
                ok = segments_match_directional(cand.segments, ref.segments, cand_tol, depth_tol, angle_tol, false);
            else if (dot <= -parallel && ref.opening_count == 2)
                ok = segments_match_directional(cand.segments, ref.segments, cand_tol, depth_tol, angle_tol, true);
        } else {
            ok = segments_match_directional(cand.segments, ref.segments, cand_tol, depth_tol, angle_tol, false) ||
                 (ref.opening_count == 2 &&
                  segments_match_directional(cand.segments, ref.segments, cand_tol, depth_tol, angle_tol, true));
        }
        if (ok)
            matched.push_back(h);
    }
    return matched;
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
    std::vector<EditedHoleMap> edited_holes;
    std::vector<EditedPlaneMap> edited_planes;
    Error error;
    switch (request.operation) {
    case Operation::Diameter:
    case Operation::MoveHole:
        error = change_hole(data, request, verts, rebuild, edited_holes);
        break;
    case Operation::Translate:
        error = request.patches.empty() ? Error::Selection : move_feature(data, request, verts, rebuild, edited_planes);
        break;
    default:
        error = request.patches.size() == 1 ? change_plane(data, request, verts, rebuild, edited_planes) : Error::Selection;
        break;
    }
    if (error != Error::None)
        return {{}, error};

    Faces faces;
    std::vector<uint32_t> source_facets;
    bool trimmed_bevel = false;
    if (!rebuild.empty()) {
        // Use the final float coordinates for the CDT. Rounding after choosing
        // diagonals can flip a thin triangle next to a split chamfer chord.
        std::vector<Vec3> rounded;
        if (request.operation == Operation::Diameter || request.operation == Operation::MoveHole) {
            rounded = verts;
            const Eigen::Matrix3d to_work = a.from_work.inverse();
            for (size_t i = 0; i < verts.size(); ++i) {
                if (verts[i] == a.mesh.vertices[i])
                    continue;
                const Vec3f stored = (a.local_origin + a.from_work * verts[i]).cast<float>();
                rounded[i] = to_work * (stored.cast<double>() - a.local_origin);
            }
        }
        faces.reserve(a.mesh.indices.size());
        source_facets.reserve(a.mesh.indices.size());
        for (size_t i = 0; i < a.mesh.indices.size(); ++i) {
            if (!rebuild.count(a.face_patch[i])) {
                faces.push_back(a.mesh.indices[i]);
                source_facets.push_back(uint32_t(i));
            }
        }
        for (int patch : rebuild) {
            if (triangulate_patch(data.patches[patch], rounded.empty() ? verts : rounded, a.patch_normals[patch], faces)) {
                const uint32_t rep = uint32_t(data.patches[patch].faces.front());
                source_facets.resize(faces.size(), rep);
                continue;
            }
            if (request.operation != Operation::Offset)
                return {{}, Error::Boundary};
            if (!trim_exterior_bevel(data, request, verts, faces, source_facets, cancelled))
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
        source_facets.resize(mesh.indices.size());
        std::iota(source_facets.begin(), source_facets.end(), uint32_t(0));

        const bool welded = weld_coincident_float_edges(mesh, source_facets);
        if (!welded) {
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
            const bool valid = workspace_triangles_non_degenerate(mesh, to_work, &changed_faces) &&
                MeshEdgeFinish::valid_edited_mesh_incremental(
                    mesh, a, changed_faces, excluded_faces, nullptr, true, data.validation_cache.get());
            if (!valid)
                return {{}, request.operation == Operation::Offset ? Error::OffsetIntersection : Error::Boundary};
        } else {
            const bool valid = workspace_triangles_non_degenerate(mesh, to_work, nullptr) &&
                MeshEdgeFinish::valid_edited_mesh(mesh, a.euler, data.validation_cache.get());
            if (!valid)
                return {{}, request.operation == Operation::Offset ? Error::OffsetIntersection : Error::Boundary};
        }
        if (cancelled())
            return {{}, Error::Cancelled};
        return {std::move(mesh), Error::None, std::move(edited_holes), std::move(edited_planes), std::move(source_facets)};
    }

    if (rebuild.empty()) {
        source_facets.resize(a.mesh.indices.size());
        std::iota(source_facets.begin(), source_facets.end(), uint32_t(0));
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

    const bool welded = weld_coincident_float_edges(mesh, source_facets);
    bool valid = false;
    if (!welded && !trimmed_bevel && !rebuild.empty()) {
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
        valid = workspace_triangles_non_degenerate(mesh, to_work, &changed_output) &&
            MeshEdgeFinish::valid_edited_mesh_incremental(
                mesh, a, changed_output, excluded_source, &remap, false, data.validation_cache.get());
    } else {
        valid = workspace_triangles_non_degenerate(mesh, to_work, nullptr) &&
            MeshEdgeFinish::valid_edited_mesh(mesh, a.euler, data.validation_cache.get());
    }
    if (!valid)
        return {{}, request.operation == Operation::Offset ? Error::OffsetIntersection : Error::Boundary};
    if (cancelled())
        return {{}, Error::Cancelled};
    return {std::move(mesh), Error::None, std::move(edited_holes), std::move(edited_planes), std::move(source_facets)};
}

} // namespace Slic3r::MeshFaceEdit
