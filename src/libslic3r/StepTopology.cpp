///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "StepTopology.hpp"
#include "ViewTransparency.hpp"

#include <fast_float.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstring>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <unordered_map>

namespace Slic3r {

namespace {

constexpr size_t kMaxEncodedStepTopologyBytes = 16u * 1024u * 1024u;
constexpr double kCylinderCrossSectionRatioTol = 1e-5;
constexpr double kPi = 3.1415926535897932384626433832795;

struct QuantVec3 {
    int64_t x = 0;
    int64_t y = 0;
    int64_t z = 0;

    bool operator==(const QuantVec3 &o) const noexcept { return x == o.x && y == o.y && z == o.z; }
    bool operator<(const QuantVec3 &o) const noexcept
    {
        if (x != o.x) return x < o.x;
        if (y != o.y) return y < o.y;
        return z < o.z;
    }
};

struct QuantTriKey {
    std::array<QuantVec3, 3> v{};

    bool operator==(const QuantTriKey &o) const noexcept { return v == o.v; }
};

struct QuantTriKeyHash {
    size_t operator()(const QuantTriKey &k) const noexcept
    {
        uint64_t h = 14695981039346656037ull;
        auto mix64 = [&h](uint64_t val) {
            h ^= val;
            h *= 1099511628211ull;
        };
        for (const QuantVec3 &p : k.v) {
            mix64(static_cast<uint64_t>(p.x));
            mix64(static_cast<uint64_t>(p.y));
            mix64(static_cast<uint64_t>(p.z));
        }
        return static_cast<size_t>(h);
    }
};

QuantVec3 quantize_point(const stl_vertex &p, double inv_step) noexcept
{
    return {
        static_cast<int64_t>(std::llround(static_cast<double>(p.x()) * inv_step)),
        static_cast<int64_t>(std::llround(static_cast<double>(p.y()) * inv_step)),
        static_cast<int64_t>(std::llround(static_cast<double>(p.z()) * inv_step))
    };
}

QuantTriKey make_tri_key(const stl_vertex &a, const stl_vertex &b, const stl_vertex &c, double inv_step) noexcept
{
    QuantTriKey key{{quantize_point(a, inv_step), quantize_point(b, inv_step), quantize_point(c, inv_step)}};
    std::sort(key.v.begin(), key.v.end());
    return key;
}

bool valid_triangle_indices(const stl_triangle_vertex_indices &tri, size_t num_vertices) noexcept
{
    return tri[0] >= 0 && tri[1] >= 0 && tri[2] >= 0
        && static_cast<size_t>(tri[0]) < num_vertices
        && static_cast<size_t>(tri[1]) < num_vertices
        && static_cast<size_t>(tri[2]) < num_vertices;
}

Eigen::Vector3d triangle_area_normal(const stl_vertex &a, const stl_vertex &b, const stl_vertex &c) noexcept
{
    const Eigen::Vector3d pa = a.cast<double>();
    const Eigen::Vector3d pb = b.cast<double>();
    const Eigen::Vector3d pc = c.cast<double>();
    return (pb - pa).cross(pc - pa);
}

bool same_cyclic_triangle(
    const stl_vertex &a0, const stl_vertex &a1, const stl_vertex &a2,
    const stl_vertex &b0, const stl_vertex &b1, const stl_vertex &b2,
    float eps_sq) noexcept
{
    auto close = [eps_sq](const stl_vertex &u, const stl_vertex &v) noexcept {
        return (u - v).squaredNorm() <= eps_sq;
    };
    return (close(a0, b0) && close(a1, b1) && close(a2, b2))
        || (close(a0, b1) && close(a1, b2) && close(a2, b0))
        || (close(a0, b2) && close(a1, b0) && close(a2, b1));
}

double min_corner_hausdorff_sq(
    const stl_vertex &a0, const stl_vertex &a1, const stl_vertex &a2,
    const stl_vertex &b0, const stl_vertex &b1, const stl_vertex &b2) noexcept
{
    const Eigen::Vector3d pa[3]{a0.cast<double>(), a1.cast<double>(), a2.cast<double>()};
    const Eigen::Vector3d pb[3]{b0.cast<double>(), b1.cast<double>(), b2.cast<double>()};
    static constexpr int perms[6][3]{
        {0, 1, 2}, {1, 2, 0}, {2, 0, 1},
        {0, 2, 1}, {2, 1, 0}, {1, 0, 2}
    };
    double best = std::numeric_limits<double>::infinity();
    for (const auto &perm : perms) {
        const double d0 = (pa[0] - pb[perm[0]]).squaredNorm();
        const double d1 = (pa[1] - pb[perm[1]]).squaredNorm();
        const double d2 = (pa[2] - pb[perm[2]]).squaredNorm();
        best = (std::min)(best, (std::max)({d0, d1, d2}));
    }
    return best;
}

void build_orthonormal_perp_basis(const Eigen::Vector3d &axis_unit, Eigen::Vector3d &u1, Eigen::Vector3d &u2) noexcept
{
    const Eigen::Vector3d ref = (std::abs(axis_unit.x()) < 0.9)
                              ? Eigen::Vector3d::UnitX()
                              : Eigen::Vector3d::UnitY();
    u1 = axis_unit.cross(ref).normalized();
    u2 = axis_unit.cross(u1).normalized();
}

void reset_to_other(OCCTFaceTopology &face) noexcept
{
    face = OCCTFaceTopology{};
}

// Non-throwing whitespace-delimited token reader over std::string_view.
struct TokenReader {
    const char *cur = nullptr;
    const char *end = nullptr;

    explicit TokenReader(std::string_view sv) noexcept
        : cur(sv.data()), end(sv.data() + sv.size()) {}

    void skip_ws() noexcept
    {
        while (cur < end) {
            const unsigned char ch = static_cast<unsigned char>(*cur);
            if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n')
                ++cur;
            else
                break;
        }
    }

    bool eof() noexcept
    {
        skip_ws();
        return cur >= end;
    }

    bool next_token(std::string_view &out) noexcept
    {
        skip_ws();
        if (cur >= end)
            return false;
        const char *start = cur;
        while (cur < end) {
            const unsigned char ch = static_cast<unsigned char>(*cur);
            if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n')
                break;
            ++cur;
        }
        out = std::string_view(start, static_cast<size_t>(cur - start));
        return true;
    }

    template<typename IntT>
    bool next_int(IntT &out) noexcept
    {
        std::string_view tok;
        if (!next_token(tok))
            return false;
        const char *t_begin = tok.data();
        const char *t_end   = tok.data() + tok.size();
        auto [ptr, ec] = std::from_chars(t_begin, t_end, out);
        return ec == std::errc{} && ptr == t_end;
    }

    template<typename FloatT>
    bool next_float(FloatT &out) noexcept
    {
        std::string_view tok;
        if (!next_token(tok))
            return false;
        const char *t_begin = tok.data();
        const char *t_end   = tok.data() + tok.size();
        auto [ptr, ec] = fast_float::from_chars(t_begin, t_end, out);
        return ec == std::errc{} && ptr == t_end && std::isfinite(out);
    }
};

} // namespace

std::array<float, 6> StepTopology::compute_local_bbox(const indexed_triangle_set &its)
{
    if (its.indices.empty() || its.vertices.empty())
        return {0.f, 0.f, 0.f, 0.f, 0.f, 0.f};

    stl_vertex bmin(std::numeric_limits<float>::infinity(),
                    std::numeric_limits<float>::infinity(),
                    std::numeric_limits<float>::infinity());
    stl_vertex bmax(-std::numeric_limits<float>::infinity(),
                    -std::numeric_limits<float>::infinity(),
                    -std::numeric_limits<float>::infinity());
    bool any = false;
    const size_t nv = its.vertices.size();
    for (const stl_triangle_vertex_indices &tri : its.indices) {
        if (!valid_triangle_indices(tri, nv))
            continue;
        for (int k = 0; k < 3; ++k) {
            const stl_vertex &p = its.vertices[tri[k]];
            bmin = bmin.cwiseMin(p);
            bmax = bmax.cwiseMax(p);
            any  = true;
        }
    }
    if (!any)
        return {0.f, 0.f, 0.f, 0.f, 0.f, 0.f};
    return {bmin.x(), bmin.y(), bmin.z(), bmax.x(), bmax.y(), bmax.z()};
}

bool StepTopology::matches_mesh(const indexed_triangle_set &its) const
{
    if (facet_count != its.indices.size() || triangle_face_ids.size() != facet_count)
        return false;
    if (facet_count == 0)
        return true;
    if (ViewTransparency::topology_signature(its) != mesh_topology_sig)
        return false;

    const std::array<float, 6> cur_bbox = compute_local_bbox(its);
    for (float v : cur_bbox)
        if (!std::isfinite(v))
            return false;
    for (float v : local_bbox)
        if (!std::isfinite(v))
            return false;

    const float cur_dx = cur_bbox[3] - cur_bbox[0];
    const float cur_dy = cur_bbox[4] - cur_bbox[1];
    const float cur_dz = cur_bbox[5] - cur_bbox[2];
    const float ref_dx = local_bbox[3] - local_bbox[0];
    const float ref_dy = local_bbox[4] - local_bbox[1];
    const float ref_dz = local_bbox[5] - local_bbox[2];

    const float cur_diag = std::sqrt(cur_dx * cur_dx + cur_dy * cur_dy + cur_dz * cur_dz);
    const float ref_diag = std::sqrt(ref_dx * ref_dx + ref_dy * ref_dy + ref_dz * ref_dz);
    const float diag     = (std::max)(cur_diag, ref_diag);
    const float dim_tol  = 1e-2f + 1e-4f * diag;

    if (std::abs(cur_dx - ref_dx) > dim_tol
        || std::abs(cur_dy - ref_dy) > dim_tol
        || std::abs(cur_dz - ref_dz) > dim_tol)
        return false;

    for (size_t k = 0; k < 6; ++k) {
        const float corner_tol = dim_tol + 1e-5f * (std::max)(std::abs(cur_bbox[k]), std::abs(local_bbox[k]));
        if (std::abs(cur_bbox[k] - local_bbox[k]) > corner_tol)
            return false;
    }

    return true;
}

std::shared_ptr<StepTopology> StepTopology::from_occt_repair_safe(
    const std::vector<stl_facet> &raw_facets,
    const OCCTVolumeTopology     &raw_topo,
    const indexed_triangle_set   &repaired_its)
{
    if (repaired_its.indices.empty()
        || repaired_its.vertices.empty()
        || raw_facets.empty()
        || raw_topo.facet_face_ids.size() != raw_facets.size()
        || repaired_its.indices.size() > static_cast<size_t>(UINT32_MAX - 1))
        return nullptr;

    const size_t num_repaired = repaired_its.indices.size();
    const size_t num_vertices = repaired_its.vertices.size();
    const std::array<float, 6> bbox = compute_local_bbox(repaired_its);
    const double dx   = static_cast<double>(bbox[3]) - static_cast<double>(bbox[0]);
    const double dy   = static_cast<double>(bbox[4]) - static_cast<double>(bbox[1]);
    const double dz   = static_cast<double>(bbox[5]) - static_cast<double>(bbox[2]);
    const double diag = std::sqrt(dx * dx + dy * dy + dz * dz);

    auto out = std::make_shared<StepTopology>();
    out->facet_count       = static_cast<uint32_t>(num_repaired);
    out->mesh_topology_sig = ViewTransparency::topology_signature(repaired_its);
    out->local_bbox        = bbox;
    out->faces             = raw_topo.faces;
    out->triangle_face_ids.assign(num_repaired, kInvalidStepFaceId);

    const size_t num_faces = out->faces.size();
    auto sanitize_fid = [num_faces](uint32_t fid) noexcept -> uint32_t {
        return fid < num_faces ? fid : kInvalidStepFaceId;
    };

    // O(N) direct 1:1 fast path when facet count and cyclic vertex positions match untouched.
    if (num_repaired == raw_facets.size()) {
        const float direct_eps = static_cast<float>((std::max)(1e-5, 1e-6 * diag));
        const float direct_eps_sq = direct_eps * direct_eps;
        bool all_direct = true;
        for (size_t i = 0; i < num_repaired; ++i) {
            const stl_triangle_vertex_indices &tri = repaired_its.indices[i];
            if (!valid_triangle_indices(tri, num_vertices)) {
                all_direct = false;
                break;
            }
            const stl_facet &rf = raw_facets[i];
            if (!same_cyclic_triangle(
                    repaired_its.vertices[tri[0]], repaired_its.vertices[tri[1]], repaired_its.vertices[tri[2]],
                    rf.vertex[0], rf.vertex[1], rf.vertex[2],
                    direct_eps_sq)) {
                all_direct = false;
                break;
            }
        }
        if (all_direct) {
            for (size_t i = 0; i < num_repaired; ++i)
                out->triangle_face_ids[i] = sanitize_fid(raw_topo.facet_face_ids[i]);
            return out;
        }
    }

    // Tier 1: Fine quantized 3-vertex canonical key lookup (handles dropped degenerate facets, welded duplicates,
    // reordered facets, and reversed facet windings).
    const double q_fine   = (std::max)(1e-5, 1e-7 * diag);
    const double inv_fine = 1.0 / q_fine;

    const size_t num_raw = raw_facets.size();
    std::unordered_map<QuantTriKey, uint32_t, QuantTriKeyHash> head_by_key;
    head_by_key.reserve(num_raw);
    std::vector<uint32_t> next_raw(num_raw, UINT32_MAX);
    for (size_t r = 0; r < num_raw; ++r) {
        const stl_facet   &rf  = raw_facets[r];
        const QuantTriKey  key = make_tri_key(rf.vertex[0], rf.vertex[1], rf.vertex[2], inv_fine);
        auto [it, inserted] = head_by_key.emplace(key, static_cast<uint32_t>(r));
        if (!inserted) {
            next_raw[r] = it->second;
            it->second  = static_cast<uint32_t>(r);
        }
    }

    std::vector<uint8_t>  raw_used(num_raw, 0);
    std::vector<double>   face_orient_vote(num_faces, 0.0);
    std::vector<uint32_t> unmatched_repaired;

    auto record_match = [&](size_t rep_idx, uint32_t raw_idx, const Eigen::Vector3d &n_rep) {
        raw_used[raw_idx] = 1;
        const uint32_t fid = sanitize_fid(raw_topo.facet_face_ids[raw_idx]);
        out->triangle_face_ids[rep_idx] = fid;
        if (fid != kInvalidStepFaceId) {
            const stl_facet       &rf    = raw_facets[raw_idx];
            const Eigen::Vector3d  n_raw = triangle_area_normal(rf.vertex[0], rf.vertex[1], rf.vertex[2]);
            const double           dot   = n_rep.dot(n_raw);
            if (std::abs(dot) > 1e-24)
                face_orient_vote[fid] += (dot >= 0.0 ? 1.0 : -1.0) * std::sqrt(std::abs(dot));
        }
    };

    for (size_t i = 0; i < num_repaired; ++i) {
        const stl_triangle_vertex_indices &tri = repaired_its.indices[i];
        if (!valid_triangle_indices(tri, num_vertices))
            continue;
        const stl_vertex      &v0    = repaired_its.vertices[tri[0]];
        const stl_vertex      &v1    = repaired_its.vertices[tri[1]];
        const stl_vertex      &v2    = repaired_its.vertices[tri[2]];
        const Eigen::Vector3d  n_rep = triangle_area_normal(v0, v1, v2);
        const QuantTriKey      key   = make_tri_key(v0, v1, v2, inv_fine);

        auto it = head_by_key.find(key);
        if (it == head_by_key.end()) {
            unmatched_repaired.push_back(static_cast<uint32_t>(i));
            continue;
        }

        uint32_t best_raw      = UINT32_MAX;
        double   best_dist_sq  = std::numeric_limits<double>::infinity();
        bool     best_unused   = false;
        bool     best_same_dir = false;

        for (uint32_t cur = it->second; cur != UINT32_MAX; cur = next_raw[cur]) {
            const stl_facet       &rf       = raw_facets[cur];
            const bool             unused   = (raw_used[cur] == 0);
            const Eigen::Vector3d  n_raw    = triangle_area_normal(rf.vertex[0], rf.vertex[1], rf.vertex[2]);
            const bool             same_dir = (n_rep.dot(n_raw) >= 0.0);
            const double           dist_sq  = min_corner_hausdorff_sq(v0, v1, v2, rf.vertex[0], rf.vertex[1], rf.vertex[2]);

            const bool better = (best_raw == UINT32_MAX)
                || (unused && !best_unused)
                || (unused == best_unused && same_dir && !best_same_dir)
                || (unused == best_unused && same_dir == best_same_dir && dist_sq < best_dist_sq);
            if (better) {
                best_raw      = cur;
                best_unused   = unused;
                best_same_dir = same_dir;
                best_dist_sq  = dist_sq;
            }
        }

        if (best_raw != UINT32_MAX)
            record_match(i, best_raw, n_rep);
        else
            unmatched_repaired.push_back(static_cast<uint32_t>(i));
    }

    // Tier 2: Coarse neighborhood fallback for facets whose vertices were snapped by admesh stl_check_facets_nearby
    // (admesh nearby tolerance reaches up to ~2 * bounding_diameter / 10000).
    if (!unmatched_repaired.empty()) {
        const double snap_tol    = (std::max)(1e-3, 5e-4 * diag);
        const double snap_tol_sq = snap_tol * snap_tol;
        const double inv_cell    = 1.0 / (2.0 * snap_tol);

        struct QuantVec3Hash {
            size_t operator()(const QuantVec3 &p) const noexcept
            {
                uint64_t h = 14695981039346656037ull;
                h ^= static_cast<uint64_t>(p.x); h *= 1099511628211ull;
                h ^= static_cast<uint64_t>(p.y); h *= 1099511628211ull;
                h ^= static_cast<uint64_t>(p.z); h *= 1099511628211ull;
                return static_cast<size_t>(h);
            }
        };

        std::unordered_map<QuantVec3, uint32_t, QuantVec3Hash> centroid_head;
        std::vector<uint32_t> centroid_next(num_raw, UINT32_MAX);
        for (size_t r = 0; r < num_raw; ++r) {
            if (raw_used[r])
                continue;
            const stl_facet  &rf = raw_facets[r];
            const stl_vertex  c  = (rf.vertex[0] + rf.vertex[1] + rf.vertex[2]) / 3.0f;
            const QuantVec3   ck = quantize_point(c, inv_cell);
            auto [it, inserted] = centroid_head.emplace(ck, static_cast<uint32_t>(r));
            if (!inserted) {
                centroid_next[r] = it->second;
                it->second       = static_cast<uint32_t>(r);
            }
        }

        for (uint32_t rep_idx : unmatched_repaired) {
            const stl_triangle_vertex_indices &tri = repaired_its.indices[rep_idx];
            const stl_vertex &v0 = repaired_its.vertices[tri[0]];
            const stl_vertex &v1 = repaired_its.vertices[tri[1]];
            const stl_vertex &v2 = repaired_its.vertices[tri[2]];
            const stl_vertex  c  = (v0 + v1 + v2) / 3.0f;
            const QuantVec3   ck = quantize_point(c, inv_cell);

            uint32_t best_raw     = UINT32_MAX;
            double   best_dist_sq = snap_tol_sq;
            for (int64_t dx_c = -1; dx_c <= 1; ++dx_c) {
                for (int64_t dy_c = -1; dy_c <= 1; ++dy_c) {
                    for (int64_t dz_c = -1; dz_c <= 1; ++dz_c) {
                        auto it = centroid_head.find(QuantVec3{ck.x + dx_c, ck.y + dy_c, ck.z + dz_c});
                        if (it == centroid_head.end())
                            continue;
                        for (uint32_t cur = it->second; cur != UINT32_MAX; cur = centroid_next[cur]) {
                            if (raw_used[cur])
                                continue;
                            const stl_facet &rf = raw_facets[cur];
                            const double dist_sq = min_corner_hausdorff_sq(v0, v1, v2, rf.vertex[0], rf.vertex[1], rf.vertex[2]);
                            if (dist_sq <= best_dist_sq) {
                                best_dist_sq = dist_sq;
                                best_raw     = cur;
                            }
                        }
                    }
                }
            }

            if (best_raw != UINT32_MAX) {
                const Eigen::Vector3d n_rep = triangle_area_normal(v0, v1, v2);
                record_match(rep_idx, best_raw, n_rep);
            }
        }
    }

    // If admesh reversed facet winding on any face (e.g. negative-volume shell fix), keep face orientation aligned.
    for (size_t fid = 0; fid < num_faces; ++fid) {
        if (face_orient_vote[fid] < 0.0) {
            OCCTFaceTopology &face = out->faces[fid];
            if (face.kind == OCCTSurfaceKind::Plane) {
                face.axis[0] = -face.axis[0];
                face.axis[1] = -face.axis[1];
                face.axis[2] = -face.axis[2];
            } else if (face.kind == OCCTSurfaceKind::Cylinder || face.kind == OCCTSurfaceKind::Cone) {
                face.is_internal = !face.is_internal;
            }
        }
    }

    return out;
}

std::vector<OCCTFaceTopology> StepTopology::transformed_faces(
    const Eigen::Transform<double, 3, Eigen::Affine> &t,
    bool                                              fix_left_handed) const
{
    std::vector<OCCTFaceTopology> out_faces = faces;

    const Eigen::Matrix3d M   = t.matrix().block<3, 3>(0, 0);
    const Eigen::Vector3d tr  = t.matrix().block<3, 1>(0, 3);
    const double          det = M.determinant();

    if (!std::isfinite(det) || std::abs(det) <= 1e-18) {
        for (OCCTFaceTopology &face : out_faces)
            reset_to_other(face);
        return out_faces;
    }

    const Eigen::Matrix3d M_inv_T     = M.inverse().transpose();
    // When det < 0 and fix_left_handed is true, TriangleMesh::transform flips triangle winding so the solid keeps
    // positive outward volume: outward plane normals transform by +M^{-T} and internal bores remain internal.
    // When det < 0 and fix_left_handed is false, triangle winding is not flipped so mesh normals invert.
    const double          orient_sign = (det < 0.0 && !fix_left_handed) ? -1.0 : 1.0;

    for (OCCTFaceTopology &face : out_faces) {
        if (face.kind == OCCTSurfaceKind::Other)
            continue;

        const Eigen::Vector3d orig(face.origin[0], face.origin[1], face.origin[2]);
        const Eigen::Vector3d ax_in(face.axis[0], face.axis[1], face.axis[2]);
        const double          ax_in_norm = ax_in.norm();
        if (!std::isfinite(ax_in_norm) || ax_in_norm <= 1e-12) {
            reset_to_other(face);
            continue;
        }
        const Eigen::Vector3d ax_unit  = ax_in / ax_in_norm;
        const Eigen::Vector3d new_orig = M * orig + tr;

        if (face.kind == OCCTSurfaceKind::Plane) {
            const Eigen::Vector3d n_raw  = orient_sign * (M_inv_T * ax_unit);
            const double          n_norm = n_raw.norm();
            if (!std::isfinite(n_norm) || n_norm <= 1e-15) {
                reset_to_other(face);
                continue;
            }
            const Eigen::Vector3d n_unit = n_raw / n_norm;
            face.origin      = {new_orig.x(), new_orig.y(), new_orig.z()};
            face.axis        = {n_unit.x(), n_unit.y(), n_unit.z()};
            face.is_internal = false;
            face.radius      = 0.0;
            face.semi_angle  = 0.0;
            continue;
        }

        // Cylinder or Cone: map symmetry axis and check circular cross-section distortion perpendicular to new axis.
        const Eigen::Vector3d mapped_axis = M * ax_unit;
        const double          s_axial     = mapped_axis.norm();
        if (!std::isfinite(s_axial) || s_axial <= 1e-15) {
            reset_to_other(face);
            continue;
        }
        const Eigen::Vector3d new_axis = mapped_axis / s_axial;

        Eigen::Vector3d u1, u2;
        build_orthonormal_perp_basis(ax_unit, u1, u2);
        const Eigen::Vector3d mu1 = M * u1;
        const Eigen::Vector3d mu2 = M * u2;

        // Project mapped radial basis vectors onto the plane orthogonal to new_axis:
        // W = [w1, w2] maps the unit circle in (u1, u2) onto the perpendicular cross-section of the transformed surface.
        const Eigen::Vector3d w1 = mu1 - mu1.dot(new_axis) * new_axis;
        const Eigen::Vector3d w2 = mu2 - mu2.dot(new_axis) * new_axis;

        const double g11   = w1.squaredNorm();
        const double g22   = w2.squaredNorm();
        const double g12   = w1.dot(w2);
        const double half_tr = 0.5 * (g11 + g22);
        const double half_df = 0.5 * (g11 - g22);
        const double disc    = std::sqrt((std::max)(0.0, half_df * half_df + g12 * g12));
        const double sigma_max = std::sqrt((std::max)(0.0, half_tr + disc));
        const double sigma_min = std::sqrt((std::max)(0.0, half_tr - disc));

        if (!std::isfinite(sigma_max) || !std::isfinite(sigma_min) || sigma_min <= 1e-15) {
            reset_to_other(face);
            continue;
        }
        if ((sigma_max - sigma_min) > kCylinderCrossSectionRatioTol * sigma_min) {
            reset_to_other(face);
            continue;
        }

        const double s_perp = 0.5 * (sigma_max + sigma_min);

        if (face.kind == OCCTSurfaceKind::Cone) {
            // A right circular cone additionally requires the reference circle planes to remain orthogonal to new_axis
            // (otherwise shear or tilted anisotropic scaling produces an oblique cone with elliptical cross-sections).
            const double mu1_norm = mu1.norm();
            const double mu2_norm = mu2.norm();
            if (mu1_norm <= 1e-15 || mu2_norm <= 1e-15
                || std::abs(mu1.dot(new_axis)) > kCylinderCrossSectionRatioTol * mu1_norm
                || std::abs(mu2.dot(new_axis)) > kCylinderCrossSectionRatioTol * mu2_norm) {
                reset_to_other(face);
                continue;
            }

            const double tan_old = std::tan(face.semi_angle);
            const double new_ang = std::atan2(s_perp * tan_old, s_axial);
            if (!std::isfinite(new_ang) || std::abs(new_ang) <= 1e-12 || std::abs(new_ang) >= (0.5 * kPi - 1e-9)) {
                reset_to_other(face);
                continue;
            }

            Eigen::Vector3d final_axis = new_axis;
            double          final_ang  = new_ang;
            if (final_ang < 0.0) {
                final_axis = -final_axis;
                final_ang  = -final_ang;
            }

            face.origin     = {new_orig.x(), new_orig.y(), new_orig.z()};
            face.axis       = {final_axis.x(), final_axis.y(), final_axis.z()};
            face.radius     = s_perp * face.radius;
            face.semi_angle = final_ang;
            if (orient_sign < 0.0)
                face.is_internal = !face.is_internal;
        } else if (face.kind == OCCTSurfaceKind::Cylinder) {
            face.origin     = {new_orig.x(), new_orig.y(), new_orig.z()};
            face.axis       = {new_axis.x(), new_axis.y(), new_axis.z()};
            face.radius     = s_perp * face.radius;
            face.semi_angle = 0.0;
            if (orient_sign < 0.0)
                face.is_internal = !face.is_internal;
        } else {
            reset_to_other(face);
        }
    }

    return out_faces;
}

std::shared_ptr<StepTopology> StepTopology::clone_with_transformed_faces(
    const Eigen::Transform<double, 3, Eigen::Affine> &t,
    bool                                              fix_left_handed) const
{
    if (empty())
        return nullptr;
    auto out = std::make_shared<StepTopology>();
    out->mesh_topology_sig = mesh_topology_sig;
    out->facet_count       = facet_count;
    out->local_bbox        = local_bbox;
    out->faces             = transformed_faces(t, fix_left_handed);
    out->triangle_face_ids = triangle_face_ids;
    return out;
}

std::shared_ptr<StepTopology> StepTopology::transformed(
    const Eigen::Transform<double, 3, Eigen::Affine> &t,
    bool                                              fix_left_handed,
    const indexed_triangle_set                       &transformed_its) const
{
    if (transformed_its.indices.empty()
        || transformed_its.indices.size() != triangle_face_ids.size()
        || transformed_its.indices.size() > static_cast<size_t>(UINT32_MAX - 1))
        return nullptr;

    auto out = std::make_shared<StepTopology>();
    out->facet_count       = static_cast<uint32_t>(transformed_its.indices.size());
    out->mesh_topology_sig = ViewTransparency::topology_signature(transformed_its);
    out->local_bbox        = compute_local_bbox(transformed_its);
    out->faces             = transformed_faces(t, fix_left_handed);
    out->triangle_face_ids = triangle_face_ids;
    return out;
}

std::shared_ptr<StepTopology> StepTopology::remapped_after_edit(
    const indexed_triangle_set                               &new_its,
    const std::vector<uint32_t>                              &source_facets,
    const std::vector<std::pair<uint32_t, OCCTFaceTopology>> &updated_faces) const
{
    if (new_its.indices.empty()
        || source_facets.size() != new_its.indices.size()
        || new_its.indices.size() > static_cast<size_t>(UINT32_MAX - 1))
        return nullptr;

    auto out = std::make_shared<StepTopology>();
    out->facet_count       = static_cast<uint32_t>(new_its.indices.size());
    out->mesh_topology_sig = ViewTransparency::topology_signature(new_its);
    out->local_bbox        = compute_local_bbox(new_its);
    out->faces             = faces;

    for (const auto &[fid, updated_topo] : updated_faces) {
        if (fid < out->faces.size())
            out->faces[fid] = updated_topo;
    }

    const size_t num_new   = new_its.indices.size();
    const size_t num_old   = triangle_face_ids.size();
    const size_t num_faces = out->faces.size();
    out->triangle_face_ids.assign(num_new, kInvalidStepFaceId);

    for (size_t new_f = 0; new_f < num_new; ++new_f) {
        const uint32_t old_f = source_facets[new_f];
        if (old_f != UINT32_MAX && static_cast<size_t>(old_f) < num_old) {
            const uint32_t fid = triangle_face_ids[old_f];
            out->triangle_face_ids[new_f] = (fid < num_faces) ? fid : kInvalidStepFaceId;
        }
    }

    return out;
}

std::string StepTopology::encode_3mf() const
{
    if (facet_count == 0 || triangle_face_ids.size() != facet_count)
        return {};

    struct Run {
        uint32_t len = 0;
        int64_t  fid = -1;
    };
    std::vector<Run> runs;
    const size_t n = triangle_face_ids.size();
    for (size_t i = 0; i < n;) {
        const uint32_t raw_fid    = triangle_face_ids[i];
        const int64_t  signed_fid = (raw_fid == kInvalidStepFaceId || raw_fid >= faces.size())
                                  ? -1
                                  : static_cast<int64_t>(raw_fid);
        size_t end = i + 1;
        while (end < n) {
            const uint32_t next_raw    = triangle_face_ids[end];
            const int64_t  next_signed = (next_raw == kInvalidStepFaceId || next_raw >= faces.size())
                                       ? -1
                                       : static_cast<int64_t>(next_raw);
            if (next_signed != signed_fid)
                break;
            ++end;
        }
        runs.push_back(Run{static_cast<uint32_t>(end - i), signed_fid});
        i = end;
    }

    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "v1 " << mesh_topology_sig << ' ' << facet_count;
    out << std::setprecision(9);
    for (float b : local_bbox)
        out << ' ' << (std::isfinite(b) ? b : 0.f);

    out << ' ' << faces.size();
    out << std::setprecision(17);
    for (const OCCTFaceTopology &f : faces) {
        out << ' ' << static_cast<uint32_t>(f.kind)
            << ' ' << (f.is_internal ? 1u : 0u)
            << ' ' << f.origin[0] << ' ' << f.origin[1] << ' ' << f.origin[2]
            << ' ' << f.axis[0]   << ' ' << f.axis[1]   << ' ' << f.axis[2]
            << ' ' << f.radius    << ' ' << f.semi_angle;
    }

    out << ' ' << runs.size();
    for (const Run &r : runs)
        out << ' ' << r.len << ' ' << r.fid;

    return out.str();
}

std::shared_ptr<StepTopology> StepTopology::decode_3mf(
    std::string_view            text,
    const indexed_triangle_set &its)
{
    try {
        if (text.empty() || text.size() > kMaxEncodedStepTopologyBytes)
            return nullptr;

        const size_t expected_facets = its.indices.size();
        if (expected_facets == 0 || expected_facets > static_cast<size_t>(UINT32_MAX - 1))
            return nullptr;

        TokenReader reader(text);
        std::string_view version;
        if (!reader.next_token(version) || version != "v1")
            return nullptr;

        auto topo = std::make_shared<StepTopology>();
        if (!reader.next_int(topo->mesh_topology_sig) || !reader.next_int(topo->facet_count))
            return nullptr;
        if (static_cast<size_t>(topo->facet_count) != expected_facets)
            return nullptr;

        for (size_t k = 0; k < 6; ++k) {
            if (!reader.next_float(topo->local_bbox[k]))
                return nullptr;
        }
        if (topo->local_bbox[0] > topo->local_bbox[3] + 1e-4f
            || topo->local_bbox[1] > topo->local_bbox[4] + 1e-4f
            || topo->local_bbox[2] > topo->local_bbox[5] + 1e-4f)
            return nullptr;

        uint32_t num_faces = 0;
        if (!reader.next_int(num_faces))
            return nullptr;
        // Each serialized face requires 10 space-separated tokens (>= 19 bytes in text), preventing OOM amplification.
        if (static_cast<size_t>(num_faces) > text.size() / 16u)
            return nullptr;

        topo->faces.resize(num_faces);
        for (uint32_t i = 0; i < num_faces; ++i) {
            uint32_t kind_raw     = 0;
            uint32_t internal_raw = 0;
            OCCTFaceTopology &f   = topo->faces[i];
            if (!reader.next_int(kind_raw) || kind_raw > static_cast<uint32_t>(OCCTSurfaceKind::Cone))
                return nullptr;
            if (!reader.next_int(internal_raw) || internal_raw > 1u)
                return nullptr;
            if (!reader.next_float(f.origin[0]) || !reader.next_float(f.origin[1]) || !reader.next_float(f.origin[2])
                || !reader.next_float(f.axis[0]) || !reader.next_float(f.axis[1]) || !reader.next_float(f.axis[2])
                || !reader.next_float(f.radius) || !reader.next_float(f.semi_angle))
                return nullptr;

            f.kind        = static_cast<OCCTSurfaceKind>(kind_raw);
            f.is_internal = (internal_raw == 1u);
            if (f.kind != OCCTSurfaceKind::Other) {
                const Eigen::Vector3d ax(f.axis[0], f.axis[1], f.axis[2]);
                const double norm = ax.norm();
                if (!std::isfinite(norm) || norm <= 1e-6)
                    return nullptr;
                f.axis = {ax.x() / norm, ax.y() / norm, ax.z() / norm};
                if (f.kind == OCCTSurfaceKind::Cylinder && f.radius <= 0.0)
                    return nullptr;
                if (f.kind == OCCTSurfaceKind::Cone
                    && (f.radius < 0.0 || std::abs(f.semi_angle) <= 1e-12 || std::abs(f.semi_angle) >= 0.5 * kPi))
                    return nullptr;
            }
        }

        uint32_t num_runs = 0;
        if (!reader.next_int(num_runs))
            return nullptr;
        // Every run has length >= 1, so num_runs can never exceed expected_facets.
        if (static_cast<size_t>(num_runs) > expected_facets || static_cast<size_t>(num_runs) > text.size() / 3u)
            return nullptr;

        topo->triangle_face_ids.assign(expected_facets, kInvalidStepFaceId);
        size_t cursor = 0;
        for (uint32_t r = 0; r < num_runs; ++r) {
            uint32_t run_len    = 0;
            int64_t  signed_fid = -1;
            if (!reader.next_int(run_len) || !reader.next_int(signed_fid))
                return nullptr;
            if (run_len == 0 || static_cast<size_t>(run_len) > expected_facets - cursor)
                return nullptr;

            uint32_t fid = kInvalidStepFaceId;
            if (signed_fid == -1) {
                fid = kInvalidStepFaceId;
            } else if (signed_fid >= 0 && static_cast<uint64_t>(signed_fid) < topo->faces.size()) {
                fid = static_cast<uint32_t>(signed_fid);
            } else {
                return nullptr;
            }

            std::fill_n(topo->triangle_face_ids.data() + cursor, static_cast<size_t>(run_len), fid);
            cursor += static_cast<size_t>(run_len);
        }

        if (cursor != expected_facets || !reader.eof())
            return nullptr;

        if (!topo->matches_mesh(its))
            return nullptr;

        topo->local_bbox = compute_local_bbox(its);
        return topo;
    } catch (...) {
        return nullptr;
    }
}

} // namespace Slic3r
