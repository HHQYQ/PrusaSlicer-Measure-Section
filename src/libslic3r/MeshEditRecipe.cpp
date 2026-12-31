///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "FeatureTreeReplay.hpp"
#include "AABBTreeIndirect.hpp"

#include <fast_float.h>
#include <tbb/parallel_for.h>

#include <algorithm>
#include <array>
#include <charconv>
#include <chrono>
#include <cmath>
#include <cstring>
#include <ctime>
#include <filesystem>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <sstream>

namespace Slic3r::MeshEditRecipe {

namespace {

namespace EF = Slic3r::MeshEdgeFinish;
namespace FE = Slic3r::MeshFaceEdit;

constexpr double kPi = 3.1415926535897932384626433832795;

// Convert between workspace coordinates (analysis.mesh.vertices) and volume-local coordinates (its.vertices).
Vec3d to_local_pt(const EF::Analysis &a, const EF::Vec3 &work_pt)
{
    return a.local_origin + a.from_work * work_pt;
}

Vec3d to_local_dir(const EF::Analysis &a, const EF::Vec3 &work_dir)
{
    const Vec3d d = a.from_work * work_dir;
    const double n = d.norm();
    return n > 1e-15 ? Vec3d(d / n) : Vec3d::UnitZ();
}

Vec3d to_local_normal(const EF::Analysis &a, const EF::Vec3 &work_normal)
{
    // If p_work = M * (p_local - o), then n_work^T * p_work = (M^T * n_work)^T * (p_local - o).
    // Here from_work = M^{-1}, so M^T = from_work^{-T}.
    const Eigen::Matrix3d to_work = a.from_work.inverse();
    const Vec3d n_loc = to_work.transpose() * work_normal;
    const double n = n_loc.norm();
    return n > 1e-15 ? Vec3d(n_loc / n) : Vec3d::UnitZ();
}

Vec3d to_work_dir(const EF::Analysis &a, const Vec3d &local_dir)
{
    const Eigen::Matrix3d to_work = a.from_work.inverse();
    const Vec3d d = to_work * local_dir;
    const double n = d.norm();
    return n > 1e-15 ? Vec3d(d / n) : Vec3d::UnitZ();
}

PatchTargetSpec make_patch_spec(const FE::Analysis &fe_a, int patch_idx)
{
    PatchTargetSpec spec;
    const auto &a = *fe_a.geometry;
    if (patch_idx < 0 || size_t(patch_idx) >= fe_a.patches.size())
        return spec;
    const auto &patch = fe_a.patches[size_t(patch_idx)];
    const Vec3d n_work = a.patch_normals[size_t(patch_idx)];
    spec.local_normal = to_local_normal(a, n_work);

    Vec3d weighted_c = Vec3d::Zero();
    double area_sum = 0.;
    for (int fi : patch.faces) {
        const auto &tri = a.mesh.indices[size_t(fi)];
        const Vec3d p0 = to_local_pt(a, a.mesh.vertices[size_t(tri[0])]);
        const Vec3d p1 = to_local_pt(a, a.mesh.vertices[size_t(tri[1])]);
        const Vec3d p2 = to_local_pt(a, a.mesh.vertices[size_t(tri[2])]);
        const double tri_area = 0.5 * (p1 - p0).cross(p2 - p0).norm();
        weighted_c += tri_area * ((p0 + p1 + p2) / 3.0);
        area_sum += tri_area;
    }
    spec.area = area_sum;
    if (area_sum > 1e-18)
        spec.local_centroid = weighted_c / area_sum;
    else if (!patch.faces.empty()) {
        const auto &tri = a.mesh.indices[size_t(patch.faces.front())];
        spec.local_centroid = (to_local_pt(a, a.mesh.vertices[size_t(tri[0])]) +
                               to_local_pt(a, a.mesh.vertices[size_t(tri[1])]) +
                               to_local_pt(a, a.mesh.vertices[size_t(tri[2])])) / 3.0;
    }
    spec.expected_after_centroid = spec.local_centroid;
    spec.expected_after_normal   = spec.local_normal;
    return spec;
}

EdgeTargetSpec make_edge_spec(const EF::Analysis &a, const EF::Edge &e)
{
    EdgeTargetSpec spec;
    spec.kind = e.kind;
    spec.outer_rim = e.outer_rim;
    if (e.kind == EF::Kind::Straight) {
        if (e.corners.size() >= 2) {
            spec.local_p1 = to_local_pt(a, a.mesh.vertices[size_t(e.corners.front())]);
            spec.local_p2 = to_local_pt(a, a.mesh.vertices[size_t(e.corners.back())]);
            spec.length_or_radius = (a.mesh.vertices[size_t(e.corners.back())] -
                                     a.mesh.vertices[size_t(e.corners.front())]).norm();
        }
        if (e.patches.size() >= 2) {
            spec.local_normal_a = to_local_normal(a, a.patch_normals[size_t(e.patches[0])]);
            spec.local_normal_b = to_local_normal(a, a.patch_normals[size_t(e.patches[1])]);
        }
    } else {
        spec.local_p1 = to_local_pt(a, e.center);
        spec.local_p2 = to_local_normal(a, e.normal);
        spec.local_normal_a = spec.local_p2;
        if (!e.corners.empty()) {
            double r_sum = 0.;
            for (int c : e.corners)
                r_sum += (a.mesh.vertices[size_t(c)] - e.center).norm();
            spec.length_or_radius = r_sum / double(e.corners.size());
        }
    }
    return spec;
}

std::string format_mm(double v)
{
    std::ostringstream oss;
    oss.imbue(std::locale::classic());
    oss << std::fixed << std::setprecision(3) << v;
    return oss.str();
}

std::string hex_encode(const std::string &s)
{
    if (s.empty())
        return "-";
    static constexpr char kHex[] = "0123456789abcdef";
    std::string out;
    out.reserve(s.size() * 2u + 1u);
    out.push_back('h');
    for (unsigned char c : s) {
        out.push_back(kHex[(c >> 4) & 0x0f]);
        out.push_back(kHex[c & 0x0f]);
    }
    return out;
}

int hex_nibble(char c) noexcept
{
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

bool hex_decode(std::string_view tok, std::string &out) noexcept
{
    try {
        if (tok == "-") {
            out.clear();
            return true;
        }
        if (tok.empty() || tok[0] != 'h' || ((tok.size() - 1u) % 2u) != 0u)
            return false;
        out.clear();
        out.reserve((tok.size() - 1u) / 2u);
        for (size_t i = 1; i < tok.size(); i += 2) {
            const int hi = hex_nibble(tok[i]);
            const int lo = hex_nibble(tok[i + 1]);
            if (hi < 0 || lo < 0)
                return false;
            out.push_back(static_cast<char>((hi << 4) | lo));
        }
        return true;
    } catch (...) {
        return false;
    }
}

struct TokenReader {
    const char *cur = nullptr;
    const char *end = nullptr;

    explicit TokenReader(std::string_view sv) noexcept : cur(sv.data()), end(sv.data() + sv.size()) {}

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

    bool next_str(std::string &out) noexcept
    {
        std::string_view tok;
        return next_token(tok) && hex_decode(tok, out);
    }

    template<typename IntT>
    bool next_int(IntT &out) noexcept
    {
        std::string_view tok;
        if (!next_token(tok))
            return false;
        auto [ptr, ec] = std::from_chars(tok.data(), tok.data() + tok.size(), out);
        return ec == std::errc{} && ptr == tok.data() + tok.size();
    }

    bool next_bool(bool &out) noexcept
    {
        uint32_t v = 0;
        if (!next_int(v) || v > 1u)
            return false;
        out = (v == 1u);
        return true;
    }

    bool next_double(double &out) noexcept
    {
        std::string_view tok;
        if (!next_token(tok))
            return false;
        auto [ptr, ec] = fast_float::from_chars(tok.data(), tok.data() + tok.size(), out);
        return ec == std::errc{} && ptr == tok.data() + tok.size() && std::isfinite(out);
    }

    bool next_vec3(Vec3d &v) noexcept
    {
        return next_double(v.x()) && next_double(v.y()) && next_double(v.z());
    }
};

void write_vec3(std::ostream &out, const Vec3d &v)
{
    out << ' ' << (std::isfinite(v.x()) ? v.x() : 0.)
        << ' ' << (std::isfinite(v.y()) ? v.y() : 0.)
        << ' ' << (std::isfinite(v.z()) ? v.z() : 0.);
}

void write_double_vec(std::ostream &out, const std::vector<double> &vals)
{
    out << ' ' << vals.size();
    for (double d : vals)
        out << ' ' << (std::isfinite(d) ? d : 0.);
}

bool read_double_vec(TokenReader &r, std::vector<double> &vals, size_t max_len = 64u) noexcept
{
    size_t n = 0;
    if (!r.next_int(n) || n > max_len)
        return false;
    vals.resize(n);
    for (size_t i = 0; i < n; ++i)
        if (!r.next_double(vals[i]))
            return false;
    return true;
}

void write_patch_spec(std::ostream &out, const PatchTargetSpec &p)
{
    write_vec3(out, p.local_normal);
    write_vec3(out, p.local_centroid);
    out << ' ' << (std::isfinite(p.area) ? p.area : 0.);
    write_vec3(out, p.expected_after_centroid);
    write_vec3(out, p.expected_after_normal);
}

bool read_patch_spec(TokenReader &r, PatchTargetSpec &p) noexcept
{
    return r.next_vec3(p.local_normal)
        && r.next_vec3(p.local_centroid)
        && r.next_double(p.area)
        && r.next_vec3(p.expected_after_centroid)
        && r.next_vec3(p.expected_after_normal)
        && p.area >= 0.;
}

void write_edge_spec(std::ostream &out, const EdgeTargetSpec &e)
{
    out << ' ' << static_cast<uint32_t>(e.kind)
        << ' ' << (e.outer_rim ? 1u : 0u);
    write_vec3(out, e.local_p1);
    write_vec3(out, e.local_p2);
    write_vec3(out, e.local_normal_a);
    write_vec3(out, e.local_normal_b);
    out << ' ' << (std::isfinite(e.length_or_radius) ? e.length_or_radius : 0.);
}

bool read_edge_spec(TokenReader &r, EdgeTargetSpec &e) noexcept
{
    uint32_t kind_raw = 0;
    if (!r.next_int(kind_raw) || kind_raw > static_cast<uint32_t>(EF::Kind::Rim))
        return false;
    e.kind = static_cast<EF::Kind>(kind_raw);
    return r.next_bool(e.outer_rim)
        && r.next_vec3(e.local_p1)
        && r.next_vec3(e.local_p2)
        && r.next_vec3(e.local_normal_a)
        && r.next_vec3(e.local_normal_b)
        && r.next_double(e.length_or_radius)
        && e.length_or_radius >= 0.;
}

bool is_in_failed_zone(const Vec3d &local_pt, const std::vector<FailedZone> &zones)
{
    for (const FailedZone &z : zones) {
        const Vec3d d = local_pt - z.local_center;
        if (z.local_axis.squaredNorm() > 0.5) {
            const double axial  = std::abs(d.dot(z.local_axis));
            const double radial = (d - d.dot(z.local_axis) * z.local_axis).norm();
            if (axial <= z.axial_extent && radial <= z.radius)
                return true;
        } else if (d.norm() <= z.radius) {
            return true;
        }
    }
    return false;
}

double hole_zone_radius(const HoleTargetSpec &ht)
{
    double max_d = 0.;
    for (double d : ht.before_diameters) max_d = std::max(max_d, d);
    for (double d : ht.after_diameters)  max_d = std::max(max_d, d);
    return std::max(1.0, 0.75 * max_d);
}

double radial_axis_distance(const Vec3d &pt, const Vec3d &origin, const Vec3d &axis_unit)
{
    const Vec3d d = pt - origin;
    return (d - d.dot(axis_unit) * axis_unit).norm();
}

bool axes_aligned(const Vec3d &a, const Vec3d &b, bool allow_opposite, double min_dot = 0.995)
{
    const double na = a.norm(), nb = b.norm();
    if (na <= 1e-12 || nb <= 1e-12)
        return false;
    const double dot = a.dot(b) / (na * nb);
    return allow_opposite ? (std::abs(dot) >= min_dot) : (dot >= min_dot);
}

// Compute max abs diameter deviation comparing candidate stages against expected stages (both orderings for through holes).
double diameter_match_error(const std::vector<double> &cand, const std::vector<double> &expected, bool allow_reverse)
{
    if (cand.size() != expected.size() || cand.empty())
        return std::numeric_limits<double>::infinity();
    double fwd = 0.;
    for (size_t i = 0; i < cand.size(); ++i)
        fwd = std::max(fwd, std::abs(cand[i] - expected[i]));
    if (!allow_reverse)
        return fwd;
    double rev = 0.;
    for (size_t i = 0; i < cand.size(); ++i)
        rev = std::max(rev, std::abs(cand[i] - expected[expected.size() - 1u - i]));
    return std::min(fwd, rev);
}

// Match an edge spec against edges in a MeshEdgeFinish::Analysis; returns edge index or nullopt.
std::optional<size_t> match_edge_spec(
    const EF::Analysis   &a,
    const EdgeTargetSpec &spec,
    const std::vector<size_t> *restrict_ids = nullptr)
{
    const double pos_tol = std::max(0.25, 10. * a.tolerance);
    std::vector<size_t> candidates;
    const auto check_edge = [&](size_t ei) {
        const EF::Edge &e = a.edges[ei];
        if (e.kind != spec.kind)
            return;
        if (e.kind == EF::Kind::Rim) {
            if (e.outer_rim != spec.outer_rim)
                return;
            const Vec3d c_loc = to_local_pt(a, e.center);
            const Vec3d n_loc = to_local_normal(a, e.normal);
            if (!axes_aligned(n_loc, spec.local_p2, false, 0.99))
                return;
            if ((c_loc - spec.local_p1).norm() > pos_tol)
                return;
            double r_sum = 0.;
            for (int c : e.corners)
                r_sum += (a.mesh.vertices[size_t(c)] - e.center).norm();
            const double r = e.corners.empty() ? 0. : (r_sum / double(e.corners.size()));
            if (std::abs(r - spec.length_or_radius) > std::max(0.08, 4. * a.tolerance))
                return;
            candidates.push_back(ei);
        } else {
            if (e.corners.size() < 2)
                return;
            const Vec3d s1 = to_local_pt(a, a.mesh.vertices[size_t(e.corners.front())]);
            const Vec3d s2 = to_local_pt(a, a.mesh.vertices[size_t(e.corners.back())]);
            const Vec3d mid_e = 0.5 * (s1 + s2);
            const Vec3d mid_s = 0.5 * (spec.local_p1 + spec.local_p2);
            const Vec3d dir_e = s2 - s1;
            const Vec3d dir_s = spec.local_p2 - spec.local_p1;
            if (!axes_aligned(dir_e, dir_s, true, 0.995))
                return;
            if ((mid_e - mid_s).norm() > std::max(pos_tol, 0.1 * dir_s.norm())) {
                // Allow endpoint-aligned match when the edge length changed slightly (e.g. elongated plate)
                const Vec3d dir_u = dir_s.normalized();
                const Vec3d dm = mid_e - mid_s;
                const double perp = (dm - dm.dot(dir_u) * dir_u).norm();
                if (perp > pos_tol)
                    return;
            }
            if (e.patches.size() >= 2 && spec.local_normal_a.norm() > 0.5 && spec.local_normal_b.norm() > 0.5) {
                const Vec3d na = to_local_normal(a, a.patch_normals[size_t(e.patches[0])]);
                const Vec3d nb = to_local_normal(a, a.patch_normals[size_t(e.patches[1])]);
                const bool match_fwd = axes_aligned(na, spec.local_normal_a, false, 0.98) && axes_aligned(nb, spec.local_normal_b, false, 0.98);
                const bool match_swp = axes_aligned(na, spec.local_normal_b, false, 0.98) && axes_aligned(nb, spec.local_normal_a, false, 0.98);
                if (!match_fwd && !match_swp)
                    return;
            }
            candidates.push_back(ei);
        }
    };

    if (restrict_ids) {
        for (size_t ei : *restrict_ids)
            if (ei < a.edges.size())
                check_edge(ei);
    } else {
        for (size_t ei = 0; ei < a.edges.size(); ++ei)
            check_edge(ei);
    }
    if (candidates.size() == 1)
        return candidates.front();
    return std::nullopt;
}

bool edge_matches_any_spec(const EF::Analysis &a, size_t ei, const std::vector<EdgeTargetSpec> &specs)
{
    for (const EdgeTargetSpec &spec : specs) {
        std::vector<size_t> single{ei};
        if (match_edge_spec(a, spec, &single).has_value())
            return true;
    }
    return false;
}

// Match a PatchTargetSpec against patches in a MeshFaceEdit::Analysis; returns patch index or -1.
// Sets *ambiguous = true when multiple patches tie closely.
int match_patch_spec(
    const FE::Analysis    &fe_a,
    const PatchTargetSpec &spec,
    bool                  *ambiguous = nullptr,
    bool                   match_expected_after = false)
{
    if (ambiguous) *ambiguous = false;
    const Vec3d ref_n = match_expected_after ? spec.expected_after_normal : spec.local_normal;
    const Vec3d ref_c = match_expected_after ? spec.expected_after_centroid : spec.local_centroid;
    const auto &a = *fe_a.geometry;

    int best_idx = -1;
    double best_score = std::numeric_limits<double>::infinity();
    int close_count = 0;
    const double plane_tol = std::max(0.05, 8. * a.tolerance);
    const double dist_tol  = std::max(2.0, 0.25 * std::sqrt(std::max(1.0, spec.area)));

    for (size_t pi = 0; pi < fe_a.patches.size(); ++pi) {
        const Vec3d n_loc = to_local_normal(a, a.patch_normals[pi]);
        if (!axes_aligned(n_loc, ref_n, false, 0.99))
            continue;
        const PatchTargetSpec cand = make_patch_spec(fe_a, int(pi));
        const double plane_offset = std::abs((cand.local_centroid - ref_c).dot(ref_n.normalized()));
        const double c_dist = (cand.local_centroid - ref_c).norm();
        if (plane_offset > plane_tol || c_dist > dist_tol)
            continue;
        const double score = plane_offset * 10.0 + c_dist;
        if (score + 1e-3 < best_score) {
            best_score = score;
            best_idx = int(pi);
            close_count = 1;
        } else if (std::abs(score - best_score) <= 1e-3) {
            ++close_count;
        }
    }
    if (close_count > 1) {
        if (ambiguous) *ambiguous = true;
        return -1;
    }
    return best_idx;
}

std::shared_ptr<StepTopology> remap_topo_after_fe(
    const std::shared_ptr<StepTopology> &cur_topo,
    const indexed_triangle_set          &new_mesh,
    const FE::Result                    &fe_res)
{
    if (!cur_topo || fe_res.source_facets.size() != new_mesh.indices.size())
        return nullptr;

    std::vector<std::pair<uint32_t, OCCTFaceTopology>> updates;
    std::set<uint32_t> demoted;
    // Any analytical face whose vertices moved during a face edit must stay consistent with its analytical surface;
    // rather than risking stale radii/origins, demote faces belonging to edited holes or moved planes safely.
    if (!fe_res.edited_holes.empty()) {
        for (size_t new_fi = 0; new_fi < fe_res.source_facets.size(); ++new_fi) {
            const uint32_t old_fi = fe_res.source_facets[new_fi];
            if (old_fi == UINT32_MAX || old_fi >= cur_topo->triangle_face_ids.size())
                continue;
            const uint32_t fid = cur_topo->triangle_face_ids[old_fi];
            if (fid >= cur_topo->faces.size())
                continue;
            const OCCTFaceTopology &ft = cur_topo->faces[fid];
            if (ft.kind != OCCTSurfaceKind::Cylinder && ft.kind != OCCTSurfaceKind::Cone)
                continue;
            // Check if any vertex of this triangle violates the original cylinder radius or cone equation.
            const Vec3d orig(ft.origin[0], ft.origin[1], ft.origin[2]);
            const Vec3d ax(ft.axis[0], ft.axis[1], ft.axis[2]);
            const auto &tri = new_mesh.indices[new_fi];
            for (int k = 0; k < 3; ++k) {
                const Vec3d p = new_mesh.vertices[size_t(tri[k])].cast<double>();
                const Vec3d d = p - orig;
                const double h = d.dot(ax);
                const double r_pt = (d - h * ax).norm();
                const double r_exp = (ft.kind == OCCTSurfaceKind::Cylinder)
                    ? ft.radius
                    : (ft.radius + h * std::tan(ft.semi_angle));
                if (std::abs(r_pt - r_exp) > std::max(0.01, 0.002 * std::max(1.0, r_exp))) {
                    demoted.insert(fid);
                    break;
                }
            }
        }
    }
    if (!fe_res.edited_planes.empty()) {
        for (size_t new_fi = 0; new_fi < fe_res.source_facets.size(); ++new_fi) {
            const uint32_t old_fi = fe_res.source_facets[new_fi];
            if (old_fi == UINT32_MAX || old_fi >= cur_topo->triangle_face_ids.size())
                continue;
            const uint32_t fid = cur_topo->triangle_face_ids[old_fi];
            if (fid >= cur_topo->faces.size())
                continue;
            const OCCTFaceTopology &ft = cur_topo->faces[fid];
            if (ft.kind != OCCTSurfaceKind::Plane)
                continue;
            const Vec3d orig(ft.origin[0], ft.origin[1], ft.origin[2]);
            const Vec3d ax(ft.axis[0], ft.axis[1], ft.axis[2]);
            const auto &tri = new_mesh.indices[new_fi];
            for (int k = 0; k < 3; ++k) {
                const Vec3d p = new_mesh.vertices[size_t(tri[k])].cast<double>();
                if (std::abs((p - orig).dot(ax)) > 0.005) {
                    demoted.insert(fid);
                    break;
                }
            }
        }
    }
    for (uint32_t fid : demoted)
        updates.emplace_back(fid, OCCTFaceTopology{});
    return cur_topo->remapped_after_edit(new_mesh, fe_res.source_facets, updates);
}

std::string build_resize_summary(const Step &step)
{
    if (step.hole_targets.empty())
        return "Resize holes";
    const auto &ht = step.hole_targets.front();
    const double d0 = ht.before_diameters.empty() ? 0. : ht.before_diameters.front();
    const double d1 = ht.after_diameters.empty() ? d0 : ht.after_diameters.front();
    if (step.diameter_mode == FE::DiameterEditMode::DeltaOffset) {
        const double delta = d1 - d0;
        return "Resize " + std::to_string(step.hole_targets.size()) + " hole(s) " +
               (delta >= 0. ? "+" : "") + format_mm(delta) + " mm";
    }
    return "Resize " + std::to_string(step.hole_targets.size()) + " hole(s) to Ø" + format_mm(d1) + " mm";
}

std::string build_move_summary(const Step &step)
{
    return "Move " + std::to_string(step.hole_targets.size()) + " hole(s) by " +
           format_mm(step.local_displacement.norm()) + " mm";
}

std::string build_face_summary(const Step &step)
{
    switch (step.face_operation) {
    case FE::Operation::Offset:    return "Offset face " + format_mm(step.value) + " mm";
    case FE::Operation::Align:     return "Align face";
    case FE::Operation::Rotate:    return "Rotate face " + format_mm(step.value) + " deg";
    case FE::Operation::Translate: return "Translate feature " + format_mm(step.value) + " mm";
    default:                       return "Face edit";
    }
}

std::string build_edge_summary(const Step &step)
{
    const std::string op = (step.edge_operation == EF::Operation::Chamfer) ? "Chamfer" : "Fillet";
    if (step.kind == StepKind::BedBottomFinish)
        return "Bed " + op + " " + format_mm(step.finish_size) + " mm (" +
               (step.include_bed_rims ? "outer + rims" : "outer") + ")";
    return op + " " + std::to_string(step.edge_targets.size()) + " edge(s) " + format_mm(step.finish_size) + " mm";
}

} // namespace

// ============================================================================
// Binary base-mesh + StepTopology snapshot codec (3MF & cereal Undo/Redo)
// ============================================================================
std::string encode_base_snapshot_binary(
    const indexed_triangle_set &mesh,
    const StepTopology         *step_topo)
{
    if (mesh.vertices.empty() || mesh.indices.empty())
        return {};
    std::string topo_str;
    if (step_topo && step_topo->matches_mesh(mesh))
        topo_str = step_topo->encode_3mf();

    const uint32_t ver   = 1u;
    const uint32_t nv    = static_cast<uint32_t>(mesh.vertices.size());
    const uint32_t nt    = static_cast<uint32_t>(mesh.indices.size());
    const uint32_t tlen  = static_cast<uint32_t>(topo_str.size());
    const uint64_t total = 16ull + uint64_t(nv) * 12ull + uint64_t(nt) * 12ull + uint64_t(tlen);
    if (total > kMaxBaseSnapshotBytes)
        return {};

    std::string buf;
    buf.resize(static_cast<size_t>(total));
    char *dst = buf.data();
    auto put_u32 = [&](uint32_t v) { std::memcpy(dst, &v, 4); dst += 4; };
    std::memcpy(dst, "PSRB", 4); dst += 4;
    put_u32(ver);
    put_u32(nv);
    put_u32(nt);
    for (const stl_vertex &v : mesh.vertices) {
        const float xyz[3] = {v.x(), v.y(), v.z()};
        std::memcpy(dst, xyz, 12);
        dst += 12;
    }
    for (const stl_triangle_vertex_indices &tri : mesh.indices) {
        const int32_t idx[3] = {tri[0], tri[1], tri[2]};
        std::memcpy(dst, idx, 12);
        dst += 12;
    }
    if (tlen > 0)
        std::memcpy(dst, topo_str.data(), tlen);
    return buf;
}

bool decode_base_snapshot_binary(
    std::string_view               bytes,
    indexed_triangle_set          &out_mesh,
    std::shared_ptr<StepTopology> &out_topo)
{
    try {
        if (bytes.size() < 16u || bytes.size() > kMaxBaseSnapshotBytes)
            return false;
        if (std::memcmp(bytes.data(), "PSRB", 4) != 0)
            return false;
        const char *src = bytes.data() + 4;
        auto get_u32 = [&]() -> uint32_t {
            uint32_t v = 0;
            std::memcpy(&v, src, 4);
            src += 4;
            return v;
        };
        const uint32_t ver = get_u32();
        if (ver != 1u)
            return false;
        const uint32_t nv = get_u32();
        const uint32_t nt = get_u32();
        if (nv == 0u || nt == 0u)
            return false;
        const uint64_t mesh_bytes = 16ull + uint64_t(nv) * 12ull + uint64_t(nt) * 12ull;
        if (mesh_bytes > bytes.size())
            return false;

        indexed_triangle_set parsed;
        parsed.vertices.resize(nv);
        for (uint32_t i = 0; i < nv; ++i) {
            float xyz[3];
            std::memcpy(xyz, src, 12);
            src += 12;
            if (!std::isfinite(xyz[0]) || !std::isfinite(xyz[1]) || !std::isfinite(xyz[2]))
                return false;
            parsed.vertices[i] = stl_vertex(xyz[0], xyz[1], xyz[2]);
        }
        parsed.indices.resize(nt);
        for (uint32_t i = 0; i < nt; ++i) {
            int32_t idx[3];
            std::memcpy(idx, src, 12);
            src += 12;
            if (idx[0] < 0 || idx[1] < 0 || idx[2] < 0 ||
                uint32_t(idx[0]) >= nv || uint32_t(idx[1]) >= nv || uint32_t(idx[2]) >= nv)
                return false;
            parsed.indices[i] = stl_triangle_vertex_indices(idx[0], idx[1], idx[2]);
        }

        std::shared_ptr<StepTopology> topo;
        const size_t rem = bytes.size() - static_cast<size_t>(mesh_bytes);
        if (rem > 0) {
            if (auto decoded = StepTopology::decode_3mf(std::string_view(src, rem), parsed))
                topo = std::move(decoded);
        }
        out_mesh = std::move(parsed);
        out_topo = std::move(topo);
        return true;
    } catch (...) {
        return false;
    }
}

// ============================================================================
// VolumeRecipe 3MF codec ("v2", non-throwing)
// ============================================================================
std::string VolumeRecipe::encode_3mf() const
{
    if (steps.empty())
        return {};
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(17);
    out << "v2"
        << ' ' << hex_encode(source_input_file)
        << ' ' << source_object_idx
        << ' ' << source_volume_idx
        << ' ' << hex_encode(source_volume_name);
    write_vec3(out, source_mesh_offset);
    out << ' ' << (source_in_inches ? 1u : 0u)
        << ' ' << (source_in_meters ? 1u : 0u)
        << ' ' << (has_step_deflections ? 1u : 0u)
        << ' ' << (std::isfinite(step_linear_deflection) ? step_linear_deflection : 0.)
        << ' ' << (std::isfinite(step_angle_deflection) ? step_angle_deflection : 0.)
        << ' ' << source_mtime_sec
        << ' ' << hex_encode(source_fingerprint)
        << ' ' << hex_encode(source_format)
        << ' ' << hex_encode(base_snapshot_3mf_path)
        << ' ' << next_step_id
        << ' ' << steps.size();

    for (const Step &s : steps) {
        out << ' ' << s.step_id
            << ' ' << static_cast<uint32_t>(s.kind)
            << ' ' << hex_encode(s.summary)
            << ' ' << static_cast<uint32_t>(s.diameter_mode)
            << ' ' << s.hole_targets.size();
        for (const HoleTargetSpec &ht : s.hole_targets) {
            write_vec3(out, ht.local_center);
            write_vec3(out, ht.local_axis);
            out << ' ' << static_cast<uint32_t>(ht.opening_count)
                << ' ' << (std::isfinite(ht.total_depth) ? ht.total_depth : 0.);
            write_double_vec(out, ht.before_diameters);
            write_double_vec(out, ht.after_diameters);
            write_double_vec(out, ht.stage_deltas);
            write_vec3(out, ht.expected_after_center);
        }
        write_vec3(out, s.local_displacement);

        out << ' ' << static_cast<uint32_t>(s.face_operation)
            << ' ' << static_cast<uint32_t>(s.offset_axis)
            << ' ' << s.patch_targets.size();
        for (const PatchTargetSpec &pt : s.patch_targets)
            write_patch_spec(out, pt);
        out << ' ' << (s.reference_patch.has_value() ? 1u : 0u);
        if (s.reference_patch.has_value())
            write_patch_spec(out, *s.reference_patch);
        out << ' ' << (s.hinge_edge.has_value() ? 1u : 0u);
        if (s.hinge_edge.has_value())
            write_edge_spec(out, *s.hinge_edge);
        write_vec3(out, s.local_direction);
        out << ' ' << (std::isfinite(s.value) ? s.value : 0.)
            << ' ' << (std::isfinite(s.feature_angle) ? s.feature_angle : 0.)
            << ' ' << (s.opposite ? 1u : 0u)
            << ' ' << (s.follow_chamfers ? 1u : 0u)
            << ' ' << (s.suppressed ? 1u : 0u)
            << ' ' << static_cast<uint32_t>(s.last_status)
            << ' ' << hex_encode(s.last_reason);

        out << ' ' << static_cast<uint32_t>(s.edge_operation)
            << ' ' << (std::isfinite(s.finish_size) ? s.finish_size : 0.)
            << ' ' << (std::isfinite(s.reference_wall) ? s.reference_wall : 0.);
        write_vec3(out, s.local_bed_normal);
        out << ' ' << (s.include_bed_outer ? 1u : 0u)
            << ' ' << (s.include_bed_rims ? 1u : 0u)
            << ' ' << s.edge_targets.size();
        for (const EdgeTargetSpec &et : s.edge_targets)
            write_edge_spec(out, et);
        out << ' ' << s.excluded_edges.size();
        for (const EdgeTargetSpec &ex : s.excluded_edges)
            write_edge_spec(out, ex);
    }
    return out.str();
}

bool VolumeRecipe::decode_3mf(std::string_view text, VolumeRecipe &out)
{
    try {
        if (text.empty() || text.size() > kMaxEncodedRecipeBytes)
            return false;
        TokenReader r(text);
        std::string_view version;
        if (!r.next_token(version) || version != "v2")
            return false;

        VolumeRecipe parsed;
        size_t num_steps = 0;
        if (!r.next_str(parsed.source_input_file)
            || !r.next_int(parsed.source_object_idx)
            || !r.next_int(parsed.source_volume_idx)
            || !r.next_str(parsed.source_volume_name)
            || !r.next_vec3(parsed.source_mesh_offset)
            || !r.next_bool(parsed.source_in_inches)
            || !r.next_bool(parsed.source_in_meters)
            || !r.next_bool(parsed.has_step_deflections)
            || !r.next_double(parsed.step_linear_deflection)
            || !r.next_double(parsed.step_angle_deflection)
            || !r.next_int(parsed.source_mtime_sec)
            || !r.next_str(parsed.source_fingerprint)
            || !r.next_str(parsed.source_format)
            || !r.next_str(parsed.base_snapshot_3mf_path)
            || !r.next_int(parsed.next_step_id)
            || !r.next_int(num_steps))
            return false;
        if (num_steps > kMaxRecipeSteps || num_steps > text.size() / 16u)
            return false;
        if (parsed.source_in_inches && parsed.source_in_meters)
            return false;

        parsed.steps.reserve(num_steps);
        for (size_t si = 0; si < num_steps; ++si) {
            Step s;
            uint32_t kind_raw = 0, dmode_raw = 0;
            size_t num_holes = 0;
            if (!r.next_int(s.step_id)
                || !r.next_int(kind_raw) || kind_raw > static_cast<uint32_t>(StepKind::ExplicitEdges)
                || !r.next_str(s.summary)
                || !r.next_int(dmode_raw) || dmode_raw > static_cast<uint32_t>(FE::DiameterEditMode::DeltaOffset)
                || !r.next_int(num_holes) || num_holes > kMaxTargetsPerStep)
                return false;
            s.kind          = static_cast<StepKind>(kind_raw);
            s.diameter_mode = static_cast<FE::DiameterEditMode>(dmode_raw);

            s.hole_targets.reserve(num_holes);
            for (size_t hi = 0; hi < num_holes; ++hi) {
                HoleTargetSpec ht;
                uint32_t oc = 0;
                if (!r.next_vec3(ht.local_center)
                    || !r.next_vec3(ht.local_axis)
                    || !r.next_int(oc) || oc > 2u
                    || !r.next_double(ht.total_depth) || ht.total_depth < 0.
                    || !read_double_vec(r, ht.before_diameters)
                    || !read_double_vec(r, ht.after_diameters)
                    || !read_double_vec(r, ht.stage_deltas)
                    || !r.next_vec3(ht.expected_after_center))
                    return false;
                ht.opening_count = static_cast<uint8_t>(oc);
                s.hole_targets.push_back(std::move(ht));
            }
            if (!r.next_vec3(s.local_displacement))
                return false;

            uint32_t fop_raw = 0, axis_raw = 0;
            size_t num_patches = 0;
            bool has_ref = false, has_hinge = false;
            if (!r.next_int(fop_raw) || fop_raw > static_cast<uint32_t>(FE::Operation::MoveHole)
                || !r.next_int(axis_raw) || axis_raw > static_cast<uint32_t>(FE::OffsetAxis::Z)
                || !r.next_int(num_patches) || num_patches > kMaxTargetsPerStep)
                return false;
            s.face_operation = static_cast<FE::Operation>(fop_raw);
            s.offset_axis    = static_cast<FE::OffsetAxis>(axis_raw);
            s.patch_targets.resize(num_patches);
            for (size_t pi = 0; pi < num_patches; ++pi)
                if (!read_patch_spec(r, s.patch_targets[pi]))
                    return false;
            if (!r.next_bool(has_ref))
                return false;
            if (has_ref) {
                PatchTargetSpec ref;
                if (!read_patch_spec(r, ref))
                    return false;
                s.reference_patch = ref;
            }
            if (!r.next_bool(has_hinge))
                return false;
            if (has_hinge) {
                EdgeTargetSpec hinge;
                if (!read_edge_spec(r, hinge))
                    return false;
                s.hinge_edge = hinge;
            }
            uint32_t st_raw = 0;
            if (!r.next_vec3(s.local_direction)
                || !r.next_double(s.value)
                || !r.next_double(s.feature_angle)
                || !r.next_bool(s.opposite)
                || !r.next_bool(s.follow_chamfers)
                || !r.next_bool(s.suppressed)
                || !r.next_int(st_raw) || st_raw > static_cast<uint32_t>(TargetStatus::Suppressed)
                || !r.next_str(s.last_reason))
                return false;
            s.last_status = static_cast<TargetStatus>(st_raw);

            uint32_t eop_raw = 0;
            size_t num_edges = 0, num_excl = 0;
            if (!r.next_int(eop_raw) || eop_raw > static_cast<uint32_t>(EF::Operation::Fillet)
                || !r.next_double(s.finish_size) || s.finish_size < 0.
                || !r.next_double(s.reference_wall) || s.reference_wall < 0.
                || !r.next_vec3(s.local_bed_normal)
                || !r.next_bool(s.include_bed_outer)
                || !r.next_bool(s.include_bed_rims)
                || !r.next_int(num_edges) || num_edges > kMaxTargetsPerStep)
                return false;
            s.edge_operation = static_cast<EF::Operation>(eop_raw);
            s.edge_targets.resize(num_edges);
            for (size_t ei = 0; ei < num_edges; ++ei)
                if (!read_edge_spec(r, s.edge_targets[ei]))
                    return false;
            if (!r.next_int(num_excl) || num_excl > kMaxTargetsPerStep)
                return false;
            s.excluded_edges.resize(num_excl);
            for (size_t ei = 0; ei < num_excl; ++ei)
                if (!read_edge_spec(r, s.excluded_edges[ei]))
                    return false;

            parsed.steps.push_back(std::move(s));
        }

        if (!r.eof())
            return false;
        parsed.next_step_id = std::max(1u, parsed.next_step_id);
        out = std::move(parsed);
        return true;
    } catch (...) {
        return false;
    }
}

// ============================================================================
// Step Builders
// ============================================================================
Step make_face_edit_step(
    uint32_t           step_id,
    const FE::Analysis &analysis,
    const FE::Request  &request,
    const FE::Result   &result)
{
    Step s;
    s.step_id = step_id;
    const auto &a = *analysis.geometry;

    if (request.operation == FE::Operation::Diameter || request.operation == FE::Operation::MoveHole) {
        s.kind = (request.operation == FE::Operation::Diameter) ? StepKind::ResizeHoles : StepKind::MoveHoles;
        s.diameter_mode = request.diameter_mode;
        s.value = request.value;
        s.local_direction = request.direction.squaredNorm() > 1e-16 ? to_local_dir(a, request.direction) : Vec3d::Zero();
        s.opposite = request.opposite;

        std::vector<std::shared_ptr<const FE::Hole>> holes;
        if (request.use_batch_targets)
            holes = request.target_holes;
        else if (request.hole)
            holes.push_back(request.hole);

        for (size_t hi = 0; hi < holes.size(); ++hi) {
            const FE::Hole &h = *holes[hi];
            HoleTargetSpec ht;
            ht.local_center = to_local_pt(a, h.center);
            ht.local_axis   = to_local_dir(a, h.profile.segments.empty() ? h.axis : h.profile.oriented_axis);
            ht.opening_count = h.profile.opening_count;
            ht.total_depth   = h.profile.total_depth;
            ht.before_diameters = h.diameters;
            if (hi < result.edited_holes.size()) {
                ht.after_diameters       = result.edited_holes[hi].new_diameters;
                ht.expected_after_center = result.edited_holes[hi].new_center;
            } else {
                ht.after_diameters       = h.diameters;
                ht.expected_after_center = ht.local_center;
            }
            if (s.kind == StepKind::ResizeHoles) {
                ht.stage_deltas.resize(ht.before_diameters.size(), 0.);
                for (size_t si = 0; si < ht.before_diameters.size() && si < ht.after_diameters.size(); ++si)
                    ht.stage_deltas[si] = ht.after_diameters[si] - ht.before_diameters[si];
            } else if (hi == 0) {
                s.local_displacement = ht.expected_after_center - ht.local_center;
            }
            s.hole_targets.push_back(std::move(ht));
        }
        s.summary = (s.kind == StepKind::ResizeHoles) ? build_resize_summary(s) : build_move_summary(s);
        return s;
    }

    s.kind           = StepKind::FaceEdit;
    s.face_operation = request.operation;
    s.offset_axis    = request.offset_axis;
    s.local_direction = request.direction.squaredNorm() > 1e-16 ? to_local_dir(a, request.direction) : Vec3d::Zero();
    s.value           = request.value;
    s.feature_angle   = request.feature_angle;
    s.opposite        = request.opposite;
    s.follow_chamfers = request.follow_chamfers;

    for (int pid : request.patches) {
        PatchTargetSpec pt = make_patch_spec(analysis, pid);
        for (const FE::EditedPlaneMap &ep : result.edited_planes) {
            if (ep.old_patch == pid) {
                const Vec3d shift = ep.new_origin - ep.old_origin;
                pt.expected_after_normal   = ep.new_normal.norm() > 1e-12 ? Vec3d(ep.new_normal.normalized()) : pt.local_normal;
                pt.expected_after_centroid = pt.local_centroid + shift;
                break;
            }
        }
        s.patch_targets.push_back(std::move(pt));
    }
    if (request.reference_patch >= 0)
        s.reference_patch = make_patch_spec(analysis, request.reference_patch);
    if (request.edge) {
        EdgeTargetSpec hinge;
        hinge.kind = EF::Kind::Straight;
        hinge.local_p1 = to_local_pt(a, a.mesh.vertices[size_t((*request.edge)[0])]);
        hinge.local_p2 = to_local_pt(a, a.mesh.vertices[size_t((*request.edge)[1])]);
        hinge.length_or_radius = (a.mesh.vertices[size_t((*request.edge)[1])] -
                                  a.mesh.vertices[size_t((*request.edge)[0])]).norm();
        s.hinge_edge = hinge;
    }
    s.summary = build_face_summary(s);
    return s;
}

Step make_edge_finish_step(
    uint32_t                        step_id,
    const EF::Analysis             &analysis,
    const std::vector<size_t>      &selected_edges,
    EF::Operation                   operation,
    double                          size,
    double                          reference_wall,
    const EF::BedContactSelection  *bed_selection,
    bool                            include_bed_rims)
{
    Step s;
    s.step_id        = step_id;
    s.edge_operation = operation;
    s.finish_size    = size;
    s.reference_wall = reference_wall;

    std::set<size_t> sel_set(selected_edges.begin(), selected_edges.end());
    if (bed_selection && bed_selection->status == EF::BedContactStatus::Ok) {
        s.kind = StepKind::BedBottomFinish;
        s.include_bed_rims = include_bed_rims;
        if (!bed_selection->bed_patches.empty()) {
            const int bp = bed_selection->bed_patches.front();
            if (bp >= 0 && size_t(bp) < analysis.patch_normals.size())
                s.local_bed_normal = to_local_normal(analysis, analysis.patch_normals[size_t(bp)]);
        }
        bool any_outer_selected = false;
        for (size_t eid : bed_selection->outer_contour_edges) {
            if (sel_set.count(eid))
                any_outer_selected = true;
            else if (eid < analysis.edges.size())
                s.excluded_edges.push_back(make_edge_spec(analysis, analysis.edges[eid]));
        }
        s.include_bed_outer = any_outer_selected;
        for (size_t eid : bed_selection->inner_hole_rims) {
            if (eid >= analysis.edges.size())
                continue;
            if (sel_set.count(eid))
                s.edge_targets.push_back(make_edge_spec(analysis, analysis.edges[eid]));
            else
                s.excluded_edges.push_back(make_edge_spec(analysis, analysis.edges[eid]));
        }
        // Preserve any extra non-bed edges the user also selected.
        std::set<size_t> bed_all(bed_selection->outer_contour_edges.begin(), bed_selection->outer_contour_edges.end());
        bed_all.insert(bed_selection->inner_hole_rims.begin(), bed_selection->inner_hole_rims.end());
        for (size_t eid : selected_edges) {
            if (eid < analysis.edges.size() && !bed_all.count(eid))
                s.edge_targets.push_back(make_edge_spec(analysis, analysis.edges[eid]));
        }
    } else {
        s.kind = StepKind::ExplicitEdges;
        for (size_t eid : selected_edges) {
            if (eid < analysis.edges.size())
                s.edge_targets.push_back(make_edge_spec(analysis, analysis.edges[eid]));
        }
    }
    s.summary = build_edge_summary(s);
    return s;
}

// ============================================================================
// Safe Replay Engine (all 6 review.md counterexample defenses)
// ============================================================================
ReplayResult replay(
    const indexed_triangle_set &fresh_mesh,
    const StepTopology         *fresh_step_topo,
    const Transform3d          &world_pose,
    const std::vector<Step>    &steps,
    const EF::Cancelled        &cancelled)
{
    return replay_tree(fresh_mesh, fresh_step_topo, world_pose, steps, cancelled, nullptr);
}

bool edit_parameter(Step &s, size_t stage, double value)
{
    if (!std::isfinite(value) || s.suppressed)
        return false;
    switch (s.kind) {
    case StepKind::ExplicitEdges:
    case StepKind::BedBottomFinish:
        if (value <= 0.) return false;
        s.finish_size = value;
        s.summary = build_edge_summary(s);
        break;
    case StepKind::ResizeHoles: {
        if (s.hole_targets.empty()) return false;
        const bool delta = s.diameter_mode == FE::DiameterEditMode::DeltaOffset;
        for (const auto &h : s.hole_targets) {
            if (stage >= h.before_diameters.size() || h.before_diameters.size() != h.after_diameters.size() ||
                h.stage_deltas.size() != h.before_diameters.size())
                return false;
            const double d = delta ? h.before_diameters[stage] + value : value;
            if (!std::isfinite(d) || d <= 0.) return false;
        }
        for (auto &h : s.hole_targets) {
            h.after_diameters[stage] = delta ? h.before_diameters[stage] + value : value;
            h.stage_deltas[stage] = delta ? value : value - h.before_diameters[stage];
        }
        s.summary = build_resize_summary(s);
        break;
    }
    case StepKind::MoveHoles:
        if (stage >= 3 || s.hole_targets.empty()) return false;
        s.local_displacement[int(stage)] = value;
        for (auto &h : s.hole_targets)
            h.expected_after_center = h.local_center + s.local_displacement;
        s.summary = build_move_summary(s);
        break;
    case StepKind::FaceEdit:
        if (s.face_operation == FE::Operation::Rotate && std::abs(value) >= 180.) return false;
        if (s.face_operation == FE::Operation::Translate && stage == 1)
            s.feature_angle = value;
        else
            s.value = value;
        s.summary = build_face_summary(s);
        break;
    default: return false;
    }
    return true;
}

ReplayResult replay_tree(const indexed_triangle_set &fresh_mesh, const StepTopology *fresh_step_topo,
    const Transform3d &world_pose, const std::vector<Step> &steps, const EF::Cancelled &cancelled, Step *edited,
    std::atomic<size_t> *progress, size_t offset, const ReplayZones *initial_zones)
{
    ReplayResult out;
    out.mesh = fresh_mesh;
    if (fresh_step_topo && fresh_step_topo->matches_mesh(fresh_mesh))
        out.step_topology = std::make_shared<StepTopology>(*fresh_step_topo);

    std::vector<FailedZone> failed_zones;
    std::vector<FailedZone> suppressed_zones;
    if (initial_zones) {
        failed_zones     = initial_zones->failed_zones;
        suppressed_zones = initial_zones->suppressed_zones;
    }
    auto push_hole_failed_zone = [&](uint32_t step_id, const HoleTargetSpec &ht) {
        const double rad = hole_zone_radius(ht);
        const Vec3d ax = ht.local_axis.norm() > 1e-12 ? Vec3d(ht.local_axis.normalized()) : Vec3d::Zero();
        const double ext = std::max(rad, ht.total_depth + 0.5);
        failed_zones.push_back({step_id, ht.local_center, ax, rad, ext});
        if ((ht.expected_after_center - ht.local_center).norm() > 1e-4)
            failed_zones.push_back({step_id, ht.expected_after_center, ax, rad, ext});
    };

    for (const Step &step : steps) {
        if (cancelled && cancelled()) {
            out.cancelled = true;
            out.has_issues = true;
            break;
        }
        if (progress)
            progress->store(offset + out.reports.size() + 1);
        ReplayStepReport rep;
        rep.step_id = step.step_id;
        rep.kind    = step.kind;
        rep.summary = step.summary;

        // SolidWorks-style suppressed step: skip execution and mark affected regions so true downstream
        // dependents report BlockedByDependency and automatically recover when unsuppressed.
        if (step.suppressed) {
            rep.overall_status = TargetStatus::Suppressed;
            rep.reason = "Step is suppressed.";
            if (step.kind == StepKind::MoveHoles) {
                for (const auto &ht : step.hole_targets) {
                    const double rad = hole_zone_radius(ht);
                    const Vec3d ax = ht.local_axis.norm() > 1e-12 ? Vec3d(ht.local_axis.normalized()) : Vec3d::Zero();
                    const double ext = std::max(rad, ht.total_depth + 0.5);
                    if ((ht.expected_after_center - ht.local_center).norm() > 1e-4)
                        failed_zones.push_back({step.step_id, ht.expected_after_center, ax, rad, ext});
                    suppressed_zones.push_back({step.step_id, ht.local_center, ax, rad, ext});
                }
            } else if (step.kind == StepKind::ResizeHoles) {
                for (const auto &ht : step.hole_targets) {
                    const double rad = hole_zone_radius(ht);
                    const Vec3d ax = ht.local_axis.norm() > 1e-12 ? Vec3d(ht.local_axis.normalized()) : Vec3d::Zero();
                    const double ext = std::max(rad, ht.total_depth + 0.5);
                    suppressed_zones.push_back({step.step_id, ht.local_center, ax, rad, ext});
                }
            } else if (step.kind == StepKind::FaceEdit) {
                for (const auto &pt : step.patch_targets) {
                    const double rad = std::max(1.0, 0.5 * std::sqrt(pt.area));
                    suppressed_zones.push_back({step.step_id, pt.local_centroid, Vec3d::Zero(), rad, 0.});
                    if ((pt.expected_after_centroid - pt.local_centroid).norm() > 1e-4)
                        suppressed_zones.push_back({step.step_id, pt.expected_after_centroid, Vec3d::Zero(), rad, 0.});
                }
            }
            out.reports.push_back(std::move(rep));
            continue;
        }

        // --------------------------------------------------------------------
        // 1. ResizeHoles & MoveHoles
        // --------------------------------------------------------------------
        if (step.kind == StepKind::ResizeHoles || step.kind == StepKind::MoveHoles) {
            if (step.hole_targets.empty()) {
                rep.overall_status = TargetStatus::SkippedMissing;
                rep.reason = "No confirmed hole targets recorded in recipe step.";
                ++out.skipped_count;
                out.has_issues = true;
                out.reports.push_back(std::move(rep));
                continue;
            }
            auto fe_a = FE::analyze(out.mesh, world_pose.linear(), cancelled, out.step_topology.get());
            if (!fe_a) {
                rep.overall_status = TargetStatus::FailedGeometry;
                rep.reason = "Mesh failed face-edit analysis.";
                for (const auto &ht : step.hole_targets)
                    push_hole_failed_zone(step.step_id, ht);
                ++out.skipped_count;
                out.has_issues = true;
                out.reports.push_back(std::move(rep));
                continue;
            }
            const auto &a = *fe_a->geometry;
            const auto all_holes = FE::find_all_holes(*fe_a, cancelled);

            struct ActionItem {
                size_t spec_idx = 0;
                std::shared_ptr<FE::Hole> hole;
            };
            std::vector<ActionItem> actionable;
            std::set<const FE::Hole*> claimed_holes;

            size_t step_applied = 0, step_satisfied = 0, step_skipped = 0;
            for (size_t ti = 0; ti < step.hole_targets.size(); ++ti) {
                const HoleTargetSpec &ht = step.hole_targets[ti];
                ReplayTargetReport tr;
                tr.description = "Hole #" + std::to_string(ti + 1) +
                                 " (" + format_mm(ht.local_center.x()) + ", " +
                                 format_mm(ht.local_center.y()) + ", " +
                                 format_mm(ht.local_center.z()) + ")";

                // Defense 4: Dependency blocking against earlier failed/skipped zones.
                if (is_in_failed_zone(ht.local_center, failed_zones) ||
                    (step.kind == StepKind::MoveHoles && is_in_failed_zone(ht.expected_after_center, failed_zones))) {
                    tr.status = TargetStatus::BlockedByDependency;
                    tr.reason = "Blocked by an earlier failed or skipped step in the same region.";
                    push_hole_failed_zone(step.step_id, ht);
                    ++step_skipped;
                    rep.targets.push_back(std::move(tr));
                    continue;
                }

                const bool allow_opp_axis = (ht.opening_count == 2);
                const double pos_tol = std::max(0.15, 8. * a.tolerance);
                const double diam_tol = std::max(0.015, 4. * a.tolerance);
                const double depth_tol = std::max(0.05, 6. * a.tolerance);
                const double axial_tol = (ht.opening_count == 2)
                    ? (ht.total_depth + pos_tol)
                    : std::max(pos_tol, 0.25 * ht.total_depth);

                if (step.kind == StepKind::ResizeHoles) {
                    // Locate hole(s) by coaxial local_center + local_axis + opening count + depth.
                    std::vector<std::shared_ptr<FE::Hole>> nearby;
                    for (const auto &h : all_holes) {
                        if (!h || claimed_holes.count(h.get()))
                            continue;
                        if (h->profile.opening_count != ht.opening_count)
                            continue;
                        if (std::abs(h->profile.total_depth - ht.total_depth) > depth_tol)
                            continue;
                        const Vec3d h_center = to_local_pt(a, h->center);
                        const Vec3d h_axis = to_local_dir(a, h->profile.segments.empty() ? h->axis : h->profile.oriented_axis);
                        if (!axes_aligned(h_axis, ht.local_axis, allow_opp_axis))
                            continue;
                        const Vec3d ax_u = ht.local_axis.normalized();
                        const double rdist = radial_axis_distance(h_center, ht.local_center, ax_u);
                        const double adist = std::abs((h_center - ht.local_center).dot(ax_u));
                        if (rdist <= pos_tol && adist <= axial_tol)
                            nearby.push_back(h);
                    }
                    if (nearby.empty()) {
                        if (is_in_failed_zone(ht.local_center, suppressed_zones)) {
                            tr.status = TargetStatus::BlockedByDependency;
                            tr.reason = "Blocked by a suppressed upstream step.";
                        } else {
                            tr.status = TargetStatus::SkippedMissing;
                            tr.reason = "Target hole was not found on the reloaded model.";
                        }
                        push_hole_failed_zone(step.step_id, ht);
                        ++step_skipped;
                    } else if (nearby.size() > 1) {
                        tr.status = TargetStatus::SkippedAmbiguous;
                        tr.reason = "Multiple candidate holes match this location.";
                        push_hole_failed_zone(step.step_id, ht);
                        ++step_skipped;
                    } else {
                        const auto &cand = nearby.front();
                        const bool exact_cad = cand->profile.has_exact_cad;
                        const double check_tol = exact_cad ? 5e-3 : diam_tol;
                        const double err_before = diameter_match_error(cand->diameters, ht.before_diameters, allow_opp_axis);
                        const double err_after  = diameter_match_error(cand->diameters, ht.after_diameters, allow_opp_axis);
                        const bool match_before = err_before <= check_tol;
                        const bool match_after  = err_after <= check_tol;
                        const bool noop_step    = diameter_match_error(ht.before_diameters, ht.after_diameters, allow_opp_axis) <= 1e-6;

                        if (noop_step && (match_before || match_after)) {
                            tr.status = TargetStatus::AlreadySatisfied;
                            tr.reason = "Target hole already matches requested diameter.";
                            ++step_satisfied;
                        } else if (match_after && (!match_before || err_after + 1e-4 < err_before)) {
                            // Defense 1: Upstream already applied this compensation — do NOT double-compensate!
                            tr.status = TargetStatus::AlreadySatisfied;
                            tr.reason = "Hole already matches target post-edit diameter; skipped to prevent double compensation.";
                            ++step_satisfied;
                        } else if (match_before && !match_after) {
                            claimed_holes.insert(cand.get());
                            actionable.push_back({ti, cand});
                            tr.status = TargetStatus::Applied;
                        } else if (match_before && match_after) {
                            tr.status = TargetStatus::SkippedAmbiguous;
                            tr.reason = "Hole diameter falls within tolerance of both before and after values; manual review required.";
                            push_hole_failed_zone(step.step_id, ht);
                            ++step_skipped;
                        } else {
                            if (is_in_failed_zone(ht.local_center, suppressed_zones)) {
                                tr.status = TargetStatus::BlockedByDependency;
                                tr.reason = "Blocked by a suppressed upstream step.";
                            } else {
                                tr.status = TargetStatus::SkippedSpecChanged;
                                tr.reason = "Hole diameter changed on the reloaded model and matches neither before nor after spec.";
                            }
                            push_hole_failed_zone(step.step_id, ht);
                            ++step_skipped;
                        }
                    }
                } else {
                    // MoveHoles: distinguish before center vs expected_after_center!
                    std::vector<std::shared_ptr<FE::Hole>> at_before, at_after;
                    for (const auto &h : all_holes) {
                        if (!h || claimed_holes.count(h.get()))
                            continue;
                        if (h->profile.opening_count != ht.opening_count ||
                            std::abs(h->profile.total_depth - ht.total_depth) > depth_tol)
                            continue;
                        const Vec3d h_center = to_local_pt(a, h->center);
                        const Vec3d h_axis = to_local_dir(a, h->profile.segments.empty() ? h->axis : h->profile.oriented_axis);
                        if (!axes_aligned(h_axis, ht.local_axis, allow_opp_axis))
                            continue;
                        if (diameter_match_error(h->diameters, ht.before_diameters, allow_opp_axis) > diam_tol)
                            continue;
                        const Vec3d ax_u = ht.local_axis.normalized();
                        if (radial_axis_distance(h_center, ht.local_center, ax_u) <= pos_tol &&
                            std::abs((h_center - ht.local_center).dot(ax_u)) <= axial_tol)
                            at_before.push_back(h);
                        else if (radial_axis_distance(h_center, ht.expected_after_center, ax_u) <= pos_tol &&
                                 std::abs((h_center - ht.expected_after_center).dot(ax_u)) <= axial_tol)
                            at_after.push_back(h);
                    }
                    if (!at_after.empty() && at_before.empty()) {
                        tr.status = TargetStatus::AlreadySatisfied;
                        tr.reason = "Hole already resides at the post-move position.";
                        ++step_satisfied;
                    } else if (at_before.size() == 1 && at_after.empty()) {
                        claimed_holes.insert(at_before.front().get());
                        actionable.push_back({ti, at_before.front()});
                        tr.status = TargetStatus::Applied;
                    } else if (at_before.empty()) {
                        if (is_in_failed_zone(ht.local_center, suppressed_zones)) {
                            tr.status = TargetStatus::BlockedByDependency;
                            tr.reason = "Blocked by a suppressed upstream step.";
                        } else {
                            tr.status = TargetStatus::SkippedMissing;
                            tr.reason = "Target hole to move was not found at its recorded location.";
                        }
                        push_hole_failed_zone(step.step_id, ht);
                        ++step_skipped;
                    } else {
                        tr.status = TargetStatus::SkippedAmbiguous;
                        tr.reason = "Ambiguous match between original and moved hole positions.";
                        push_hole_failed_zone(step.step_id, ht);
                        ++step_skipped;
                    }
                }
                rep.targets.push_back(std::move(tr));
            }

            // Defense 3: Never invoke edit on empty actionable set.
            if (!actionable.empty()) {
                if (step.kind == StepKind::ResizeHoles) {
                    // Check if all actionable targets share identical stage_deltas (single atomic edit!)
                    const auto &first_spec = step.hole_targets[actionable.front().spec_idx];
                    bool same_deltas = !first_spec.stage_deltas.empty();
                    for (size_t ai = 1; ai < actionable.size() && same_deltas; ++ai) {
                        const auto &ds = step.hole_targets[actionable[ai].spec_idx].stage_deltas;
                        if (ds.size() != first_spec.stage_deltas.size()) {
                            same_deltas = false;
                            break;
                        }
                        for (size_t k = 0; k < ds.size(); ++k)
                            if (std::abs(ds[k] - first_spec.stage_deltas[k]) > 1e-6)
                                same_deltas = false;
                    }

                    FE::Result res;
                    bool tried_batch = false;
                    if (same_deltas) {
                        tried_batch = true;
                        FE::Request req;
                        req.operation         = FE::Operation::Diameter;
                        req.use_batch_targets = true;
                        req.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
                        req.diameter_deltas   = first_spec.stage_deltas;
                        for (const auto &ai : actionable)
                            req.target_holes.push_back(ai.hole);
                        res = FE::edit(*fe_a, req, cancelled);
                    }

                    if (tried_batch && res.error == FE::Error::None) {
                        out.step_topology = remap_topo_after_fe(out.step_topology, res.mesh, res);
                        out.mesh = std::move(res.mesh);
                        out.any_mesh_modified = true;
                        out.edited_holes.insert(out.edited_holes.end(), res.edited_holes.begin(), res.edited_holes.end());
                        step_applied += actionable.size();
                    } else if (tried_batch && res.error == FE::Error::Cancelled) {
                        out.cancelled = true;
                        out.has_issues = true;
                        break;
                    } else {
                        // Fall back to executing actionable targets independently with individual validation.
                        for (const auto &ai : actionable) {
                            const HoleTargetSpec &ht = step.hole_targets[ai.spec_idx];
                            auto cur_fe = FE::analyze(out.mesh, world_pose.linear(), cancelled, out.step_topology.get());
                            if (!cur_fe) {
                                rep.targets[ai.spec_idx].status = TargetStatus::FailedGeometry;
                                rep.targets[ai.spec_idx].reason = "Re-analysis failed during hole resize.";
                                push_hole_failed_zone(step.step_id, ht);
                                ++step_skipped;
                                continue;
                            }
                            const auto cur_holes = FE::find_all_holes(*cur_fe, cancelled);
                            std::shared_ptr<FE::Hole> target_h;
                            const Vec3d ax_u = ht.local_axis.normalized();
                            for (const auto &ch : cur_holes) {
                                const Vec3d hc = to_local_pt(*cur_fe->geometry, ch->center);
                                if (radial_axis_distance(hc, ht.local_center, ax_u) <= std::max(0.15, 8. * cur_fe->geometry->tolerance) &&
                                    ch->diameters.size() == ht.after_diameters.size()) {
                                    target_h = ch;
                                    break;
                                }
                            }
                            if (!target_h) {
                                rep.targets[ai.spec_idx].status = TargetStatus::SkippedMissing;
                                rep.targets[ai.spec_idx].reason = "Target hole disappeared during sequential resize.";
                                push_hole_failed_zone(step.step_id, ht);
                                ++step_skipped;
                                continue;
                            }
                            FE::Request one;
                            one.operation         = FE::Operation::Diameter;
                            one.use_batch_targets = true;
                            one.target_holes      = {target_h};
                            if (step.diameter_mode == FE::DiameterEditMode::DeltaOffset && !ht.stage_deltas.empty()) {
                                one.diameter_mode   = FE::DiameterEditMode::DeltaOffset;
                                one.diameter_deltas = ht.stage_deltas;
                            } else {
                                one.diameter_mode    = FE::DiameterEditMode::TargetDiameter;
                                one.diameter_targets = ht.after_diameters;
                            }
                            FE::Result one_res = FE::edit(*cur_fe, one, cancelled);
                            if (one_res.error == FE::Error::None) {
                                out.step_topology = remap_topo_after_fe(out.step_topology, one_res.mesh, one_res);
                                out.mesh = std::move(one_res.mesh);
                                out.any_mesh_modified = true;
                                out.edited_holes.insert(out.edited_holes.end(), one_res.edited_holes.begin(), one_res.edited_holes.end());
                                ++step_applied;
                            } else if (one_res.error == FE::Error::Cancelled) {
                                out.cancelled = true;
                                out.has_issues = true;
                                break;
                            } else {
                                rep.targets[ai.spec_idx].status = TargetStatus::FailedGeometry;
                                rep.targets[ai.spec_idx].reason = "Hole resize failed geometric validation.";
                                push_hole_failed_zone(step.step_id, ht);
                                ++step_skipped;
                            }
                        }
                    }
                } else {
                    // MoveHoles: execute single-hole batch move using local_displacement converted to work space.
                    FE::Request req;
                    req.operation         = FE::Operation::MoveHole;
                    req.use_batch_targets = true;
                    const Vec3d work_disp = a.from_work.inverse() * step.local_displacement;
                    req.value             = work_disp.norm();
                    req.direction         = req.value > 1e-12 ? Vec3d(work_disp / req.value) : Vec3d::UnitX();
                    for (const auto &ai : actionable)
                        req.target_holes.push_back(ai.hole);
                    FE::Result res = FE::edit(*fe_a, req, cancelled);
                    if (res.error == FE::Error::None) {
                        out.step_topology = remap_topo_after_fe(out.step_topology, res.mesh, res);
                        out.mesh = std::move(res.mesh);
                        out.any_mesh_modified = true;
                        out.edited_holes.insert(out.edited_holes.end(), res.edited_holes.begin(), res.edited_holes.end());
                        step_applied += actionable.size();
                    } else if (res.error == FE::Error::Cancelled) {
                        out.cancelled = true;
                        out.has_issues = true;
                        break;
                    } else {
                        for (const auto &ai : actionable) {
                            rep.targets[ai.spec_idx].status = TargetStatus::FailedGeometry;
                            rep.targets[ai.spec_idx].reason = "Hole move failed geometric validation.";
                            push_hole_failed_zone(step.step_id, step.hole_targets[ai.spec_idx]);
                            ++step_skipped;
                        }
                    }
                }
            }

            if (step_skipped > 0) {
                rep.overall_status = step_applied > 0 ? TargetStatus::Applied : rep.targets.front().status;
                if (step_applied == 0) {
                    // Prefer reporting the first non-satisfied issue as overall status.
                    for (const auto &tr : rep.targets) {
                        if (tr.status != TargetStatus::Applied && tr.status != TargetStatus::AlreadySatisfied) {
                            rep.overall_status = tr.status;
                            rep.reason = tr.reason;
                            break;
                        }
                    }
                } else {
                    rep.reason = "Applied " + std::to_string(step_applied) + " target(s), skipped " + std::to_string(step_skipped) + ".";
                }
                ++out.skipped_count;
                out.has_issues = true;
                if (step_applied > 0) ++out.applied_count;
            } else if (step_applied > 0) {
                rep.overall_status = TargetStatus::Applied;
                ++out.applied_count;
            } else {
                rep.overall_status = TargetStatus::AlreadySatisfied;
                rep.reason = "All targets already satisfy the requested state.";
                ++out.satisfied_count;
            }
            out.reports.push_back(std::move(rep));
            continue;
        }

        // --------------------------------------------------------------------
        // 2. FaceEdit (Offset / Align / Rotate / Translate)
        // --------------------------------------------------------------------
        if (step.kind == StepKind::FaceEdit) {
            if (step.patch_targets.empty()) {
                rep.overall_status = TargetStatus::SkippedMissing;
                rep.reason = "No face patch targets recorded.";
                ++out.skipped_count;
                out.has_issues = true;
                out.reports.push_back(std::move(rep));
                continue;
            }
            auto fe_a = FE::analyze(out.mesh, world_pose.linear(), cancelled, out.step_topology.get());
            if (!fe_a) {
                rep.overall_status = TargetStatus::FailedGeometry;
                rep.reason = "Mesh failed face-edit analysis.";
                ++out.skipped_count;
                out.has_issues = true;
                out.reports.push_back(std::move(rep));
                continue;
            }
            bool blocked = false;
            for (const auto &pt : step.patch_targets) {
                if (is_in_failed_zone(pt.local_centroid, failed_zones)) {
                    blocked = true;
                    break;
                }
            }
            if (blocked) {
                rep.overall_status = TargetStatus::BlockedByDependency;
                rep.reason = "Blocked by an earlier failed or skipped step in the same region.";
                ++out.skipped_count;
                out.has_issues = true;
                out.reports.push_back(std::move(rep));
                continue;
            }

            std::vector<int> matched_before, matched_after;
            bool any_ambig = false;
            for (const auto &pt : step.patch_targets) {
                bool amb = false;
                const int pb = match_patch_spec(*fe_a, pt, &amb, false);
                if (amb) any_ambig = true;
                if (pb >= 0) matched_before.push_back(pb);
                if ((pt.expected_after_centroid - pt.local_centroid).norm() > 1e-4) {
                    const int pa = match_patch_spec(*fe_a, pt, &amb, true);
                    if (pa >= 0) matched_after.push_back(pa);
                }
            }
            if (any_ambig) {
                rep.overall_status = TargetStatus::SkippedAmbiguous;
                rep.reason = "Multiple candidate faces match this step.";
                ++out.skipped_count;
                out.has_issues = true;
                out.reports.push_back(std::move(rep));
                continue;
            }
            if (matched_before.size() != step.patch_targets.size()) {
                if (matched_after.size() == step.patch_targets.size()) {
                    rep.overall_status = TargetStatus::AlreadySatisfied;
                    rep.reason = "Face already lies at the post-edit position.";
                    ++out.satisfied_count;
                } else {
                    bool hit_suppressed = false;
                    for (const auto &pt : step.patch_targets)
                        if (is_in_failed_zone(pt.local_centroid, suppressed_zones))
                            hit_suppressed = true;
                    rep.overall_status = hit_suppressed ? TargetStatus::BlockedByDependency : TargetStatus::SkippedMissing;
                    rep.reason = hit_suppressed
                        ? "Blocked by a suppressed upstream step."
                        : "Target face could not be matched uniquely on the reloaded model.";
                    for (const auto &pt : step.patch_targets)
                        failed_zones.push_back({step.step_id, pt.local_centroid, Vec3d::Zero(), std::max(1.0, 0.5 * std::sqrt(pt.area)), 0.});
                    ++out.skipped_count;
                    out.has_issues = true;
                }
                out.reports.push_back(std::move(rep));
                continue;
            }

            FE::Request req;
            req.operation       = step.face_operation;
            req.offset_axis     = step.offset_axis;
            req.patches         = matched_before;
            req.direction       = step.local_direction.squaredNorm() > 1e-16 ? to_work_dir(*fe_a->geometry, step.local_direction) : Vec3d::Zero();
            req.value           = step.value;
            req.feature_angle   = step.feature_angle;
            req.opposite        = step.opposite;
            req.follow_chamfers = step.follow_chamfers;

            if (step.reference_patch) {
                bool ref_amb = false;
                const int rp = match_patch_spec(*fe_a, *step.reference_patch, &ref_amb, false);
                if (rp < 0) {
                    rep.overall_status = ref_amb ? TargetStatus::SkippedAmbiguous : TargetStatus::SkippedMissing;
                    rep.reason = "Reference face could not be matched uniquely.";
                    ++out.skipped_count;
                    out.has_issues = true;
                    out.reports.push_back(std::move(rep));
                    continue;
                }
                req.reference_patch = rp;
            }

            if (step.hinge_edge && !matched_before.empty()) {
                const Vec3d hp1 = step.hinge_edge->local_p1;
                const Vec3d hp2 = step.hinge_edge->local_p2;
                const Vec3d hvec = hp2 - hp1;
                const double hlen = hvec.norm();
                std::optional<std::array<int, 2>> matched_hinge;
                if (hlen > 1e-6) {
                    const Vec3d hdir = hvec / hlen;
                    const double line_tol = std::max(0.15, 0.02 * hlen);
                    double best_score = std::numeric_limits<double>::infinity();
                    const auto &ef_geom = *fe_a->geometry;
                    const auto &target_patch = fe_a->patches[size_t(matched_before.front())];
                    for (const auto &loop : target_patch.loops) {
                        for (const FE::BoundaryEdge &be : loop) {
                            const Vec3d v0 = to_local_pt(ef_geom, ef_geom.mesh.vertices[size_t(be.from)]);
                            const Vec3d v1 = to_local_pt(ef_geom, ef_geom.mesh.vertices[size_t(be.to)]);
                            const Vec3d ev = v1 - v0;
                            const double elen = ev.norm();
                            if (elen <= 1e-6)
                                continue;
                            const double dir_dot = (ev / elen).dot(hdir);
                            if (std::abs(dir_dot) < 0.998)
                                continue;
                            const Vec3d r0 = v0 - hp1;
                            const Vec3d r1 = v1 - hp1;
                            const double t0 = r0.dot(hdir);
                            const double t1 = r1.dot(hdir);
                            const double d0 = (r0 - t0 * hdir).norm();
                            const double d1 = (r1 - t1 * hdir).norm();
                            const double max_d = std::max(d0, d1);
                            if (max_d > line_tol)
                                continue;
                            if (std::max(t0, t1) < -line_tol || std::min(t0, t1) > hlen + line_tol)
                                continue;
                            // Prefer closest collinear edge (and longer segment if subdivided).
                            const double score = max_d * 10.0 - std::min(elen, hlen) * 1e-3;
                            if (score < best_score) {
                                best_score = score;
                                matched_hinge = (dir_dot >= 0.)
                                    ? std::array<int, 2>{be.from, be.to}
                                    : std::array<int, 2>{be.to, be.from};
                            }
                        }
                    }
                }
                if (!matched_hinge) {
                    rep.overall_status = TargetStatus::SkippedMissing;
                    rep.reason = "Hinge edge could not be matched on the target face.";
                    for (const auto &pt : step.patch_targets)
                        failed_zones.push_back({step.step_id, pt.local_centroid, Vec3d::Zero(), std::max(1.0, 0.5 * std::sqrt(pt.area)), 0.});
                    ++out.skipped_count;
                    out.has_issues = true;
                    out.reports.push_back(std::move(rep));
                    continue;
                }
                req.edge = *matched_hinge;
            }

            FE::Result res = FE::edit(*fe_a, req, cancelled);
            if (res.error == FE::Error::None) {
                if (edited && edited->step_id == step.step_id)
                    edited->patch_targets = make_face_edit_step(step.step_id, *fe_a, req, res).patch_targets;
                out.step_topology = remap_topo_after_fe(out.step_topology, res.mesh, res);
                out.mesh = std::move(res.mesh);
                out.any_mesh_modified = true;
                out.edited_holes.insert(out.edited_holes.end(), res.edited_holes.begin(), res.edited_holes.end());
                rep.overall_status = TargetStatus::Applied;
                ++out.applied_count;
            } else if (res.error == FE::Error::Cancelled) {
                out.cancelled = true;
                out.has_issues = true;
                break;
            } else {
                rep.overall_status = TargetStatus::FailedGeometry;
                rep.reason = "Face edit failed geometric validation.";
                for (const auto &pt : step.patch_targets)
                    failed_zones.push_back({step.step_id, pt.local_centroid, Vec3d::Zero(), std::max(1.0, 0.5 * std::sqrt(pt.area)), 0.});
                ++out.skipped_count;
                out.has_issues = true;
            }
            out.reports.push_back(std::move(rep));
            continue;
        }

        // --------------------------------------------------------------------
        // 3. BedBottomFinish & ExplicitEdges
        // --------------------------------------------------------------------
        auto ef_a = EF::analyze(out.mesh, world_pose.linear(), cancelled, true, out.step_topology.get());
        if (!ef_a) {
            rep.overall_status = TargetStatus::FailedGeometry;
            rep.reason = "Mesh failed edge-finish analysis.";
            ++out.skipped_count;
            out.has_issues = true;
            out.reports.push_back(std::move(rep));
            continue;
        }

        std::vector<size_t> selected_ids;
        std::set<size_t> selected_set;
        size_t missing_targets = 0;

        if (step.kind == StepKind::BedBottomFinish) {
            // Defense 5: Orientation lock — NEVER silently switch bed face when part is flipped or rotated!
            // World normal (0,0,-1) mapped into volume-local normal space is linear^T * (0,0,-1).
            const Vec3d exact_local_bed_normal = (world_pose.linear().transpose() * (-Vec3d::UnitZ())).normalized();
            if (!axes_aligned(exact_local_bed_normal, step.local_bed_normal, false, 0.995)) {
                rep.overall_status = TargetStatus::SkippedAmbiguous;
                rep.reason = "Part orientation changed relative to the build plate; refusing to switch bed face automatically.";
                ++out.skipped_count;
                out.has_issues = true;
                out.reports.push_back(std::move(rep));
                continue;
            }

            const EF::BedContactSelection bed = EF::analyze_bed_contact_edges(*ef_a, world_pose);
            if (bed.status != EF::BedContactStatus::Ok) {
                rep.overall_status = TargetStatus::SkippedMissing;
                rep.reason = "No valid flat bed-contact face detected on the reloaded model.";
                ++out.skipped_count;
                out.has_issues = true;
                out.reports.push_back(std::move(rep));
                continue;
            }

            if (step.include_bed_outer) {
                for (size_t eid : bed.outer_contour_edges) {
                    if (!edge_matches_any_spec(*ef_a, eid, step.excluded_edges) && selected_set.insert(eid).second)
                        selected_ids.push_back(eid);
                }
            }
            // Only re-apply confirmed bed rims / explicit extra edges (never re-adding excluded or new rims!).
            for (const EdgeTargetSpec &et : step.edge_targets) {
                if (et.kind == EF::Kind::Rim && is_in_failed_zone(et.local_p1, failed_zones)) {
                    ++missing_targets;
                    rep.targets.push_back({"Rim", TargetStatus::BlockedByDependency, "Blocked by an earlier failed step."});
                    continue;
                }
                const auto matched = match_edge_spec(*ef_a, et,
                    et.kind == EF::Kind::Rim ? &bed.inner_hole_rims : nullptr);
                if (matched && !edge_matches_any_spec(*ef_a, *matched, step.excluded_edges)) {
                    if (selected_set.insert(*matched).second)
                        selected_ids.push_back(*matched);
                } else if (et.kind == EF::Kind::Rim) {
                    // Fallback: check against all rims in case the rim sits off the bed check tolerance slightly.
                    const auto any_rim = match_edge_spec(*ef_a, et, nullptr);
                    if (any_rim && !edge_matches_any_spec(*ef_a, *any_rim, step.excluded_edges)) {
                        if (selected_set.insert(*any_rim).second)
                            selected_ids.push_back(*any_rim);
                    } else {
                        ++missing_targets;
                        rep.targets.push_back({"Rim", TargetStatus::SkippedMissing, "Recorded rim not found on reloaded model."});
                    }
                } else {
                    ++missing_targets;
                    rep.targets.push_back({"Edge", TargetStatus::SkippedMissing, "Recorded edge not found on reloaded model."});
                }
            }
        } else {
            for (const EdgeTargetSpec &et : step.edge_targets) {
                const auto matched = match_edge_spec(*ef_a, et, nullptr);
                if (matched) {
                    if (selected_set.insert(*matched).second)
                        selected_ids.push_back(*matched);
                } else {
                    ++missing_targets;
                    rep.targets.push_back({"Edge", TargetStatus::SkippedMissing, "Recorded edge not found on reloaded model."});
                }
            }
        }

        if (selected_ids.empty()) {
            rep.overall_status = TargetStatus::SkippedMissing;
            rep.reason = "No matching edges remained for this edge-finish step.";
            ++out.skipped_count;
            out.has_issues = true;
            out.reports.push_back(std::move(rep));
            continue;
        }

        EF::Result ef_res = EF::finish(*ef_a, selected_ids, step.edge_operation, step.finish_size, step.reference_wall, cancelled);
        if (ef_res.error == EF::Error::None) {
            if (out.step_topology && ef_res.source_facets.size() == ef_res.mesh.indices.size())
                out.step_topology = out.step_topology->remapped_after_edit(ef_res.mesh, ef_res.source_facets);
            else
                out.step_topology.reset();
            out.mesh = std::move(ef_res.mesh);
            out.any_mesh_modified = true;
            rep.overall_status = TargetStatus::Applied;
            ++out.applied_count;
            if (missing_targets > 0) {
                rep.reason = "Applied available edges; " + std::to_string(missing_targets) + " target edge(s) were missing.";
                out.has_issues = true;
            }
        } else if (ef_res.error == EF::Error::Cancelled) {
            out.cancelled = true;
            out.has_issues = true;
            break;
        } else {
            rep.overall_status = TargetStatus::FailedGeometry;
            rep.reason = "Edge finish failed geometric validation or size limit.";
            ++out.skipped_count;
            out.has_issues = true;
        }
        out.reports.push_back(std::move(rep));
    }

    out.zones.failed_zones     = std::move(failed_zones);
    out.zones.suppressed_zones = std::move(suppressed_zones);
    return out;
}

bool same_reload_source_path(const std::string &a, const std::string &b)
{
    if (a.empty() || b.empty())
        return false;
    try {
        std::filesystem::path pa = std::filesystem::path(a).lexically_normal();
        std::filesystem::path pb = std::filesystem::path(b).lexically_normal();
        std::error_code ec;
        if (std::filesystem::exists(pa, ec) && !ec)
            pa = std::filesystem::weakly_canonical(pa, ec);
        ec.clear();
        if (std::filesystem::exists(pb, ec) && !ec)
            pb = std::filesystem::weakly_canonical(pb, ec);
        std::string sa = pa.generic_string();
        std::string sb = pb.generic_string();
#ifdef _WIN32
        auto to_lower = [](std::string &s) {
            std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) {
                return (c >= 'A' && c <= 'Z') ? char(c - 'A' + 'a') : char(c);
            });
        };
        to_lower(sa);
        to_lower(sb);
#endif
        return sa == sb;
    } catch (...) {
        return false;
    }
}

const char* target_status_label(TargetStatus status) noexcept
{
    switch (status) {
    case TargetStatus::Applied:             return "Applied";
    case TargetStatus::AlreadySatisfied:    return "Already satisfied";
    case TargetStatus::SkippedMissing:      return "Skipped (missing)";
    case TargetStatus::SkippedSpecChanged:  return "Skipped (spec changed)";
    case TargetStatus::SkippedAmbiguous:    return "Skipped (ambiguous)";
    case TargetStatus::BlockedByDependency: return "Blocked by dependency";
    case TargetStatus::FailedGeometry:      return "Failed (geometry)";
    case TargetStatus::Suppressed:          return "Suppressed";
    }
    return "Unknown";
}

void sync_step_statuses(std::vector<Step> &steps, const ReplayResult &result)
{
    std::map<uint32_t, const ReplayStepReport*> by_id;
    for (const ReplayStepReport &rep : result.reports)
        by_id[rep.step_id] = &rep;
    for (Step &s : steps) {
        if (s.suppressed) {
            s.last_status = TargetStatus::Suppressed;
            s.last_reason = "Step is suppressed.";
            continue;
        }
        auto it = by_id.find(s.step_id);
        if (it != by_id.end()) {
            s.last_status = it->second->overall_status;
            s.last_reason = it->second->reason;
        }
    }
}

std::string compute_mesh_fingerprint(const indexed_triangle_set &its)
{
    uint64_t h = 14695981039346656037ull;
    auto mix = [&](uint64_t v) {
        h ^= v;
        h *= 1099511628211ull;
    };
    mix(uint64_t(its.vertices.size()));
    mix(uint64_t(its.indices.size()));
    for (const stl_vertex &v : its.vertices) {
        // Quantize to 1e-4 mm so identical meshes produce identical hashes across float noise (-0.0 vs +0.0).
        mix(uint64_t(int64_t(std::llround(double(v.x()) * 1e4))));
        mix(uint64_t(int64_t(std::llround(double(v.y()) * 1e4))));
        mix(uint64_t(int64_t(std::llround(double(v.z()) * 1e4))));
    }
    for (const stl_triangle_vertex_indices &tri : its.indices) {
        mix(uint64_t(uint32_t(tri[0])));
        mix(uint64_t(uint32_t(tri[1])));
        mix(uint64_t(uint32_t(tri[2])));
    }
    // Fold 64-bit FNV-1a to 24 bits (6 lowercase hex chars, e.g. "a3f9c2").
    const uint32_t folded = uint32_t((h ^ (h >> 24) ^ (h >> 48)) & 0xFFFFFFu);
    std::ostringstream oss;
    oss << std::hex << std::nouppercase << std::setfill('0') << std::setw(6) << folded;
    return oss.str();
}

int64_t query_file_mtime_sec(const std::string &path)
{
    if (path.empty())
        return 0;
    try {
        std::error_code ec;
        const std::filesystem::path p = std::filesystem::u8path(path);
        const auto ftime = std::filesystem::last_write_time(p, ec);
        if (ec)
            return 0;
        const auto now_file = std::filesystem::file_time_type::clock::now();
        const auto now_sys  = std::chrono::system_clock::now();
        const auto sys_time = std::chrono::time_point_cast<std::chrono::seconds>(
            now_sys + std::chrono::duration_cast<std::chrono::system_clock::duration>(ftime - now_file));
        return static_cast<int64_t>(sys_time.time_since_epoch().count());
    } catch (...) {
        return 0;
    }
}

std::string detect_source_format(const std::string &path, bool has_step_topo)
{
    if (has_step_topo)
        return "STEP";
    try {
        std::string ext = std::filesystem::u8path(path).extension().string();
        std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) {
            return (c >= 'a' && c <= 'z') ? char(c - 'a' + 'A') : char(c);
        });
        if (ext == ".STEP" || ext == ".STP")
            return "STEP";
        if (ext == ".STL")
            return "STL";
        if (ext == ".3MF")
            return "3MF";
        if (ext == ".OBJ")
            return "OBJ";
        if (ext == ".AMF")
            return "AMF";
    } catch (...) {}
    return "MESH";
}

static bool epoch_to_local_tm(int64_t epoch_sec, std::tm &out_tm)
{
    if (epoch_sec <= 0)
        return false;
    const std::time_t tt = static_cast<std::time_t>(epoch_sec);
#ifdef _WIN32
    return localtime_s(&out_tm, &tt) == 0;
#else
    return localtime_r(&tt, &out_tm) != nullptr;
#endif
}

std::string format_mtime_short(int64_t epoch_sec)
{
    std::tm tm_val{};
    if (!epoch_to_local_tm(epoch_sec, tm_val))
        return {};
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%02d-%02d %02d:%02d",
        tm_val.tm_mon + 1, tm_val.tm_mday, tm_val.tm_hour, tm_val.tm_min);
    return buf;
}

std::string format_mtime_full(int64_t epoch_sec)
{
    std::tm tm_val{};
    if (!epoch_to_local_tm(epoch_sec, tm_val))
        return {};
    char buf[32];
    std::snprintf(buf, sizeof(buf), "%04d-%02d-%02d %02d:%02d:%02d",
        tm_val.tm_year + 1900, tm_val.tm_mon + 1, tm_val.tm_mday,
        tm_val.tm_hour, tm_val.tm_min, tm_val.tm_sec);
    return buf;
}

// ============================================================================
// STL Orthogonal 90-deg + Rigid Translation Alignment
// ============================================================================
namespace {

std::vector<Eigen::Matrix3d> all_24_proper_rotations()
{
    static constexpr std::array<std::array<int, 3>, 6> perms{{
        {{0, 1, 2}}, {{0, 2, 1}}, {{1, 0, 2}},
        {{1, 2, 0}}, {{2, 0, 1}}, {{2, 1, 0}}
    }};
    static constexpr std::array<int, 6> perm_sign{{+1, -1, -1, +1, +1, -1}};
    std::vector<Eigen::Matrix3d> rots;
    rots.reserve(24);
    for (size_t pi = 0; pi < 6; ++pi) {
        for (int s0 : {-1, 1}) {
            for (int s1 : {-1, 1}) {
                const int s2 = perm_sign[pi] * s0 * s1;
                Eigen::Matrix3d R = Eigen::Matrix3d::Zero();
                R(0, perms[pi][0]) = double(s0);
                R(1, perms[pi][1]) = double(s1);
                R(2, perms[pi][2]) = double(s2);
                rots.push_back(R);
            }
        }
    }
    return rots;
}

std::string describe_orthogonal_rotation(const Eigen::Matrix3d &R)
{
    if ((R - Eigen::Matrix3d::Identity()).norm() < 1e-6)
        return "0°";
    const Eigen::AngleAxisd aa(R);
    const double deg = std::round(aa.angle() * 180.0 / kPi);
    const Vec3d ax = aa.axis();
    auto is_cardinal = [](const Vec3d &v, int axis) {
        return std::abs(std::abs(v[axis]) - 1.0) < 1e-4;
    };
    const char *names[3] = {"X", "Y", "Z"};
    for (int k = 0; k < 3; ++k) {
        if (is_cardinal(ax, k)) {
            const int signed_deg = (deg > 175.0) ? 180 : (ax[k] >= 0. ? int(deg) : -int(deg));
            std::ostringstream oss;
            if (signed_deg > 0 && signed_deg < 180)
                oss << "+";
            oss << signed_deg << "° " << names[k];
            return oss.str();
        }
    }
    // Compound orthogonal rotation: list basis mapping, e.g. "(X,Y,Z)->(Y,-Z,-X)".
    auto axis_name = [&](int col) -> std::string {
        for (int row = 0; row < 3; ++row) {
            if (std::abs(R(row, col)) > 0.5)
                return std::string(R(row, col) > 0. ? "+" : "-") + names[row];
        }
        return "?";
    };
    return "90° (" + axis_name(0) + ", " + axis_name(1) + ", " + axis_name(2) + ")";
}

void compute_mesh_bounds(const indexed_triangle_set &its, Vec3d &mn, Vec3d &mx)
{
    mn = Vec3d::Constant(std::numeric_limits<double>::infinity());
    mx = Vec3d::Constant(-std::numeric_limits<double>::infinity());
    for (const stl_vertex &v : its.vertices) {
        const Vec3d p = v.cast<double>();
        mn = mn.cwiseMin(p);
        mx = mx.cwiseMax(p);
    }
}

double median_of(std::vector<double> &vals)
{
    if (vals.empty())
        return 0.;
    const size_t mid = vals.size() / 2;
    std::nth_element(vals.begin(), vals.begin() + mid, vals.end());
    return vals[mid];
}

} // namespace

AlignmentCandidate detect_stl_alignment(
    const indexed_triangle_set &old_base_mesh,
    const indexed_triangle_set &new_mesh)
{
    AlignmentCandidate result;
    if (old_base_mesh.vertices.empty() || old_base_mesh.indices.empty() ||
        new_mesh.vertices.empty() || new_mesh.indices.empty())
        return result;

    Vec3d old_min, old_max, new_min, new_max;
    compute_mesh_bounds(old_base_mesh, old_min, old_max);
    compute_mesh_bounds(new_mesh, new_min, new_max);
    const Vec3d old_size = old_max - old_min;
    const Vec3d new_size = new_max - new_min;
    const Vec3d old_ctr  = 0.5 * (old_min + old_max);
    const Vec3d new_ctr  = 0.5 * (new_min + new_max);
    result.old_size = old_size;
    result.new_size = new_size;

    const double old_diag = old_size.norm();
    if (old_diag <= 1e-6)
        return result;
    if (old_base_mesh == new_mesh) {
        result.identity_score = 1.;
        return result;
    }

    // Precompute unit normals of old_base_mesh triangles.
    std::vector<Vec3d> old_normals(old_base_mesh.indices.size(), Vec3d::Zero());
    for (size_t i = 0; i < old_base_mesh.indices.size(); ++i) {
        const auto &tri = old_base_mesh.indices[i];
        const Vec3d a = old_base_mesh.vertices[size_t(tri[0])].cast<double>();
        const Vec3d b = old_base_mesh.vertices[size_t(tri[1])].cast<double>();
        const Vec3d c = old_base_mesh.vertices[size_t(tri[2])].cast<double>();
        const Vec3d n = (b - a).cross(c - a);
        const double len = n.norm();
        if (len > 1e-12)
            old_normals[i] = n / len;
    }

    // Build AABB tree over old_base_mesh once (~15 ms on 90k facets).
    const auto tree = AABBTreeIndirect::build_aabb_tree_over_indexed_triangle_set(
        old_base_mesh.vertices, old_base_mesh.indices);
    if (tree.empty())
        return result;

    // Sample up to 400 deterministic triangle centroids + unit normals on new_mesh.
    struct Sample { Vec3d pt; Vec3d normal; };
    std::vector<Sample> samples;
    const size_t total_tris = new_mesh.indices.size();
    const size_t stride = std::max<size_t>(1, total_tris / 400u);
    samples.reserve(std::min<size_t>(total_tris, 420u));
    for (size_t i = 0; i < total_tris; i += stride) {
        const auto &tri = new_mesh.indices[i];
        const Vec3d a = new_mesh.vertices[size_t(tri[0])].cast<double>();
        const Vec3d b = new_mesh.vertices[size_t(tri[1])].cast<double>();
        const Vec3d c = new_mesh.vertices[size_t(tri[2])].cast<double>();
        const Vec3d n = (b - a).cross(c - a);
        const double len = n.norm();
        if (len > 1e-10)
            samples.push_back({(a + b + c) / 3.0, n / len});
    }
    if (samples.empty())
        return result;

    const double inlier_tol = std::max(0.5, 0.008 * old_diag);
    const double clamp_dist = 4.0 * inlier_tol;

    struct EvalScore {
        double inlier_ratio = 0.;
        double rms          = std::numeric_limits<double>::infinity();
        Vec3d  translation  = Vec3d::Zero();
    };

    auto eval_pose = [&](const Eigen::Matrix3d &R, const Vec3d &t, bool refine_t) -> EvalScore {
        auto score_once = [&](const Vec3d &cur_t, std::vector<Vec3d> *deltas) -> EvalScore {
            size_t inliers = 0;
            double sq_sum = 0.;
            if (deltas)
                deltas->clear();
            for (const Sample &s : samples) {
                const Vec3d q = R * s.pt + cur_t;
                const Vec3d m = R * s.normal;
                size_t hit_idx = 0;
                Vec3f hit_pt = Vec3f::Zero();
                const float sq_d = AABBTreeIndirect::squared_distance_to_indexed_triangle_set(
                    old_base_mesh.vertices, old_base_mesh.indices, tree, Vec3f(q.cast<float>()), hit_idx, hit_pt);
                if (sq_d < 0.f || hit_idx >= old_normals.size()) {
                    sq_sum += clamp_dist * clamp_dist;
                    continue;
                }
                const double dist = std::sqrt(double(sq_d));
                const double ndot = m.dot(old_normals[hit_idx]);
                if (dist <= inlier_tol && ndot >= 0.90)
                    ++inliers;
                const double cd = std::min(dist, clamp_dist);
                sq_sum += cd * cd;
                if (deltas && ndot >= 0.90 && dist <= std::max(8.0, 0.20 * old_diag))
                    deltas->push_back(hit_pt.cast<double>() - q);
            }
            EvalScore es;
            es.inlier_ratio = double(inliers) / double(samples.size());
            es.rms          = std::sqrt(sq_sum / double(samples.size()));
            es.translation  = cur_t;
            return es;
        };

        std::vector<Vec3d> deltas;
        EvalScore best = score_once(t, refine_t ? &deltas : nullptr);
        if (refine_t && deltas.size() >= std::max<size_t>(16u, samples.size() / 8u)) {
            std::vector<double> dx, dy, dz;
            dx.reserve(deltas.size());
            dy.reserve(deltas.size());
            dz.reserve(deltas.size());
            for (const Vec3d &d : deltas) {
                dx.push_back(d.x());
                dy.push_back(d.y());
                dz.push_back(d.z());
            }
            const Vec3d dt(median_of(dx), median_of(dy), median_of(dz));
            if (dt.norm() > 0.05 && dt.norm() <= std::max(15.0, 0.25 * old_diag)) {
                EvalScore refined = score_once(t + dt, nullptr);
                if (refined.inlier_ratio > best.inlier_ratio + 1e-4 ||
                    (std::abs(refined.inlier_ratio - best.inlier_ratio) <= 1e-4 && refined.rms < best.rms))
                    best = refined;
            }
        }
        return best;
    };

    // Baseline: identity (zero rotation, zero translation in volume-local coords).
    const EvalScore id_eval = eval_pose(Eigen::Matrix3d::Identity(), Vec3d::Zero(), false);
    result.identity_score = id_eval.inlier_ratio;

    struct Ranked {
        Eigen::Matrix3d R;
        EvalScore       eval;
    };
    std::vector<Ranked> ranked;
    const double max_ext_diff = std::max(25.0, 0.45 * old_diag);
    for (const Eigen::Matrix3d &R : all_24_proper_rotations()) {
        const Vec3d rot_size = R.cwiseAbs() * new_size;
        if ((rot_size - old_size).cwiseAbs().maxCoeff() <= max_ext_diff)
            ranked.push_back({R, {}});
    }

    // Each rotation reads the same immutable tree. Preserve the serial order for ties.
    tbb::parallel_for(size_t(0), ranked.size(), [&](size_t i) {
        const Eigen::Matrix3d &R = ranked[i].R;
        const Vec3d rot_size = R.cwiseAbs() * new_size;
        const Vec3d t_center = old_ctr - R * new_ctr;
        std::vector<Vec3d> t_cands = {t_center};
        // Also test flush-min / flush-max along any axis with size change > 0.5 mm (asymmetric elongation).
        for (int axis = 0; axis < 3; ++axis) {
            const double diff = rot_size[axis] - old_size[axis];
            if (std::abs(diff) > 0.5) {
                Vec3d t_lo = t_center; t_lo[axis] -= 0.5 * diff;
                Vec3d t_hi = t_center; t_hi[axis] += 0.5 * diff;
                t_cands.push_back(t_lo);
                t_cands.push_back(t_hi);
            }
        }
        EvalScore best_for_r;
        best_for_r.inlier_ratio = -1.;
        for (const Vec3d &tc : t_cands) {
            EvalScore ev = eval_pose(R, tc, true);
            if (ev.inlier_ratio > best_for_r.inlier_ratio + 1e-4 ||
                (std::abs(ev.inlier_ratio - best_for_r.inlier_ratio) <= 1e-4 && ev.rms < best_for_r.rms))
                best_for_r = ev;
        }
        ranked[i].eval = best_for_r;
    });

    if (ranked.empty())
        return result;

    std::sort(ranked.begin(), ranked.end(), [](const Ranked &a, const Ranked &b) {
        if (std::abs(a.eval.inlier_ratio - b.eval.inlier_ratio) > 0.015)
            return a.eval.inlier_ratio > b.eval.inlier_ratio;
        return a.eval.rms < b.eval.rms;
    });

    const Ranked &top = ranked.front();
    Vec3d snapped_t = top.eval.translation;
    for (int k = 0; k < 3; ++k)
        if (std::abs(snapped_t[k]) < 0.15)
            snapped_t[k] = 0.;

    const bool is_identity_rot = (top.R - Eigen::Matrix3d::Identity()).norm() < 1e-6;
    const bool has_shift = snapped_t.norm() >= 0.25;
    if (is_identity_rot && !has_shift)
        return result;

    const bool clearly_better =
        top.eval.inlier_ratio >= 0.50 &&
        (top.eval.inlier_ratio >= id_eval.inlier_ratio + 0.10 ||
         (!is_identity_rot && top.eval.rms < 0.65 * id_eval.rms) ||
         (has_shift && top.eval.rms < 0.65 * id_eval.rms));
    if (!clearly_better)
        return result;

    result.needs_alignment = true;
    result.rotation        = top.R;
    result.translation     = snapped_t;
    result.confidence      = top.eval.inlier_ratio;
    result.rotation_label  = describe_orthogonal_rotation(top.R);
    if (ranked.size() >= 2) {
        const Ranked &second = ranked[1];
        if (second.eval.inlier_ratio >= top.eval.inlier_ratio - 0.03 &&
            second.eval.rms <= top.eval.rms * 1.15)
            result.ambiguous = true;
    }
    return result;
}

indexed_triangle_set apply_rigid_alignment(
    const indexed_triangle_set &mesh,
    const Eigen::Matrix3d      &rotation,
    const Vec3d                &translation)
{
    indexed_triangle_set out = mesh;
    for (stl_vertex &v : out.vertices) {
        const Vec3d p = rotation * v.cast<double>() + translation;
        v = stl_vertex(float(p.x()), float(p.y()), float(p.z()));
    }
    return out;
}

} // namespace Slic3r::MeshEditRecipe
