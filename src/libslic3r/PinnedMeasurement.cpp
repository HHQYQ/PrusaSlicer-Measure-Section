///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "PinnedMeasurement.hpp"

#include "TriangleMesh.hpp"
#include "libslic3r.h"

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <Eigen/SVD>

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <optional>
#include <set>
#include <sstream>
#include <string>
#include <string_view>
#include <tuple>
#include <unordered_map>
#include <utility>
#include <vector>

namespace Slic3r::PinnedMeasure {

namespace {

constexpr const char *kReasonInvalidDatum       = "基准已失效";
constexpr const char *kReasonOpeningChamfered   = "原孔口棱边已倒角变更";
constexpr const char *kReasonEdgeChamfered      = "原棱边或顶点已倒角变更";
constexpr const char *kReasonThreePointModified = "三点拟圆取样面已变更，基准已失效";
constexpr const char *kReasonFilletModified     = "圆角表面已变更，基准已失效";
constexpr const char *kReasonChamferModified    = "倒角表面已变更，基准已失效";
constexpr const char *kReasonSectionChanged     = "剖切面已变更，依赖切面的基准已失效";
constexpr const char *kReasonVolumeDeleted      = "所属几何体已删除，基准已失效";
constexpr const char *kReasonNonUniformCircle   = "非等比缩放已使圆形基准变形，基准已失效";

constexpr double kCos2Deg       = 0.9993908270190958; // cos(2 deg)
constexpr double kCos1Deg       = 0.9998476951563913; // cos(1 deg)
constexpr size_t kMaxStringLen  = 16384u;

double compute_local_mesh_tolerance(const indexed_triangle_set &mesh) noexcept
{
    if (mesh.vertices.empty())
        return 1e-5;
    Vec3d lo = mesh.vertices.front().cast<double>();
    Vec3d hi = lo;
    for (const stl_vertex &v : mesh.vertices) {
        const Vec3d p = v.cast<double>();
        if (!p.allFinite())
            return 1e-5;
        lo = lo.cwiseMin(p);
        hi = hi.cwiseMax(p);
    }
    const double diag = (hi - lo).norm();
    const double tol = std::max(1e-5, diag * 8. * double(std::numeric_limits<float>::epsilon()));
    return std::isfinite(tol) ? tol : 1e-5;
}

Vec3d safe_normalized(const Vec3d &v, const Vec3d &fallback = Vec3d::UnitZ()) noexcept
{
    const double n = v.norm();
    if (!std::isfinite(n) || n <= 1e-15)
        return fallback;
    return v / n;
}

std::pair<Vec3d, Vec3d> make_perp_basis(const Vec3d &unit_axis) noexcept
{
    int min_idx = 0;
    unit_axis.cwiseAbs().minCoeff(&min_idx);
    Vec3d cardinal = Vec3d::Zero();
    cardinal[min_idx] = 1.;
    const Vec3d u = safe_normalized(unit_axis.cross(cardinal), Vec3d::UnitX());
    const Vec3d v = safe_normalized(unit_axis.cross(u), Vec3d::UnitY());
    return {u, v};
}

struct MappedCircleStats {
    bool   valid_circle = false;
    Vec3d  center       = Vec3d::Zero();
    Vec3d  axis         = Vec3d::UnitZ();
    double radius       = 0.;
    double axial_min    = 0.;
    double axial_max    = 0.;
    double s_min        = 0.;
    double s_max        = 0.;
};

MappedCircleStats map_circle_through_affine(
    const Vec3d       &p1,
    const Vec3d       &p2,
    double             radius,
    double             axial_min,
    double             axial_max,
    const Transform3d &t,
    bool               check_cylinder_shear) noexcept
{
    MappedCircleStats out;
    if (!t.matrix().allFinite() || !p1.allFinite() || !p2.allFinite() || !std::isfinite(radius))
        return out;

    const Eigen::Matrix3d L = t.linear();
    const double det = L.determinant();
    if (!std::isfinite(det) || std::abs(det) <= 1e-18)
        return out;

    const Vec3d unit_axis = safe_normalized(p2);
    const auto [u, v] = make_perp_basis(unit_axis);
    const Vec3d Lu = L * u;
    const Vec3d Lv = L * v;

    const double g11 = Lu.squaredNorm();
    const double g22 = Lv.squaredNorm();
    const double g12 = Lu.dot(Lv);
    const double trace = g11 + g22;
    const double diff  = std::hypot(g11 - g22, 2. * g12);
    out.s_max = std::sqrt(std::max(0., 0.5 * (trace + diff)));
    out.s_min = std::sqrt(std::max(0., 0.5 * (trace - diff)));
    if (out.s_max <= 1e-15)
        return out;

    Vec3d plane_normal = Lu.cross(Lv);
    const double pn_norm = plane_normal.norm();
    if (!std::isfinite(pn_norm) || pn_norm <= 1e-15)
        return out;
    plane_normal /= pn_norm;

    const Vec3d mapped_axis_vec = L * unit_axis;
    const double mapped_axis_len = mapped_axis_vec.norm();
    if (!std::isfinite(mapped_axis_len) || mapped_axis_len <= 1e-15)
        return out;

    // Preserve the physical outward/axial sign of p2 along L * unit_axis
    // (note: (L^{-T} unit_axis).dot(L * unit_axis) == 1 > 0 even under reflection det < 0).
    if (plane_normal.dot(mapped_axis_vec) < 0.)
        plane_normal = -plane_normal;

    out.center = t * p1;
    out.axis   = plane_normal;
    out.radius = 0.5 * (out.s_min + out.s_max) * radius;

    const double proj_scale = mapped_axis_vec.dot(plane_normal);
    out.axial_min = axial_min * proj_scale;
    out.axial_max = axial_max * proj_scale;
    if (out.axial_min > out.axial_max)
        std::swap(out.axial_min, out.axial_max);

    const bool circular = (out.s_max - out.s_min) <= 1e-4 * out.s_max;
    if (!circular)
        return out;

    if (check_cylinder_shear && (axial_max - axial_min) > 1e-6) {
        const Vec3d generator_dir = mapped_axis_vec / mapped_axis_len;
        if (generator_dir.cross(plane_normal).norm() > 1e-3)
            return out;
    }

    out.valid_circle = true;
    return out;
}

Vec3d transform_outward_plane_normal(const Eigen::Matrix3d &L, const Vec3d &local_normal) noexcept
{
    const double det = L.determinant();
    if (!std::isfinite(det) || std::abs(det) <= 1e-18)
        return safe_normalized(local_normal);
    // (L^{-T} n) . (L dx) == n . dx, preserving exterior (> 0) vs interior (< 0) half-spaces even when det(L) < 0.
    const Vec3d mapped = L.inverse().transpose() * local_normal;
    return safe_normalized(mapped, safe_normalized(local_normal));
}

double point_segment_distance_sq(const Vec3d &p, const Vec3d &a, const Vec3d &b, double *out_t = nullptr) noexcept
{
    const Vec3d ab = b - a;
    const double len_sq = ab.squaredNorm();
    if (len_sq <= 1e-24) {
        if (out_t)
            *out_t = 0.;
        return (p - a).squaredNorm();
    }
    const double t = std::clamp((p - a).dot(ab) / len_sq, 0., 1.);
    if (out_t)
        *out_t = t;
    return (p - (a + t * ab)).squaredNorm();
}

double point_triangle_distance_sq(const Vec3d &p, const Vec3d &a, const Vec3d &b, const Vec3d &c) noexcept
{
    const Vec3d ab = b - a;
    const Vec3d ac = c - a;
    const Vec3d ap = p - a;
    const double d1 = ab.dot(ap);
    const double d2 = ac.dot(ap);
    if (d1 <= 0. && d2 <= 0.)
        return ap.squaredNorm();

    const Vec3d bp = p - b;
    const double d3 = ab.dot(bp);
    const double d4 = ac.dot(bp);
    if (d3 >= 0. && d4 <= d3)
        return bp.squaredNorm();

    const double vc = d1 * d4 - d3 * d2;
    if (vc <= 0. && d1 >= 0. && d3 <= 0.) {
        const double denom = d1 - d3;
        const Vec3d q = denom > 1e-24 ? Vec3d(a + (d1 / denom) * ab) : a;
        return (p - q).squaredNorm();
    }

    const Vec3d cp = p - c;
    const double d5 = ab.dot(cp);
    const double d6 = ac.dot(cp);
    if (d6 >= 0. && d5 <= d6)
        return cp.squaredNorm();

    const double vb = d5 * d2 - d1 * d6;
    if (vb <= 0. && d2 >= 0. && d6 <= 0.) {
        const double denom = d2 - d6;
        const Vec3d q = denom > 1e-24 ? Vec3d(a + (d2 / denom) * ac) : a;
        return (p - q).squaredNorm();
    }

    const double va = d3 * d6 - d5 * d4;
    if (va <= 0. && (d4 - d3) >= 0. && (d5 - d6) >= 0.) {
        const double denom = (d4 - d3) + (d5 - d6);
        const Vec3d q = denom > 1e-24 ? Vec3d(b + ((d4 - d3) / denom) * (c - b)) : b;
        return (p - q).squaredNorm();
    }

    const Vec3d n = ab.cross(ac);
    const double n_sq = n.squaredNorm();
    if (n_sq <= 1e-24) {
        return std::min({point_segment_distance_sq(p, a, b),
                         point_segment_distance_sq(p, b, c),
                         point_segment_distance_sq(p, c, a)});
    }
    const double dist = ap.dot(n);
    return (dist * dist) / n_sq;
}

bool triangle_normal_unit(const indexed_triangle_set &mesh, size_t f, Vec3d &out_n) noexcept
{
    if (f >= mesh.indices.size())
        return false;
    const auto &tri = mesh.indices[f];
    if (tri[0] < 0 || tri[1] < 0 || tri[2] < 0 ||
        size_t(tri[0]) >= mesh.vertices.size() ||
        size_t(tri[1]) >= mesh.vertices.size() ||
        size_t(tri[2]) >= mesh.vertices.size())
        return false;
    const Vec3d a = mesh.vertices[tri[0]].cast<double>();
    const Vec3d b = mesh.vertices[tri[1]].cast<double>();
    const Vec3d c = mesh.vertices[tri[2]].cast<double>();
    const Vec3d cr = (b - a).cross(c - a);
    const double len = cr.norm();
    if (!std::isfinite(len) || len <= 1e-18)
        return false;
    out_n = cr / len;
    return true;
}

Vec3d work_pt_to_local(const MeshEdgeFinish::Analysis &a, const Vec3d &w) noexcept
{
    return a.local_origin + a.from_work * w;
}

Vec3d work_dir_to_local(const MeshEdgeFinish::Analysis &a, const Vec3d &w_dir) noexcept
{
    return safe_normalized(a.from_work * w_dir, safe_normalized(w_dir));
}

Vec3d work_normal_to_local(const MeshEdgeFinish::Analysis &a, const Vec3d &w_normal) noexcept
{
    const Eigen::Matrix3d to_work = a.from_work.inverse();
    return safe_normalized(to_work.transpose() * w_normal, safe_normalized(w_normal));
}

double work_circle_radius_to_local(const MeshEdgeFinish::Analysis &a, const Vec3d &work_axis, double work_radius) noexcept
{
    const Vec3d unit_axis = safe_normalized(work_axis);
    const auto [u, v] = make_perp_basis(unit_axis);
    const Vec3d lu = a.from_work * u;
    const Vec3d lv = a.from_work * v;
    const double s = std::sqrt(0.5 * (lu.squaredNorm() + lv.squaredNorm()));
    return (std::isfinite(s) && s > 1e-15) ? (s * work_radius) : work_radius;
}

// O(1) exact AngleAndEdges between an infinite/finite edge and an infinite plane (matches Measure.cpp::angle_edge_plane).
Measure::AngleAndEdges compute_angle_edge_plane_fast(const std::pair<Vec3d, Vec3d> &e, const Vec3d &normal, const Vec3d &origin)
{
    Vec3d e1e2_unit = Measure::edge_direction(e);
    if (Measure::are_perpendicular(e1e2_unit, normal))
        return Measure::AngleAndEdges::Dummy;

    const Eigen::Hyperplane<double, 3> plane(normal, origin);
    const Eigen::ParametrizedLine<double, 3> line = Eigen::ParametrizedLine<double, 3>::Through(e.first, e.second);
    const Vec3d inters = line.intersectionPoint(plane);

    Vec3d e1 = e.first;
    Vec3d e2 = e.second;
    if ((e1 - inters).squaredNorm() > (e2 - inters).squaredNorm()) {
        std::swap(e1, e2);
        e1e2_unit = -e1e2_unit;
    }

    if (Measure::are_parallel(e1e2_unit, normal)) {
        const auto [u_perp, v_perp] = make_perp_basis(e1e2_unit);
        (void)u_perp;
        const double radius = (0.5 * (e1 + e2) - inters).norm();
        const Vec3d edge_on_plane_dir = (v_perp.dot(origin - inters) >= 0.0) ? v_perp : -v_perp;
        std::pair<Vec3d, Vec3d> edge_on_plane = std::make_pair(inters, inters + radius * edge_on_plane_dir);
        if (!inters.isApprox(e1)) {
            edge_on_plane.first  += radius * edge_on_plane_dir;
            edge_on_plane.second += radius * edge_on_plane_dir;
        }
        return Measure::AngleAndEdges(0.5 * double(PI), inters, std::make_pair(e1, e2), edge_on_plane, radius, inters.isApprox(e1));
    }

    const Vec3d e1e2 = e2 - e1;
    const double e1e2_len = e1e2.norm();
    const Vec3d temp = normal.cross(e1e2);
    const Vec3d edge_on_plane_unit = safe_normalized(normal.cross(temp));
    std::pair<Vec3d, Vec3d> edge_on_plane = {origin, origin + e1e2_len * edge_on_plane_unit};
    if ((edge_on_plane.second - edge_on_plane.first).cross(e1e2).dot(temp) < 0.0)
        edge_on_plane = {origin, origin - e1e2_len * edge_on_plane_unit};

    const Measure::MeasurementResult ee = Measure::get_measurement(
        Measure::SurfaceFeature(Measure::SurfaceFeatureType::Edge, e1, e2),
        Measure::SurfaceFeature(Measure::SurfaceFeatureType::Edge, edge_on_plane.first, edge_on_plane.second),
        nullptr);
    if (!ee.angle.has_value())
        return Measure::AngleAndEdges::Dummy;
    Measure::AngleAndEdges ret = *ee.angle;
    ret.radius = (inters - 0.5 * (e1 + e2)).norm();
    return ret;
}

// O(1) measurement across all SurfaceFeatureType pairs without requiring Measure::Measuring mesh extraction.
Measure::MeasurementResult measure_features_fast(const Measure::SurfaceFeature &a, const Measure::SurfaceFeature &b)
{
    const auto ta = a.get_type();
    const auto tb = b.get_type();
    if (ta == Measure::SurfaceFeatureType::Undef || tb == Measure::SurfaceFeatureType::Undef)
        return {};

    // Measure::get_measurement asserts measuring != nullptr ONLY for (Edge, Plane) and (Circle, Plane).
    const bool is_edge_plane =
        (ta == Measure::SurfaceFeatureType::Edge && tb == Measure::SurfaceFeatureType::Plane) ||
        (ta == Measure::SurfaceFeatureType::Plane && tb == Measure::SurfaceFeatureType::Edge);
    const bool is_circle_plane =
        (ta == Measure::SurfaceFeatureType::Circle && tb == Measure::SurfaceFeatureType::Plane) ||
        (ta == Measure::SurfaceFeatureType::Plane && tb == Measure::SurfaceFeatureType::Circle);

    if (!is_edge_plane && !is_circle_plane) {
        Measure::MeasurementResult res = Measure::get_measurement(a, b, nullptr);
        // Supplement circle-circle or circle-edge axis angle if needed for Radians measurements.
        if (!res.angle.has_value()) {
            if (ta == Measure::SurfaceFeatureType::Circle && tb == Measure::SurfaceFeatureType::Circle) {
                const auto [c1, r1, n1] = a.get_circle();
                const auto [c2, r2, n2] = b.get_circle();
                const double ang = std::atan2(n1.cross(n2).norm(), std::abs(n1.dot(n2)));
                res.angle.emplace(ang, 0.5 * (c1 + c2), std::make_pair(c1, c1 + n1), std::make_pair(c2, c2 + n2),
                                  std::max(r1, r2), false);
            } else if (ta == Measure::SurfaceFeatureType::Circle && tb == Measure::SurfaceFeatureType::Edge) {
                const auto [c1, r1, n1] = a.get_circle();
                const auto e2 = b.get_edge();
                const Vec3d dir = Measure::edge_direction(e2);
                const double ang = std::atan2(n1.cross(dir).norm(), std::abs(n1.dot(dir)));
                res.angle.emplace(ang, c1, std::make_pair(c1, c1 + n1), e2, r1, false);
            } else if (ta == Measure::SurfaceFeatureType::Edge && tb == Measure::SurfaceFeatureType::Circle) {
                const auto e1 = a.get_edge();
                const auto [c2, r2, n2] = b.get_circle();
                const Vec3d dir = Measure::edge_direction(e1);
                const double ang = std::atan2(dir.cross(n2).norm(), std::abs(dir.dot(n2)));
                res.angle.emplace(ang, c2, e1, std::make_pair(c2, c2 + n2), r2, false);
            }
        }
        return res;
    }

    Measure::MeasurementResult result;
    if (is_edge_plane) {
        const Measure::SurfaceFeature &fe = (ta == Measure::SurfaceFeatureType::Edge) ? a : b;
        const Measure::SurfaceFeature &fp = (ta == Measure::SurfaceFeatureType::Edge) ? b : a;
        const auto [from, to] = fe.get_edge();
        const auto [idx, normal_raw, origin] = fp.get_plane();
        (void)idx;
        const Vec3d normal = safe_normalized(normal_raw);
        const Eigen::Hyperplane<double, 3> plane(normal, origin);
        const Vec3d edge_unit = safe_normalized(to - from);

        if (Measure::are_perpendicular(edge_unit, normal)) {
            const double d_from = plane.absDistance(from);
            const double d_to   = plane.absDistance(to);
            const Vec3d &best   = (d_from <= d_to) ? from : to;
            result.distance_infinite.emplace(plane.absDistance(best), best, plane.projection(best));
        } else {
            const double s_from = (from - origin).dot(normal);
            const double s_to   = (to - origin).dot(normal);
            if ((s_from <= 0. && s_to >= 0.) || (s_from >= 0. && s_to <= 0.)) {
                const double denom = std::abs(s_from) + std::abs(s_to);
                const double t = denom > 1e-18 ? (std::abs(s_from) / denom) : 0.;
                const Vec3d inter = from + t * (to - from);
                result.distance_infinite.emplace(0., inter, plane.projection(inter));
            } else {
                const Vec3d &best = (std::abs(s_from) <= std::abs(s_to)) ? from : to;
                result.distance_infinite.emplace(plane.absDistance(best), best, plane.projection(best));
            }
        }
        result.angle = compute_angle_edge_plane_fast({from, to}, normal, origin);
        return result;
    }

    // (Circle, Plane)
    const Measure::SurfaceFeature &fc = (ta == Measure::SurfaceFeatureType::Circle) ? a : b;
    const Measure::SurfaceFeature &fp = (ta == Measure::SurfaceFeatureType::Circle) ? b : a;
    const auto [center, radius, c_norm_raw] = fc.get_circle();
    const auto [idx, p_norm_raw, p_origin]  = fp.get_plane();
    (void)idx;
    const Vec3d c_normal = safe_normalized(c_norm_raw);
    const Vec3d p_normal = safe_normalized(p_norm_raw);
    const Eigen::Hyperplane<double, 3> plane(p_normal, p_origin);

    const double signed_h   = (center - p_origin).dot(p_normal);
    const double cross_norm = c_normal.cross(p_normal).norm();
    const double ang        = std::atan2(cross_norm, std::abs(c_normal.dot(p_normal)));
    result.angle.emplace(ang, center, std::make_pair(center, center + c_normal),
                         std::make_pair(p_origin, p_origin + p_normal), radius, cross_norm < EPSILON && std::abs(signed_h) < EPSILON);

    if (cross_norm < EPSILON) {
        if (std::abs(signed_h) >= EPSILON)
            result.distance_infinite.emplace(std::abs(signed_h), center, plane.projection(center));
    } else {
        const Vec3d in_plane = p_normal - p_normal.dot(c_normal) * c_normal;
        const Vec3d u_toward = ((signed_h >= 0.) ? -1. : 1.) * safe_normalized(in_plane);
        const double radial_drop = radius * cross_norm;
        if (std::abs(signed_h) >= radial_drop) {
            const Vec3d pt_on_circle = center + radius * u_toward;
            result.distance_infinite.emplace(std::abs(signed_h) - radial_drop, pt_on_circle, plane.projection(pt_on_circle));
        } else {
            const Vec3d u_grad = safe_normalized(in_plane);
            const Vec3d v_perp = safe_normalized(c_normal.cross(u_grad));
            const double cos_t = std::clamp(-signed_h / radial_drop, -1., 1.);
            const double sin_t = std::sqrt(std::max(0., 1. - cos_t * cos_t));
            const Vec3d pt_inter = center + radius * (cos_t * u_grad + sin_t * v_perp);
            result.distance_infinite.emplace(0., pt_inter, plane.projection(pt_inter));
        }
    }
    return result;
}

bool is_world_anchor_completely_clipped(
    const FeatureAnchor       &local_anchor,
    const Transform3d         &world_trafo,
    const indexed_triangle_set *active_local_mesh,
    const SectionSnapshot     &section)
{
    if (!section.active || !SectionSnapshot::is_plane_active(section.planes[0]))
        return false;
    if (local_anchor.source_kind == AnchorSourceKind::SectionDependent)
        return false;

    const auto sup_below_zero_for_plane = [&](const Eigen::Vector4d &plane) -> bool {
        const Vec3d m = safe_normalized(Vec3d(plane[0], plane[1], plane[2]));
        const auto d_at = [&](const Vec3d &wpt) { return SectionSnapshot::plane_distance(plane, wpt); };

        switch (local_anchor.source_kind) {
        case AnchorSourceKind::RealVertex:
            return d_at(world_trafo * local_anchor.p1) < -EPSILON;

        case AnchorSourceKind::RealStraightEdge: {
            const Vec3d w1 = world_trafo * local_anchor.p1;
            const Vec3d w2 = world_trafo * local_anchor.p2;
            return std::max(d_at(w1), d_at(w2)) < -EPSILON;
        }

        case AnchorSourceKind::RecognizedHole: {
            const MappedCircleStats cs = map_circle_through_affine(
                local_anchor.p1, local_anchor.p2, local_anchor.radius,
                local_anchor.axial_span_min, local_anchor.axial_span_max, world_trafo, false);
            const double radial_reach = cs.radius * m.cross(cs.axis).norm();
            if (local_anchor.hole_role == HoleAnchorRole::BoreStage && (cs.axial_max - cs.axial_min) > 1e-9) {
                const Vec3d c_lo = cs.center + cs.axial_min * cs.axis;
                const Vec3d c_hi = cs.center + cs.axial_max * cs.axis;
                return (std::max(d_at(c_lo), d_at(c_hi)) + radial_reach) < -EPSILON;
            }
            const Vec3d c_ring = cs.center + 0.5 * (cs.axial_min + cs.axial_max) * cs.axis;
            return (d_at(c_ring) + radial_reach) < -EPSILON;
        }

        case AnchorSourceKind::ThreePointCircle: {
            const Vec3d s0 = world_trafo * local_anchor.sample_pts[0];
            const Vec3d s1 = world_trafo * local_anchor.sample_pts[1];
            const Vec3d s2 = world_trafo * local_anchor.sample_pts[2];
            if (const auto circ = Measure::circle_from_three_points(s0, s1, s2)) {
                const auto [c, r, n] = circ->get_circle();
                return (d_at(c) + r * m.cross(safe_normalized(n)).norm()) < -EPSILON;
            }
            return std::max({d_at(s0), d_at(s1), d_at(s2)}) < -EPSILON;
        }

        case AnchorSourceKind::RealPlanarPatch: {
            const Vec3d w_origin = world_trafo * local_anchor.p1;
            if (d_at(w_origin) >= -EPSILON)
                return false;
            if (!active_local_mesh || active_local_mesh->indices.empty())
                return true;
            const double tol = compute_local_mesh_tolerance(*active_local_mesh);
            const Vec3d l_norm = safe_normalized(local_anchor.p2);
            for (size_t f = 0; f < active_local_mesh->indices.size(); ++f) {
                Vec3d fn;
                if (!triangle_normal_unit(*active_local_mesh, f, fn))
                    continue;
                if (fn.dot(l_norm) < 0.999)
                    continue;
                const auto &tri = active_local_mesh->indices[f];
                const Vec3d v0 = active_local_mesh->vertices[tri[0]].cast<double>();
                if (std::abs((v0 - local_anchor.p1).dot(l_norm)) > 4. * tol)
                    continue;
                for (int k = 0; k < 3; ++k) {
                    const Vec3d wv = world_trafo * active_local_mesh->vertices[tri[k]].cast<double>();
                    if (d_at(wv) >= -EPSILON)
                        return false;
                }
            }
            return true;
        }

        case AnchorSourceKind::SectionDependent:
            return false;
        }
        return false;
    };

    if (!sup_below_zero_for_plane(section.planes[0]))
        return false;
    if (SectionSnapshot::is_plane_active(section.planes[1]))
        return sup_below_zero_for_plane(section.planes[1]);
    return true;
}

struct WorldFeatureBuildResult {
    EvalStatus                             status = EvalStatus::Valid;
    std::string                            reason;
    std::optional<Measure::SurfaceFeature> feature;
};

WorldFeatureBuildResult anchor_to_world_feature(
    const FeatureAnchor        &anchor,
    Kind                        item_kind,
    bool                        is_first,
    const Transform3d          &world_trafo,
    const indexed_triangle_set *active_local_mesh,
    const SectionSnapshot      &active_section)
{
    WorldFeatureBuildResult out;
    if (anchor.source_kind == AnchorSourceKind::SectionDependent) {
        if (!(active_section == anchor.section_state)) {
            out.status = EvalStatus::InvalidatedBySection;
            out.reason = kReasonSectionChanged;
            return out;
        }
    }

    if (!world_trafo.matrix().allFinite()) {
        out.status = EvalStatus::InvalidatedGeometry;
        out.reason = kReasonInvalidDatum;
        return out;
    }
    const Eigen::Matrix3d L = world_trafo.linear();
    const double det = L.determinant();
    if (!std::isfinite(det) || std::abs(det) <= 1e-18) {
        out.status = EvalStatus::InvalidatedGeometry;
        out.reason = kReasonInvalidDatum;
        return out;
    }

    const Measure::SurfaceFeatureType target_ft = anchor.effective_feature_type(item_kind, is_first);

    switch (anchor.source_kind) {
    case AnchorSourceKind::RealVertex: {
        const Vec3d wp = world_trafo * anchor.p1;
        if (!wp.allFinite()) {
            out.status = EvalStatus::InvalidatedGeometry;
            out.reason = kReasonInvalidDatum;
            return out;
        }
        out.feature.emplace(wp);
        break;
    }

    case AnchorSourceKind::RealStraightEdge: {
        const Vec3d w1 = world_trafo * anchor.p1;
        const Vec3d w2 = world_trafo * anchor.p2;
        if (!w1.allFinite() || !w2.allFinite() || (w2 - w1).squaredNorm() <= 1e-20) {
            out.status = EvalStatus::InvalidatedGeometry;
            out.reason = kReasonInvalidDatum;
            return out;
        }
        if (target_ft == Measure::SurfaceFeatureType::Point)
            out.feature.emplace(Vec3d(0.5 * (w1 + w2)));
        else
            out.feature.emplace(Measure::SurfaceFeatureType::Edge, w1, w2);
        break;
    }

    case AnchorSourceKind::RealPlanarPatch: {
        const Vec3d w_origin = world_trafo * anchor.p1;
        const Vec3d w_normal = transform_outward_plane_normal(L, anchor.p2);
        if (!w_origin.allFinite() || !w_normal.allFinite()) {
            out.status = EvalStatus::InvalidatedGeometry;
            out.reason = kReasonInvalidDatum;
            return out;
        }
        if (target_ft == Measure::SurfaceFeatureType::Point)
            out.feature.emplace(w_origin);
        else
            out.feature.emplace(Measure::SurfaceFeatureType::Plane, w_normal, w_origin, std::nullopt, 0.);
        break;
    }

    case AnchorSourceKind::RecognizedHole: {
        const bool check_shear = (anchor.hole_role == HoleAnchorRole::BoreStage);
        const MappedCircleStats cs = map_circle_through_affine(
            anchor.p1, anchor.p2, anchor.radius,
            anchor.axial_span_min, anchor.axial_span_max, world_trafo, check_shear);
        if (!cs.valid_circle || cs.radius <= 1e-12) {
            out.status = EvalStatus::InvalidatedGeometry;
            out.reason = kReasonNonUniformCircle;
            return out;
        }
        const Vec3d ring_center = (anchor.hole_role == HoleAnchorRole::BoreStage)
            ? cs.center
            : Vec3d(cs.center + 0.5 * (cs.axial_min + cs.axial_max) * cs.axis);
        if (target_ft == Measure::SurfaceFeatureType::Point)
            out.feature.emplace(ring_center);
        else
            out.feature.emplace(Measure::SurfaceFeatureType::Circle, ring_center, cs.axis, std::nullopt, cs.radius);
        break;
    }

    case AnchorSourceKind::ThreePointCircle: {
        const Vec3d w0 = world_trafo * anchor.sample_pts[0];
        const Vec3d w1 = world_trafo * anchor.sample_pts[1];
        const Vec3d w2 = world_trafo * anchor.sample_pts[2];
        auto circ = Measure::circle_from_three_points(w0, w1, w2);
        if (!circ.has_value()) {
            out.status = EvalStatus::InvalidatedGeometry;
            out.reason = kReasonInvalidDatum;
            return out;
        }
        auto [c, r, n] = circ->get_circle();
        if (anchor.p2.squaredNorm() > 1e-12) {
            const Vec3d expected_n = transform_outward_plane_normal(L, anchor.p2);
            if (n.dot(expected_n) < 0.)
                n = -n;
        }
        if (target_ft == Measure::SurfaceFeatureType::Point)
            out.feature.emplace(c);
        else
            out.feature.emplace(Measure::SurfaceFeatureType::Circle, c, n, std::nullopt, r);
        break;
    }

    case AnchorSourceKind::SectionDependent: {
        switch (target_ft) {
        case Measure::SurfaceFeatureType::Point: {
            const Vec3d wp = world_trafo * anchor.p1;
            out.feature.emplace(wp);
            break;
        }
        case Measure::SurfaceFeatureType::Edge: {
            const Vec3d w1 = world_trafo * anchor.p1;
            const Vec3d w2 = world_trafo * anchor.p2;
            if ((w2 - w1).squaredNorm() <= 1e-20) {
                out.status = EvalStatus::InvalidatedGeometry;
                out.reason = kReasonInvalidDatum;
                return out;
            }
            out.feature.emplace(Measure::SurfaceFeatureType::Edge, w1, w2);
            break;
        }
        case Measure::SurfaceFeatureType::Circle: {
            if (anchor.sample_pts[0] != anchor.sample_pts[1] || anchor.sample_pts[1] != anchor.sample_pts[2]) {
                const auto circ = Measure::circle_from_three_points(
                    world_trafo * anchor.sample_pts[0],
                    world_trafo * anchor.sample_pts[1],
                    world_trafo * anchor.sample_pts[2]);
                if (!circ.has_value()) {
                    out.status = EvalStatus::InvalidatedGeometry;
                    out.reason = kReasonInvalidDatum;
                    return out;
                }
                out.feature = *circ;
            } else {
                const MappedCircleStats cs = map_circle_through_affine(
                    anchor.p1, anchor.p2, anchor.radius, 0., 0., world_trafo, false);
                if (!cs.valid_circle || cs.radius <= 1e-12) {
                    out.status = EvalStatus::InvalidatedGeometry;
                    out.reason = kReasonNonUniformCircle;
                    return out;
                }
                out.feature.emplace(Measure::SurfaceFeatureType::Circle, cs.center, cs.axis, std::nullopt, cs.radius);
            }
            break;
        }
        case Measure::SurfaceFeatureType::Plane: {
            const Vec3d w_origin = world_trafo * anchor.p1;
            const Vec3d w_normal = transform_outward_plane_normal(L, anchor.p2);
            out.feature.emplace(Measure::SurfaceFeatureType::Plane, w_normal, w_origin, std::nullopt, 0.);
            break;
        }
        case Measure::SurfaceFeatureType::Undef:
            out.status = EvalStatus::InvalidatedGeometry;
            out.reason = kReasonInvalidDatum;
            return out;
        }
        break;
    }
    }

    if (out.status == EvalStatus::Valid &&
        is_world_anchor_completely_clipped(anchor, world_trafo, active_local_mesh, active_section)) {
        out.status = EvalStatus::HiddenBySection;
    }
    return out;
}

struct ScalarEvalOutput {
    bool                                     ok    = false;
    double                                   value = 0.;
    Vec3d                                    from  = Vec3d::Zero();
    Vec3d                                    to    = Vec3d::Zero();
    Vec3d                                    label = Vec3d::Zero();
    std::optional<Measure::AngleAndEdges>    angle;
    std::optional<Measure::CircleComparison> circle_comp;
};

ScalarEvalOutput compute_scalar_from_world_features(
    const Item                             &item,
    const Measure::SurfaceFeature          &wf1,
    const std::optional<Measure::SurfaceFeature> &wf2)
{
    ScalarEvalOutput out;

    switch (item.kind) {
    case Kind::CircleDiameter: {
        if (wf1.get_type() != Measure::SurfaceFeatureType::Circle || item.unit != ValueUnit::Millimeters)
            return out;
        const auto [center, radius, normal] = wf1.get_circle();
        if (!center.allFinite() || !std::isfinite(radius) || radius <= 0.)
            return out;
        const auto [u, v] = make_perp_basis(safe_normalized(normal));
        (void)v;
        out.ok    = true;
        out.value = 2.0 * radius;
        out.from  = center - radius * u;
        out.to    = center + radius * u;
        out.label = center;
        return out;
    }

    case Kind::CircleDistance: {
        if (!wf2.has_value() ||
            wf1.get_type() != Measure::SurfaceFeatureType::Circle ||
            wf2->get_type() != Measure::SurfaceFeatureType::Circle)
            return out;
        const Measure::CircleComparison comp = Measure::compare_circles(wf1, *wf2);
        const auto [c1, r1, n1] = wf1.get_circle();
        const auto [c2, r2, n2] = wf2->get_circle();
        (void)r1; (void)r2; (void)n1; (void)n2;
        out.circle_comp = comp;
        if (item.unit == ValueUnit::Radians) {
            out.from  = c1;
            out.to    = c2;
            out.label = 0.5 * (c1 + c2);
            out.value = comp.normal_angle;
        } else {
            switch (item.circle_distance_component) {
            case CircleDistanceComponent::DeltaX:
                out.from  = c1;
                out.to    = Vec3d(c2.x(), c1.y(), c1.z());
                out.label = 0.5 * (out.from + out.to);
                out.value = std::abs(comp.delta.x());
                break;
            case CircleDistanceComponent::DeltaY:
                out.from  = Vec3d(c2.x(), c1.y(), c1.z());
                out.to    = Vec3d(c2.x(), c2.y(), c1.z());
                out.label = 0.5 * (out.from + out.to);
                out.value = std::abs(comp.delta.y());
                break;
            case CircleDistanceComponent::DeltaZ:
                out.from  = Vec3d(c2.x(), c2.y(), c1.z());
                out.to    = c2;
                out.label = 0.5 * (out.from + out.to);
                out.value = std::abs(comp.delta.z());
                break;
            case CircleDistanceComponent::Center3D:
            default:
                out.from  = c1;
                out.to    = c2;
                out.label = 0.5 * (c1 + c2);
                out.value = comp.center_distance;
                break;
            }
        }
        out.ok = std::isfinite(out.value);
        return out;
    }

    case Kind::Perpendicular: {
        if (!wf2.has_value())
            return out;
        const bool f1_plane = (wf1.get_type() == Measure::SurfaceFeatureType::Plane);
        const bool f2_plane = (wf2->get_type() == Measure::SurfaceFeatureType::Plane);
        if (!f1_plane && !f2_plane)
            return out;

        const Measure::SurfaceFeature &plane_f = f1_plane ? wf1 : *wf2;
        const Measure::SurfaceFeature &other_f = f1_plane ? *wf2 : wf1;
        const auto [idx, p_norm_raw, p_orig] = plane_f.get_plane();
        (void)idx;
        const Vec3d p_norm = safe_normalized(p_norm_raw);
        const Eigen::Hyperplane<double, 3> plane(p_norm, p_orig);

        if (item.unit == ValueUnit::Radians) {
            const Measure::MeasurementResult res = measure_features_fast(wf1, *wf2);
            if (!res.angle.has_value() || !std::isfinite(res.angle->angle))
                return out;
            out.ok    = true;
            out.value = res.angle->angle;
            out.angle = res.angle;
            out.from  = p_orig;
            out.to    = res.angle->center;
            out.label = res.angle->center;
            return out;
        }

        Vec3d target_pt = Vec3d::Zero();
        if (other_f.get_type() == Measure::SurfaceFeatureType::Point) {
            target_pt = other_f.get_point();
        } else if (other_f.get_type() == Measure::SurfaceFeatureType::Circle) {
            target_pt = std::get<0>(other_f.get_circle());
        } else if (other_f.get_type() == Measure::SurfaceFeatureType::Plane) {
            const auto [idx2, n2_raw, o2] = other_f.get_plane();
            (void)idx2;
            if (!Measure::are_parallel(p_norm, safe_normalized(n2_raw)))
                return out;
            target_pt = o2;
        } else if (other_f.get_type() == Measure::SurfaceFeatureType::Edge) {
            const auto [e1, e2] = other_f.get_edge();
            if (!Measure::are_perpendicular(safe_normalized(e2 - e1), p_norm))
                return out;
            target_pt = 0.5 * (e1 + e2);
        } else {
            return out;
        }

        const Vec3d proj = plane.projection(target_pt);
        out.value = plane.absDistance(target_pt);
        out.from  = target_pt;
        out.to    = proj;
        out.label = 0.5 * (target_pt + proj);
        out.ok    = std::isfinite(out.value);
        return out;
    }

    case Kind::Chamfer: {
        if (!wf2.has_value())
            return out;
        if (wf1.get_type() == Measure::SurfaceFeatureType::Plane &&
            wf2->get_type() == Measure::SurfaceFeatureType::Edge) {
            const auto [a, b] = wf2->get_edge();
            const double width = (b - a).norm();
            if (!a.allFinite() || !b.allFinite() || !std::isfinite(width) || width <= 1e-6)
                return out;
            out.ok    = true;
            out.value = item.prefer_strict_distance ? (width / std::sqrt(2.0)) : width;
            out.from  = a;
            out.to    = b;
            out.label = 0.5 * (a + b);
            return out;
        }
        if (wf1.get_type() == Measure::SurfaceFeatureType::Circle &&
            wf2->get_type() == Measure::SurfaceFeatureType::Circle) {
            const auto [c_out, r_out, n_out] = wf1.get_circle();
            const auto [c_in,  r_in,  n_in]  = wf2->get_circle();
            (void)n_in;
            const Vec3d axis = safe_normalized(n_out);
            const auto [u, v] = make_perp_basis(axis);
            (void)v;
            const double dr = std::abs(r_out - r_in);
            const double dz = std::abs((c_in - c_out).dot(axis));
            if (!std::isfinite(dr) || !std::isfinite(dz) || (dr <= 1e-6 && dz <= 1e-6))
                return out;
            out.ok    = true;
            out.value = item.prefer_strict_distance ? (0.5 * (dr + dz)) : std::hypot(dr, dz);
            out.from  = c_out + r_out * u;
            out.to    = c_in + r_in * u;
            out.label = c_out;
            return out;
        }
        return out;
    }

    case Kind::FeaturePair: {
        if (!wf2.has_value())
            return out;
        const Measure::MeasurementResult res = measure_features_fast(wf1, *wf2);
        if (item.unit == ValueUnit::Radians) {
            if (!res.angle.has_value() || !std::isfinite(res.angle->angle))
                return out;
            out.ok    = true;
            out.value = res.angle->angle;
            out.angle = res.angle;
            out.from  = res.angle->e1.first;
            out.to    = res.angle->e2.first;
            out.label = res.angle->center;
            return out;
        }

        std::optional<Measure::DistAndPoints> dap;
        if (item.prefer_strict_distance && res.distance_strict.has_value())
            dap = res.distance_strict;
        else if (res.distance_infinite.has_value())
            dap = res.distance_infinite;
        else if (res.distance_strict.has_value())
            dap = res.distance_strict;

        if (!dap.has_value() || !std::isfinite(dap->dist))
            return out;
        out.ok    = true;
        out.value = dap->dist;
        out.from  = dap->from;
        out.to    = dap->to;
        out.label = 0.5 * (dap->from + dap->to);
        return out;
    }
    }
    return out;
}

// ============================================================================
// Tier 1 Rebinding (Explicit EditCorrespondence from FaceEdit or EdgeFinish)
// ============================================================================

struct RebindAnchorResult {
    bool          ok     = false;
    FeatureAnchor anchor{};
    std::string   reason;
};

bool mesh_has_vertex_near(const indexed_triangle_set &mesh, const Vec3d &pt, double tol,
                          const std::vector<bool> *cut_faces = nullptr)
{
    const double tol_sq = tol * tol;
    if (!cut_faces || cut_faces->size() != mesh.indices.size()) {
        for (const stl_vertex &v : mesh.vertices)
            if ((v.cast<double>() - pt).squaredNorm() <= tol_sq)
                return true;
        return false;
    }

    bool on_uncut = false;
    for (size_t f = 0; f < mesh.indices.size(); ++f) {
        const auto &tri = mesh.indices[f];
        const bool is_cut = (*cut_faces)[f];
        if (is_cut) {
            const Vec3d a = mesh.vertices[tri[0]].cast<double>();
            const Vec3d b = mesh.vertices[tri[1]].cast<double>();
            const Vec3d c = mesh.vertices[tri[2]].cast<double>();
            if (point_triangle_distance_sq(pt, a, b, c) <= tol_sq)
                return false; // Touched by EdgeFinish cut face!
        } else {
            for (int k = 0; k < 3; ++k)
                if ((mesh.vertices[tri[k]].cast<double>() - pt).squaredNorm() <= tol_sq)
                    on_uncut = true;
        }
    }
    return on_uncut;
}

bool verify_straight_edge_survives_on_mesh(
    const indexed_triangle_set &mesh,
    const Vec3d                &p1,
    const Vec3d                &p2,
    double                      tol,
    const std::vector<bool>    *cut_faces)
{
    const Vec3d seg = p2 - p1;
    const double seg_len = seg.norm();
    if (seg_len <= 2. * tol)
        return false;
    const Vec3d dir = seg / seg_len;
    const double endpoint_tol = 4. * tol;
    const double touch_tol    = 2. * tol;
    const double touch_tol_sq = touch_tol * touch_tol;

    bool has_p1 = false;
    bool has_p2 = false;

    if (cut_faces && cut_faces->size() == mesh.indices.size()) {
        const std::array<Vec3d, 5> probes{
            p1,
            p1 + 0.25 * seg,
            p1 + 0.50 * seg,
            p1 + 0.75 * seg,
            p2
        };
        for (size_t f = 0; f < mesh.indices.size(); ++f) {
            if (!(*cut_faces)[f])
                continue;
            const auto &tri = mesh.indices[f];
            const Vec3d a = mesh.vertices[tri[0]].cast<double>();
            const Vec3d b = mesh.vertices[tri[1]].cast<double>();
            const Vec3d c = mesh.vertices[tri[2]].cast<double>();
            for (const Vec3d &pr : probes)
                if (point_triangle_distance_sq(pr, a, b, c) <= touch_tol_sq)
                    return false;
        }
    }

    // Collect collinear uncut mesh triangle edges along [p1, p2] and check sharp dihedral coverage.
    struct CollinearEdge {
        double t0 = 0.;
        double t1 = 0.;
        Vec3d  n  = Vec3d::Zero();
    };
    std::vector<CollinearEdge> aligned_edges;
    const double line_tol_sq = (4. * tol) * (4. * tol);

    for (size_t f = 0; f < mesh.indices.size(); ++f) {
        if (cut_faces && f < cut_faces->size() && (*cut_faces)[f])
            continue;
        Vec3d fn;
        if (!triangle_normal_unit(mesh, f, fn))
            continue;
        const auto &tri = mesh.indices[f];
        for (int k = 0; k < 3; ++k) {
            const Vec3d va = mesh.vertices[tri[k]].cast<double>();
            const Vec3d vb = mesh.vertices[tri[(k + 1) % 3]].cast<double>();
            if ((va - p1).squaredNorm() <= endpoint_tol * endpoint_tol)
                has_p1 = true;
            if ((va - p2).squaredNorm() <= endpoint_tol * endpoint_tol)
                has_p2 = true;

            const Vec3d da = va - p1;
            const Vec3d db = vb - p1;
            const double sa = da.dot(dir);
            const double sb = db.dot(dir);
            if ((da - sa * dir).squaredNorm() > line_tol_sq ||
                (db - sb * dir).squaredNorm() > line_tol_sq)
                continue;
            const double lo = std::max(0., std::min(sa, sb));
            const double hi = std::min(seg_len, std::max(sa, sb));
            if (hi - lo > tol)
                aligned_edges.push_back({lo, hi, fn});
        }
    }

    if (!has_p1 || !has_p2 || aligned_edges.empty())
        return false;

    // Verify at least two non-coplanar faces meet along [p1, p2] and intervals cover [0, seg_len].
    bool sharp_dihedral = false;
    for (size_t i = 0; i < aligned_edges.size() && !sharp_dihedral; ++i)
        for (size_t j = i + 1; j < aligned_edges.size(); ++j)
            if (std::min(aligned_edges[i].t1, aligned_edges[j].t1) -
                    std::max(aligned_edges[i].t0, aligned_edges[j].t0) > tol &&
                aligned_edges[i].n.dot(aligned_edges[j].n) < 0.9995) {
                sharp_dihedral = true;
                break;
            }
    if (!sharp_dihedral)
        return false;

    std::sort(aligned_edges.begin(), aligned_edges.end(),
              [](const CollinearEdge &x, const CollinearEdge &y) { return x.t0 < y.t0; });
    if (aligned_edges.front().t0 > 4. * tol)
        return false;
    double covered = aligned_edges.front().t1;
    for (size_t i = 1; i < aligned_edges.size(); ++i) {
        if (aligned_edges[i].t0 > covered + 4. * tol)
            return false;
        covered = std::max(covered, aligned_edges[i].t1);
    }
    return covered + 4. * tol >= seg_len;
}

bool solve_displaced_vertex_from_planes(
    const Vec3d                &old_pt,
    const indexed_triangle_set *old_mesh,
    const EditCorrespondence   &corr,
    double                      tol,
    Vec3d                      &out_new_pt)
{
    const double plane_tol = std::max(0.01, 4. * tol);

    auto find_edited_plane = [&](const Vec3d &n, const Vec3d &pt) -> const MeshFaceEdit::EditedPlaneMap * {
        for (const auto &ep : corr.edited_planes) {
            const Vec3d ep_n = safe_normalized(ep.old_normal);
            if (ep_n.dot(n) >= kCos1Deg && std::abs((pt - ep.old_origin).dot(ep_n)) <= plane_tol)
                return &ep;
        }
        return nullptr;
    };

    // Collect distinct incident support planes at old_pt from old_mesh if available.
    std::vector<Vec3d> old_normals;
    if (old_mesh && !old_mesh->indices.empty()) {
        const double v_tol_sq = (4. * tol) * (4. * tol);
        for (size_t f = 0; f < old_mesh->indices.size(); ++f) {
            const auto &tri = old_mesh->indices[f];
            bool touches = false;
            for (int k = 0; k < 3; ++k) {
                if ((old_mesh->vertices[tri[k]].cast<double>() - old_pt).squaredNorm() <= v_tol_sq) {
                    touches = true;
                    break;
                }
            }
            if (!touches)
                continue;
            Vec3d fn;
            if (!triangle_normal_unit(*old_mesh, f, fn))
                continue;
            if (std::none_of(old_normals.begin(), old_normals.end(),
                             [&](const Vec3d &en) { return en.dot(fn) >= 0.9995; }))
                old_normals.push_back(fn);
        }
    }

    bool any_plane_edited = false;
    struct PlaneEq {
        Vec3d  new_n     = Vec3d::Zero();
        double rhs_shift = 0.;
    };
    std::vector<PlaneEq> eqs;

    if (!old_normals.empty()) {
        for (const Vec3d &on : old_normals) {
            if (const auto *ep = find_edited_plane(on, old_pt)) {
                any_plane_edited = true;
                const Vec3d nn = safe_normalized(ep->new_normal);
                eqs.push_back({nn, nn.dot(ep->new_origin - old_pt)});
            } else {
                eqs.push_back({on, 0.});
            }
        }
    } else {
        for (const auto &ep : corr.edited_planes) {
            const Vec3d on = safe_normalized(ep.old_normal);
            if (std::abs((old_pt - ep.old_origin).dot(on)) <= plane_tol) {
                any_plane_edited = true;
                const Vec3d nn = safe_normalized(ep.new_normal);
                eqs.push_back({nn, nn.dot(ep.new_origin - old_pt)});
            }
        }
    }

    if (!any_plane_edited) {
        out_new_pt = old_pt;
        return true;
    }

    if (eqs.size() == 1) {
        // Single matched plane (or MoveFeature/Rotate rigid motion when old_mesh is omitted):
        for (const auto &ep : corr.edited_planes) {
            const Vec3d on = safe_normalized(ep.old_normal);
            if (std::abs((old_pt - ep.old_origin).dot(on)) <= plane_tol) {
                const Vec3d nn = safe_normalized(ep.new_normal);
                const Eigen::Quaterniond q = Eigen::Quaterniond::FromTwoVectors(on, nn);
                out_new_pt = ep.new_origin + q * (old_pt - ep.old_origin);
                return out_new_pt.allFinite();
            }
        }
    }

    Eigen::Matrix3d sys = Eigen::Matrix3d::Zero();
    Vec3d rhs = Vec3d::Zero();
    for (const auto &eq : eqs) {
        sys += eq.new_n * eq.new_n.transpose();
        rhs += eq.rhs_shift * eq.new_n;
    }
    Eigen::JacobiSVD<Eigen::Matrix3d> svd(sys, Eigen::ComputeFullU | Eigen::ComputeFullV);
    svd.setThreshold(1e-10);
    const Vec3d delta = svd.solve(rhs);
    if (!delta.allFinite())
        return false;
    for (const auto &eq : eqs)
        if (std::abs(eq.new_n.dot(delta) - eq.rhs_shift) > 4. * tol)
            return false;
    out_new_pt = old_pt + delta;
    return out_new_pt.allFinite();
}

bool mesh_supports_planar_point(
    const indexed_triangle_set &mesh,
    const Vec3d                &pt,
    const Vec3d                &unit_normal,
    double                      tol,
    const std::vector<bool>    *cut_faces,
    bool                       *out_any_coplanar_triangle = nullptr,
    Vec3d                      *out_fallback_point = nullptr)
{
    if (out_any_coplanar_triangle)
        *out_any_coplanar_triangle = false;
    const double plane_tol = std::max(1e-4, 4. * tol);
    const double hit_tol_sq = plane_tol * plane_tol;
    double best_dist_sq = std::numeric_limits<double>::infinity();

    for (size_t f = 0; f < mesh.indices.size(); ++f) {
        if (cut_faces && f < cut_faces->size() && (*cut_faces)[f])
            continue;
        Vec3d fn;
        if (!triangle_normal_unit(mesh, f, fn))
            continue;
        if (fn.dot(unit_normal) < kCos1Deg)
            continue;
        const auto &tri = mesh.indices[f];
        const Vec3d a = mesh.vertices[tri[0]].cast<double>();
        if (std::abs((a - pt).dot(unit_normal)) > plane_tol)
            continue;
        if (out_any_coplanar_triangle)
            *out_any_coplanar_triangle = true;

        const Vec3d b = mesh.vertices[tri[1]].cast<double>();
        const Vec3d c = mesh.vertices[tri[2]].cast<double>();
        const double d_sq = point_triangle_distance_sq(pt, a, b, c);
        if (d_sq < best_dist_sq) {
            best_dist_sq = d_sq;
            if (out_fallback_point)
                *out_fallback_point = (a + b + c) / 3.;
        }
        if (d_sq <= hit_tol_sq)
            return true;
    }
    return false;
}

RebindAnchorResult rebind_anchor_tier1(
    const FeatureAnchor        &anchor,
    const indexed_triangle_set &new_mesh,
    const EditCorrespondence   &corr,
    const indexed_triangle_set *old_mesh)
{
    RebindAnchorResult res;
    res.anchor = anchor;
    const double tol = corr.local_tolerance > 0. ? corr.local_tolerance : compute_local_mesh_tolerance(new_mesh);
    const uint64_t new_sig = ViewTransparency::topology_signature(new_mesh);

    switch (anchor.source_kind) {
    case AnchorSourceKind::RecognizedHole: {
        const Vec3d anchor_axis = safe_normalized(anchor.p2);
        const Vec3d anchor_rim_center = anchor.p1 + 0.5 * (anchor.axial_span_min + anchor.axial_span_max) * anchor_axis;
        const double radial_tol = std::max(0.05, 4. * tol);

        if (corr.origin == EditOrigin::EdgeFinish) {
            // Check explicit finished_edges first.
            for (const FinishedEdgeRecord &fe : corr.finished_edges) {
                if (fe.kind != MeshEdgeFinish::Kind::Rim)
                    continue;
                const Vec3d rim_n = safe_normalized(fe.local_p2);
                if (std::abs(rim_n.dot(anchor_axis)) < kCos2Deg)
                    continue;
                const Vec3d d = fe.local_p1 - anchor.p1;
                const double rad_off = (d - d.dot(anchor_axis) * anchor_axis).norm();
                if (rad_off > radial_tol)
                    continue;

                if (anchor.hole_role == HoleAnchorRole::OpeningRim || anchor.hole_role == HoleAnchorRole::StepRim) {
                    const double axial_diff = std::abs((fe.local_p1 - anchor_rim_center).dot(anchor_axis));
                    if (axial_diff <= std::max(0.05, 8. * tol) && rim_n.dot(anchor_axis) >= kCos2Deg) {
                        res.ok     = false;
                        res.reason = kReasonOpeningChamfered;
                        return res;
                    }
                }
            }

            if (anchor.hole_role == HoleAnchorRole::OpeningRim || anchor.hole_role == HoleAnchorRole::StepRim) {
                // Also verify geometrically on new_mesh that cut_faces did not slice away the pinned rim circle,
                // and that uncut rim vertices at anchor.radius still exist on the opening plane.
                const auto [u, v] = make_perp_basis(anchor_axis);
                constexpr int kSamples = 16;
                const double cut_tol_sq = (2.5 * tol) * (2.5 * tol);
                if (corr.cut_faces.size() == new_mesh.indices.size()) {
                    for (size_t f = 0; f < new_mesh.indices.size(); ++f) {
                        if (!corr.cut_faces[f])
                            continue;
                        const auto &tri = new_mesh.indices[f];
                        const Vec3d a = new_mesh.vertices[tri[0]].cast<double>();
                        const Vec3d b = new_mesh.vertices[tri[1]].cast<double>();
                        const Vec3d c = new_mesh.vertices[tri[2]].cast<double>();
                        for (int s = 0; s < kSamples; ++s) {
                            const double ang = (2. * PI * double(s)) / double(kSamples);
                            const Vec3d probe = anchor_rim_center + anchor.radius * (std::cos(ang) * u + std::sin(ang) * v);
                            if (point_triangle_distance_sq(probe, a, b, c) <= cut_tol_sq) {
                                res.ok     = false;
                                res.reason = kReasonOpeningChamfered;
                                return res;
                            }
                        }
                    }
                }
                // Verify at least 4 uncut vertices still lie on the original rim circle (radius & plane).
                int rim_vert_hits = 0;
                const double r_tol = std::max(0.02, 4. * tol);
                for (size_t f = 0; f < new_mesh.indices.size(); ++f) {
                    if (f < corr.cut_faces.size() && corr.cut_faces[f])
                        continue;
                    const auto &tri = new_mesh.indices[f];
                    for (int k = 0; k < 3; ++k) {
                        const Vec3d pv = new_mesh.vertices[tri[k]].cast<double>() - anchor_rim_center;
                        const double h = pv.dot(anchor_axis);
                        if (std::abs(h) <= 4. * tol &&
                            std::abs((pv - h * anchor_axis).norm() - anchor.radius) <= r_tol) {
                            ++rim_vert_hits;
                        }
                    }
                }
                if (rim_vert_hits < 4) {
                    res.ok     = false;
                    res.reason = kReasonOpeningChamfered;
                    return res;
                }

                res.anchor.source_mesh_topo_sig = new_sig;
                res.ok = true;
                return res;
            }

            // BoreStage under EdgeFinish: measure surviving uncut cylindrical bore length!
            const double h_lo_bound = std::min(anchor.axial_span_min, anchor.axial_span_max) - 8. * tol;
            const double h_hi_bound = std::max(anchor.axial_span_min, anchor.axial_span_max) + 8. * tol;
            const bool had_explicit_span = (anchor.axial_span_max - anchor.axial_span_min) > 4. * tol;
            const double r_tol = std::max(0.02, std::max(4. * tol, 0.005 * anchor.radius));

            double surviving_lo = std::numeric_limits<double>::infinity();
            double surviving_hi = -std::numeric_limits<double>::infinity();
            for (size_t f = 0; f < new_mesh.indices.size(); ++f) {
                if (f < corr.cut_faces.size() && corr.cut_faces[f])
                    continue;
                Vec3d fn;
                if (!triangle_normal_unit(new_mesh, f, fn))
                    continue;
                // Cylindrical bore wall normal is perpendicular to hole axis and points radially inward.
                if (std::abs(fn.dot(anchor_axis)) > 0.15)
                    continue;
                const auto &tri = new_mesh.indices[f];
                bool all_on_bore = true;
                double tri_lo = std::numeric_limits<double>::infinity();
                double tri_hi = -std::numeric_limits<double>::infinity();
                for (int k = 0; k < 3; ++k) {
                    const Vec3d rel = new_mesh.vertices[tri[k]].cast<double>() - anchor.p1;
                    const double h = rel.dot(anchor_axis);
                    const Vec3d rad = rel - h * anchor_axis;
                    const double rn = rad.norm();
                    if (std::abs(rn - anchor.radius) > r_tol || fn.dot(rad) > -0.5 * rn) {
                        all_on_bore = false;
                        break;
                    }
                    if (had_explicit_span && (h < h_lo_bound || h > h_hi_bound)) {
                        all_on_bore = false;
                        break;
                    }
                    tri_lo = std::min(tri_lo, h);
                    tri_hi = std::max(tri_hi, h);
                }
                if (all_on_bore && tri_hi > tri_lo) {
                    surviving_lo = std::min(surviving_lo, tri_lo);
                    surviving_hi = std::max(surviving_hi, tri_hi);
                }
            }

            if (!std::isfinite(surviving_lo) || !std::isfinite(surviving_hi) ||
                (surviving_hi - surviving_lo) <= 4. * tol) {
                res.ok     = false;
                res.reason = kReasonInvalidDatum;
                return res;
            }

            if (had_explicit_span) {
                if (surviving_lo > 0. || surviving_hi < 0.) {
                    const double mid_shift = 0.5 * (surviving_lo + surviving_hi);
                    const double half_span = 0.5 * (surviving_hi - surviving_lo);
                    res.anchor.p1             = anchor.p1 + mid_shift * anchor_axis;
                    res.anchor.axial_span_min = -half_span;
                    res.anchor.axial_span_max = +half_span;
                } else {
                    res.anchor.axial_span_min = surviving_lo;
                    res.anchor.axial_span_max = surviving_hi;
                }
            }
            res.anchor.source_mesh_topo_sig = new_sig;
            res.ok = true;
            return res;
        }

        // FaceEdit correspondence for RecognizedHole:
        for (const auto &eh : corr.edited_holes) {
            const Vec3d old_ax = safe_normalized(eh.old_axis);
            if (std::abs(old_ax.dot(anchor_axis)) < kCos2Deg)
                continue;
            const Vec3d delta_c = anchor.p1 - eh.old_center;
            const double rad_off = (delta_c - delta_c.dot(old_ax) * old_ax).norm();
            if (rad_off > radial_tol)
                continue;

            const size_t n_stages = std::min(eh.old_diameters.size(), eh.new_diameters.size());
            if (n_stages == 0)
                continue;

            // Convert workspace diameters to local radii if from_work was supplied; otherwise match via scale-consistent stage ratio.
            double local_r_scale = 1.;
            if (corr.has_from_work) {
                const Eigen::Matrix3d to_work = corr.from_work.inverse();
                const Vec3d work_ax = safe_normalized(to_work * old_ax);
                const auto [wu, wv] = make_perp_basis(work_ax);
                const Vec3d lu = corr.from_work * wu;
                const Vec3d lv = corr.from_work * wv;
                const double s = std::sqrt(0.5 * (lu.squaredNorm() + lv.squaredNorm()));
                if (std::isfinite(s) && s > 1e-15)
                    local_r_scale = s;
            }

            size_t best_stage = n_stages;
            double best_diff  = std::numeric_limits<double>::infinity();
            for (size_t s = 0; s < n_stages; ++s) {
                const double old_local_r = 0.5 * eh.old_diameters[s] * local_r_scale;
                const double d = std::abs(old_local_r - anchor.radius);
                if (d < best_diff) {
                    best_diff  = d;
                    best_stage = s;
                }
            }
            if (best_stage == n_stages)
                continue;
            if (n_stages > 1 && corr.has_from_work && best_diff > std::max(0.05, 8. * tol))
                continue;

            double new_local_r = anchor.radius;
            if (corr.has_from_work) {
                new_local_r = 0.5 * eh.new_diameters[best_stage] * local_r_scale;
            } else if (eh.old_diameters[best_stage] > 1e-12) {
                new_local_r = anchor.radius * (eh.new_diameters[best_stage] / eh.old_diameters[best_stage]);
            }

            const Vec3d new_ax_raw = safe_normalized(eh.new_axis);
            const Vec3d old_signed = (old_ax.dot(anchor_axis) >= 0.) ? old_ax : Vec3d(-old_ax);
            const Vec3d new_signed = (old_ax.dot(anchor_axis) >= 0.) ? new_ax_raw : Vec3d(-new_ax_raw);
            const Eigen::Quaterniond q = Eigen::Quaterniond::FromTwoVectors(old_signed, new_signed);

            res.anchor.p1                   = eh.new_center + q * (anchor.p1 - eh.old_center);
            res.anchor.p2                   = safe_normalized(q * anchor_axis);
            res.anchor.radius               = new_local_r;
            res.anchor.source_mesh_topo_sig = new_sig;
            res.ok                          = (new_local_r > tol);
            if (!res.ok)
                res.reason = kReasonInvalidDatum;
            return res;
        }

        // Check if an opening plane of this hole was offset/translated in edited_planes.
        for (const auto &ep : corr.edited_planes) {
            const Vec3d on = safe_normalized(ep.old_normal);
            const Vec3d nn = safe_normalized(ep.new_normal);
            if (std::abs(on.dot(anchor_axis)) < kCos2Deg)
                continue;

            if (anchor.hole_role == HoleAnchorRole::OpeningRim) {
                if (on.dot(anchor_axis) >= kCos2Deg &&
                    std::abs((anchor_rim_center - ep.old_origin).dot(on)) <= std::max(0.02, 4. * tol)) {
                    if (nn.dot(on) < kCos1Deg) {
                        res.ok     = false;
                        res.reason = kReasonInvalidDatum;
                        return res;
                    }
                    const double dh = on.dot(ep.new_origin - ep.old_origin);
                    res.anchor.p1                   = anchor.p1 + dh * on;
                    res.anchor.source_mesh_topo_sig = new_sig;
                    res.ok                          = true;
                    return res;
                }
            } else if (anchor.hole_role == HoleAnchorRole::BoreStage &&
                       (anchor.axial_span_max - anchor.axial_span_min) > 4. * tol) {
                const Vec3d c_lo = anchor.p1 + anchor.axial_span_min * anchor_axis;
                const Vec3d c_hi = anchor.p1 + anchor.axial_span_max * anchor_axis;
                const double dh_along_axis = anchor_axis.dot(on * on.dot(ep.new_origin - ep.old_origin));
                if (std::abs((c_hi - ep.old_origin).dot(on)) <= std::max(0.02, 4. * tol)) {
                    if (nn.dot(on) < kCos1Deg || (anchor.axial_span_max + dh_along_axis - anchor.axial_span_min) <= 4. * tol) {
                        res.ok     = false;
                        res.reason = kReasonInvalidDatum;
                        return res;
                    }
                    res.anchor.axial_span_max += dh_along_axis;
                    res.anchor.source_mesh_topo_sig = new_sig;
                    res.ok = true;
                    return res;
                }
                if (std::abs((c_lo - ep.old_origin).dot(on)) <= std::max(0.02, 4. * tol)) {
                    if (nn.dot(on) < kCos1Deg || (anchor.axial_span_max - (anchor.axial_span_min + dh_along_axis)) <= 4. * tol) {
                        res.ok     = false;
                        res.reason = kReasonInvalidDatum;
                        return res;
                    }
                    res.anchor.axial_span_min += dh_along_axis;
                    res.anchor.source_mesh_topo_sig = new_sig;
                    res.ok = true;
                    return res;
                }
            }
        }

        res.anchor.source_mesh_topo_sig = new_sig;
        res.ok = true;
        return res;
    }

    case AnchorSourceKind::RealPlanarPatch: {
        const Vec3d old_n = safe_normalized(anchor.p2);
        const std::vector<bool> *cuts = (corr.origin == EditOrigin::EdgeFinish && corr.cut_faces.size() == new_mesh.indices.size())
            ? &corr.cut_faces : nullptr;

        if (corr.origin == EditOrigin::FaceEdit && !corr.edited_planes.empty()) {
            // If anchor.p1 still sits directly on an unmoved coplanar triangle of new_mesh, a separate
            // coplanar pad may have been edited while this pad stayed untouched — check displacement first.
            const double plane_tol = std::max(0.01, 4. * tol);
            const MeshFaceEdit::EditedPlaneMap *matched_ep = nullptr;
            for (const auto &ep : corr.edited_planes) {
                const Vec3d ep_on = safe_normalized(ep.old_normal);
                if (ep_on.dot(old_n) >= kCos1Deg && std::abs((anchor.p1 - ep.old_origin).dot(ep_on)) <= plane_tol) {
                    const Vec3d ep_nn = safe_normalized(ep.new_normal);
                    const bool plane_actually_changed =
                        std::abs((ep.new_origin - ep.old_origin).dot(ep_on)) > 2. * tol ||
                        ep_nn.dot(ep_on) < 1. - 1e-7;
                    if (plane_actually_changed &&
                        mesh_supports_planar_point(new_mesh, anchor.p1, old_n, tol, nullptr)) {
                        // Separate coplanar island remained unmoved at anchor.p1!
                        continue;
                    }
                    matched_ep = &ep;
                    break;
                }
            }

            if (matched_ep != nullptr) {
                const Vec3d ep_on = safe_normalized(matched_ep->old_normal);
                const Vec3d ep_nn = safe_normalized(matched_ep->new_normal);
                const Eigen::Quaterniond q = Eigen::Quaterniond::FromTwoVectors(ep_on, ep_nn);
                Vec3d cand_p1 = matched_ep->new_origin + q * (anchor.p1 - matched_ep->old_origin);
                bool any_coplanar = false;
                Vec3d fallback_pt = cand_p1;
                if (!mesh_supports_planar_point(new_mesh, cand_p1, ep_nn, tol, nullptr, &any_coplanar, &fallback_pt)) {
                    if (!any_coplanar) {
                        res.ok     = false;
                        res.reason = kReasonInvalidDatum;
                        return res;
                    }
                    cand_p1 = fallback_pt;
                }
                res.anchor.p1                   = cand_p1;
                res.anchor.p2                   = ep_nn;
                res.anchor.source_mesh_topo_sig = new_sig;
                res.ok                          = true;
                return res;
            }
        }

        // Untouched support plane verification (for both EdgeFinish and non-targeted FaceEdit):
        bool any_coplanar = false;
        Vec3d fallback_pt = anchor.p1;
        if (!mesh_supports_planar_point(new_mesh, anchor.p1, old_n, tol, cuts, &any_coplanar, &fallback_pt)) {
            if (!any_coplanar) {
                res.ok     = false;
                res.reason = kReasonInvalidDatum;
                return res;
            }
            res.anchor.p1 = fallback_pt;
        }
        res.anchor.source_mesh_topo_sig = new_sig;
        res.ok = true;
        return res;
    }

    case AnchorSourceKind::RealVertex: {
        if (corr.origin == EditOrigin::EdgeFinish) {
            if (!mesh_has_vertex_near(new_mesh, anchor.p1, 2. * tol, &corr.cut_faces)) {
                res.ok     = false;
                res.reason = kReasonEdgeChamfered;
                return res;
            }
            res.anchor.source_mesh_topo_sig = new_sig;
            res.ok = true;
            return res;
        }

        // FaceEdit: if unmoved and not on any displaced plane, verify vertex survives; else solve plane displacement.
        Vec3d new_pt = anchor.p1;
        if (!solve_displaced_vertex_from_planes(anchor.p1, old_mesh, corr, tol, new_pt) ||
            !mesh_has_vertex_near(new_mesh, new_pt, 4. * tol, nullptr)) {
            // Check if vertex belonged to a separate unmoved coplanar island:
            if (mesh_has_vertex_near(new_mesh, anchor.p1, 2. * tol, nullptr)) {
                new_pt = anchor.p1;
            } else {
                res.ok     = false;
                res.reason = kReasonInvalidDatum;
                return res;
            }
        }
        res.anchor.p1                   = new_pt;
        res.anchor.source_mesh_topo_sig = new_sig;
        res.ok                          = true;
        return res;
    }

    case AnchorSourceKind::RealStraightEdge: {
        if (corr.origin == EditOrigin::EdgeFinish) {
            const Vec3d dir = safe_normalized(anchor.p2 - anchor.p1);
            const double len = (anchor.p2 - anchor.p1).norm();
            for (const FinishedEdgeRecord &fe : corr.finished_edges) {
                if (fe.kind != MeshEdgeFinish::Kind::Straight)
                    continue;
                Vec3d fe_a = fe.local_p1;
                Vec3d fe_b = fe.local_p2;
                bool valid_ab = fe.has_endpoints;
                if (!valid_ab && old_mesh && fe.corner_indices.size() >= 2) {
                    const int i0 = fe.corner_indices[0];
                    const int i1 = fe.corner_indices[1];
                    if (i0 >= 0 && i1 >= 0 &&
                        size_t(i0) < old_mesh->vertices.size() &&
                        size_t(i1) < old_mesh->vertices.size()) {
                        fe_a = old_mesh->vertices[i0].cast<double>();
                        fe_b = old_mesh->vertices[i1].cast<double>();
                        valid_ab = true;
                    }
                }
                if (!valid_ab)
                    continue;
                const Vec3d fe_dir = safe_normalized(fe_b - fe_a);
                if (std::abs(fe_dir.dot(dir)) < kCos2Deg)
                    continue;
                const Vec3d da = fe_a - anchor.p1;
                if ((da - da.dot(dir) * dir).norm() > std::max(0.05, 4. * tol))
                    continue;
                const double s0 = da.dot(dir);
                const double s1 = (fe_b - anchor.p1).dot(dir);
                if (std::min(len, std::max(s0, s1)) - std::max(0., std::min(s0, s1)) > -4. * tol) {
                    res.ok     = false;
                    res.reason = kReasonEdgeChamfered;
                    return res;
                }
            }

            if (!verify_straight_edge_survives_on_mesh(new_mesh, anchor.p1, anchor.p2, tol, &corr.cut_faces)) {
                res.ok     = false;
                res.reason = kReasonEdgeChamfered;
                return res;
            }
            res.anchor.source_mesh_topo_sig = new_sig;
            res.ok = true;
            return res;
        }

        // FaceEdit: solve endpoint displacement and verify sharp crease survives on new_mesh.
        Vec3d np1 = anchor.p1;
        Vec3d np2 = anchor.p2;
        bool ok_solve = solve_displaced_vertex_from_planes(anchor.p1, old_mesh, corr, tol, np1) &&
                        solve_displaced_vertex_from_planes(anchor.p2, old_mesh, corr, tol, np2) &&
                        verify_straight_edge_survives_on_mesh(new_mesh, np1, np2, tol, nullptr);
        if (!ok_solve) {
            if (verify_straight_edge_survives_on_mesh(new_mesh, anchor.p1, anchor.p2, tol, nullptr)) {
                np1 = anchor.p1;
                np2 = anchor.p2;
            } else {
                res.ok     = false;
                res.reason = kReasonInvalidDatum;
                return res;
            }
        }
        res.anchor.p1                   = np1;
        res.anchor.p2                   = np2;
        res.anchor.source_mesh_topo_sig = new_sig;
        res.ok                          = true;
        return res;
    }

    case AnchorSourceKind::ThreePointCircle: {
        // Valid ONLY if all 3 sample_pts remain on unmodified surface triangles.
        // For mesh-fitted arcs/circles (e.g. discrete fillets), allow baseline chord/fit residual observed on old_mesh
        // up to a tight geometric cap while still rejecting any cut or displaced triangle.
        const double base_tol = 2. * tol;
        const double max_fit_res = std::max(4. * tol, std::min(0.05, 0.05 * std::max(anchor.radius, 0.)));
        for (const Vec3d &sp : anchor.sample_pts) {
            double allow_dist = base_tol;
            if (old_mesh && !old_mesh->indices.empty()) {
                double d_old_sq = std::numeric_limits<double>::infinity();
                for (const auto &otri : old_mesh->indices) {
                    const double d2 = point_triangle_distance_sq(
                        sp,
                        old_mesh->vertices[otri[0]].cast<double>(),
                        old_mesh->vertices[otri[1]].cast<double>(),
                        old_mesh->vertices[otri[2]].cast<double>());
                    if (d2 < d_old_sq) {
                        d_old_sq = d2;
                        if (d_old_sq <= base_tol * base_tol)
                            break;
                    }
                }
                const double d_old = std::sqrt(d_old_sq);
                if (std::isfinite(d_old) && d_old <= max_fit_res)
                    allow_dist = std::max(base_tol, d_old + base_tol);
            }
            const double max_dist_sq = allow_dist * allow_dist;
            const double cut_dist_sq = max_dist_sq;

            if (corr.origin == EditOrigin::EdgeFinish && corr.cut_faces.size() == new_mesh.indices.size()) {
                for (size_t f = 0; f < new_mesh.indices.size(); ++f) {
                    if (!corr.cut_faces[f])
                        continue;
                    const auto &tri = new_mesh.indices[f];
                    if (point_triangle_distance_sq(
                            sp,
                            new_mesh.vertices[tri[0]].cast<double>(),
                            new_mesh.vertices[tri[1]].cast<double>(),
                            new_mesh.vertices[tri[2]].cast<double>()) <= cut_dist_sq) {
                        res.ok     = false;
                        res.reason = kReasonThreePointModified;
                        return res;
                    }
                }
            }

            bool on_unmodified_tri = false;
            for (size_t f = 0; f < new_mesh.indices.size(); ++f) {
                if (corr.origin == EditOrigin::EdgeFinish && f < corr.cut_faces.size() && corr.cut_faces[f])
                    continue;
                if (!corr.source_facets.empty() &&
                    (f >= corr.source_facets.size() || corr.source_facets[f] == UINT32_MAX))
                    continue;

                const auto &ntri = new_mesh.indices[f];
                const Vec3d na = new_mesh.vertices[ntri[0]].cast<double>();
                const Vec3d nb = new_mesh.vertices[ntri[1]].cast<double>();
                const Vec3d nc = new_mesh.vertices[ntri[2]].cast<double>();
                if (point_triangle_distance_sq(sp, na, nb, nc) > max_dist_sq)
                    continue;

                if (corr.origin == EditOrigin::FaceEdit) {
                    if (old_mesh && f < corr.source_facets.size()) {
                        const uint32_t src_f = corr.source_facets[f];
                        if (src_f >= old_mesh->indices.size())
                            continue;
                        const auto &otri = old_mesh->indices[src_f];
                        const Vec3d oa = old_mesh->vertices[otri[0]].cast<double>();
                        const Vec3d ob = old_mesh->vertices[otri[1]].cast<double>();
                        const Vec3d oc = old_mesh->vertices[otri[2]].cast<double>();
                        // Check either identical triangle vertices OR coplanar unmoved patch surface containing sp on old_mesh:
                        const bool exact_same_tri =
                            (na - oa).squaredNorm() <= max_dist_sq &&
                            (nb - ob).squaredNorm() <= max_dist_sq &&
                            (nc - oc).squaredNorm() <= max_dist_sq;
                        if (!exact_same_tri) {
                            Vec3d nn, on;
                            if (!triangle_normal_unit(new_mesh, f, nn) ||
                                !triangle_normal_unit(*old_mesh, src_f, on) ||
                                nn.dot(on) < 1. - 1e-6 ||
                                std::abs((na - oa).dot(on)) > 2. * tol ||
                                point_triangle_distance_sq(sp, oa, ob, oc) > max_dist_sq) {
                                continue;
                            }
                            // Also reject if sp sat on an edited hole wall/rim that resized or moved!
                            bool on_edited_hole = false;
                            for (const auto &eh : corr.edited_holes) {
                                const Vec3d ax = safe_normalized(eh.old_axis);
                                const Vec3d d  = sp - eh.old_center;
                                const double r = (d - d.dot(ax) * ax).norm();
                                for (size_t s = 0; s < eh.old_diameters.size(); ++s) {
                                    const double old_r = 0.5 * eh.old_diameters[s];
                                    const bool changed = (eh.new_center - eh.old_center).norm() > tol ||
                                        (s < eh.new_diameters.size() && std::abs(eh.new_diameters[s] - eh.old_diameters[s]) > tol);
                                    if (changed && std::abs(r - old_r) <= std::max(0.05, 8. * tol)) {
                                        on_edited_hole = true;
                                        break;
                                    }
                                }
                                if (on_edited_hole)
                                    break;
                            }
                            if (on_edited_hole)
                                continue;
                        }
                    } else {
                        // Fallback without old_mesh: reject if sp lies on any displaced edited plane or changed hole.
                        bool touched_by_edit = false;
                        for (const auto &ep : corr.edited_planes) {
                            const Vec3d on = safe_normalized(ep.old_normal);
                            const Vec3d nn = safe_normalized(ep.new_normal);
                            const bool moved = std::abs((ep.new_origin - ep.old_origin).dot(on)) > 2. * tol ||
                                               nn.dot(on) < 1. - 1e-6;
                            if (moved &&
                                (std::abs((sp - ep.old_origin).dot(on)) <= 4. * tol ||
                                 std::abs((sp - ep.new_origin).dot(nn)) <= 4. * tol)) {
                                touched_by_edit = true;
                                break;
                            }
                        }
                        for (const auto &eh : corr.edited_holes) {
                            const Vec3d ax = safe_normalized(eh.old_axis);
                            const Vec3d d  = sp - eh.old_center;
                            const double r = (d - d.dot(ax) * ax).norm();
                            for (size_t s = 0; s < eh.old_diameters.size(); ++s) {
                                const bool changed = (eh.new_center - eh.old_center).norm() > tol ||
                                    (s < eh.new_diameters.size() && std::abs(eh.new_diameters[s] - eh.old_diameters[s]) > tol);
                                if (changed && (std::abs(r - 0.5 * eh.old_diameters[s]) <= std::max(0.05, 8. * tol) ||
                                                (s < eh.new_diameters.size() && std::abs(r - 0.5 * eh.new_diameters[s]) <= std::max(0.05, 8. * tol)))) {
                                    touched_by_edit = true;
                                    break;
                                }
                            }
                            if (touched_by_edit)
                                break;
                        }
                        if (touched_by_edit)
                            continue;
                    }
                }

                on_unmodified_tri = true;
                break;
            }

            if (!on_unmodified_tri) {
                res.ok     = false;
                res.reason = kReasonThreePointModified;
                return res;
            }
        }

        res.anchor.source_mesh_topo_sig = new_sig;
        res.ok = true;
        return res;
    }

    case AnchorSourceKind::SectionDependent: {
        // Section-dependent anchor edited in place becomes invalid if the mesh region changed.
        res.ok     = false;
        res.reason = kReasonInvalidDatum;
        return res;
    }
    }

    res.ok     = false;
    res.reason = kReasonInvalidDatum;
    return res;
}

// ============================================================================
// Tier 2 Rebinding (Strict 1:1 Unique Feature Extraction & Matching)
// ============================================================================

struct LocalCircleFit {
    Vec3d  center = Vec3d::Zero();
    double radius = 0.;
};

std::optional<LocalCircleFit> fit_local_circle_from_loop(
    const std::vector<MeshFaceEdit::BoundaryEdge> &loop,
    const std::vector<stl_vertex>                 &local_verts,
    const Vec3d                                   &local_plane_normal,
    double                                         local_tol)
{
    if (loop.size() < 8)
        return std::nullopt;

    // Filter chord-interior collinear Steiner points in local space.
    std::vector<Vec3d> raw;
    raw.reserve(loop.size());
    for (const auto &be : loop) {
        if (be.from < 0 || size_t(be.from) >= local_verts.size())
            return std::nullopt;
        const Vec3d p = local_verts[be.from].cast<double>();
        if (raw.empty() || (p - raw.back()).norm() > 2. * local_tol)
            raw.push_back(p);
    }
    if (raw.size() > 1 && (raw.front() - raw.back()).norm() <= 2. * local_tol)
        raw.pop_back();
    if (raw.size() < 8)
        return std::nullopt;

    std::vector<Vec3d> corners;
    corners.reserve(raw.size());
    const size_t m = raw.size();
    for (size_t i = 0; i < m; ++i) {
        const Vec3d &prev = raw[(i + m - 1) % m];
        const Vec3d &curr = raw[i];
        const Vec3d &next = raw[(i + 1) % m];
        const Vec3d u = curr - prev;
        const Vec3d v = next - curr;
        const double un = u.norm();
        const double vn = v.norm();
        if (un <= 2. * local_tol || vn <= 2. * local_tol)
            continue;
        if (u.dot(v) > 0. && u.cross(v).norm() <= 1e-4 * un * vn)
            continue;
        corners.push_back(curr);
    }
    if (corners.size() < 8)
        return std::nullopt;

    const Vec3d n = safe_normalized(local_plane_normal);
    const auto [ux, uy] = make_perp_basis(n);
    const Vec3d a0 = corners.front();

    std::vector<Eigen::Vector2d> xy;
    xy.reserve(corners.size());
    Eigen::Vector2d mean = Eigen::Vector2d::Zero();
    double z_mean = 0.;
    for (const Vec3d &p : corners) {
        const Vec3d d = p - a0;
        const double z = d.dot(n);
        if (std::abs(z) > 8. * local_tol)
            return std::nullopt;
        z_mean += z;
        xy.emplace_back(d.dot(ux), d.dot(uy));
        mean += xy.back();
    }
    z_mean /= double(corners.size());
    mean /= double(corners.size());

    Eigen::Matrix2d fit = Eigen::Matrix2d::Zero();
    Eigen::Vector2d rhs = Eigen::Vector2d::Zero();
    for (const auto &p : xy) {
        const Eigen::Vector2d q = p - mean;
        fit += q * q.transpose();
        rhs += q.squaredNorm() * q;
    }
    const double tr = fit.trace();
    if (!std::isfinite(tr) || tr <= 0. || fit.determinant() <= 1e-12 * tr * tr)
        return std::nullopt;

    const Eigen::Vector2d c2 = mean + 0.5 * (fit.inverse() * rhs);
    double r = 0.;
    for (const auto &p : xy)
        r += (p - c2).norm();
    r /= double(xy.size());
    if (!std::isfinite(r) || r <= 4. * local_tol)
        return std::nullopt;

    const double allowed = std::max(6. * local_tol, 0.005 * r);
    for (const auto &p : xy)
        if (std::abs((p - c2).norm() - r) > allowed)
            return std::nullopt;

    const Vec3d center = a0 + z_mean * n + c2.x() * ux + c2.y() * uy;
    return LocalCircleFit{center, r};
}

struct HoleCandidate {
    HoleAnchorRole role             = HoleAnchorRole::BoreStage;
    Vec3d          center           = Vec3d::Zero();
    Vec3d          axis             = Vec3d::UnitZ();
    double         radius           = 0.;
    double         axial_span_min   = 0.;
    double         axial_span_max   = 0.;
    bool           is_chamfer_mouth = false;
};

struct PlaneCandidate {
    Vec3d              origin = Vec3d::Zero();
    Vec3d              normal = Vec3d::UnitZ();
    std::vector<int>   faces;
};

struct EdgeCandidate {
    Vec3d p1 = Vec3d::Zero();
    Vec3d p2 = Vec3d::Zero();
};

struct Tier2MeshCandidates {
    uint64_t                    topo_sig  = 0;
    double                      local_tol = 1e-5;
    const indexed_triangle_set *mesh      = nullptr;

    std::vector<HoleCandidate>  holes;
    std::vector<PlaneCandidate> planes;
    std::vector<EdgeCandidate>  edges;
    std::vector<Vec3d>          unique_vertices;
    std::vector<Vec3d>          sharp_corner_vertices;
};

Tier2MeshCandidates extract_tier2_candidates(
    const indexed_triangle_set &mesh,
    const Eigen::Matrix3d      &volume_linear)
{
    Tier2MeshCandidates out;
    out.mesh      = &mesh;
    out.topo_sig  = ViewTransparency::topology_signature(mesh);
    out.local_tol = compute_local_mesh_tolerance(mesh);
    if (mesh.vertices.empty() || mesh.indices.empty())
        return out;

    // Weld coincident vertices within local_tol using quantized spatial buckets.
    const double inv_cell = 1. / std::max(1e-6, 2. * out.local_tol);
    struct QKey {
        int64_t x, y, z;
        bool operator<(const QKey &o) const noexcept { return std::tie(x, y, z) < std::tie(o.x, o.y, o.z); }
    };
    std::map<QKey, int> welded_map;
    std::vector<int> vert_to_welded(mesh.vertices.size(), -1);
    for (size_t i = 0; i < mesh.vertices.size(); ++i) {
        const Vec3d p = mesh.vertices[i].cast<double>();
        if (!p.allFinite())
            continue;
        const QKey q{
            int64_t(std::llround(p.x() * inv_cell)),
            int64_t(std::llround(p.y() * inv_cell)),
            int64_t(std::llround(p.z() * inv_cell))
        };
        auto [it, inserted] = welded_map.emplace(q, int(out.unique_vertices.size()));
        if (inserted)
            out.unique_vertices.push_back(p);
        vert_to_welded[i] = it->second;
    }

    auto face_analysis = MeshFaceEdit::analyze(mesh, volume_linear, [] { return false; });
    if (face_analysis && face_analysis->geometry) {
        const auto &a = *face_analysis->geometry;

        // 1. Planar patches & sharp corner vertices
        std::vector<std::vector<Vec3d>> welded_incident_normals(out.unique_vertices.size());
        out.planes.reserve(face_analysis->patches.size());
        for (size_t pid = 0; pid < face_analysis->patches.size(); ++pid) {
            const auto &patch = face_analysis->patches[pid];
            if (patch.faces.empty())
                continue;
            const Vec3d local_n = work_normal_to_local(a, a.patch_normals[pid]);
            Vec3d acc = Vec3d::Zero();
            size_t cnt = 0;
            for (int f : patch.faces) {
                for (int vid : a.mesh.indices[f]) {
                    const Vec3d lp = a.original_vertices[vid].cast<double>();
                    acc += lp;
                    ++cnt;
                    const int wid = (vid >= 0 && size_t(vid) < vert_to_welded.size()) ? vert_to_welded[vid] : -1;
                    if (wid >= 0) {
                        auto &nlist = welded_incident_normals[wid];
                        if (std::none_of(nlist.begin(), nlist.end(),
                                         [&](const Vec3d &en) { return en.dot(local_n) >= 0.995; }))
                            nlist.push_back(local_n);
                    }
                }
            }
            const Vec3d origin = cnt > 0 ? Vec3d(acc / double(cnt))
                                         : a.original_vertices[a.mesh.indices[patch.faces.front()][0]].cast<double>();
            out.planes.push_back({origin, local_n, patch.faces});
        }

        for (size_t wid = 0; wid < out.unique_vertices.size(); ++wid) {
            const auto &nlist = welded_incident_normals[wid];
            if (nlist.size() >= 3) {
                // Verify 3 normals span 3D (not coaxial around a cylinder edge).
                bool full_rank = false;
                for (size_t i = 0; i < nlist.size() && !full_rank; ++i)
                    for (size_t j = i + 1; j < nlist.size() && !full_rank; ++j)
                        for (size_t k = j + 1; k < nlist.size(); ++k)
                            if (std::abs(nlist[i].dot(nlist[j].cross(nlist[k]))) > 1e-2) {
                                full_rank = true;
                                break;
                            }
                if (full_rank)
                    out.sharp_corner_vertices.push_back(out.unique_vertices[wid]);
            }
        }

        // 2. Deduplicated sharp straight edges from patch boundary loops
        auto seam_corner = [&](int patch_id, const std::vector<MeshFaceEdit::BoundaryEdge> &loop, size_t idx) {
            const auto &edge = loop[idx];
            const int outside = a.face_patch[edge.outside];
            if (a.face_patch[loop[(idx + loop.size() - 1) % loop.size()].outside] != outside)
                return true;
            for (int f : a.incident[edge.from])
                if (a.face_patch[f] != patch_id && a.face_patch[f] != outside)
                    return true;
            return false;
        };

        std::set<std::pair<int, int>> seen_edge_endpoints;
        for (size_t pid = 0; pid < face_analysis->patches.size(); ++pid) {
            for (const auto &loop : face_analysis->patches[pid].loops) {
                const size_t count = loop.size();
                if (count < 3)
                    continue;
                size_t first = 0;
                while (first < count && !seam_corner(int(pid), loop, first))
                    ++first;
                if (first == count)
                    continue;

                for (size_t start = first, finish = first + 1; finish <= first + count; ++finish) {
                    if (!seam_corner(int(pid), loop, finish % count))
                        continue;
                    const int v_from = loop[start % count].from;
                    const int v_to   = loop[finish % count].from;
                    const Vec3d p_from = a.original_vertices[v_from].cast<double>();
                    const Vec3d p_to   = a.original_vertices[v_to].cast<double>();
                    const Vec3d seg    = p_to - p_from;
                    const double len   = seg.norm();
                    if (len > 4. * out.local_tol) {
                        const Vec3d dir = seg / len;
                        bool all_collinear = true;
                        for (size_t at = start + 1; at < finish; ++at) {
                            const Vec3d pm = a.original_vertices[loop[at % count].from].cast<double>() - p_from;
                            if ((pm - pm.dot(dir) * dir).norm() > 4. * out.local_tol) {
                                all_collinear = false;
                                break;
                            }
                        }
                        if (all_collinear) {
                            const int w0 = vert_to_welded[v_from];
                            const int w1 = vert_to_welded[v_to];
                            if (w0 >= 0 && w1 >= 0 && w0 != w1 &&
                                seen_edge_endpoints.insert(std::minmax(w0, w1)).second) {
                                out.edges.push_back({p_from, p_to});
                            }
                        }
                    }
                    start = finish;
                }
            }
        }

        // 3. Recognized holes -> BoreStage, OpeningRim, StepRim
        const auto holes = MeshFaceEdit::find_all_holes(*face_analysis, [] { return false; });
        std::vector<int> face_hole_tag(a.mesh.indices.size(), -1);
        for (size_t hi = 0; hi < holes.size(); ++hi) {
            const auto &hole = holes[hi];
            if (!hole)
                continue;
            for (int f : hole->faces)
                if (f >= 0 && size_t(f) < face_hole_tag.size())
                    face_hole_tag[f] = int(hi);

            const Vec3d work_axis = safe_normalized(
                hole->profile.segments.empty() ? hole->axis : hole->profile.oriented_axis);
            const Vec3d local_axis = work_dir_to_local(a, work_axis);
            const double axial_scale = (a.from_work * work_axis).norm();

            // Build vertex -> constant stage index map (-1 if conical bevel interior vertex)
            std::unordered_map<int, size_t> const_stage_of_vert;
            for (const auto &vw : hole->vertex_weights)
                if (vw.stage_a == vw.stage_b && vw.stage_a < hole->diameters.size())
                    const_stage_of_vert[vw.vertex] = vw.stage_a;

            // Connected cylindrical bore bands
            std::unordered_map<int, size_t> cyl_face_stage;
            for (int f : hole->faces) {
                const auto &tri = a.mesh.indices[f];
                auto it0 = const_stage_of_vert.find(tri[0]);
                auto it1 = const_stage_of_vert.find(tri[1]);
                auto it2 = const_stage_of_vert.find(tri[2]);
                if (it0 != const_stage_of_vert.end() &&
                    it1 != const_stage_of_vert.end() &&
                    it2 != const_stage_of_vert.end() &&
                    it0->second == it1->second && it1->second == it2->second) {
                    cyl_face_stage[f] = it0->second;
                }
            }

            std::unordered_map<int, bool> visited_cyl;
            for (int seed : hole->faces) {
                auto it_seed = cyl_face_stage.find(seed);
                if (it_seed == cyl_face_stage.end() || visited_cyl[seed])
                    continue;
                const size_t stage_idx = it_seed->second;
                std::vector<int> queue{seed};
                visited_cyl[seed] = true;
                double h_lo = std::numeric_limits<double>::infinity();
                double h_hi = -std::numeric_limits<double>::infinity();

                for (size_t qi = 0; qi < queue.size(); ++qi) {
                    const int cf = queue[qi];
                    for (int vid : a.mesh.indices[cf]) {
                        const double h = (a.mesh.vertices[vid] - hole->center).dot(work_axis);
                        h_lo = std::min(h_lo, h);
                        h_hi = std::max(h_hi, h);
                    }
                    for (int nb : a.face_neighbors[cf]) {
                        auto it_nb = cyl_face_stage.find(nb);
                        if (it_nb != cyl_face_stage.end() && it_nb->second == stage_idx && !visited_cyl[nb]) {
                            visited_cyl[nb] = true;
                            queue.push_back(nb);
                        }
                    }
                }

                if (std::isfinite(h_lo) && std::isfinite(h_hi) && (h_hi - h_lo) > 4. * a.tolerance) {
                    const Vec3d work_mid = hole->center + 0.5 * (h_lo + h_hi) * work_axis;
                    const Vec3d local_mid = work_pt_to_local(a, work_mid);
                    const double local_r = work_circle_radius_to_local(a, work_axis, 0.5 * hole->diameters[stage_idx]);
                    const double half_len = 0.5 * (h_hi - h_lo) * (std::isfinite(axial_scale) && axial_scale > 0. ? axial_scale : 1.);
                    out.holes.push_back({HoleAnchorRole::BoreStage, local_mid, local_axis, local_r, -half_len, +half_len, false});
                }
            }

            // OpeningRim candidates on hole->openings
            for (int op_patch : hole->openings) {
                if (op_patch < 0 || size_t(op_patch) >= face_analysis->patches.size())
                    continue;
                const Vec3d local_patch_n = work_normal_to_local(a, a.patch_normals[op_patch]);
                for (const auto &loop : face_analysis->patches[op_patch].loops) {
                    const bool borders_this_hole = std::any_of(loop.begin(), loop.end(), [&](const auto &be) {
                        return be.outside >= 0 && size_t(be.outside) < face_hole_tag.size() && face_hole_tag[be.outside] == int(hi);
                    });
                    if (!borders_this_hole)
                        continue;
                    const auto fit = fit_local_circle_from_loop(loop, a.original_vertices, local_patch_n, out.local_tol);
                    if (!fit.has_value())
                        continue;
                    // Check if the adjacent wall faces around this opening loop are conical bevels rather than a cylindrical stage.
                    size_t cyl_adj = 0, wall_adj = 0;
                    for (const auto &be : loop) {
                        if (be.outside >= 0 && size_t(be.outside) < face_hole_tag.size() && face_hole_tag[be.outside] == int(hi)) {
                            ++wall_adj;
                            if (cyl_face_stage.find(be.outside) != cyl_face_stage.end())
                                ++cyl_adj;
                        }
                    }
                    const bool is_bevel_mouth = (wall_adj > 0 && cyl_adj * 2 < wall_adj);
                    out.holes.push_back({HoleAnchorRole::OpeningRim, fit->center, local_patch_n, fit->radius, 0., 0., is_bevel_mouth});
                }
            }

            // StepRim candidates on hole->planar_patches
            for (int sh_patch : hole->planar_patches) {
                if (sh_patch < 0 || size_t(sh_patch) >= face_analysis->patches.size())
                    continue;
                const Vec3d local_patch_n = work_normal_to_local(a, a.patch_normals[sh_patch]);
                for (const auto &loop : face_analysis->patches[sh_patch].loops) {
                    const auto fit = fit_local_circle_from_loop(loop, a.original_vertices, local_patch_n, out.local_tol);
                    if (fit.has_value())
                        out.holes.push_back({HoleAnchorRole::StepRim, fit->center, local_patch_n, fit->radius, 0., 0., false});
                }
            }
        }
        return out;
    }

    // Fallback extractor when mesh is open / non-manifold (e.g. open surface fixtures):
    const std::vector<Vec3i> neighbors = its_face_neighbors(mesh);
    std::vector<Vec3d> face_normals(mesh.indices.size(), Vec3d::Zero());
    std::vector<char> valid_face(mesh.indices.size(), false);
    for (size_t f = 0; f < mesh.indices.size(); ++f)
        valid_face[f] = triangle_normal_unit(mesh, f, face_normals[f]);

    std::vector<int> face_patch(mesh.indices.size(), -1);
    for (size_t seed = 0; seed < mesh.indices.size(); ++seed) {
        if (!valid_face[seed] || face_patch[seed] != -1)
            continue;
        const int pid = int(out.planes.size());
        PlaneCandidate &pc = out.planes.emplace_back();
        pc.normal = face_normals[seed];
        pc.faces.push_back(int(seed));
        face_patch[seed] = pid;
        const Vec3d seed_pt = mesh.vertices[mesh.indices[seed][0]].cast<double>();

        for (size_t qi = 0; qi < pc.faces.size(); ++qi) {
            const int cf = pc.faces[qi];
            for (int k = 0; k < 3; ++k) {
                const int nb = neighbors[cf][k];
                if (nb >= 0 && valid_face[nb] && face_patch[nb] == -1 &&
                    face_normals[nb].dot(pc.normal) >= 0.9999 &&
                    std::abs((mesh.vertices[mesh.indices[nb][0]].cast<double>() - seed_pt).dot(pc.normal)) <= 4. * out.local_tol) {
                    face_patch[nb] = pid;
                    pc.faces.push_back(nb);
                }
            }
        }
        Vec3d acc = Vec3d::Zero();
        for (int f : pc.faces)
            for (int k = 0; k < 3; ++k)
                acc += mesh.vertices[mesh.indices[f][k]].cast<double>();
        pc.origin = acc / double(3 * pc.faces.size());
    }

    // Fallback sharp/boundary edges merged per coplanar/collinear segment
    std::set<std::pair<int, int>> raw_sharp_pairs;
    for (size_t f = 0; f < mesh.indices.size(); ++f) {
        if (!valid_face[f])
            continue;
        for (int k = 0; k < 3; ++k) {
            const int nb = neighbors[f][k];
            if (nb < 0 || !valid_face[nb] || face_patch[nb] != face_patch[f]) {
                const int w0 = vert_to_welded[mesh.indices[f][k]];
                const int w1 = vert_to_welded[mesh.indices[f][(k + 1) % 3]];
                if (w0 >= 0 && w1 >= 0 && w0 != w1)
                    raw_sharp_pairs.insert(std::minmax(w0, w1));
            }
        }
    }
    for (const auto &[w0, w1] : raw_sharp_pairs)
        out.edges.push_back({out.unique_vertices[w0], out.unique_vertices[w1]});
    out.sharp_corner_vertices = out.unique_vertices;
    return out;
}

struct DirectHoleMatch {
    HoleAnchorRole role           = HoleAnchorRole::BoreStage;
    Vec3d          center         = Vec3d::Zero();
    Vec3d          axis           = Vec3d::UnitZ();
    double         radius         = 0.;
    double         axial_span_min = 0.;
    double         axial_span_max = 0.;
    bool           bore_exists    = false;
};

int popcount_u64(uint64_t x) noexcept
{
    int c = 0;
    while (x) {
        x &= (x - 1u);
        ++c;
    }
    return c;
}

// Direct scale-invariant cylindrical bore / opening-rim detector for holes missed by MeshFaceEdit::find_all_holes
// (e.g. cylindrical bores with a fillet at one end such as V4.STL Ø35, or chamfered/stepped bores).
std::optional<DirectHoleMatch> detect_direct_cylindrical_hole(
    const indexed_triangle_set &mesh,
    const Vec3d                &query_center,
    const Vec3d                &query_axis_raw,
    double                      query_radius,
    double                      local_tol,
    bool                        check_opening_rim,
    bool                        use_axial_window = false,
    double                      win_lo_rel       = 0.,
    double                      win_hi_rel       = 0.)
{
    if (mesh.indices.empty() || !std::isfinite(query_radius) || query_radius <= 4. * local_tol)
        return std::nullopt;

    const Vec3d axis = safe_normalized(query_axis_raw);
    const auto [u_perp, v_perp] = make_perp_basis(axis);
    const double pos_tol = std::max(0.05, 4. * local_tol);
    const double r_tol   = std::max(0.02, std::max(4. * local_tol, 0.005 * query_radius));

    struct BoreTriSpan {
        double   lo   = 0.;
        double   hi   = 0.;
        uint64_t mask = 0;
    };
    std::vector<BoreTriSpan> spans;
    for (size_t f = 0; f < mesh.indices.size(); ++f) {
        Vec3d fn;
        if (!triangle_normal_unit(mesh, f, fn))
            continue;
        if (std::abs(fn.dot(axis)) > 0.15)
            continue;
        const auto &tri = mesh.indices[f];
        bool ok = true;
        double t_lo = std::numeric_limits<double>::infinity();
        double t_hi = -std::numeric_limits<double>::infinity();
        Vec3d rad_sum = Vec3d::Zero();
        for (int k = 0; k < 3; ++k) {
            const Vec3d rel = mesh.vertices[tri[k]].cast<double>() - query_center;
            const double h  = rel.dot(axis);
            const Vec3d rad = rel - h * axis;
            const double rn = rad.norm();
            if (std::abs(rn - query_radius) > r_tol || fn.dot(rad) > -0.5 * rn) {
                ok = false;
                break;
            }
            t_lo = std::min(t_lo, h);
            t_hi = std::max(t_hi, h);
            rad_sum += rad;
        }
        if (!ok || t_hi <= t_lo)
            continue;
        const double ang = std::atan2(rad_sum.dot(v_perp), rad_sum.dot(u_perp));
        int bin = int(std::floor((ang + PI) * (36.0 / (2.0 * PI))));
        bin = std::clamp(bin, 0, 35);
        spans.push_back({t_lo, t_hi, uint64_t(1) << bin});
    }
    if (spans.empty())
        return std::nullopt;

    std::sort(spans.begin(), spans.end(), [](const BoreTriSpan &a, const BoreTriSpan &b) {
        return a.lo < b.lo;
    });
    std::vector<BoreTriSpan> bands;
    for (const auto &s : spans) {
        if (bands.empty() || s.lo > bands.back().hi + pos_tol)
            bands.push_back(s);
        else {
            bands.back().hi = std::max(bands.back().hi, s.hi);
            bands.back().mask |= s.mask;
        }
    }

    std::vector<BoreTriSpan> matched_bands;
    bool any_coaxial_bore = false;
    for (const auto &b : bands) {
        if ((b.hi - b.lo) <= 4. * local_tol || popcount_u64(b.mask) < 18)
            continue;
        any_coaxial_bore = true;
        bool overlaps = false;
        if (use_axial_window && (win_hi_rel - win_lo_rel) > 8. * local_tol)
            overlaps = (std::min(b.hi, win_hi_rel) - std::max(b.lo, win_lo_rel)) > 4. * local_tol;
        else
            overlaps = (b.lo - pos_tol <= 0. && 0. <= b.hi + pos_tol);
        if (overlaps)
            matched_bands.push_back(b);
    }

    if (matched_bands.size() != 1) {
        if (any_coaxial_bore) {
            DirectHoleMatch partial;
            partial.bore_exists = true;
            return partial;
        }
        return std::nullopt;
    }

    const BoreTriSpan &band = matched_bands.front();
    if (check_opening_rim) {
        const bool at_lo = std::abs(band.lo) <= pos_tol && band.hi > pos_tol;
        const bool at_hi = std::abs(band.hi) <= pos_tol && band.lo < -pos_tol;
        if (at_lo || at_hi) {
            const Vec3d outward = at_lo ? Vec3d(-axis) : axis;
            uint64_t rim_mask = 0;
            for (size_t f = 0; f < mesh.indices.size(); ++f) {
                Vec3d fn;
                if (!triangle_normal_unit(mesh, f, fn))
                    continue;
                if (fn.dot(outward) < kCos2Deg)
                    continue;
                const auto &tri = mesh.indices[f];
                const Vec3d p0 = mesh.vertices[tri[0]].cast<double>();
                if (std::abs((p0 - query_center).dot(outward)) > 4. * local_tol)
                    continue;
                for (int k = 0; k < 3; ++k) {
                    const Vec3d rel = mesh.vertices[tri[k]].cast<double>() - query_center;
                    const double h = rel.dot(outward);
                    if (std::abs(h) > 4. * local_tol)
                        continue;
                    const Vec3d rad = rel - h * outward;
                    if (std::abs(rad.norm() - query_radius) <= r_tol) {
                        const double ang = std::atan2(rad.dot(v_perp), rad.dot(u_perp));
                        int bin = int(std::floor((ang + PI) * (36.0 / (2.0 * PI))));
                        rim_mask |= (uint64_t(1) << std::clamp(bin, 0, 35));
                    }
                }
            }
            if (popcount_u64(rim_mask) >= 18) {
                DirectHoleMatch m;
                m.role           = HoleAnchorRole::OpeningRim;
                m.center         = query_center;
                m.axis           = outward;
                m.radius         = query_radius;
                m.axial_span_min = 0.;
                m.axial_span_max = 0.;
                m.bore_exists    = true;
                return m;
            }
        }
    }

    DirectHoleMatch m;
    m.role           = HoleAnchorRole::BoreStage;
    m.center         = query_center + 0.5 * (band.lo + band.hi) * axis;
    m.axis           = axis;
    m.radius         = query_radius;
    m.axial_span_min = -0.5 * (band.hi - band.lo);
    m.axial_span_max = +0.5 * (band.hi - band.lo);
    m.bore_exists    = true;
    return m;
}

RebindAnchorResult rebind_anchor_tier2(
    const FeatureAnchor       &anchor,
    const Tier2MeshCandidates &cands)
{
    RebindAnchorResult res;
    res.anchor = anchor;
    const double tol        = cands.local_tol;
    const double match_tol  = std::max(0.05, 4. * tol);

    switch (anchor.source_kind) {
    case AnchorSourceKind::RecognizedHole: {
        const Vec3d anchor_axis = safe_normalized(anchor.p2);
        const double a_base     = anchor.p1.dot(anchor_axis);
        const double a_lo       = a_base + std::min(anchor.axial_span_min, anchor.axial_span_max);
        const double a_hi       = a_base + std::max(anchor.axial_span_min, anchor.axial_span_max);
        const double a_span     = a_hi - a_lo;

        std::vector<const HoleCandidate *> matched;
        for (const HoleCandidate &hc : cands.holes) {
            if (hc.role != anchor.hole_role)
                continue;

            const double dot = hc.axis.dot(anchor_axis);
            if (anchor.hole_role == HoleAnchorRole::BoreStage) {
                if (std::abs(dot) < kCos2Deg)
                    continue;
            } else {
                if (dot < kCos2Deg)
                    continue;
            }

            const Vec3d dc = hc.center - anchor.p1;
            const double rad_off = (dc - dc.dot(anchor_axis) * anchor_axis).norm();
            if (rad_off > match_tol)
                continue;

            const double c_base = hc.center.dot(anchor_axis);
            const double s0 = (dot >= 0.) ? hc.axial_span_min : -hc.axial_span_max;
            const double s1 = (dot >= 0.) ? hc.axial_span_max : -hc.axial_span_min;
            const double c_lo = c_base + std::min(s0, s1);
            const double c_hi = c_base + std::max(s0, s1);
            const double c_span = c_hi - c_lo;

            bool axial_overlap = false;
            if (anchor.hole_role == HoleAnchorRole::BoreStage && a_span > 8. * tol && c_span > 8. * tol) {
                axial_overlap = (std::min(a_hi, c_hi) - std::max(a_lo, c_lo)) > 4. * tol;
            } else {
                axial_overlap = std::max(a_lo, c_lo) <= std::min(a_hi, c_hi) + match_tol;
            }
            if (!axial_overlap)
                continue;

            matched.push_back(&hc);
        }

        if (matched.size() != 1) {
            if (matched.empty() && cands.mesh &&
                (anchor.hole_role == HoleAnchorRole::BoreStage || anchor.hole_role == HoleAnchorRole::OpeningRim)) {
                const bool is_bore = (anchor.hole_role == HoleAnchorRole::BoreStage);
                const auto direct = detect_direct_cylindrical_hole(
                    *cands.mesh, anchor.p1, anchor_axis, anchor.radius, tol,
                    !is_bore, is_bore,
                    std::min(anchor.axial_span_min, anchor.axial_span_max),
                    std::max(anchor.axial_span_min, anchor.axial_span_max));
                if (direct && direct->radius > 0.) {
                    if (is_bore && direct->role == HoleAnchorRole::BoreStage) {
                        const double d_lo = (direct->center - anchor.p1).dot(anchor_axis) + direct->axial_span_min;
                        const double d_hi = (direct->center - anchor.p1).dot(anchor_axis) + direct->axial_span_max;
                        if (d_lo > 0. || d_hi < 0.) {
                            res.anchor.p1             = direct->center;
                            res.anchor.axial_span_min = direct->axial_span_min;
                            res.anchor.axial_span_max = direct->axial_span_max;
                        } else {
                            res.anchor.axial_span_min = d_lo;
                            res.anchor.axial_span_max = d_hi;
                        }
                        res.anchor.source_mesh_topo_sig = cands.topo_sig;
                        res.ok                          = true;
                        return res;
                    }
                    if (!is_bore && direct->role == HoleAnchorRole::OpeningRim &&
                        direct->axis.dot(anchor_axis) >= kCos2Deg) {
                        res.anchor.p1                   = direct->center;
                        res.anchor.p2                   = direct->axis;
                        res.anchor.radius               = direct->radius;
                        res.anchor.source_mesh_topo_sig = cands.topo_sig;
                        res.ok                          = true;
                        return res;
                    }
                }
                if (!is_bore && direct && direct->bore_exists) {
                    res.ok     = false;
                    res.reason = kReasonOpeningChamfered;
                    return res;
                }
            }
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }

        const HoleCandidate &best = *matched.front();
        // If an OpeningRim became a newly chamfered conical bevel mouth whose radius jumped away from the pinned sharp rim,
        // reject jumping to the larger chamfer mouth!
        if (anchor.hole_role == HoleAnchorRole::OpeningRim &&
            best.is_chamfer_mouth &&
            std::abs(best.radius - anchor.radius) > std::max(0.02, 4. * tol)) {
            res.ok     = false;
            res.reason = kReasonOpeningChamfered;
            return res;
        }

        const bool flip = (best.axis.dot(anchor_axis) < 0.);
        res.anchor.p1                   = best.center;
        res.anchor.p2                   = flip ? Vec3d(-best.axis) : best.axis;
        res.anchor.radius               = best.radius;
        res.anchor.axial_span_min       = flip ? -best.axial_span_max : best.axial_span_min;
        res.anchor.axial_span_max       = flip ? -best.axial_span_min : best.axial_span_max;
        res.anchor.source_mesh_topo_sig = cands.topo_sig;
        res.ok                          = true;
        return res;
    }

    case AnchorSourceKind::RealPlanarPatch: {
        if (!cands.mesh) {
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }
        const Vec3d anchor_n = safe_normalized(anchor.p2);
        std::vector<const PlaneCandidate *> matched;
        for (const PlaneCandidate &pc : cands.planes) {
            if (pc.normal.dot(anchor_n) < kCos2Deg)
                continue;
            if (std::abs((pc.origin - anchor.p1).dot(anchor_n)) > match_tol)
                continue;

            bool near_patch = false;
            const double hit_sq = match_tol * match_tol;
            for (int f : pc.faces) {
                const auto &tri = cands.mesh->indices[f];
                if (point_triangle_distance_sq(
                        anchor.p1,
                        cands.mesh->vertices[tri[0]].cast<double>(),
                        cands.mesh->vertices[tri[1]].cast<double>(),
                        cands.mesh->vertices[tri[2]].cast<double>()) <= hit_sq) {
                    near_patch = true;
                    break;
                }
            }
            if (near_patch)
                matched.push_back(&pc);
        }

        if (matched.size() != 1) {
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }

        const PlaneCandidate &best = *matched.front();
        const Eigen::Hyperplane<double, 3> new_plane(best.normal, best.origin);
        res.anchor.p1                   = new_plane.projection(anchor.p1);
        res.anchor.p2                   = best.normal;
        res.anchor.source_mesh_topo_sig = cands.topo_sig;
        res.ok                          = true;
        return res;
    }

    case AnchorSourceKind::RealStraightEdge: {
        const Vec3d seg = anchor.p2 - anchor.p1;
        const double len = seg.norm();
        if (len <= 2. * tol) {
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }
        const Vec3d dir = seg / len;
        std::vector<const EdgeCandidate *> matched;
        for (const EdgeCandidate &ec : cands.edges) {
            const Vec3d cseg = ec.p2 - ec.p1;
            const double clen = cseg.norm();
            if (clen <= 2. * tol)
                continue;
            const Vec3d cdir = cseg / clen;
            if (std::abs(cdir.dot(dir)) < kCos2Deg)
                continue;
            const Vec3d d0 = ec.p1 - anchor.p1;
            if ((d0 - d0.dot(dir) * dir).norm() > match_tol)
                continue;
            const double s0 = d0.dot(dir);
            const double s1 = (ec.p2 - anchor.p1).dot(dir);
            const double lo = std::min(s0, s1);
            const double hi = std::max(s0, s1);
            if (std::min(len, hi) - std::max(0., lo) <= 4. * tol)
                continue;
            if (std::abs(lo) > match_tol || std::abs(hi - len) > match_tol)
                continue;
            matched.push_back(&ec);
        }

        if (matched.size() != 1) {
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }

        const EdgeCandidate &best = *matched.front();
        const bool same_order = ((best.p2 - best.p1).dot(dir) >= 0.);
        res.anchor.p1                   = same_order ? best.p1 : best.p2;
        res.anchor.p2                   = same_order ? best.p2 : best.p1;
        res.anchor.source_mesh_topo_sig = cands.topo_sig;
        res.ok                          = true;
        return res;
    }

    case AnchorSourceKind::RealVertex: {
        // First check unique exact welded vertex within 4 * tol; otherwise unique sharp corner vertex within match_tol.
        std::vector<Vec3d> exact_hits;
        const double exact_sq = (4. * tol) * (4. * tol);
        for (const Vec3d &v : cands.unique_vertices)
            if ((v - anchor.p1).squaredNorm() <= exact_sq)
                exact_hits.push_back(v);

        if (exact_hits.size() == 1) {
            res.anchor.p1                   = exact_hits.front();
            res.anchor.source_mesh_topo_sig = cands.topo_sig;
            res.ok                          = true;
            return res;
        }
        if (exact_hits.size() >= 2) {
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }

        std::vector<Vec3d> corner_hits;
        const double corner_sq = match_tol * match_tol;
        for (const Vec3d &v : cands.sharp_corner_vertices)
            if ((v - anchor.p1).squaredNorm() <= corner_sq)
                corner_hits.push_back(v);

        if (corner_hits.size() != 1) {
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }
        res.anchor.p1                   = corner_hits.front();
        res.anchor.source_mesh_topo_sig = cands.topo_sig;
        res.ok                          = true;
        return res;
    }

    case AnchorSourceKind::ThreePointCircle: {
        if (!cands.mesh || cands.mesh->indices.empty()) {
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }
        const double hit_tol = std::max(4. * tol, std::min(0.025, 0.05 * std::max(anchor.radius, 0.)));
        const double hit_sq = hit_tol * hit_tol;
        for (const Vec3d &sp : anchor.sample_pts) {
            bool on_surface = false;
            for (const auto &tri : cands.mesh->indices) {
                if (point_triangle_distance_sq(
                        sp,
                        cands.mesh->vertices[tri[0]].cast<double>(),
                        cands.mesh->vertices[tri[1]].cast<double>(),
                        cands.mesh->vertices[tri[2]].cast<double>()) <= hit_sq) {
                    on_surface = true;
                    break;
                }
            }
            if (!on_surface) {
                res.ok     = false;
                res.reason = kReasonInvalidDatum;
                return res;
            }
        }
        if (!Measure::circle_from_three_points(anchor.sample_pts[0], anchor.sample_pts[1], anchor.sample_pts[2])) {
            res.ok     = false;
            res.reason = kReasonInvalidDatum;
            return res;
        }
        res.anchor.source_mesh_topo_sig = cands.topo_sig;
        res.ok                          = true;
        return res;
    }

    case AnchorSourceKind::SectionDependent: {
        if (anchor.source_mesh_topo_sig != 0 && anchor.source_mesh_topo_sig == cands.topo_sig) {
            res.ok = true;
            return res;
        }
        res.ok     = false;
        res.reason = kReasonInvalidDatum;
        return res;
    }
    }

    res.ok     = false;
    res.reason = kReasonInvalidDatum;
    return res;
}

void refresh_local_committed_value(Item &item)
{
    if (item.invalidated_permanently)
        return;
    const SectionSnapshot &sec1 = (item.first.source_kind == AnchorSourceKind::SectionDependent)
        ? item.first.section_state : SectionSnapshot{};
    const auto wf1 = anchor_to_world_feature(item.first, item.kind, true, Transform3d::Identity(), nullptr, sec1);
    if (wf1.status != EvalStatus::Valid || !wf1.feature.has_value())
        return;

    std::optional<Measure::SurfaceFeature> wf2;
    if (item.uses_second_anchor()) {
        const SectionSnapshot &sec2 = (item.second.source_kind == AnchorSourceKind::SectionDependent)
            ? item.second.section_state : SectionSnapshot{};
        const auto r2 = anchor_to_world_feature(item.second, item.kind, false, Transform3d::Identity(), nullptr, sec2);
        if (r2.status != EvalStatus::Valid || !r2.feature.has_value())
            return;
        wf2 = r2.feature;
    }

    const ScalarEvalOutput sc = compute_scalar_from_world_features(item, *wf1.feature, wf2);
    if (sc.ok && std::isfinite(sc.value))
        item.committed_value = sc.value;
}

// ============================================================================
// Hex string codec helpers for locale/XML-safe 3MF serialization
// ============================================================================

std::string encode_hex_string(std::string_view s)
{
    if (s.empty())
        return "-";
    static constexpr char kHex[] = "0123456789abcdef";
    std::string out;
    out.reserve(s.size() * 2);
    for (unsigned char c : s) {
        out.push_back(kHex[(c >> 4) & 0x0f]);
        out.push_back(kHex[c & 0x0f]);
    }
    return out;
}

int hex_nibble(char c) noexcept
{
    if (c >= '0' && c <= '9')
        return c - '0';
    if (c >= 'a' && c <= 'f')
        return 10 + (c - 'a');
    if (c >= 'A' && c <= 'F')
        return 10 + (c - 'A');
    return -1;
}

bool decode_hex_string(std::string_view token, std::string &out)
{
    out.clear();
    if (token == "-")
        return true;
    if (token.empty() || (token.size() % 2u) != 0u || (token.size() / 2u) > kMaxStringLen)
        return false;
    out.reserve(token.size() / 2u);
    for (size_t i = 0; i < token.size(); i += 2u) {
        const int hi = hex_nibble(token[i]);
        const int lo = hex_nibble(token[i + 1u]);
        if (hi < 0 || lo < 0)
            return false;
        out.push_back(char((hi << 4) | lo));
    }
    return true;
}

} // namespace

// ============================================================================
// SectionSnapshot
// ============================================================================

bool SectionSnapshot::is_plane_active(const Eigen::Vector4d &plane) noexcept
{
    if (!plane.head<3>().allFinite() || !std::isfinite(plane[3]))
        return false;
    if (std::abs(plane[3]) >= 0.5 * std::numeric_limits<double>::max())
        return false;
    return plane.head<3>().squaredNorm() > 1e-12;
}

double SectionSnapshot::plane_distance(const Eigen::Vector4d &plane, const Vec3d &world_pt) noexcept
{
    const Vec3d n(plane[0], plane[1], plane[2]);
    const double len = n.norm();
    if (!std::isfinite(len) || len <= 1e-15 || !std::isfinite(plane[3]))
        return std::numeric_limits<double>::infinity();
    return (-n.dot(world_pt) + plane[3]) / len;
}

SectionSnapshot SectionSnapshot::from_plane_data(
    bool                         active,
    const std::array<double, 4> &first_plane,
    const std::array<double, 4> &second_plane) noexcept
{
    SectionSnapshot snap;
    snap.active    = active;
    snap.planes[0] = Eigen::Vector4d(first_plane[0], first_plane[1], first_plane[2], first_plane[3]);
    snap.planes[1] = Eigen::Vector4d(second_plane[0], second_plane[1], second_plane[2], second_plane[3]);
    return snap;
}

bool SectionSnapshot::operator==(const SectionSnapshot &other) const noexcept
{
    if (!active && !other.active)
        return true;
    if (active != other.active)
        return false;

    for (size_t i = 0; i < 2; ++i) {
        const bool a_act = is_plane_active(planes[i]);
        const bool b_act = is_plane_active(other.planes[i]);
        if (a_act != b_act)
            return false;
        if (a_act) {
            const double na = planes[i].head<3>().norm();
            const double nb = other.planes[i].head<3>().norm();
            const Eigen::Vector4d pa = planes[i] / na;
            const Eigen::Vector4d pb = other.planes[i] / nb;
            if ((pa - pb).cwiseAbs().maxCoeff() > 1e-6)
                return false;
        }
    }
    return true;
}

// ============================================================================
// FeatureAnchor
// ============================================================================

Measure::SurfaceFeatureType FeatureAnchor::effective_feature_type(Kind item_kind, bool is_first) const noexcept
{
    if (feature_type != Measure::SurfaceFeatureType::Undef)
        return feature_type;

    switch (source_kind) {
    case AnchorSourceKind::RealVertex:
        return Measure::SurfaceFeatureType::Point;
    case AnchorSourceKind::RealStraightEdge:
        return Measure::SurfaceFeatureType::Edge;
    case AnchorSourceKind::RealPlanarPatch:
        return Measure::SurfaceFeatureType::Plane;
    case AnchorSourceKind::RecognizedHole:
    case AnchorSourceKind::ThreePointCircle:
        return Measure::SurfaceFeatureType::Circle;
    case AnchorSourceKind::SectionDependent: {
        if (item_kind == Kind::CircleDiameter || item_kind == Kind::CircleDistance)
            return Measure::SurfaceFeatureType::Circle;
        if (radius > 0.)
            return Measure::SurfaceFeatureType::Circle;
        if ((sample_pts[1] - sample_pts[0]).squaredNorm() > 1e-18 &&
            (sample_pts[2] - sample_pts[0]).squaredNorm() > 1e-18)
            return Measure::SurfaceFeatureType::Circle;
        if (item_kind == Kind::Perpendicular) {
            if (is_first && p2.squaredNorm() > 1e-18)
                return Measure::SurfaceFeatureType::Plane;
            if (!is_first && p2.squaredNorm() <= 1e-18)
                return Measure::SurfaceFeatureType::Point;
            return p2.squaredNorm() > 1e-18 ? Measure::SurfaceFeatureType::Plane
                                            : Measure::SurfaceFeatureType::Point;
        }
        if (p2.squaredNorm() <= 1e-18)
            return Measure::SurfaceFeatureType::Point;
        return Measure::SurfaceFeatureType::Plane;
    }
    }
    return Measure::SurfaceFeatureType::Point;
}

void FeatureAnchor::transform_in_place(const Transform3d &t)
{
    if (!t.matrix().allFinite())
        return;
    const Eigen::Matrix3d L = t.linear();
    const double det = L.determinant();
    if (!std::isfinite(det) || std::abs(det) <= 1e-18)
        return;

    switch (source_kind) {
    case AnchorSourceKind::RealVertex:
        p1 = t * p1;
        break;

    case AnchorSourceKind::RealStraightEdge:
        p1 = t * p1;
        p2 = t * p2;
        break;

    case AnchorSourceKind::RealPlanarPatch:
        p1 = t * p1;
        p2 = transform_outward_plane_normal(L, p2);
        break;

    case AnchorSourceKind::RecognizedHole: {
        const MappedCircleStats cs = map_circle_through_affine(
            p1, p2, radius, axial_span_min, axial_span_max, t, false);
        p1             = cs.center;
        p2             = cs.axis;
        radius         = cs.radius;
        axial_span_min = cs.axial_min;
        axial_span_max = cs.axial_max;
        break;
    }

    case AnchorSourceKind::ThreePointCircle: {
        const Vec3d old_n = p2;
        for (Vec3d &sp : sample_pts)
            sp = t * sp;
        if (const auto circ = Measure::circle_from_three_points(sample_pts[0], sample_pts[1], sample_pts[2])) {
            auto [c, r, n] = circ->get_circle();
            if (old_n.squaredNorm() > 1e-12 && n.dot(transform_outward_plane_normal(L, old_n)) < 0.)
                n = -n;
            p1     = c;
            p2     = n;
            radius = r;
        } else {
            p1 = t * p1;
        }
        break;
    }

    case AnchorSourceKind::SectionDependent: {
        const auto ft = effective_feature_type();
        if (ft == Measure::SurfaceFeatureType::Edge) {
            p1 = t * p1;
            p2 = t * p2;
        } else if (ft == Measure::SurfaceFeatureType::Plane) {
            p1 = t * p1;
            p2 = transform_outward_plane_normal(L, p2);
        } else if (ft == Measure::SurfaceFeatureType::Circle) {
            for (Vec3d &sp : sample_pts)
                if (sp.squaredNorm() > 0.)
                    sp = t * sp;
            const MappedCircleStats cs = map_circle_through_affine(
                p1, p2, radius, axial_span_min, axial_span_max, t, false);
            p1     = cs.center;
            p2     = cs.axis;
            radius = cs.radius;
        } else {
            p1 = t * p1;
        }
        break;
    }
    }
}

// ============================================================================
// EditCorrespondence & PreviewSyncToken
// ============================================================================

EditCorrespondence::EditCorrespondence(
    const MeshFaceEdit::Result   &face_result,
    const MeshFaceEdit::Analysis *face_analysis)
{
    origin        = EditOrigin::FaceEdit;
    edited_holes  = face_result.edited_holes;
    edited_planes = face_result.edited_planes;
    source_facets = face_result.source_facets;
    if (face_analysis && face_analysis->geometry) {
        from_work     = face_analysis->geometry->from_work;
        has_from_work = true;
    }
    if (!face_result.mesh.vertices.empty())
        local_tolerance = compute_local_mesh_tolerance(face_result.mesh);
}

EditCorrespondence::EditCorrespondence(
    const MeshEdgeFinish::Analysis &edge_analysis,
    const std::vector<size_t>      &selected_edge_indices,
    const MeshEdgeFinish::Result   &edge_result,
    double                          cut_size)
{
    (void)cut_size;
    origin        = EditOrigin::EdgeFinish;
    cut_faces     = edge_result.cut_faces;
    source_facets = edge_result.source_facets;
    from_work     = edge_analysis.from_work;
    has_from_work = true;
    if (!edge_result.mesh.vertices.empty())
        local_tolerance = compute_local_mesh_tolerance(edge_result.mesh);

    finished_edges.reserve(selected_edge_indices.size());
    for (size_t eid : selected_edge_indices) {
        if (eid >= edge_analysis.edges.size())
            continue;
        const MeshEdgeFinish::Edge &we = edge_analysis.edges[eid];
        FinishedEdgeRecord rec;
        rec.kind           = we.kind;
        rec.corner_indices = we.corners;

        if (we.kind == MeshEdgeFinish::Kind::Rim) {
            rec.local_p1      = work_pt_to_local(edge_analysis, we.center);
            rec.local_p2      = work_normal_to_local(edge_analysis, we.normal);
            rec.has_endpoints = true;
        } else if (we.corners.size() >= 2 &&
                   we.corners[0] >= 0 && we.corners[1] >= 0 &&
                   size_t(we.corners[0]) < edge_analysis.original_vertices.size() &&
                   size_t(we.corners[1]) < edge_analysis.original_vertices.size()) {
            rec.local_p1      = edge_analysis.original_vertices[we.corners[0]].cast<double>();
            rec.local_p2      = edge_analysis.original_vertices[we.corners[1]].cast<double>();
            rec.has_endpoints = true;
        }
        finished_edges.push_back(std::move(rec));
    }
}

EditCorrespondence EditCorrespondence::from_face_edit(
    const MeshFaceEdit::Result   &face_result,
    const MeshFaceEdit::Analysis *face_analysis)
{
    return EditCorrespondence(face_result, face_analysis);
}

EditCorrespondence EditCorrespondence::from_edge_finish(
    const MeshEdgeFinish::Analysis &edge_analysis,
    const std::vector<size_t>      &selected_edge_indices,
    const MeshEdgeFinish::Result   &edge_result,
    double                          cut_size)
{
    return EditCorrespondence(edge_analysis, selected_edge_indices, edge_result, cut_size);
}

bool PreviewSyncToken::matches_active(
    uint64_t           active_volume_uid,
    uint64_t           active_base_mesh_topo_sig,
    uint64_t           active_request_generation,
    const Transform3d &active_world_pose,
    double             active_preview_dz,
    double             pose_eps) const noexcept
{
    if (volume_uid == 0 || volume_uid != active_volume_uid)
        return false;
    if (base_mesh_topo_sig == 0 || base_mesh_topo_sig != active_base_mesh_topo_sig)
        return false;
    if (request_generation != active_request_generation)
        return false;
    if (!std::isfinite(preview_dz) || !std::isfinite(active_preview_dz) ||
        std::abs(preview_dz - active_preview_dz) > pose_eps)
        return false;
    if (!world_pose.matrix().allFinite() || !active_world_pose.matrix().allFinite())
        return false;
    return (world_pose.matrix() - active_world_pose.matrix()).cwiseAbs().maxCoeff() <= pose_eps;
}

// ============================================================================
// Anchor Builders & Hole Circle Classification
// ============================================================================

FeatureAnchor make_vertex_anchor(uint64_t volume_uid, uint64_t topo_sig, const Vec3d &local_pt)
{
    FeatureAnchor a;
    a.source_kind          = AnchorSourceKind::RealVertex;
    a.volume_uid           = volume_uid;
    a.source_mesh_topo_sig = topo_sig;
    a.p1                   = local_pt;
    a.feature_type         = Measure::SurfaceFeatureType::Point;
    return a;
}

FeatureAnchor make_edge_anchor(
    uint64_t volume_uid, uint64_t topo_sig,
    const Vec3d &local_start, const Vec3d &local_end,
    bool measure_center_point)
{
    FeatureAnchor a;
    a.source_kind          = AnchorSourceKind::RealStraightEdge;
    a.volume_uid           = volume_uid;
    a.source_mesh_topo_sig = topo_sig;
    a.p1                   = local_start;
    a.p2                   = local_end;
    a.feature_type         = measure_center_point ? Measure::SurfaceFeatureType::Point
                                                  : Measure::SurfaceFeatureType::Edge;
    return a;
}

FeatureAnchor make_plane_anchor(
    uint64_t volume_uid, uint64_t topo_sig,
    const Vec3d &local_origin, const Vec3d &local_outward_normal)
{
    FeatureAnchor a;
    a.source_kind          = AnchorSourceKind::RealPlanarPatch;
    a.volume_uid           = volume_uid;
    a.source_mesh_topo_sig = topo_sig;
    a.p1                   = local_origin;
    a.p2                   = safe_normalized(local_outward_normal);
    a.feature_type         = Measure::SurfaceFeatureType::Plane;
    return a;
}

static FeatureAnchor make_hole_anchor(
    uint64_t volume_uid, uint64_t topo_sig, HoleAnchorRole role,
    const Vec3d &local_center, const Vec3d &local_outward_axis, double local_radius,
    double axial_span_min = 0., double axial_span_max = 0.,
    bool measure_center_point = false)
{
    FeatureAnchor a;
    a.source_kind          = AnchorSourceKind::RecognizedHole;
    a.hole_role            = role;
    a.volume_uid           = volume_uid;
    a.source_mesh_topo_sig = topo_sig;
    a.p1                   = local_center;
    a.p2                   = safe_normalized(local_outward_axis);
    a.radius               = local_radius;
    a.axial_span_min       = std::min(axial_span_min, axial_span_max);
    a.axial_span_max       = std::max(axial_span_min, axial_span_max);
    a.feature_type         = measure_center_point ? Measure::SurfaceFeatureType::Point
                                                  : Measure::SurfaceFeatureType::Circle;
    return a;
}

std::optional<FeatureAnchor> make_three_point_circle_anchor(
    uint64_t volume_uid, uint64_t topo_sig,
    const std::array<Vec3d, 3> &local_sample_pts,
    bool measure_center_point)
{
    const auto circ = Measure::circle_from_three_points(
        local_sample_pts[0], local_sample_pts[1], local_sample_pts[2]);
    if (!circ.has_value())
        return std::nullopt;
    const auto [center, radius, normal] = circ->get_circle();
    FeatureAnchor a;
    a.source_kind          = AnchorSourceKind::ThreePointCircle;
    a.volume_uid           = volume_uid;
    a.source_mesh_topo_sig = topo_sig;
    a.p1                   = center;
    a.p2                   = safe_normalized(normal);
    a.radius               = radius;
    a.sample_pts           = local_sample_pts;
    a.feature_type         = measure_center_point ? Measure::SurfaceFeatureType::Point
                                                  : Measure::SurfaceFeatureType::Circle;
    return a;
}

FeatureAnchor make_section_dependent_anchor(
    uint64_t volume_uid, uint64_t topo_sig,
    const Measure::SurfaceFeature &local_feature,
    const SectionSnapshot &section_snapshot)
{
    FeatureAnchor a;
    a.source_kind          = AnchorSourceKind::SectionDependent;
    a.volume_uid           = volume_uid;
    a.source_mesh_topo_sig = topo_sig;
    a.section_state        = section_snapshot;
    a.feature_type         = local_feature.get_type();

    switch (local_feature.get_type()) {
    case Measure::SurfaceFeatureType::Point:
        a.p1 = local_feature.get_point();
        break;
    case Measure::SurfaceFeatureType::Edge: {
        const auto [s, e] = local_feature.get_edge();
        a.p1 = s;
        a.p2 = e;
        break;
    }
    case Measure::SurfaceFeatureType::Circle: {
        const auto [c, r, n] = local_feature.get_circle();
        a.p1     = c;
        a.p2     = safe_normalized(n);
        a.radius = r;
        break;
    }
    case Measure::SurfaceFeatureType::Plane: {
        const auto [idx, n, o] = local_feature.get_plane();
        (void)idx;
        a.p1 = o;
        a.p2 = safe_normalized(n);
        break;
    }
    case Measure::SurfaceFeatureType::Undef:
        break;
    }
    return a;
}

std::optional<FeatureAnchor> classify_recognized_hole_circle_on_mesh(
    uint64_t                    volume_uid,
    const indexed_triangle_set &local_mesh,
    const Vec3d                &local_circle_center,
    const Vec3d                &local_circle_normal,
    double                      local_circle_radius,
    const Eigen::Matrix3d      &volume_linear)
{
    const Tier2MeshCandidates cands = extract_tier2_candidates(local_mesh, volume_linear);
    const Vec3d n = safe_normalized(local_circle_normal);
    const double pos_tol = std::max(0.05, 4. * cands.local_tol);
    const double r_tol   = std::max(0.05, 4. * cands.local_tol);

    // Prefer exact OpeningRim / StepRim match on planar circle first; otherwise BoreStage spanning center.
    std::vector<const HoleCandidate *> rim_matches;
    for (const HoleCandidate &hc : cands.holes) {
        if (hc.role != HoleAnchorRole::OpeningRim && hc.role != HoleAnchorRole::StepRim)
            continue;
        if (std::abs(hc.axis.dot(n)) < kCos2Deg)
            continue;
        const Vec3d dc = hc.center - local_circle_center;
        if ((dc - dc.dot(n) * n).norm() <= pos_tol &&
            std::abs(dc.dot(n)) <= pos_tol &&
            std::abs(hc.radius - local_circle_radius) <= r_tol) {
            rim_matches.push_back(&hc);
        }
    }
    if (rim_matches.size() == 1) {
        const HoleCandidate &hc = *rim_matches.front();
        return make_hole_anchor(volume_uid, cands.topo_sig, hc.role,
                                hc.center, hc.axis, hc.radius, hc.axial_span_min, hc.axial_span_max);
    }

    std::vector<const HoleCandidate *> bore_matches;
    for (const HoleCandidate &hc : cands.holes) {
        if (hc.role != HoleAnchorRole::BoreStage)
            continue;
        if (std::abs(hc.axis.dot(n)) < kCos2Deg)
            continue;
        const Vec3d dc = local_circle_center - hc.center;
        const double axial_pos = dc.dot(hc.axis);
        if ((dc - axial_pos * hc.axis).norm() <= pos_tol &&
            axial_pos >= hc.axial_span_min - pos_tol &&
            axial_pos <= hc.axial_span_max + pos_tol &&
            std::abs(hc.radius - local_circle_radius) <= r_tol) {
            bore_matches.push_back(&hc);
        }
    }
    if (bore_matches.size() == 1) {
        const HoleCandidate &hc = *bore_matches.front();
        return make_hole_anchor(volume_uid, cands.topo_sig, HoleAnchorRole::BoreStage,
                                hc.center, hc.axis, hc.radius, hc.axial_span_min, hc.axial_span_max);
    }

    // Direct cylindrical bore / rim fallback for holes not recognized by MeshFaceEdit::find_all_holes
    // (e.g. bores with a fillet at one end, or chamfered/partial cylindrical holes).
    if (auto direct = detect_direct_cylindrical_hole(
            local_mesh, local_circle_center, n, local_circle_radius, cands.local_tol, true);
        direct && direct->radius > 0.) {
        return make_hole_anchor(volume_uid, cands.topo_sig, direct->role,
                                direct->center, direct->axis, direct->radius,
                                direct->axial_span_min, direct->axial_span_max);
    }
    return std::nullopt;
}

// ============================================================================
// Evaluation Engine (O(1) Fast Path + Tier 1 Preview + Tier 2 Unmapped Fallback)
// ============================================================================

namespace {

std::string format_invalid_reason_for_item(const Item &item, const std::string &raw_reason)
{
    if (raw_reason.empty())
        return kReasonInvalidDatum;
    if (raw_reason == kReasonThreePointModified) {
        if (item.kind == Kind::CircleDiameter && item.prefer_strict_distance)
            return kReasonFilletModified;
        if (item.kind == Kind::Chamfer)
            return kReasonChamferModified;
    }
    return raw_reason;
}

EvalStatus merge_eval_status(EvalStatus a, EvalStatus b) noexcept
{
    return (uint8_t(a) >= uint8_t(b)) ? a : b;
}

EvaluatedItem evaluate_item_impl(
    const Item                                       &item,
    const std::vector<VolumeEvalInput>               &volumes,
    const SectionSnapshot                            &active_section,
    std::unordered_map<uint64_t, Tier2MeshCandidates> &tier2_cache)
{
    EvaluatedItem out;
    out.id              = item.id;
    out.kind            = item.kind;
    out.unit            = item.unit;
    out.committed_value = item.committed_value;
    out.value           = item.committed_value;

    if (item.invalidated_permanently) {
        out.status        = EvalStatus::InvalidatedGeometry;
        out.status_reason = item.invalid_reason.empty() ? kReasonInvalidDatum : item.invalid_reason;
        return out;
    }

    const auto find_vol = [&](uint64_t uid) -> const VolumeEvalInput * {
        for (const VolumeEvalInput &v : volumes)
            if (v.volume_uid == uid)
                return &v;
        return nullptr;
    };

    const bool two_anchors = item.uses_second_anchor();
    const VolumeEvalInput *vol1 = find_vol(item.first.volume_uid);
    const VolumeEvalInput *vol2 = two_anchors ? find_vol(item.second.volume_uid) : nullptr;
    if (!vol1 || (two_anchors && !vol2)) {
        out.status        = EvalStatus::InvalidatedGeometry;
        out.status_reason = kReasonInvalidDatum;
        return out;
    }

    const auto resolve_committed_anchor = [&](const FeatureAnchor &anc, const VolumeEvalInput &vol,
                                              FeatureAnchor &out_anc, std::string &out_reason) -> bool {
        out_anc = anc;
        if (!vol.committed_mesh)
            return true; // Allow O(1) evaluation when committed_mesh is omitted and topo_sig == 0.
        const uint64_t cur_sig = ViewTransparency::topology_signature(*vol.committed_mesh);
        if (anc.source_mesh_topo_sig == 0 || anc.source_mesh_topo_sig == cur_sig)
            return true; // Fast O(1) path: zero mesh feature analysis!

        auto it = tier2_cache.find(vol.volume_uid);
        if (it == tier2_cache.end())
            it = tier2_cache.emplace(vol.volume_uid, extract_tier2_candidates(*vol.committed_mesh, vol.world_trafo.linear())).first;
        const RebindAnchorResult rb = rebind_anchor_tier2(anc, it->second);
        if (!rb.ok) {
            out_reason = rb.reason.empty() ? kReasonInvalidDatum : rb.reason;
            return false;
        }
        out_anc = rb.anchor;
        return true;
    };

    FeatureAnchor base_a1;
    FeatureAnchor base_a2;
    std::string reason;
    if (!resolve_committed_anchor(item.first, *vol1, base_a1, reason) ||
        (two_anchors && !resolve_committed_anchor(item.second, *vol2, base_a2, reason))) {
        out.status        = EvalStatus::InvalidatedGeometry;
        out.status_reason = reason.empty() ? kReasonInvalidDatum : reason;
        return out;
    }

    // Evaluate committed geometry in O(1):
    const WorldFeatureBuildResult c_wf1 = anchor_to_world_feature(
        base_a1, item.kind, true, vol1->world_trafo, vol1->committed_mesh, active_section);
    WorldFeatureBuildResult c_wf2;
    if (two_anchors) {
        c_wf2 = anchor_to_world_feature(
            base_a2, item.kind, false, vol2->world_trafo, vol2->committed_mesh, active_section);
    }

    const EvalStatus committed_status = two_anchors
        ? merge_eval_status(c_wf1.status, c_wf2.status)
        : c_wf1.status;

    if (committed_status == EvalStatus::InvalidatedGeometry ||
        committed_status == EvalStatus::InvalidatedBySection) {
        out.status = committed_status;
        out.status_reason = !c_wf1.reason.empty() ? c_wf1.reason
                          : !c_wf2.reason.empty() ? c_wf2.reason
                          : (committed_status == EvalStatus::InvalidatedBySection ? kReasonSectionChanged : kReasonInvalidDatum);
        return out;
    }

    const ScalarEvalOutput committed_scalar = compute_scalar_from_world_features(
        item, *c_wf1.feature, two_anchors ? c_wf2.feature : std::nullopt);
    if (!committed_scalar.ok) {
        out.status        = EvalStatus::InvalidatedGeometry;
        out.status_reason = kReasonInvalidDatum;
        return out;
    }

    out.committed_value   = committed_scalar.value;
    out.value             = committed_scalar.value;
    out.world_from        = committed_scalar.from;
    out.world_to          = committed_scalar.to;
    out.world_label       = committed_scalar.label;
    out.world_first       = c_wf1.feature;

    const bool any_preview = (vol1->preview_mesh != nullptr) ||
                             (two_anchors && vol2->preview_mesh != nullptr);
    if (!any_preview) {
        out.status = committed_status; // Valid or HiddenBySection
        return out;
    }

    // Tier 1 Preview evaluation:
    const auto resolve_preview_anchor = [&](const FeatureAnchor &committed_anc, const VolumeEvalInput &vol,
                                            FeatureAnchor &out_prev_anc, std::string &out_prev_reason) -> bool {
        if (!vol.preview_mesh) {
            out_prev_anc = committed_anc;
            return true;
        }
        if (vol.preview_correspondence) {
            const RebindAnchorResult rb = rebind_anchor_tier1(
                committed_anc, *vol.preview_mesh, *vol.preview_correspondence, vol.committed_mesh);
            if (!rb.ok) {
                out_prev_reason = rb.reason.empty() ? kReasonInvalidDatum : rb.reason;
                return false;
            }
            out_prev_anc = rb.anchor;
            return true;
        }
        // Defensive fallback if preview_mesh was supplied without EditCorrespondence: enforce Tier-2 strict uniqueness.
        const Tier2MeshCandidates pcands = extract_tier2_candidates(*vol.preview_mesh, vol.world_trafo.linear());
        const RebindAnchorResult rb = rebind_anchor_tier2(committed_anc, pcands);
        if (!rb.ok) {
            out_prev_reason = rb.reason.empty() ? kReasonInvalidDatum : rb.reason;
            return false;
        }
        out_prev_anc = rb.anchor;
        return true;
    };

    FeatureAnchor prev_a1;
    FeatureAnchor prev_a2;
    std::string prev_reason;
    if (!resolve_preview_anchor(base_a1, *vol1, prev_a1, prev_reason) ||
        (two_anchors && !resolve_preview_anchor(base_a2, *vol2, prev_a2, prev_reason))) {
        out.status        = EvalStatus::InvalidatedGeometry;
        out.status_reason = format_invalid_reason_for_item(item, prev_reason);
        out.has_preview   = false;
        out.preview_value.reset();
        out.preview_delta.reset();
        return out;
    }

    const auto make_preview_trafo = [](const VolumeEvalInput &vol) {
        Transform3d t = vol.world_trafo;
        if (std::isfinite(vol.preview_world_dz) && vol.preview_world_dz != 0.)
            t.pretranslate(Vec3d(0., 0., vol.preview_world_dz));
        return t;
    };

    const Transform3d p_trafo1 = make_preview_trafo(*vol1);
    const indexed_triangle_set *p_mesh1 = vol1->preview_mesh ? vol1->preview_mesh : vol1->committed_mesh;
    const WorldFeatureBuildResult p_wf1 = anchor_to_world_feature(
        prev_a1, item.kind, true, p_trafo1, p_mesh1, active_section);

    WorldFeatureBuildResult p_wf2;
    if (two_anchors) {
        const Transform3d p_trafo2 = make_preview_trafo(*vol2);
        const indexed_triangle_set *p_mesh2 = vol2->preview_mesh ? vol2->preview_mesh : vol2->committed_mesh;
        p_wf2 = anchor_to_world_feature(
            prev_a2, item.kind, false, p_trafo2, p_mesh2, active_section);
    }

    const EvalStatus preview_status = two_anchors
        ? merge_eval_status(p_wf1.status, p_wf2.status)
        : p_wf1.status;

    if (preview_status != EvalStatus::Valid) {
        out.status = preview_status;
        if (preview_status == EvalStatus::InvalidatedGeometry || preview_status == EvalStatus::InvalidatedBySection) {
            out.status_reason = !p_wf1.reason.empty() ? p_wf1.reason
                              : !p_wf2.reason.empty() ? p_wf2.reason
                              : (preview_status == EvalStatus::InvalidatedBySection ? kReasonSectionChanged : kReasonInvalidDatum);
        }
        out.has_preview = false;
        out.preview_value.reset();
        out.preview_delta.reset();
        return out;
    }

    const ScalarEvalOutput prev_scalar = compute_scalar_from_world_features(
        item, *p_wf1.feature, two_anchors ? p_wf2.feature : std::nullopt);
    if (!prev_scalar.ok) {
        out.status        = EvalStatus::InvalidatedGeometry;
        out.status_reason = kReasonInvalidDatum;
        out.has_preview   = false;
        out.preview_value.reset();
        out.preview_delta.reset();
        return out;
    }

    out.status            = EvalStatus::Valid;
    out.has_preview       = true;
    out.preview_value     = prev_scalar.value;
    out.preview_delta     = prev_scalar.value - out.committed_value;
    out.value             = prev_scalar.value;
    out.world_from        = prev_scalar.from;
    out.world_to          = prev_scalar.to;
    out.world_label       = prev_scalar.label;
    out.world_first       = p_wf1.feature;
    return out;
}

} // namespace

EvaluatedItem evaluate_item(
    const Item                         &item,
    const std::vector<VolumeEvalInput> &volumes,
    const SectionSnapshot              &active_section)
{
    std::unordered_map<uint64_t, Tier2MeshCandidates> tier2_cache;
    return evaluate_item_impl(item, volumes, active_section, tier2_cache);
}

std::vector<EvaluatedItem> evaluate_items(
    const std::vector<Item>            &items,
    const std::vector<VolumeEvalInput> &volumes,
    const SectionSnapshot              &active_section)
{
    if (items.empty())
        return {};
    std::unordered_map<uint64_t, Tier2MeshCandidates> tier2_cache;
    std::vector<EvaluatedItem> results;
    results.reserve(items.size());
    for (const Item &item : items)
        results.push_back(evaluate_item_impl(item, volumes, active_section, tier2_cache));
    return results;
}

// ============================================================================
// Commit Rebind, Post-Reload Rebind & Volume Lifecycle Helpers
// ============================================================================

void commit_edit_rebind(
    std::vector<Item>          &items,
    uint64_t                    volume_uid,
    const indexed_triangle_set &new_mesh,
    const EditCorrespondence   &corr,
    const indexed_triangle_set *old_mesh)
{
    if (items.empty())
        return;

    for (Item &item : items) {
        if (item.invalidated_permanently || !item.references_volume(volume_uid))
            continue;

        bool touched = false;
        if (item.first.volume_uid == volume_uid) {
            const RebindAnchorResult r1 = rebind_anchor_tier1(item.first, new_mesh, corr, old_mesh);
            if (!r1.ok) {
                item.invalidated_permanently = true;
                item.invalid_reason          = format_invalid_reason_for_item(item, r1.reason);
                continue;
            }
            item.first = r1.anchor;
            touched    = true;
        }

        if (item.uses_second_anchor() && item.second.volume_uid == volume_uid) {
            const RebindAnchorResult r2 = rebind_anchor_tier1(item.second, new_mesh, corr, old_mesh);
            if (!r2.ok) {
                item.invalidated_permanently = true;
                item.invalid_reason          = format_invalid_reason_for_item(item, r2.reason);
                continue;
            }
            item.second = r2.anchor;
            touched     = true;
        }

        if (touched)
            refresh_local_committed_value(item);
    }
}

void rebind_items_after_mesh_change(
    std::vector<Item>          &items,
    uint64_t                    volume_uid,
    const indexed_triangle_set &new_mesh,
    const Eigen::Matrix3d      &volume_linear)
{
    const bool any_ref = std::any_of(items.begin(), items.end(), [&](const Item &item) {
        return !item.invalidated_permanently && item.references_volume(volume_uid);
    });
    if (!any_ref)
        return;

    const Tier2MeshCandidates cands = extract_tier2_candidates(new_mesh, volume_linear);

    for (Item &item : items) {
        if (item.invalidated_permanently || !item.references_volume(volume_uid))
            continue;

        bool touched = false;
        if (item.first.volume_uid == volume_uid) {
            const RebindAnchorResult r1 = rebind_anchor_tier2(item.first, cands);
            if (!r1.ok) {
                item.invalidated_permanently = true;
                item.invalid_reason          = r1.reason.empty() ? kReasonInvalidDatum : r1.reason;
                continue;
            }
            item.first = r1.anchor;
            touched    = true;
        }

        if (item.uses_second_anchor() && item.second.volume_uid == volume_uid) {
            const RebindAnchorResult r2 = rebind_anchor_tier2(item.second, cands);
            if (!r2.ok) {
                item.invalidated_permanently = true;
                item.invalid_reason          = r2.reason.empty() ? kReasonInvalidDatum : r2.reason;
                continue;
            }
            item.second = r2.anchor;
            touched     = true;
        }

        if (touched)
            refresh_local_committed_value(item);
    }
}

void on_volume_deleted(
    std::vector<Item> &items,
    uint64_t           deleted_volume_uid,
    bool               erase_items)
{
    if (erase_items) {
        items.erase(
            std::remove_if(items.begin(), items.end(), [&](const Item &item) {
                return item.references_volume(deleted_volume_uid);
            }),
            items.end());
        return;
    }

    for (Item &item : items) {
        if (item.references_volume(deleted_volume_uid)) {
            item.invalidated_permanently = true;
            if (item.invalid_reason.empty())
                item.invalid_reason = kReasonVolumeDeleted;
        }
    }
}

void on_volume_transform_folded(
    std::vector<Item>          &items,
    uint64_t                    volume_uid,
    const Transform3d          &local_mesh_trafo,
    const indexed_triangle_set *updated_local_mesh)
{
    if (items.empty())
        return;
    const bool is_identity = (local_mesh_trafo.matrix() - Transform3d::Identity().matrix()).cwiseAbs().maxCoeff() <= 1e-12;
    const std::optional<uint64_t> new_sig = updated_local_mesh
        ? std::make_optional(ViewTransparency::topology_signature(*updated_local_mesh))
        : std::nullopt;

    auto check_circle_survived = [&](const FeatureAnchor &anc) -> bool {
        if (is_identity)
            return true;
        if (anc.source_kind != AnchorSourceKind::RecognizedHole)
            return true;
        const MappedCircleStats cs = map_circle_through_affine(
            anc.p1, anc.p2, anc.radius, anc.axial_span_min, anc.axial_span_max,
            local_mesh_trafo, anc.hole_role == HoleAnchorRole::BoreStage);
        return cs.valid_circle;
    };

    for (Item &item : items) {
        if (!item.references_volume(volume_uid))
            continue;

        bool touched = false;
        if (item.first.volume_uid == volume_uid) {
            if (!check_circle_survived(item.first)) {
                item.invalidated_permanently = true;
                item.invalid_reason          = kReasonNonUniformCircle;
            }
            if (!is_identity)
                item.first.transform_in_place(local_mesh_trafo);
            if (new_sig.has_value())
                item.first.source_mesh_topo_sig = *new_sig;
            touched = true;
        }

        if (item.uses_second_anchor() && item.second.volume_uid == volume_uid) {
            if (!check_circle_survived(item.second)) {
                item.invalidated_permanently = true;
                item.invalid_reason          = kReasonNonUniformCircle;
            }
            if (!is_identity)
                item.second.transform_in_place(local_mesh_trafo);
            if (new_sig.has_value())
                item.second.source_mesh_topo_sig = *new_sig;
            touched = true;
        }

        if (touched && !is_identity && !item.invalidated_permanently)
            refresh_local_committed_value(item);
    }
}

// ============================================================================
// Versioned ("v1") 3MF Codec (<= 16 MiB, Locale-Independent, Non-Throwing)
// ============================================================================

namespace {

void write_section_3mf(std::ostream &out, const SectionSnapshot &sec)
{
    out << ' ' << int(sec.active ? 1 : 0);
    for (size_t i = 0; i < 2; ++i) {
        const bool p_act = SectionSnapshot::is_plane_active(sec.planes[i]);
        out << ' ' << int(p_act ? 1 : 0);
        if (p_act) {
            out << ' ' << sec.planes[i][0] << ' ' << sec.planes[i][1]
                << ' ' << sec.planes[i][2] << ' ' << sec.planes[i][3];
        } else {
            out << " 0 0 0 0";
        }
    }
}

bool read_section_3mf(std::istream &in, SectionSnapshot &sec)
{
    int active_i = 0;
    if (!(in >> active_i) || (active_i != 0 && active_i != 1))
        return false;
    sec.active = (active_i == 1);
    for (size_t i = 0; i < 2; ++i) {
        int p_act = 0;
        double c0 = 0., c1 = 0., c2 = 0., c3 = 0.;
        if (!(in >> p_act >> c0 >> c1 >> c2 >> c3) || (p_act != 0 && p_act != 1))
            return false;
        if (!std::isfinite(c0) || !std::isfinite(c1) || !std::isfinite(c2) || !std::isfinite(c3))
            return false;
        sec.planes[i] = (p_act == 1) ? Eigen::Vector4d(c0, c1, c2, c3) : Eigen::Vector4d::Zero();
    }
    return true;
}

double sanitize_finite(double v) noexcept
{
    return std::isfinite(v) ? v : 0.;
}

void write_vec3_3mf(std::ostream &out, const Vec3d &v)
{
    out << ' ' << sanitize_finite(v.x())
        << ' ' << sanitize_finite(v.y())
        << ' ' << sanitize_finite(v.z());
}

bool read_vec3_3mf(std::istream &in, Vec3d &v)
{
    double x = 0., y = 0., z = 0.;
    if (!(in >> x >> y >> z) || !std::isfinite(x) || !std::isfinite(y) || !std::isfinite(z))
        return false;
    v = Vec3d(x, y, z);
    return true;
}

bool is_valid_surface_feature_type(int raw) noexcept
{
    return raw == int(Measure::SurfaceFeatureType::Undef) ||
           raw == int(Measure::SurfaceFeatureType::Point) ||
           raw == int(Measure::SurfaceFeatureType::Edge) ||
           raw == int(Measure::SurfaceFeatureType::Circle) ||
           raw == int(Measure::SurfaceFeatureType::Plane);
}

void write_anchor_3mf(std::ostream &out, const FeatureAnchor &a)
{
    out << ' ' << unsigned(a.source_kind)
        << ' ' << unsigned(a.hole_role)
        << ' ' << int(a.feature_type)
        << ' ' << a.volume_uid
        << ' ' << a.source_mesh_topo_sig;
    write_vec3_3mf(out, a.p1);
    write_vec3_3mf(out, a.p2);
    out << ' ' << sanitize_finite(a.radius)
        << ' ' << sanitize_finite(a.axial_span_min)
        << ' ' << sanitize_finite(a.axial_span_max);
    for (const Vec3d &sp : a.sample_pts)
        write_vec3_3mf(out, sp);
    write_section_3mf(out, a.section_state);
}

bool read_anchor_3mf(std::istream &in, FeatureAnchor &a)
{
    unsigned sk = 0, hr = 0;
    int ft = 0;
    uint64_t vol_uid = 0, topo_sig = 0;
    if (!(in >> sk >> hr >> ft >> vol_uid >> topo_sig))
        return false;
    if (sk > unsigned(AnchorSourceKind::SectionDependent) ||
        hr > unsigned(HoleAnchorRole::StepRim) ||
        !is_valid_surface_feature_type(ft))
        return false;

    a.source_kind          = AnchorSourceKind(uint8_t(sk));
    a.hole_role            = HoleAnchorRole(uint8_t(hr));
    a.feature_type         = Measure::SurfaceFeatureType(ft);
    a.volume_uid           = vol_uid;
    a.source_mesh_topo_sig = topo_sig;

    if (!read_vec3_3mf(in, a.p1) || !read_vec3_3mf(in, a.p2))
        return false;

    double r = 0., smin = 0., smax = 0.;
    if (!(in >> r >> smin >> smax) ||
        !std::isfinite(r) || r < 0. || !std::isfinite(smin) || !std::isfinite(smax))
        return false;
    a.radius         = r;
    a.axial_span_min = smin;
    a.axial_span_max = smax;

    for (Vec3d &sp : a.sample_pts)
        if (!read_vec3_3mf(in, sp))
            return false;

    return read_section_3mf(in, a.section_state);
}

} // namespace

std::string encode_3mf(const std::vector<Item> &items, uint32_t next_id)
{
    if (items.empty() && next_id <= 1u)
        return {};

    uint32_t effective_next_id = next_id;
    for (const Item &item : items)
        if (item.id >= effective_next_id && item.id < std::numeric_limits<uint32_t>::max())
            effective_next_id = item.id + 1u;

    const bool needs_v2 = std::any_of(items.begin(), items.end(), [](const Item &item) {
        return item.circle_distance_component != CircleDistanceComponent::Center3D;
    });

    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(17);
    out << (needs_v2 ? "v2 " : "v1 ") << effective_next_id << ' ' << items.size();

    for (const Item &item : items) {
        out << '\n'
            << item.id
            << ' ' << unsigned(item.kind)
            << ' ' << unsigned(item.unit)
            << ' ' << int(item.visible ? 1 : 0)
            << ' ' << int(item.invalidated_permanently ? 1 : 0)
            << ' ' << int(item.prefer_strict_distance ? 1 : 0);
        if (needs_v2)
            out << ' ' << unsigned(item.circle_distance_component);
        out << ' ' << sanitize_finite(item.committed_value)
            << ' ' << encode_hex_string(item.label)
            << ' ' << encode_hex_string(item.invalid_reason);
        write_anchor_3mf(out, item.first);
        write_anchor_3mf(out, item.second);
    }
    return out.str();
}

bool decode_3mf(std::string_view encoded, std::vector<Item> &out_items, uint32_t &out_next_id) noexcept
{
    try {
        if (encoded.empty() || encoded.size() > kMaxEncoded3mfBytes)
            return false;

        std::istringstream in{std::string(encoded)};
        in.imbue(std::locale::classic());

        std::string version;
        uint32_t parsed_next_id = 0;
        size_t count = 0;
        if (!(in >> version >> parsed_next_id >> count) || (version != "v1" && version != "v2"))
            return false;
        const bool is_v2 = (version == "v2");

        // Prevent malicious huge count allocations on tiny payloads (each item has >= 60 tokens > 120 bytes).
        if (count > (encoded.size() / 64u) + 1u)
            return false;

        std::vector<Item> decoded;
        decoded.reserve(count);
        uint32_t max_id = 0;

        for (size_t i = 0; i < count; ++i) {
            Item item;
            unsigned kind_u = 0, unit_u = 0, comp_u = 0;
            int vis_i = 0, inv_i = 0, strict_i = 0;
            double comm_val = 0.;
            std::string label_hex, reason_hex;

            if (!(in >> item.id >> kind_u >> unit_u >> vis_i >> inv_i >> strict_i))
                return false;
            if (is_v2 && !(in >> comp_u))
                return false;
            if (!(in >> comm_val >> label_hex >> reason_hex))
                return false;
            if (kind_u > unsigned(Kind::Chamfer) ||
                unit_u > unsigned(ValueUnit::Radians) ||
                (is_v2 && comp_u > unsigned(CircleDistanceComponent::DeltaZ)) ||
                (vis_i != 0 && vis_i != 1) ||
                (inv_i != 0 && inv_i != 1) ||
                (strict_i != 0 && strict_i != 1) ||
                !std::isfinite(comm_val))
                return false;

            item.kind                      = Kind(uint8_t(kind_u));
            item.unit                      = ValueUnit(uint8_t(unit_u));
            item.visible                   = (vis_i == 1);
            item.invalidated_permanently   = (inv_i == 1);
            item.prefer_strict_distance    = (strict_i == 1);
            item.circle_distance_component = is_v2 ? CircleDistanceComponent(uint8_t(comp_u)) : CircleDistanceComponent::Center3D;
            item.committed_value           = comm_val;

            if (!decode_hex_string(label_hex, item.label) ||
                !decode_hex_string(reason_hex, item.invalid_reason))
                return false;

            if (!read_anchor_3mf(in, item.first) ||
                !read_anchor_3mf(in, item.second))
                return false;

            max_id = std::max(max_id, item.id);
            decoded.push_back(std::move(item));
        }

        in >> std::ws;
        if (!in.eof())
            return false;

        if (!decoded.empty() && parsed_next_id <= max_id && max_id < std::numeric_limits<uint32_t>::max())
            parsed_next_id = max_id + 1u;
        if (parsed_next_id == 0u)
            parsed_next_id = 1u;

        out_items   = std::move(decoded);
        out_next_id = parsed_next_id;
        return true;
    } catch (...) {
        return false;
    }
}

} // namespace Slic3r::PinnedMeasure
