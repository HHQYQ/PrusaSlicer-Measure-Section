///|/ Copyright (c) Prusa Research 2022 - 2023 Lukáš Matěna @lukasmatena, Enrico Turri @enricoturri1966, Vojtěch Bubník @bubnikv, Pavel Mikuš @Godrak
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#include <oneapi/tbb/blocked_range.h>
#include <oneapi/tbb/parallel_for.h>
#include <boost/container/small_vector.hpp>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <array>
#include <iterator>
#include <limits>
#include <set>
#include <unordered_map>
#include <unordered_set>
#include <cinttypes>

#include "libslic3r/libslic3r.h"
#include "Measure.hpp"
#include "MeasureUtils.hpp"
#include "StepTopology.hpp"
#include "libslic3r/Geometry/Circle.hpp"
#include "libslic3r/SurfaceMesh.hpp"
#include "admesh/stl.h"
#include "libslic3r/Point.hpp"
#include "libslic3r/TriangleMesh.hpp"

#define DEBUG_EXTRACT_ALL_FEATURES_AT_ONCE 0

namespace Slic3r {
namespace Measure {


std::optional<SurfaceFeature> circle_from_three_points(const Vec3d& a, const Vec3d& b, const Vec3d& c)
{
    const Vec3d ab = b - a;
    const Vec3d ac = c - a;
    const double ab_length = ab.norm();
    const double ac_length = ac.norm();
    const double bc_length = (c - b).norm();
    if (std::min({ ab_length, ac_length, bc_length }) <= EPSILON)
        return std::nullopt;

    const double longest_side = std::max({ ab_length, ac_length, bc_length });
    Vec3d normal = ab.cross(ac);
    const double area_twice = normal.norm();
    // Near-collinear picks are too sensitive to small mouse errors.
    if (area_twice <= 1e-4 * longest_side * longest_side)
        return std::nullopt;

    normal /= area_twice;
    const Vec3d x_axis = ab / ab_length;
    const Vec3d y_axis = normal.cross(x_axis);
    const Vec2d center_2d = Geometry::circle_center(Vec2d(0., 0.), Vec2d(ab_length, 0.),
        Vec2d(ac.dot(x_axis), ac.dot(y_axis)), 0.);
    const Vec3d center = a + center_2d.x() * x_axis + center_2d.y() * y_axis;
    const double radius = center_2d.norm();
    if (!center.allFinite() || !std::isfinite(radius))
        return std::nullopt;

    return SurfaceFeature(SurfaceFeatureType::Circle, center, normal, std::nullopt, radius);
}

CircleComparison compare_circles(const SurfaceFeature& reference, const SurfaceFeature& current)
{
    const auto [center1, radius1, normal1] = reference.get_circle();
    const auto [center2, radius2, normal2] = current.get_circle();
    const Vec3d delta = center2 - center1;
    const double axial = delta.dot(normal1);
    return {delta, delta.norm(), (delta - axial * normal1).norm(), std::abs(axial),
        2.0 * (radius2 - radius1), std::atan2(normal1.cross(normal2).norm(), std::abs(normal1.dot(normal2)))};
}

std::optional<double> overhang_slope(const Vec3d& normal)
{
    if (!normal.allFinite() || normal.z() >= 0.0)
        return std::nullopt;
    return std::atan2(normal.head<2>().norm(), -normal.z());
}

constexpr double feature_hover_limit = 0.5; // how close to a feature the mouse must be to highlight it

static std::tuple<Vec3d, double, double> get_center_and_radius(const std::vector<Vec3d>& points, const Transform3d& trafo, const Transform3d& trafo_inv)
{
    Vec2ds out;
    double z = 0.;
    for (const Vec3d& pt : points) {
        Vec3d pt_transformed = trafo * pt;
        z = pt_transformed.z();
        out.emplace_back(pt_transformed.x(), pt_transformed.y());
    }

    const int iter = points.size() < 10  ? 2 :
                     points.size() < 100 ? 4 :
                     6;

    double error = std::numeric_limits<double>::max();
    auto circle = Geometry::circle_ransac(out, iter, &error);
    
    return std::make_tuple(trafo.inverse() * Vec3d(circle.center.x(), circle.center.y(), z), circle.radius, error);
}



static std::array<Vec3d, 3> orthonormal_basis(const Vec3d& v)
{
    std::array<Vec3d, 3> ret;
    ret[2] = v.normalized();
    int index;
    ret[2].cwiseAbs().maxCoeff(&index);
    switch (index)
    {
    case 0: { ret[0] = Vec3d(ret[2].y(), -ret[2].x(), 0.0).normalized(); break; }
    case 1: { ret[0] = Vec3d(0.0, ret[2].z(), -ret[2].y()).normalized(); break; }
    case 2: { ret[0] = Vec3d(-ret[2].z(), 0.0, ret[2].x()).normalized(); break; }
    }
    ret[1] = ret[2].cross(ret[0]).normalized();
    return ret;
}



class MeasuringImpl {
public:
    explicit MeasuringImpl(const indexed_triangle_set& its, bool allow_open_boundaries, const StepTopology* step_topo = nullptr);
    struct PlaneData {
        std::vector<int> facets;
        std::vector<std::vector<Vec3d>> borders; // FIXME: should be in fact local in update_planes()
        std::vector<bool> border_is_open;
        std::vector<SurfaceFeature> surface_features;
        std::vector<GeometryRecognition::GeometryProvenance> feature_provenance;
        Vec3d normal;
        float area;
        bool features_extracted = false;
        bool has_open_boundary = false;
    };

    struct CylinderInfo {
        Vec3d  origin = Vec3d::Zero();
        Vec3d  axis   = Vec3d::UnitZ();
        double radius = 0.0;
        double h_min  = 0.0;
        double h_max  = 0.0;
        GeometryRecognition::GeometryProvenance provenance;
    };

    std::optional<SurfaceFeature> get_feature(size_t face_idx, const Vec3d& point);
    std::optional<FeatureWithProvenance> get_feature_with_provenance(size_t face_idx, const Vec3d& point);
    std::optional<SurfaceFeature> get_fillet_arc(size_t face_idx, const Vec3d& point);
    std::optional<FeatureWithProvenance> get_fillet_arc_with_provenance(size_t face_idx, const Vec3d& point);
    std::optional<ChamferMeasurement> get_chamfer(size_t face_idx) const;
    GeometryRecognition::GeometryProvenance get_chamfer_provenance(const ChamferMeasurement& ch) const;
    GeometryRecognition::PickDiagnostic diagnose_pick_miss(size_t face_idx, const Vec3d& point, bool want_circle);
    std::optional<ChamferMeasurement> conical_chamfer(size_t plane_id) const;
    std::optional<SurfaceFeature> surface_fillet(size_t plane_id, const Vec3d& point, GeometryRecognition::GeometryProvenance* out_prov = nullptr) const;
    const CylinderInfo* get_cylinder(size_t plane_id);
    std::optional<SurfaceFeature> get_plane(size_t face_idx) const;
    int get_num_of_planes() const;
    const std::vector<int>& get_plane_triangle_indices(int idx) const;
    const std::vector<SurfaceFeature>& get_plane_features(unsigned int plane_id);
    const indexed_triangle_set& get_its() const;

private:
    void update_planes(bool allow_open_boundaries);
    void extract_plane_borders(size_t plane_id);
    void extract_features(int plane_idx);
    uint32_t next_facet_gen();
    uint32_t next_plane_gen();
    const CylinderInfo* try_cylinder_axis(size_t plane_id, const Vec3d& cand_ax);
    
    std::vector<PlaneData>    m_planes;
    std::vector<size_t>       m_face_to_plane;
    std::vector<Vec3i>        m_face_neighbors;
    std::vector<int>          m_plane_to_cylinder; // -2: unchecked, -1: not a cylinder, >= 0: index into m_cylinders
    std::vector<CylinderInfo> m_cylinders;
    std::vector<uint32_t>     m_facet_stamp;
    uint32_t                  m_facet_stamp_gen = 0;
    std::vector<uint32_t>     m_plane_stamp;
    uint32_t                  m_plane_stamp_gen = 0;
    std::vector<int>          m_cyl_facets_buf;
    std::vector<size_t>       m_cyl_planes_buf;
    std::shared_ptr<const StepTopology> m_step_topo;
    std::unordered_map<uint32_t, std::vector<size_t>> m_step_face_tris;
    bool                   m_allow_open_boundaries = false;
    indexed_triangle_set   m_its;

    bool step_cylinder_span(uint32_t fid, const OCCTFaceTopology& f, double& sweep_rad, double& h_min, double& h_max, uint16_t* out_seg_count = nullptr) const;
};






MeasuringImpl::MeasuringImpl(const indexed_triangle_set& its, bool allow_open_boundaries, const StepTopology* step_topo)
: m_its(its)
{
    if (step_topo != nullptr && step_topo->matches_mesh(m_its)) {
        m_step_topo = std::make_shared<StepTopology>(*step_topo);
        for (size_t ti = 0; ti < m_step_topo->triangle_face_ids.size(); ++ti) {
            const uint32_t fid = m_step_topo->triangle_face_ids[ti];
            if (fid < m_step_topo->faces.size() && m_step_topo->faces[fid].kind == OCCTSurfaceKind::Cylinder)
                m_step_face_tris[fid].push_back(ti);
        }
    }
    update_planes(allow_open_boundaries);

    // Extracting features will be done as needed.
    // To extract all planes at once, run the following:
#if DEBUG_EXTRACT_ALL_FEATURES_AT_ONCE
    for (int i=0; i<int(m_planes.size()); ++i)
        extract_features(i);
#endif
}

bool MeasuringImpl::step_cylinder_span(uint32_t fid, const OCCTFaceTopology& f, double& sweep_rad, double& h_min, double& h_max, uint16_t* out_seg_count) const
{
    sweep_rad = 0.;
    h_min = 0.;
    h_max = 0.;
    if (out_seg_count)
        *out_seg_count = 0;
    auto it = m_step_face_tris.find(fid);
    if (it == m_step_face_tris.end() || it->second.empty() || f.radius <= 0.)
        return false;
    const Vec3d orig(f.origin[0], f.origin[1], f.origin[2]);
    const Vec3d ax_raw(f.axis[0], f.axis[1], f.axis[2]);
    if (ax_raw.norm() <= 1e-12)
        return false;
    const Vec3d ax = ax_raw.normalized();
    const Vec3d ref = (std::abs(ax.x()) < 0.9) ? Vec3d::UnitX() : Vec3d::UnitY();
    const Vec3d u = ax.cross(ref).normalized();
    const Vec3d v = ax.cross(u).normalized();

    std::vector<double> angles;
    angles.reserve(it->second.size() * 3u);
    h_min = std::numeric_limits<double>::infinity();
    h_max = -std::numeric_limits<double>::infinity();
    for (size_t ti : it->second) {
        const auto& tri = m_its.indices[ti];
        for (int k = 0; k < 3; ++k) {
            const Vec3d d = m_its.vertices[tri[k]].cast<double>() - orig;
            const double h = d.dot(ax);
            h_min = std::min(h_min, h);
            h_max = std::max(h_max, h);
            const Vec3d r = d - h * ax;
            if (r.squaredNorm() > 1e-12)
                angles.push_back(std::atan2(r.dot(v), r.dot(u)));
        }
    }
    if (angles.size() < 2 || !std::isfinite(h_min) || !std::isfinite(h_max))
        return false;
    std::sort(angles.begin(), angles.end());
    double max_gap = (angles.front() + 2. * PI) - angles.back();
    size_t distinct_ang = (max_gap > 5e-4) ? 1u : 0u;
    for (size_t i = 1; i < angles.size(); ++i) {
        const double g = angles[i] - angles[i - 1];
        if (g > 5e-4)
            ++distinct_ang;
        max_gap = std::max(max_gap, g);
    }
    if (out_seg_count)
        *out_seg_count = uint16_t(std::min<size_t>(distinct_ang, std::numeric_limits<uint16_t>::max()));
    sweep_rad = std::clamp(2. * PI - max_gap, 0., 2. * PI);
    return true;
}


void MeasuringImpl::update_planes(bool allow_open_boundaries)
{
    // Now we'll go through all the facets and append Points of facets sharing the same normal.
    // This part is still performed in mesh coordinate system.
    const size_t             num_of_facets = m_its.indices.size();
    m_allow_open_boundaries = allow_open_boundaries;
    m_face_to_plane.assign(num_of_facets, size_t(-1));
    const std::vector<Vec3f> face_normals = its_face_normals(m_its);
    m_face_neighbors = its_face_neighbors(m_its);
    const auto& face_neighbors = m_face_neighbors;

    auto is_same_normal = [](const stl_normal& a, const stl_normal& b) -> bool {
        return (std::abs(a(0) - b(0)) < 0.001 && std::abs(a(1) - b(1)) < 0.001 && std::abs(a(2) - b(2)) < 0.001);
    };

    m_planes.clear();
    m_planes.reserve(num_of_facets / 5); // empty plane data object is quite lightweight, let's save the initial reallocations


    // Seed well-conditioned triangles before microscopic needle slivers so strictly
    // coplanar float32-quantized flat-face slivers (1-ULP z jitter on a tiny edge)
    // stay merged into their parent flat face instead of punching V-notches in borders.
    auto tri_cross2 = [&](size_t f) -> double {
        const auto& t = m_its.indices[f];
        const Vec3d p0 = m_its.vertices[t[0]].cast<double>();
        const Vec3d p1 = m_its.vertices[t[1]].cast<double>();
        const Vec3d p2 = m_its.vertices[t[2]].cast<double>();
        return (p1 - p0).cross(p2 - p0).squaredNorm();
    };
    for (int pass = 0; pass < 2; ++pass) {
        for (size_t seed = 0; seed < num_of_facets; ++seed) {
            if (m_face_to_plane[seed] != size_t(-1))
                continue;
            if (pass == 0 && tri_cross2(seed) < 1e-6)
                continue;
            const size_t plane_idx = m_planes.size();
            PlaneData& plane = m_planes.emplace_back();
            plane.normal = face_normals[seed].cast<double>().normalized();
            const Vec3d seed_origin = m_its.vertices[m_its.indices[seed][0]].cast<double>();
            const double coplanar_tol = std::max(2e-6, 2e-7 * std::abs(seed_origin.dot(plane.normal)));
            const double max_sliver_alt = std::min(0.025, 2500. * coplanar_tol);
            const bool allow_coplanar_sliver = (pass == 0);
            plane.facets.push_back(int(seed));
            m_face_to_plane[seed] = plane_idx;
            // Mark on enqueue so two paths around a hole cannot add the same facet twice.
            for (size_t i = 0; i < plane.facets.size(); ++i) {
                const Vec3i& neighbors = face_neighbors[plane.facets[i]];
                for (int j = 0; j < 3; ++j) {
                    const int neighbor = neighbors[j];
                    if (neighbor < 0 || m_face_to_plane[neighbor] != size_t(-1))
                        continue;
                    bool same = is_same_normal(face_normals[neighbor], face_normals[seed]);
                    if (!same && allow_coplanar_sliver) {
                        const auto& nt = m_its.indices[neighbor];
                        const Vec3d q0 = m_its.vertices[nt[0]].cast<double>();
                        const Vec3d q1 = m_its.vertices[nt[1]].cast<double>();
                        const Vec3d q2 = m_its.vertices[nt[2]].cast<double>();
                        if (std::abs(plane.normal.dot(q0 - seed_origin)) <= coplanar_tol &&
                            std::abs(plane.normal.dot(q1 - seed_origin)) <= coplanar_tol &&
                            std::abs(plane.normal.dot(q2 - seed_origin)) <= coplanar_tol) {
                            const Vec3d nd = (q1 - q0).cross(q2 - q0);
                            const double nd_len = nd.norm();
                            const double max_e = std::max({(q1 - q0).norm(), (q2 - q1).norm(), (q0 - q2).norm()});
                            const double alt = max_e > 1e-12 ? (nd_len / max_e) : 0.;
                            // Only absorb genuine needle slivers so adjacent curved fillet/cylinder
                            // strips at large world coordinates are never merged across ~0.5 deg seams.
                            if (alt <= max_sliver_alt)
                                same = (nd_len <= 0.) || (nd.dot(plane.normal) > 0.995 * nd_len);
                        }
                    }
                    if (same) {
                        m_face_to_plane[neighbor] = plane_idx;
                        plane.facets.push_back(neighbor);
                    }
                }
            }
            std::sort(plane.facets.begin(), plane.facets.end());
        }
    }
    
    // Check that each facet is part of one of the planes.
    assert(std::none_of(m_face_to_plane.begin(), m_face_to_plane.end(), [](size_t val) { return val == size_t(-1); }));
    m_planes.shrink_to_fit();
    m_plane_to_cylinder.assign(m_planes.size(), -2);
    m_cylinders.clear();
    m_facet_stamp.assign(num_of_facets, 0);
    m_facet_stamp_gen = 0;
    m_plane_stamp.assign(m_planes.size(), 0);
    m_plane_stamp_gen = 0;
}

void MeasuringImpl::extract_plane_borders(size_t plane_id)
{
    const auto& facets = m_planes[plane_id].facets;
    auto& borders = m_planes[plane_id].borders;
    auto& border_is_open = m_planes[plane_id].border_is_open;
    borders.clear();
    border_is_open.clear();
    m_planes[plane_id].has_open_boundary = false;
    std::vector<std::array<bool, 3>> visited(facets.size(), {false, false, false});

    struct HalfEdge {
        int face = -1;
        int side = -1;
        bool is_invalid() const { return face < 0; }
        bool operator==(const HalfEdge& o) const { return face == o.face && side == o.side; }
        bool operator!=(const HalfEdge& o) const { return !(*this == o); }
    };
    const auto next_he = [](HalfEdge h) -> HalfEdge { return {h.face, (h.side + 1) % 3}; };
    const auto source_v = [this](HalfEdge h) -> int { return m_its.indices[h.face][h.side]; };
    const auto opposite_he = [this](HalfEdge h) -> HalfEdge {
        const int opp_face = m_face_neighbors[h.face][h.side];
        if (opp_face < 0)
            return {};
        const int src = m_its.indices[h.face][h.side];
        const int tgt = m_its.indices[h.face][(h.side + 1) % 3];
        const Vec3i& ot = m_its.indices[opp_face];
        for (int s = 0; s < 3; ++s) {
            if (ot[s] == tgt && ot[(s + 1) % 3] == src && m_face_neighbors[opp_face][s] == h.face)
                return {opp_face, s};
        }
        return {};
    };

    auto reset_borders = [&]() {
        borders.clear();
        border_is_open.clear();
        m_planes[plane_id].has_open_boundary = false;
    };

    for (int face_id = 0; face_id < int(facets.size()); ++face_id) {
        assert(m_face_to_plane[facets[face_id]] == plane_id);

        for (int edge_id = 0; edge_id < 3; ++edge_id) {
            const int neighbor_idx = m_face_neighbors[facets[face_id]][edge_id];
            if (neighbor_idx == -1 && !m_allow_open_boundaries) {
                reset_borders();
                return;
            }
            if (visited[face_id][edge_id] || (neighbor_idx >= 0 && m_face_to_plane[neighbor_idx] == plane_id)) {
                visited[face_id][edge_id] = true;
                continue;
            }

            HalfEdge he{facets[face_id], edge_id};
            const HalfEdge he_start = he;
            bool loop_open = (neighbor_idx < 0);
            borders.emplace_back();
            std::vector<Vec3d>& last_border = borders.back();
            last_border.reserve(4);
            last_border.emplace_back(m_its.vertices[source_v(he)].cast<double>());
            visited[face_id][he.side] = true;

            do {
                const HalfEdge he_orig = he;
                boost::container::small_vector<HalfEdge, 10> he_seen;
                for (;;) {
                    const HalfEdge next = next_he(he);
                    const HalfEdge opposite = opposite_he(next);
                    if (opposite.is_invalid()) {
                        if (!m_allow_open_boundaries || m_face_neighbors[next.face][next.side] >= 0) {
                            reset_borders();
                            return;
                        }
                        loop_open = true;
                        he = next;
                        break;
                    }
                    if (m_face_to_plane[opposite.face] != plane_id || opposite == he_orig) {
                        he = next;
                        break;
                    }
                    if (std::find(he_seen.begin(), he_seen.end(), opposite) != he_seen.end()) {
                        reset_borders();
                        return;
                    }
                    he_seen.emplace_back(opposite);
                    he = opposite;
                }

                auto face_it = std::lower_bound(facets.begin(), facets.end(), he.face);
                if (face_it == facets.end() || *face_it != he.face) {
                    reset_borders();
                    return;
                }
                if (visited[face_it - facets.begin()][he.side] && he != he_start) {
                    last_border.resize(1);
                    break;
                }
                visited[face_it - facets.begin()][he.side] = true;
                last_border.emplace_back(m_its.vertices[source_v(he)].cast<double>());

                if (last_border.size() > 3 * facets.size() + 1) {
                    reset_borders();
                    return;
                }
            } while (he != he_start);

            if (last_border.size() == 1)
                borders.pop_back();
            else {
                assert(last_border.front() == last_border.back());
                last_border.pop_back();
                border_is_open.push_back(loop_open);
                if (loop_open)
                    m_planes[plane_id].has_open_boundary = true;
            }
        }
    }
}






static std::optional<std::tuple<Vec3d, double, Vec3d>> fit_closed_circle(const std::vector<Vec3d>& points);

void MeasuringImpl::extract_features(int plane_idx)
{
    assert(! m_planes[plane_idx].features_extracted);

    extract_plane_borders(size_t(plane_idx));
    PlaneData& plane = m_planes[plane_idx];
    plane.surface_features.clear();
    plane.feature_provenance.clear();
    const Vec3d& normal = plane.normal;

    Eigen::Quaterniond q;
    q.setFromTwoVectors(plane.normal, Vec3d::UnitZ());
    Transform3d trafo = Transform3d::Identity();
    trafo.rotate(q);
    const Transform3d trafo_inv = trafo.inverse();

    std::vector<double> angles; // placed in outer scope to prevent reallocations
    std::vector<double> lengths;

    for (size_t bi_loop = 0; bi_loop < plane.borders.size(); ++bi_loop) {
        const std::vector<Vec3d>& border = plane.borders[bi_loop];
        if (border.size() <= 1)
            continue;

        const bool border_open = bi_loop < plane.border_is_open.size() ? plane.border_is_open[bi_loop] : plane.has_open_boundary;
        const GeometryRecognition::ProvenanceKind border_mesh_kind = (m_allow_open_boundaries && border_open)
            ? GeometryRecognition::ProvenanceKind::SectionCut
            : GeometryRecognition::ProvenanceKind::MeshFit;

        bool done = false;

        // If analytical STEP topology is attached, detect closed borders adjacent to a coaxial STEP cylinder
        // even when tessellated coarsely (<= 8 segments).
        if (m_step_topo && border.size() >= 3) {
            const double p_dist_tol = 1e-3;
            const OCCTFaceTopology* matched_cyl = nullptr;
            // Find any triangle in this plane touching border[0]..border[1] and inspect its non-plane neighbor.
            auto find_border_cyl = [&](const Vec3d& a_pt, const Vec3d& b_pt) -> uint32_t {
                for (int fi : plane.facets) {
                    const auto& tri = m_its.indices[size_t(fi)];
                    for (int k = 0; k < 3; ++k) {
                        const Vec3d p0 = m_its.vertices[tri[k]].cast<double>();
                        const Vec3d p1 = m_its.vertices[tri[(k + 1) % 3]].cast<double>();
                        const bool match = ((p0 - a_pt).squaredNorm() <= p_dist_tol * p_dist_tol && (p1 - b_pt).squaredNorm() <= p_dist_tol * p_dist_tol) ||
                                           ((p0 - b_pt).squaredNorm() <= p_dist_tol * p_dist_tol && (p1 - a_pt).squaredNorm() <= p_dist_tol * p_dist_tol);
                        if (!match)
                            continue;
                        const int nb = m_face_neighbors[size_t(fi)][k];
                        if (nb >= 0 && m_face_to_plane[size_t(nb)] != size_t(plane_idx))
                            return m_step_topo->face_id_for_triangle(size_t(nb));
                    }
                }
                return kInvalidStepFaceId;
            };
            bool all_same_cyl = true;
            Vec3d proj_center = Vec3d::Zero();
            for (size_t bi = 0; bi < border.size(); ++bi) {
                const uint32_t fid = find_border_cyl(border[bi], border[(bi + 1) % border.size()]);
                const OCCTFaceTopology* ft = (fid < m_step_topo->faces.size()) ? &m_step_topo->faces[fid] : nullptr;
                if (!ft || ft->kind != OCCTSurfaceKind::Cylinder || ft->radius <= 0.) {
                    all_same_cyl = false;
                    break;
                }
                const Vec3d fax(ft->axis[0], ft->axis[1], ft->axis[2]);
                if (fax.norm() <= 1e-12 || std::abs(fax.normalized().dot(plane.normal)) <= 1. - 1e-4) {
                    all_same_cyl = false;
                    break;
                }
                if (!matched_cyl) {
                    matched_cyl = ft;
                    const Vec3d orig(ft->origin[0], ft->origin[1], ft->origin[2]);
                    const Vec3d ax_u = fax.normalized();
                    const double t_pl = plane.normal.dot(border.front() - orig) / plane.normal.dot(ax_u);
                    proj_center = orig + t_pl * ax_u;
                } else {
                    if (std::abs(ft->radius - matched_cyl->radius) > std::max(1e-3, 1e-4 * matched_cyl->radius)) {
                        all_same_cyl = false;
                        break;
                    }
                    const Vec3d orig(ft->origin[0], ft->origin[1], ft->origin[2]);
                    const Vec3d ax_u = Vec3d(matched_cyl->axis[0], matched_cyl->axis[1], matched_cyl->axis[2]).normalized();
                    const Vec3d d = orig - proj_center;
                    if ((d - d.dot(ax_u) * ax_u).norm() > std::max(1e-3, 1e-4 * matched_cyl->radius)) {
                        all_same_cyl = false;
                        break;
                    }
                }
                const Vec3d dv = border[bi] - proj_center;
                if (std::abs((dv - dv.dot(plane.normal) * plane.normal).norm() - matched_cyl->radius) > std::max(2e-3, 0.002 * matched_cyl->radius)) {
                    all_same_cyl = false;
                    break;
                }
            }
            if (all_same_cyl && matched_cyl) {
                plane.surface_features.emplace_back(SurfaceFeature(SurfaceFeatureType::Circle, proj_center, plane.normal, std::nullopt, matched_cyl->radius));
                plane.feature_provenance.push_back({GeometryRecognition::ProvenanceKind::StepAnalytical, 0., 0.,
                    uint16_t(std::min<size_t>(border.size(), std::numeric_limits<uint16_t>::max())), false});
                done = true;
            }
        }

        if (!done && border.size() > 4) {
            // Collapse collinear Boolean-split vertices before checking circularity
            // or polygon regularity so uneven chord subdivisions never break circle
            // detection, and a split 3/4-corner triangle/quad is never mistaken for a circle.
            std::vector<Vec3d> corners = GeometryRecognition::extract_loop_corners(border, 5e-4);
            if (corners.size() > 4) {
                const std::vector<Vec3d>& loop_pts = corners;
                const bool is_polygon = loop_pts.size() <= 8;
                auto approx_rel_len = [](double la, double lb) {
                    const double m = std::max(la, lb);
                    return m > 1e-9 && std::abs(la - lb) <= std::max(1e-4, 0.05 * m);
                };
                const double close_len = (loop_pts.front() - loop_pts.back()).norm();
                const double first_len = (loop_pts[1] - loop_pts[0]).norm();
                bool lengths_match = approx_rel_len(close_len, first_len);
                for (size_t i = 2; lengths_match && i < loop_pts.size(); ++i)
                    lengths_match = approx_rel_len((loop_pts[i] - loop_pts[i - 1]).norm(),
                                                   (loop_pts[i - 1] - loop_pts[i - 2]).norm());

                if (lengths_match) {
                    const auto& [center, radius, err] = get_center_and_radius(loop_pts, trafo, trafo_inv);
                    const double err_tol = std::min(0.05, 0.05 * radius);
                    if (radius >= 0.02 && err < err_tol) {
                        if (is_polygon) {
                            // This is a regular polygon, add the separate edges with the center.
                            for (size_t j = 0; j < loop_pts.size(); ++j) {
                                plane.surface_features.emplace_back(SurfaceFeature(SurfaceFeatureType::Edge,
                                    loop_pts[j == 0 ? loop_pts.size() - 1 : j - 1], loop_pts[j],
                                    std::make_optional(center)));
                                plane.feature_provenance.push_back({border_mesh_kind, 0., 0., 0, false});
                            }
                        } else {
                            // The fit went well and it has more than 8 points - let's consider this a circle.
                            double max_err = 0.;
                            for (const Vec3d& lp : loop_pts) {
                                const Vec3d d = lp - center;
                                const double z_err = std::abs(d.dot(plane.normal));
                                const double r_err = std::abs((d - d.dot(plane.normal) * plane.normal).norm() - radius);
                                max_err = std::max({max_err, z_err, r_err});
                            }
                            plane.surface_features.emplace_back(SurfaceFeature(SurfaceFeatureType::Circle, center, plane.normal, std::nullopt, radius));
                            plane.feature_provenance.push_back({border_mesh_kind, max_err, max_err,
                                uint16_t(std::min<size_t>(loop_pts.size(), std::numeric_limits<uint16_t>::max())), false});
                        }
                        done = true;
                    }
                } else if (!is_polygon && loop_pts.size() >= 12) {
                    // Boolean fillets/chamfers split circular rims unevenly where they cross
                    // planar triangulation edges. Accept closed planar loops whose vertices all
                    // lie tightly on a fitted circle with monotonic 360-deg sweep and <= 30-deg chords.
                    if (const auto fit = fit_closed_circle(loop_pts)) {
                        const auto [center, radius, fit_normal] = *fit;
                        const double rad_tol = std::min(0.02, std::max(0.005, radius * 0.002));
                        bool valid_circle = std::abs(fit_normal.dot(plane.normal)) > 0.999;
                        double total_angle = 0.;
                        double max_step = 0.;
                        double sign = 0.;
                        double max_err = 0.;
                        size_t distinct_steps = 0;
                        const size_t cn = loop_pts.size();
                        for (size_t i = 0; valid_circle && i < cn; ++i) {
                            const Vec3d r0 = loop_pts[i] - center;
                            const Vec3d r1 = loop_pts[(i + 1) % cn] - center;
                            const double r_err = std::abs(r0.norm() - radius);
                            const double z_err = std::abs(plane.normal.dot(r0));
                            if (r_err > rad_tol || z_err > rad_tol) {
                                valid_circle = false;
                                break;
                            }
                            max_err = std::max({max_err, r_err, z_err});
                            const double da = std::atan2(plane.normal.dot(r0.cross(r1)), r0.dot(r1));
                            if (std::abs(da) > 1e-4) {
                                if (sign == 0.)
                                    sign = da > 0. ? 1. : -1.;
                                else if (da * sign < -1e-3) {
                                    valid_circle = false;
                                    break;
                                }
                                ++distinct_steps;
                                max_step = std::max(max_step, std::abs(da));
                            }
                            total_angle += da;
                        }
                        if (valid_circle && distinct_steps >= 12 &&
                            max_step <= PI / 6. + 0.01 &&
                            std::abs(std::abs(total_angle) - 2. * PI) < 0.05) {
                            plane.surface_features.emplace_back(SurfaceFeature(SurfaceFeatureType::Circle, center, plane.normal, std::nullopt, radius));
                            plane.feature_provenance.push_back({border_mesh_kind, max_err, max_err,
                                uint16_t(std::min<size_t>(loop_pts.size(), std::numeric_limits<uint16_t>::max())), false});
                            done = true;
                        }
                    }
                }
            }
        }

        if (! done) {
            // In this case, the border is not a circle and may contain circular
            // segments. Try to find them and then add all remaining edges as edges.

            auto are_angles_same  = [](double a, double b) { return Slic3r::is_approx(a,b,0.01); };
            auto are_lengths_same = [](double a, double b) {
                const double m = std::max(a, b);
                return m > 1e-9 && std::abs(a - b) <= std::max(1e-4, 0.05 * m);
            };


            // Given an idx into border, return the index that is idx+offset position,
            // while taking into account the need for wrap-around and the fact that
            // the first and last point are the same.
            auto offset_to_index = [border_size = int(border.size())](int idx, int offset) -> int {
                assert(std::abs(offset) < border_size);
                int out = idx+offset;
                if (out >= border_size)
                    out = out - border_size;
                else if (out < 0)
                    out = border_size + out;

                return out;
            };

            // First calculate angles at all the vertices.
            angles.clear();
            lengths.clear();
            int first_different_angle_idx = 0;
            for (int i=0; i<int(border.size()); ++i) {
                const Vec3d& v2 = border[i] - (i == 0 ? border[border.size()-1] : border[i-1]);
                const Vec3d& v1 = (i == int(border.size()-1) ? border[0] : border[i+1]) - border[i];
                double angle = atan2(-normal.dot(v1.cross(v2)), -v1.dot(v2)) + M_PI;
                if (angle > M_PI)
                    angle = 2*M_PI - angle;

                angles.push_back(angle);
                lengths.push_back(v2.norm());
                if (first_different_angle_idx == 0 && angles.size() > 1) {
                    if (! are_angles_same(angles.back(), angles[angles.size()-2]))
                        first_different_angle_idx = angles.size()-1;
                }
            }
            assert(border.size() == angles.size());
            assert(border.size() == lengths.size());

            // First go around the border and pick what might be circular segments.
            // Save pair of indices to where such potential segments start and end.
            // Also remember the length of these segments.
            int start_idx = -1;
            bool circle = false;
            bool first_iter = true;
            std::vector<SurfaceFeature> circles;
            std::vector<GeometryRecognition::GeometryProvenance> circle_provs;
            std::vector<SurfaceFeature> edges;
            std::vector<std::pair<int, int>> circles_idxs;
            //std::vector<double> circles_lengths;
            std::vector<Vec3d> single_circle; // could be in loop-scope, but reallocations
            double single_circle_length = 0.;
            int first_pt_idx = offset_to_index(first_different_angle_idx, 1);
            int i = first_pt_idx;
            while (i != first_pt_idx || first_iter) {
                if (angles[i] < M_PI - 1e-3 && angles[offset_to_index(i, -1)] < M_PI - 1e-3
                && are_angles_same(angles[i], angles[offset_to_index(i,-1)])
                && i != offset_to_index(first_pt_idx, -1) // not the last point
                && i != start_idx  ) {
                    // circle
                    if (! circle) {
                        circle = true;
                        single_circle.clear();
                        single_circle_length = 0.;
                        start_idx = offset_to_index(i, -2);
                        single_circle = { border[start_idx], border[offset_to_index(start_idx,1)] };
                        single_circle_length += lengths[offset_to_index(i, -1)];
                    }
                    single_circle.emplace_back(border[i]);
                    single_circle_length += lengths[i];
                } else {
                    if (circle && single_circle.size() >= 5) { // Less than 5 vertices? Not a circle.
                        single_circle.emplace_back(border[i]);
                        single_circle_length += lengths[i];

                        bool accept_circle = true;
                        {
                            // Check that lengths of internal (!!!) edges match.
                            int j = offset_to_index(start_idx, 3);
                            while (j != i) {
                                if (! are_lengths_same(lengths[offset_to_index(j,-1)], lengths[j])) {
                                    accept_circle = false;
                                    break;
                                }
                                j = offset_to_index(j, 1);
                            }
                        }

                        if (accept_circle) {
                            const auto& [center, radius, err] = get_center_and_radius(single_circle, trafo, trafo_inv);

                            // Check that the fit went well relative to the fitted radius.
                            const double err_tol = std::min(0.05, 0.05 * radius);
                            accept_circle &= radius >= 0.02 && err < err_tol;

                            // If the segment subtends less than 90 degrees, throw it away.
                            accept_circle &= radius > 1e-9 && single_circle_length / radius > 0.9*M_PI/2.;

                            if (accept_circle) {
                                // Add the circle and remember indices into borders.
                                double max_err = 0.;
                                for (const Vec3d& sp : single_circle) {
                                    const Vec3d d = sp - center;
                                    const double z_err = std::abs(d.dot(plane.normal));
                                    const double r_err = std::abs((d - d.dot(plane.normal) * plane.normal).norm() - radius);
                                    max_err = std::max({max_err, z_err, r_err});
                                }
                                circles_idxs.emplace_back(start_idx, i);
                                circles.emplace_back(SurfaceFeature(SurfaceFeatureType::Circle, center, plane.normal, std::nullopt, radius));
                                circle_provs.push_back({border_mesh_kind, max_err, max_err,
                                    uint16_t(std::min<size_t>(single_circle.size() > 1 ? single_circle.size() - 1 : 0, std::numeric_limits<uint16_t>::max())), true});
                            }
                        }
                    }
                    circle = false;
                }
                // Take care of the wrap around.
                first_iter = false;
                i = offset_to_index(i, 1);
            }

            // We have the circles. Now go around again and pick edges, while jumping over circles.
            if (circles_idxs.empty()) {
                // Just add all edges in consistent loop order, including the closing segment.
                edges.reserve(border.size());
                for (int i=1; i<int(border.size()); ++i)
                    edges.emplace_back(SurfaceFeature(SurfaceFeatureType::Edge, border[i-1], border[i]));
                edges.emplace_back(SurfaceFeature(SurfaceFeatureType::Edge, border[border.size()-1], border[0]));
            } else if (circles_idxs.size() > 1 || circles_idxs.front().first != circles_idxs.front().second) {
                // There is at least one circular segment. Start at its end and add edges until the start of the next one.
                int i = circles_idxs.front().second;
                int circle_idx = 1;
                while (true) {
                    i = offset_to_index(i, 1);
                    edges.emplace_back(SurfaceFeature(SurfaceFeatureType::Edge, border[offset_to_index(i,-1)], border[i]));
                    if (circle_idx < int(circles_idxs.size()) && i == circles_idxs[circle_idx].first) {
                        i = circles_idxs[circle_idx].second;
                        ++circle_idx;
                    }
                    if (i == circles_idxs.front().first)
                        break;
                }
            }

            // Merge adjacent collinear edges in O(N), including across the loop wrap-around.
            assert(std::all_of(edges.begin(), edges.end(),
                            [](const SurfaceFeature& f) { return f.get_type() == SurfaceFeatureType::Edge; }));
            auto can_merge_edges = [](const SurfaceFeature& prev, const SurfaceFeature& curr) {
                const auto& [first_start, first_end] = prev.get_edge();
                const auto& [second_start, second_end] = curr.get_edge();
                return Slic3r::is_approx(first_end, second_start) &&
                    Slic3r::is_approx((first_end - first_start).normalized().dot((second_end - second_start).normalized()), 1.);
            };
            if (edges.size() > 1) {
                std::vector<SurfaceFeature> merged;
                merged.reserve(edges.size());
                for (const SurfaceFeature& edge : edges) {
                    if (!merged.empty() && can_merge_edges(merged.back(), edge)) {
                        const auto& [s, _] = merged.back().get_edge();
                        const auto& [__, e] = edge.get_edge();
                        merged.back() = SurfaceFeature(SurfaceFeatureType::Edge, s, e);
                    } else {
                        merged.push_back(edge);
                    }
                }
                if (merged.size() > 1 && can_merge_edges(merged.back(), merged.front())) {
                    const auto& [s, _] = merged.back().get_edge();
                    const auto& [__, e] = merged.front().get_edge();
                    merged.front() = SurfaceFeature(SurfaceFeatureType::Edge, s, e);
                    merged.pop_back();
                }
                edges = std::move(merged);
            }

            // Now move the circles and edges into the feature list for the plane.
            assert(std::all_of(circles.begin(), circles.end(), [](const SurfaceFeature& f) {
                return f.get_type() == SurfaceFeatureType::Circle;
            }));
            assert(std::all_of(edges.begin(), edges.end(), [](const SurfaceFeature& f) {
                return f.get_type() == SurfaceFeatureType::Edge;
            }));
            plane.surface_features.insert(plane.surface_features.end(), std::make_move_iterator(circles.begin()),
                std::make_move_iterator(circles.end()));
            plane.feature_provenance.insert(plane.feature_provenance.end(), circle_provs.begin(), circle_provs.end());
            plane.surface_features.insert(plane.surface_features.end(), std::make_move_iterator(edges.begin()),
                std::make_move_iterator(edges.end()));
            plane.feature_provenance.insert(plane.feature_provenance.end(), edges.size(),
                GeometryRecognition::GeometryProvenance{border_mesh_kind, 0., 0., 0, false});
        }
    }

    // The last surface feature is the plane itself.
    Vec3d cog = Vec3d::Zero();
    size_t counter = 0;
    for (const std::vector<Vec3d>& b : plane.borders) {
        for (size_t i = 1; i < b.size(); ++i) {
            cog += b[i];
            ++counter;
        }
    }
    if (counter > 0)
        cog /= double(counter);
    else
        cog = m_its.vertices[m_its.indices[plane.facets.front()][0]].cast<double>();
    plane.surface_features.emplace_back(SurfaceFeature(SurfaceFeatureType::Plane,
        plane.normal, cog, std::optional<Vec3d>(), plane_idx + 0.0001));
    GeometryRecognition::GeometryProvenance plane_prov;
    bool step_plane = false;
    if (m_step_topo && !plane.facets.empty()) {
        step_plane = true;
        for (int fi : plane.facets) {
            const OCCTFaceTopology* ft = m_step_topo->face_for_triangle(size_t(fi));
            if (!ft || ft->kind != OCCTSurfaceKind::Plane) {
                step_plane = false;
                break;
            }
        }
    }
    if (step_plane) {
        plane_prov = {GeometryRecognition::ProvenanceKind::StepAnalytical, 0., 0., 0, false};
    } else {
        double max_planar_err = 0.;
        for (int fi : plane.facets) {
            const auto& tri = m_its.indices[size_t(fi)];
            for (int k = 0; k < 3; ++k)
                max_planar_err = std::max(max_planar_err, std::abs(plane.normal.dot(m_its.vertices[size_t(tri[k])].cast<double>() - cog)));
        }
        plane_prov.kind = (m_allow_open_boundaries && plane.has_open_boundary)
            ? GeometryRecognition::ProvenanceKind::SectionCut
            : GeometryRecognition::ProvenanceKind::MeshFit;
        plane_prov.local_residual = max_planar_err;
        plane_prov.max_residual   = max_planar_err;
    }
    plane.feature_provenance.push_back(plane_prov);
    assert(plane.surface_features.size() == plane.feature_provenance.size());

    // Section triangulation may split a single chord into several segments.
    for (auto &loop : plane.borders) {
        loop = GeometryRecognition::extract_loop_corners(loop, 1e-4);
    }

    plane.features_extracted = true;
}








uint32_t MeasuringImpl::next_facet_gen()
{
    if (++m_facet_stamp_gen == 0) {
        std::fill(m_facet_stamp.begin(), m_facet_stamp.end(), 0u);
        m_facet_stamp_gen = 1;
    }
    return m_facet_stamp_gen;
}

uint32_t MeasuringImpl::next_plane_gen()
{
    if (++m_plane_stamp_gen == 0) {
        std::fill(m_plane_stamp.begin(), m_plane_stamp.end(), 0u);
        m_plane_stamp_gen = 1;
    }
    return m_plane_stamp_gen;
}

const MeasuringImpl::CylinderInfo* MeasuringImpl::try_cylinder_axis(size_t plane_id, const Vec3d& cand_ax)
{
    if (plane_id >= m_plane_to_cylinder.size())
        return nullptr;
    const auto& seed_plane = m_planes[plane_id];
    if (seed_plane.facets.empty() || seed_plane.facets.size() > 256)
        return nullptr;
    const Vec3d& seed_n = seed_plane.normal;
    if (std::abs(seed_n.dot(cand_ax)) > 0.025)
        return nullptr;

    auto vertex = [&](int idx) -> Vec3d { return m_its.vertices[idx].cast<double>(); };
    auto face_area_normal = [&](int f, Vec3d& n_out) -> double {
        const auto& t = m_its.indices[f];
        const Vec3d cr = (vertex(t[1]) - vertex(t[0])).cross(vertex(t[2]) - vertex(t[0]));
        const double len = cr.norm();
        if (len > 1e-18) {
            n_out = cr / len;
            return 0.5 * len;
        }
        n_out = m_planes[m_face_to_plane[f]].normal;
        return 0.0;
    };

    // Allow steps up to 20 deg so 24-seg cylinders (15 deg/step, even with uneven
    // Boolean splits) are collected while stopping at sharp corners and <= 16-seg walls.
    const double cos_step = std::cos(20.0 * PI / 180.);
    const size_t max_facets = std::min<size_t>(m_its.indices.size(), 250000);
    const uint32_t fgen = next_facet_gen();
    const uint32_t pgen = next_plane_gen();
    const Vec3d t_seed = cand_ax.cross(seed_n).normalized();
    double min_dot_seed = 1.0;
    double min_t = 0.0, max_t = 0.0;
    auto& cyl_facets = m_cyl_facets_buf;
    auto& cyl_planes = m_cyl_planes_buf;
    cyl_facets.clear();
    cyl_planes.clear();
    m_plane_stamp[plane_id] = pgen;
    cyl_planes.push_back(plane_id);
    for (int f : seed_plane.facets) {
        m_facet_stamp[f] = fgen;
        cyl_facets.push_back(f);
    }
    for (size_t qi = 0; qi < cyl_facets.size(); ++qi) {
        const int f = cyl_facets[qi];
        const size_t pf = m_face_to_plane[f];
        const Vec3d& nf = m_planes[pf].normal;
        for (int k = 0; k < 3; ++k) {
            const int other = m_face_neighbors[f][k];
            if (other < 0 || m_facet_stamp[other] == fgen)
                continue;
            const size_t np = m_face_to_plane[other];
            if (np != pf) {
                const Vec3d& nn = m_planes[np].normal;
                // Strict orthogonality to cand_ax blocks flat faces, cones, and all fillet bands.
                if (std::abs(nn.dot(cand_ax)) > 0.025 || nf.dot(nn) < cos_step)
                    continue;
                if (m_plane_stamp[np] != pgen) {
                    m_plane_stamp[np] = pgen;
                    cyl_planes.push_back(np);
                    const double ds = nn.dot(seed_n);
                    if (ds < min_dot_seed) min_dot_seed = ds;
                    const double ts = nn.dot(t_seed);
                    if (ts < min_t) min_t = ts;
                    if (ts > max_t) max_t = ts;
                }
            }
            m_facet_stamp[other] = fgen;
            cyl_facets.push_back(other);
            if (cyl_facets.size() > max_facets)
                return nullptr;
        }
    }

    // Fast angular-span & plane-count bailout BEFORE pinhole healing, sorting, or SVD.
    // Immediately rejects torus/fillet bands (which stall at <= 50 deg from seed) and 90 deg fillets.
    const size_t min_planes = m_allow_open_boundaries ? 12u : 24u;
    if (cyl_facets.size() < min_planes || cyl_planes.size() < min_planes)
        return nullptr;
    if (!m_allow_open_boundaries) {
        if (min_dot_seed > -0.90 || min_t > -0.85 || max_t < 0.85)
            return nullptr;
    } else {
        if (min_dot_seed > -0.85 && (min_dot_seed > 0.15 || (max_t - min_t) < 1.40))
            return nullptr;
    }

    // Heal isolated single-triangle interior pinholes (e.g. a Boolean sliver on the bore wall).
    bool healed = true;
    while (healed) {
        healed = false;
        std::vector<int> to_add;
        for (int f : cyl_facets) {
            for (int k = 0; k < 3; ++k) {
                const int other = m_face_neighbors[f][k];
                if (other < 0 || m_facet_stamp[other] == fgen)
                    continue;
                int nbs = 0;
                for (int j = 0; j < 3; ++j)
                    if (m_face_neighbors[other][j] >= 0 && m_facet_stamp[m_face_neighbors[other][j]] == fgen)
                        ++nbs;
                if (nbs == 3) {
                    to_add.push_back(other);
                    m_facet_stamp[other] = fgen;
                    const size_t np = m_face_to_plane[other];
                    if (m_plane_stamp[np] != pgen) {
                        m_plane_stamp[np] = pgen;
                        cyl_planes.push_back(np);
                    }
                }
            }
        }
        if (!to_add.empty()) {
            cyl_facets.insert(cyl_facets.end(), to_add.begin(), to_add.end());
            healed = true;
        }
    }

    // Refine cylinder axis via area-weighted PCA of collected facet normals.
    Eigen::Matrix3d cov_n = Eigen::Matrix3d::Zero();
    double total_area = 0.;
    for (int f : cyl_facets) {
        Vec3d nf;
        const double a = face_area_normal(f, nf);
        if (a <= 0.)
            continue;
        total_area += a;
        cov_n += a * (nf * nf.transpose());
    }
    if (total_area <= 1e-12)
        return nullptr;
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(cov_n);
    if (eig.info() != Eigen::Success)
        return nullptr;
    const Vec3d evals = eig.eigenvalues();
    if (evals[0] / total_area > 4e-4 || evals[2] <= 1e-12 || evals[1] / evals[2] < 0.05)
        return nullptr;
    Vec3d axis = eig.eigenvectors().col(0).normalized();
    int major = 0;
    axis.cwiseAbs().maxCoeff(&major);
    if (axis[major] < 0.)
        axis = -axis;
    if (std::abs(seed_n.dot(axis)) > 0.02)
        return nullptr;

    double ortho_area = 0.;
    for (int f : cyl_facets) {
        Vec3d nf;
        const double a = face_area_normal(f, nf);
        if (a > 0. && std::abs(nf.dot(axis)) <= 0.02)
            ortho_area += a;
    }
    if (ortho_area < 0.98 * total_area)
        return nullptr;

    // Collect unique vertices and fit 2D circle perpendicular to axis via Kasa + Gauss-Newton.
    std::vector<int> verts;
    verts.reserve(cyl_facets.size() * 3);
    for (int f : cyl_facets) {
        const auto& t = m_its.indices[f];
        verts.push_back(t[0]);
        verts.push_back(t[1]);
        verts.push_back(t[2]);
    }
    std::sort(verts.begin(), verts.end());
    verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
    if (verts.size() < 12)
        return nullptr;

    Vec3d centroid = Vec3d::Zero();
    for (int vi : verts)
        centroid += vertex(vi);
    centroid /= double(verts.size());

    const auto basis = orthonormal_basis(axis);
    const Vec3d& u = basis[0];
    const Vec3d& v = basis[1];

    std::vector<Vec2d> pts2;
    pts2.reserve(verts.size());
    Eigen::Matrix2d cov2 = Eigen::Matrix2d::Zero();
    Vec2d rhs = Vec2d::Zero();
    double h_min = std::numeric_limits<double>::infinity();
    double h_max = -std::numeric_limits<double>::infinity();
    for (int vi : verts) {
        const Vec3d d = vertex(vi) - centroid;
        const double h = d.dot(axis);
        h_min = std::min(h_min, h);
        h_max = std::max(h_max, h);
        const Vec2d q(d.dot(u), d.dot(v));
        pts2.push_back(q);
        cov2 += q * q.transpose();
        rhs += q.squaredNorm() * q;
    }
    if (!std::isfinite(h_min) || !std::isfinite(h_max) || (h_max - h_min) < 0.01)
        return nullptr;
    const double tr2 = cov2.trace();
    if (tr2 <= 1e-12 || cov2.determinant() <= 1e-10 * tr2 * tr2)
        return nullptr;

    Vec2d c2 = 0.5 * cov2.inverse() * rhs;
    double radius = 0.;
    for (const Vec2d& q : pts2)
        radius += (q - c2).norm();
    radius /= double(pts2.size());
    if (!c2.allFinite() || !std::isfinite(radius) || radius < 0.05)
        return nullptr;

    auto sse = [&](const Vec2d& ctr, double rad) {
        double s = 0.;
        for (const Vec2d& q : pts2) {
            const double e = (q - ctr).norm() - rad;
            s += e * e;
        }
        return s;
    };
    double cur_sse = sse(c2, radius);
    for (int iter = 0; iter < 6; ++iter) {
        Eigen::Matrix3d jtj = Eigen::Matrix3d::Zero();
        Eigen::Vector3d jtr = Eigen::Vector3d::Zero();
        bool valid = true;
        for (const Vec2d& q : pts2) {
            const Vec2d d = q - c2;
            const double dist = d.norm();
            if (dist < 1e-9) {
                valid = false;
                break;
            }
            const Eigen::Vector3d j(-d.x() / dist, -d.y() / dist, -1.);
            const double r = dist - radius;
            jtj += j * j.transpose();
            jtr += j * r;
        }
        if (!valid || jtj.determinant() <= 1e-16)
            break;
        const Eigen::Vector3d step = jtj.ldlt().solve(-jtr);
        if (!step.allFinite() || step.norm() > 0.5 * radius)
            break;
        const Vec2d next_c = c2 + step.head<2>();
        const double next_r = radius + step.z();
        if (next_r < 0.05)
            break;
        const double next_sse = sse(next_c, next_r);
        if (next_sse < cur_sse) {
            c2 = next_c;
            radius = next_r;
            cur_sse = next_sse;
            if (step.norm() < 1e-11)
                break;
        } else {
            break;
        }
    }

    const double rad_tol = std::min(0.025, std::max(0.005, radius * 0.004));
    double max_rad_err = 0.;
    std::vector<double> angles;
    angles.reserve(pts2.size());
    for (const Vec2d& q : pts2) {
        const Vec2d d = q - c2;
        const double r_err = std::abs(d.norm() - radius);
        if (r_err > rad_tol)
            return nullptr;
        max_rad_err = std::max(max_rad_err, r_err);
        angles.push_back(std::atan2(d.y(), d.x()));
    }
    std::sort(angles.begin(), angles.end());
    double max_gap = (angles.front() + 2. * PI) - angles.back();
    double second_gap = 0.;
    size_t distinct_ang = 0;
    for (size_t i = 0; i < angles.size(); ++i) {
        const double g = (i == 0) ? ((angles.front() + 2. * PI) - angles.back()) : (angles[i] - angles[i - 1]);
        if (g > 5e-4)
            ++distinct_ang;
        if (i > 0) {
            if (g > max_gap) {
                second_gap = max_gap;
                max_gap = g;
            } else if (g > second_gap) {
                second_gap = g;
            }
        }
    }
    const double sweep = 2. * PI - max_gap;
    // Max circumferential step ~16.36 deg accepts 24-seg cylinders (15 deg/step) while
    // rejecting coarse <24-seg holes (<=20-seg = >=18 deg) and D-holes / partial fillets.
    const double max_step_allowed = PI / 11.0;
    if (!m_allow_open_boundaries) {
        if (distinct_ang < 24u || max_gap > max_step_allowed)
            return nullptr;
    } else {
        if (distinct_ang < 12u || sweep < PI - 0.05 || second_gap > max_step_allowed)
            return nullptr;
    }

    // Verify consistent radial normal alignment (all inward bore or all outward boss).
    const Vec3d origin = centroid + c2.x() * u + c2.y() * v;
    double area_in = 0., area_out = 0.;
    for (int f : cyl_facets) {
        Vec3d nf;
        const double a = face_area_normal(f, nf);
        if (a <= 0.)
            continue;
        const auto& t = m_its.indices[f];
        const Vec3d fc = (vertex(t[0]) + vertex(t[1]) + vertex(t[2])) / 3.;
        const Vec3d d = fc - origin;
        const Vec3d r_vec = d - d.dot(axis) * axis;
        const double r_len = r_vec.norm();
        if (r_len <= 1e-6)
            continue;
        const double rn = nf.dot(r_vec / r_len);
        if (rn <= -0.95)
            area_in += a;
        else if (rn >= 0.95)
            area_out += a;
    }
    if (std::max(area_in, area_out) < 0.96 * total_area)
        return nullptr;
    const double expected_sign = (area_out >= area_in) ? 1. : -1.;
    {
        const auto& st = m_its.indices[seed_plane.facets.front()];
        const Vec3d sc = (vertex(st[0]) + vertex(st[1]) + vertex(st[2])) / 3.;
        const Vec3d d = sc - origin;
        const Vec3d r_vec = d - d.dot(axis) * axis;
        const double r_len = r_vec.norm();
        if (r_len <= 1e-6 || expected_sign * seed_n.dot(r_vec / r_len) < 0.95)
            return nullptr;
    }

    bool has_open_edge = false;
    for (int f : cyl_facets) {
        for (int k = 0; k < 3; ++k) {
            if (m_face_neighbors[f][k] < 0) {
                has_open_edge = true;
                break;
            }
        }
        if (has_open_edge)
            break;
    }

    GeometryRecognition::GeometryProvenance cyl_prov;
    cyl_prov.kind = (m_allow_open_boundaries && has_open_edge)
        ? GeometryRecognition::ProvenanceKind::SectionCut
        : GeometryRecognition::ProvenanceKind::MeshFit;
    cyl_prov.local_residual = max_rad_err;
    cyl_prov.max_residual   = max_rad_err;
    cyl_prov.segment_count  = uint16_t(std::min<size_t>(distinct_ang, std::numeric_limits<uint16_t>::max()));
    cyl_prov.partial_arc    = (m_allow_open_boundaries && sweep < 2. * PI - 0.1);

    const int cyl_idx = int(m_cylinders.size());
    m_cylinders.push_back(CylinderInfo{origin, axis, radius, h_min, h_max, cyl_prov});
    for (size_t pid : cyl_planes)
        m_plane_to_cylinder[pid] = cyl_idx;
    return &m_cylinders[size_t(cyl_idx)];
}

const MeasuringImpl::CylinderInfo* MeasuringImpl::get_cylinder(size_t plane_id)
{
    if (plane_id >= m_plane_to_cylinder.size())
        return nullptr;
    const int cached = m_plane_to_cylinder[plane_id];
    if (cached >= 0)
        return &m_cylinders[size_t(cached)];
    if (cached == -1)
        return nullptr;

    m_plane_to_cylinder[plane_id] = -1;
    const auto& seed_plane = m_planes[plane_id];
    if (seed_plane.facets.empty() || seed_plane.facets.size() > 256)
        return nullptr;

    auto vertex = [&](int idx) -> Vec3d { return m_its.vertices[idx].cast<double>(); };
    auto face_area_normal = [&](int f, Vec3d& n_out) -> double {
        const auto& t = m_its.indices[f];
        const Vec3d cr = (vertex(t[1]) - vertex(t[0])).cross(vertex(t[2]) - vertex(t[0]));
        const double len = cr.norm();
        if (len > 1e-18) {
            n_out = cr / len;
            return 0.5 * len;
        }
        n_out = m_planes[m_face_to_plane[f]].normal;
        return 0.0;
    };

    const Vec3d seed_n = seed_plane.normal;
    const double cos_step = std::cos(20.0 * PI / 180.);

    // Seed candidate cylinder axes from the longest shared boundary edges with
    // smooth neighbors (avoids 1/sin(0.5 deg) cross-product noise amplification on
    // high-density 720+ seg bores).
    std::vector<std::pair<double, Vec3d>> edge_cands;
    bool has_smooth_neighbor = false;
    for (int f : seed_plane.facets) {
        const auto& t = m_its.indices[f];
        for (int k = 0; k < 3; ++k) {
            const int other = m_face_neighbors[f][k];
            if (other < 0)
                continue;
            const size_t np = m_face_to_plane[other];
            if (np == plane_id || m_planes[np].facets.empty())
                continue;
            const Vec3d& nn = m_planes[np].normal;
            if (seed_n.dot(nn) < cos_step)
                continue;
            has_smooth_neighbor = true;
            const Vec3d e = vertex(t[(k + 1) % 3]) - vertex(t[k]);
            const double len2 = e.squaredNorm();
            if (len2 > 1e-10) {
                const Vec3d eu = e / std::sqrt(len2);
                if (std::abs(eu.dot(seed_n)) <= 0.05 && std::abs(eu.dot(nn)) <= 0.05)
                    edge_cands.emplace_back(len2, eu);
            }
        }
    }

    if (has_smooth_neighbor) {
        std::sort(edge_cands.begin(), edge_cands.end(),
            [](const auto& a, const auto& b) { return a.first > b.first; });
        std::vector<Vec3d> axes;
        axes.reserve(2);
        for (const auto& [len2, eu] : edge_cands) {
            if (std::any_of(axes.begin(), axes.end(), [&](const Vec3d& a) { return std::abs(a.dot(eu)) > 0.99; }))
                continue;
            axes.push_back(eu);
            if (const CylinderInfo* cyl = try_cylinder_axis(plane_id, eu))
                return cyl;
            if (axes.size() >= 2)
                break;
        }

        // Fallback for diagonally triangulated cylinders without longitudinal edges:
        // estimate axis from local area-weighted normal PCA over <= 16 smooth neighbors
        // using flat stamp array (zero heap allocations).
        const uint32_t loc_gen = next_plane_gen();
        std::array<size_t, 16> loc_planes{};
        size_t loc_count = 0;
        m_plane_stamp[plane_id] = loc_gen;
        loc_planes[loc_count++] = plane_id;
        for (size_t qi = 0; qi < loc_count && loc_count < 16; ++qi) {
            const size_t cur = loc_planes[qi];
            const Vec3d& nc = m_planes[cur].normal;
            for (int f : m_planes[cur].facets) {
                for (int k = 0; k < 3; ++k) {
                    const int other = m_face_neighbors[f][k];
                    if (other < 0)
                        continue;
                    const size_t np = m_face_to_plane[other];
                    if (m_plane_stamp[np] == loc_gen || m_planes[np].facets.empty())
                        continue;
                    if (nc.dot(m_planes[np].normal) < cos_step)
                        continue;
                    m_plane_stamp[np] = loc_gen;
                    loc_planes[loc_count++] = np;
                    if (loc_count >= 16)
                        break;
                }
                if (loc_count >= 16)
                    break;
            }
        }
        if (loc_count >= 6) {
            Eigen::Matrix3d cov_n = Eigen::Matrix3d::Zero();
            double loc_area = 0.;
            for (size_t li = 0; li < loc_count; ++li)
                for (int f : m_planes[loc_planes[li]].facets) {
                    Vec3d nf;
                    const double a = face_area_normal(f, nf);
                    if (a > 0.) {
                        loc_area += a;
                        cov_n += a * (nf * nf.transpose());
                    }
                }
            if (loc_area > 1e-12) {
                Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(cov_n);
                if (eig.info() == Eigen::Success) {
                    const Vec3d ev = eig.eigenvalues();
                    if (ev[0] / loc_area <= 4e-4 && ev[2] > 1e-12 && ev[1] / ev[2] >= 1e-4) {
                        const Vec3d pca_ax = eig.eigenvectors().col(0).normalized();
                        if (std::none_of(axes.begin(), axes.end(), [&](const Vec3d& a) { return std::abs(a.dot(pca_ax)) > 0.95; }))
                            if (const CylinderInfo* cyl = try_cylinder_axis(plane_id, pca_ax))
                                return cyl;
                    }
                }
            }
        }
    }

    // Microscopic sliver fallback on a cylinder wall (e.g. a <=4-facet Boolean sliver
    // slightly tilted by float32 quantization): attach to an adjacent verified cylinder
    // only if the sliver's normal is strictly near-cylindrical (< 2.86 deg tilt, well
    // steeper than even a 10-seg R5 fillet band at 4.5 deg) and all vertices lie on it.
    if (seed_plane.facets.size() <= 4) {
        double seed_max_alt = 0.;
        for (int f : seed_plane.facets) {
            const auto& t = m_its.indices[f];
            const Vec3d p0 = vertex(t[0]), p1 = vertex(t[1]), p2 = vertex(t[2]);
            const double max_e = std::max({(p1 - p0).norm(), (p2 - p1).norm(), (p0 - p2).norm()});
            if (max_e > 1e-12)
                seed_max_alt = std::max(seed_max_alt, (p1 - p0).cross(p2 - p0).norm() / max_e);
        }
        if (seed_max_alt < 0.005) {
            std::vector<std::pair<double, size_t>> nbs;
            for (int f : seed_plane.facets) {
                const auto& t = m_its.indices[f];
                for (int k = 0; k < 3; ++k) {
                    const int other = m_face_neighbors[f][k];
                    if (other < 0)
                        continue;
                    const size_t np = m_face_to_plane[other];
                    if (np == plane_id || m_planes[np].facets.empty())
                        continue;
                    if (m_planes[np].normal.dot(seed_n) < std::cos(5.0 * PI / 180.))
                        continue;
                    nbs.emplace_back((vertex(t[(k + 1) % 3]) - vertex(t[k])).squaredNorm(), np);
                }
            }
            std::sort(nbs.begin(), nbs.end(), [](const auto& a, const auto& b) { return a.first > b.first; });
            std::unordered_set<size_t> tried;
            for (const auto& [len2, np] : nbs) {
                if (!tried.insert(np).second)
                    continue;
                if (const CylinderInfo* cyl = get_cylinder(np)) {
                    if (std::abs(seed_n.dot(cyl->axis)) > 0.05)
                        continue;
                    const double rad_tol = std::min(0.01, std::max(0.002, cyl->radius * 0.002));
                    bool on_cyl = true;
                    for (int f : seed_plane.facets) {
                        for (int k = 0; k < 3; ++k) {
                            const Vec3d d = vertex(m_its.indices[f][k]) - cyl->origin;
                            const double h = d.dot(cyl->axis);
                            const double r = (d - h * cyl->axis).norm();
                            if (std::abs(r - cyl->radius) > rad_tol || h < cyl->h_min - 0.01 || h > cyl->h_max + 0.01) {
                                on_cyl = false;
                                break;
                            }
                        }
                        if (!on_cyl)
                            break;
                    }
                    if (on_cyl) {
                        m_plane_to_cylinder[plane_id] = m_plane_to_cylinder[np];
                        return cyl;
                    }
                }
            }
        }
    }

    return nullptr;
}

std::optional<SurfaceFeature> MeasuringImpl::get_feature(size_t face_idx, const Vec3d& point)
{
    auto res = get_feature_with_provenance(face_idx, point);
    return res ? std::make_optional(std::move(res->feature)) : std::nullopt;
}

std::optional<FeatureWithProvenance> MeasuringImpl::get_feature_with_provenance(size_t face_idx, const Vec3d& point)
{
    if (face_idx >= m_face_to_plane.size())
        return std::nullopt;

    // When analytical STEP topology identifies a full/majority cylinder (>= 180 deg), return the exact CAD circle.
    if (m_step_topo) {
        const uint32_t fid = m_step_topo->face_id_for_triangle(face_idx);
        const OCCTFaceTopology* ft = (fid < m_step_topo->faces.size()) ? &m_step_topo->faces[fid] : nullptr;
        if (ft && ft->kind == OCCTSurfaceKind::Cylinder && ft->radius > 0.) {
            double sweep = 0., h_min = 0., h_max = 0.;
            uint16_t seg_count = 0;
            if (step_cylinder_span(fid, *ft, sweep, h_min, h_max, &seg_count) && sweep >= PI) {
                const Vec3d orig(ft->origin[0], ft->origin[1], ft->origin[2]);
                Vec3d ax = Vec3d(ft->axis[0], ft->axis[1], ft->axis[2]).normalized();
                int major = 0;
                ax.cwiseAbs().maxCoeff(&major);
                if (ax[major] < 0.) {
                    ax = -ax;
                    const double tmp = h_min;
                    h_min = -h_max;
                    h_max = -tmp;
                }
                const double h = (point - orig).dot(ax);
                const bool upper = (h >= 0.5 * (h_min + h_max));
                const double h_snap = upper ? h_max : h_min;
                GeometryRecognition::GeometryProvenance prov;
                prov.kind           = GeometryRecognition::ProvenanceKind::StepAnalytical;
                prov.local_residual = 0.;
                prov.max_residual   = 0.;
                prov.segment_count  = seg_count;
                prov.partial_arc    = (sweep < 2. * PI - 0.1);
                return FeatureWithProvenance{
                    SurfaceFeature(SurfaceFeatureType::Circle, orig + h_snap * ax, upper ? ax : -ax, std::nullopt, ft->radius),
                    prov
                };
            }
        }
    }

    const size_t plane_id = m_face_to_plane[face_idx];
    if (const CylinderInfo* cyl = get_cylinder(plane_id)) {
        const double h = (point - cyl->origin).dot(cyl->axis);
        const bool upper = (h >= 0.5 * (cyl->h_min + cyl->h_max));
        const double h_snap = upper ? cyl->h_max : cyl->h_min;
        GeometryRecognition::GeometryProvenance prov = cyl->provenance;
        double local_err = 0.;
        for (int fi : m_planes[plane_id].facets) {
            const auto& tri = m_its.indices[size_t(fi)];
            for (int k = 0; k < 3; ++k) {
                const Vec3d d = m_its.vertices[size_t(tri[k])].cast<double>() - cyl->origin;
                const double r = (d - d.dot(cyl->axis) * cyl->axis).norm();
                local_err = std::max(local_err, std::abs(r - cyl->radius));
            }
        }
        prov.local_residual = std::min(local_err, std::max(0., prov.max_residual));
        return FeatureWithProvenance{
            SurfaceFeature(SurfaceFeatureType::Circle, cyl->origin + h_snap * cyl->axis, upper ? cyl->axis : -cyl->axis, std::nullopt, cyl->radius),
            prov
        };
    }

    const PlaneData& plane = m_planes[plane_id];

    if (! plane.features_extracted)
        extract_features(int(plane_id));

    size_t closest_feature_idx = size_t(-1);
    double min_dist = std::numeric_limits<double>::max();

    MeasurementResult res;
    SurfaceFeature point_sf(point);

    assert(plane.surface_features.empty() || plane.surface_features.back().get_type() == SurfaceFeatureType::Plane);
    assert(plane.surface_features.size() == plane.feature_provenance.size());

    for (size_t i=0; i<plane.surface_features.size() - 1; ++i) {
        // The -1 is there to prevent measuring distance to the plane itself,
        // which is needless and relatively expensive.
        res = get_measurement(plane.surface_features[i], point_sf);
        if (res.distance_strict) { // TODO: this should become an assert after all combinations are implemented.
            double dist = res.distance_strict->dist;
            if (dist < feature_hover_limit && dist < min_dist) {
                min_dist = std::min(dist, min_dist);
                closest_feature_idx = i;
            }
        }
    }

    if (closest_feature_idx != size_t(-1)) {
        const SurfaceFeature& f = plane.surface_features[closest_feature_idx];
        const GeometryRecognition::GeometryProvenance& prov = plane.feature_provenance[closest_feature_idx];
        if (f.get_type() == SurfaceFeatureType::Edge) {
            // If this is an edge, check if we are not close to the endpoint. If so,
            // we will include the endpoint as well. Close = 10% of the lenghth of
            // the edge, clamped between 0.025 and 0.5 mm.
            const auto& [sp, ep] = f.get_edge();
            double len_sq = (ep-sp).squaredNorm();
            double limit_sq = std::max(0.025*0.025, std::min(0.5*0.5, 0.1 * 0.1 * len_sq));

            if ((point-sp).squaredNorm() < limit_sq)
                return FeatureWithProvenance{SurfaceFeature(sp), prov};
            if ((point-ep).squaredNorm() < limit_sq)
                return FeatureWithProvenance{SurfaceFeature(ep), prov};
        }
        return FeatureWithProvenance{f, prov};
    }

    // Nothing detected, return the plane as a whole.
    assert(plane.surface_features.back().get_type() == SurfaceFeatureType::Plane);
    return FeatureWithProvenance{plane.surface_features.back(), plane.feature_provenance.back()};
}





int MeasuringImpl::get_num_of_planes() const
{
    return (m_planes.size());
}



const std::vector<int>& MeasuringImpl::get_plane_triangle_indices(int idx) const
{
    assert(idx >= 0 && idx < int(m_planes.size()));
    return m_planes[idx].facets;
}

const std::vector<SurfaceFeature>& MeasuringImpl::get_plane_features(unsigned int plane_id)
{
    assert(plane_id < m_planes.size());
    if (! m_planes[plane_id].features_extracted)
        extract_features(plane_id);
    return m_planes[plane_id].surface_features;
}

const indexed_triangle_set& MeasuringImpl::get_its() const
{
    return this->m_its;
}











Measuring::Measuring(const indexed_triangle_set& its, bool allow_open_boundaries, const StepTopology* step_topo)
: priv{std::make_unique<MeasuringImpl>(its, allow_open_boundaries, step_topo)}
{}

Measuring::~Measuring() {}



std::optional<SurfaceFeature> Measuring::get_feature(size_t face_idx, const Vec3d& point) const
{
    return priv->get_feature(face_idx, point);
}

std::optional<Measuring::FeatureWithProvenance> Measuring::get_feature_with_provenance(size_t face_idx, const Vec3d& point) const
{
    return priv->get_feature_with_provenance(face_idx, point);
}

std::optional<SurfaceFeature> Measuring::get_fillet_arc(size_t face_idx, const Vec3d& point) const
{
    return priv->get_fillet_arc(face_idx, point);
}

std::optional<Measuring::FeatureWithProvenance> Measuring::get_fillet_arc_with_provenance(size_t face_idx, const Vec3d& point) const
{
    return priv->get_fillet_arc_with_provenance(face_idx, point);
}

std::optional<ChamferMeasurement> Measuring::get_chamfer(size_t face_idx, const Vec3d& /*point*/) const
{
    return priv->get_chamfer(face_idx);
}

GeometryRecognition::GeometryProvenance Measuring::get_chamfer_provenance(const ChamferMeasurement& ch) const
{
    return priv->get_chamfer_provenance(ch);
}

GeometryRecognition::PickDiagnostic Measuring::diagnose_pick_miss(size_t face_idx, const Vec3d& point, bool want_circle) const
{
    return priv->diagnose_pick_miss(face_idx, point, want_circle);
}

// Fit the whole sampled profile in its best-fit PCA plane with coordinates
// relative to the centroid, then refine the Kasa initial guess via Gauss-Newton
// geometric least squares to remove partial-arc radius bias.
static std::optional<SurfaceFeature> fit_arc(const std::vector<Vec3d>& points, double* residual = nullptr)
{
    if (points.size() < 4)
        return {};
    Vec3d centroid = Vec3d::Zero();
    for (const auto& p : points)
        centroid += p;
    centroid /= double(points.size());
    Eigen::Matrix3d cov3 = Eigen::Matrix3d::Zero();
    for (const auto& p : points) {
        const Vec3d d = p - centroid;
        cov3 += d * d.transpose();
    }
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(cov3);
    if (eig.info() != Eigen::Success)
        return {};
    Vec3d normal = eig.eigenvectors().col(0).normalized();
    const Vec3d ref_normal = (points.back() - points.front()).cross(points[points.size() / 2] - points.front());
    if (ref_normal.norm() < 1e-8)
        return {};
    if (normal.dot(ref_normal) < 0.)
        normal = -normal;
    const Vec3d u = eig.eigenvectors().col(2).normalized();
    const Vec3d v = normal.cross(u).normalized();
    std::vector<Vec2d> pts2;
    pts2.reserve(points.size());
    Eigen::Matrix2d cov = Eigen::Matrix2d::Zero();
    Vec2d rhs = Vec2d::Zero();
    for (const auto& p : points) {
        const Vec3d d = p - centroid;
        const Vec2d q(d.dot(u), d.dot(v));
        pts2.push_back(q);
        cov += q * q.transpose();
        rhs += q.squaredNorm() * q;
    }
    if (cov.determinant() <= 1e-10 * cov.trace() * cov.trace())
        return {};
    Vec2d c = 0.5 * cov.inverse() * rhs;
    double radius = 0.;
    for (const Vec2d& q : pts2)
        radius += (q - c).norm();
    radius /= double(pts2.size());
    if (!c.allFinite() || !std::isfinite(radius) || radius < 1e-5)
        return {};
    // Gauss-Newton geometric refinement minimizing sum((|q_i - c| - r)^2).
    auto sse = [&](const Vec2d& ctr, double rad) {
        double s = 0.;
        for (const Vec2d& q : pts2) {
            const double e = (q - ctr).norm() - rad;
            s += e * e;
        }
        return s;
    };
    double cur_sse = sse(c, radius);
    for (int iter = 0; iter < 6; ++iter) {
        Eigen::Matrix3d jtj = Eigen::Matrix3d::Zero();
        Eigen::Vector3d jtr = Eigen::Vector3d::Zero();
        bool valid = true;
        for (const Vec2d& q : pts2) {
            const Vec2d d = q - c;
            const double dist = d.norm();
            if (dist < 1e-9) {
                valid = false;
                break;
            }
            const Eigen::Vector3d j(-d.x() / dist, -d.y() / dist, -1.);
            const double r = dist - radius;
            jtj += j * j.transpose();
            jtr += j * r;
        }
        if (!valid || jtj.determinant() <= 1e-16)
            break;
        const Eigen::Vector3d step = jtj.ldlt().solve(-jtr);
        if (!step.allFinite() || step.norm() > 0.5 * radius)
            break;
        const Vec2d next_c = c + step.head<2>();
        const double next_r = radius + step.z();
        if (next_r < 1e-5)
            break;
        const double next_sse = sse(next_c, next_r);
        if (next_sse < cur_sse) {
            c = next_c;
            radius = next_r;
            cur_sse = next_sse;
            if (step.norm() < 1e-11)
                break;
        } else {
            break;
        }
    }
    const Vec3d center = centroid + c.x() * u + c.y() * v;
    // Allow small CAD/STL tessellation and float rounding error on small radii (e.g. R0.5).
    const double tol = points.size() == 4 ? std::max(0.002, radius * 0.005) : std::max(0.005, radius * 0.005);
    double sweep = 0., error = 0.;
    for (size_t i = 0; i < points.size(); ++i) {
        const Vec3d r = points[i] - center;
        error = std::max(error, std::abs(r.norm()-radius));
        if (error > tol || std::abs(normal.dot(r)) > tol)
            return {};
        if (i > 0) {
            const Vec3d prev = points[i-1] - center;
            const double angle = std::atan2(normal.dot(prev.cross(r)), prev.dot(r));
            // Accept 3-segment 90° fillets (~30°/step) while rejecting 2-segment 45° corners.
            if (std::abs(angle) > PI / 5. + 1e-4 || sweep * angle < 0.)
                return {};
            sweep += angle;
        }
    }
    if (std::abs(sweep) < PI / 4. - 1e-4 || std::abs(sweep) > PI + 1e-4)
        return {};
    if (residual)
        *residual = error;
    return SurfaceFeature(SurfaceFeatureType::Circle, center, normal, std::nullopt, radius);
}

// A triangulated round-over often consists of a strip of planar quads.
// Follow opposite edges in both directions, keeping the two profiles
// separate. A closed strip is the circumference, not the fillet radius.
std::optional<SurfaceFeature> MeasuringImpl::surface_fillet(size_t id, const Vec3d& point, GeometryRecognition::GeometryProvenance* out_prov) const
{
    if (m_planes[id].facets.empty())
        return {};
    struct Link { int from, to, neighbor; };
    auto boundary = [&](size_t plane) {
        std::vector<Link> links;
        for (int f : m_planes[plane].facets)
            for (int i = 0; i < 3; ++i) {
                int other = m_face_neighbors[f][i];
                if (other < 0 || m_face_to_plane[other] != plane)
                    links.push_back({m_its.indices[f][i], m_its.indices[f][(i+1)%3], other});
                // Bound the profile search by perimeter complexity, not internal tessellation.
                if (links.size() > 32)
                    return std::vector<Link>{};
            }
        return links;
    };
    const auto seed = boundary(id);
    if (seed.empty())
        return {};
    const Vec3d seed_normal = m_planes[id].normal;
    auto vertex = [&](int i) -> Vec3d { return m_its.vertices[i].cast<double>(); };
    // A true fillet profile lies in the normal plane (meridian), so its arc
    // plane normal is orthogonal to every surface normal along the strip.
    // Partial circumferential arcs around a hole rim fail this test.
    auto is_meridional_arc = [&](const SurfaceFeature& feat, const std::vector<Vec3d>& strip_normals) {
        const Vec3d arc_n = std::get<2>(feat.get_circle()).normalized();
        if (std::abs(arc_n.dot(seed_normal)) > 0.06)
            return false;
        for (const Vec3d& sn : strip_normals)
            if (std::abs(arc_n.dot(sn)) > 0.08)
                return false;
        return true;
    };
    std::optional<SurfaceFeature> result;
    double closest = std::numeric_limits<double>::max();
    double best_error = std::numeric_limits<double>::max();
    size_t best_path_size = 0;
    std::vector<std::pair<Link, std::vector<Vec3d>>> profiles;
    for (const Link& edge : seed) {
        const Vec3d a = vertex(edge.from), b = vertex(edge.to);
        const double step = (b-a).norm();
        if (step < 1e-6)
            continue;
        auto extend = [&](int start, int end, std::vector<Vec3d>& normals_out) {
            std::vector<Vec3d> path;
            size_t plane = id;
            auto links = seed;
            // Allow >256 steps so high-density revolved circumferences (>= 512 segs)
            // still wrap past 180 deg and get rejected if ever followed.
            for (int k = 0; k < 1024; ++k) {
                const Vec3d cur_dir = (vertex(end) - vertex(start));
                const double cur_len = cur_dir.norm();
                const Vec3d cur_u = (cur_len > 1e-9) ? Vec3d(cur_dir / cur_len) : Vec3d::Zero();
                // Pick the boundary edge leaving `end` that actually crosses to a
                // gently curving adjacent strip plane (skipping split collinear edges).
                const Link* crossing = nullptr;
                double best_cross_score = -2.;
                for (const Link& e : links) {
                    if (!((e.from == end && e.to != start) || (e.to == end && e.from != start)))
                        continue;
                    if (e.neighbor < 0)
                        continue;
                    const size_t cand_next = m_face_to_plane[e.neighbor];
                    if (cand_next == id || cand_next == plane || m_planes[cand_next].facets.empty())
                        continue;
                    const double nd = m_planes[cand_next].normal.dot(m_planes[plane].normal);
                    if (nd < 0.80)
                        continue;
                    const int other_v = (e.from == end) ? e.to : e.from;
                    const Vec3d e_dir = vertex(other_v) - vertex(end);
                    const double e_len = e_dir.norm();
                    // Prefer the edge most transverse to the walking direction (the strip seam).
                    const double perp = (cur_len > 1e-9 && e_len > 1e-9) ? (1. - std::abs(cur_u.dot(e_dir / e_len))) : 0.;
                    if (perp > best_cross_score) {
                        best_cross_score = perp;
                        crossing = &e;
                    }
                }
                if (!crossing)
                    break;
                const size_t next = m_face_to_plane[crossing->neighbor];
                const int across = crossing->from == end ? crossing->to : crossing->from;
                links = boundary(next);
                if (links.empty())
                    break;
                // Pick the side edge leaving `end` most aligned with the walking direction.
                const Link* side = nullptr;
                double best_side_dot = -2.;
                for (const Link& e : links) {
                    if (!((e.from == end && e.to != across) || (e.to == end && e.from != across)))
                        continue;
                    const int other_v = (e.from == end) ? e.to : e.from;
                    const Vec3d s_dir = vertex(other_v) - vertex(end);
                    const double s_len = s_dir.norm();
                    if (s_len < 1e-9)
                        continue;
                    const double align = (cur_len > 1e-9) ? cur_u.dot(s_dir / s_len) : 0.;
                    if (align > best_side_dot) {
                        best_side_dot = align;
                        side = &e;
                    }
                }
                if (!side)
                    break;
                start = end;
                end = side->from == start ? side->to : side->from;
                const double length = (vertex(end)-vertex(start)).norm();
                if (length > 2.5 * step || length < 0.35 * step)
                    break;
                path.push_back(vertex(end));
                normals_out.push_back(m_planes[next].normal);
                plane = next;
            }
            return path;
        };
        std::vector<Vec3d> head_normals, tail_normals;
        auto path = extend(edge.to, edge.from, head_normals);
        std::reverse(path.begin(), path.end());
        std::reverse(head_normals.begin(), head_normals.end());
        const size_t seed_seg = path.size();
        path.push_back(a);
        path.push_back(b);
        const auto tail = extend(edge.from, edge.to, tail_normals);
        path.insert(path.end(), tail.begin(), tail.end());
        std::vector<Vec3d> strip_normals;
        strip_normals.reserve(head_normals.size() + tail_normals.size() + 1);
        strip_normals.insert(strip_normals.end(), head_normals.begin(), head_normals.end());
        strip_normals.push_back(seed_normal);
        strip_normals.insert(strip_normals.end(), tail_normals.begin(), tail_normals.end());
        double error = std::numeric_limits<double>::max();
        auto fit = fit_arc(path, &error);
        size_t fit_pts_count = path.size();
        const bool raw_fit_ok = bool(fit);
        if (fit && !is_meridional_arc(*fit, strip_normals))
            fit.reset();
        // If extend stepped 1 segment onto an adjacent tangent flat face or short bore wall,
        // trim at most 1 endpoint segment while keeping the hovered seed segment inside the arc.
        // Guard with !raw_fit_ok && path.size() <= 64 so high-density circumferential rings
        // (720+ segments) never run redundant 720-point Gauss-Newton fits.
        if (!raw_fit_ok && path.size() >= 5 && path.size() <= 64 && strip_normals.size() + 1 == path.size()) {
            const size_t n_pts = path.size();
            for (const auto [trim_l, trim_r] : std::array<std::pair<size_t, size_t>, 3>{{{1, 0}, {0, 1}, {1, 1}}}) {
                if (trim_l + trim_r >= n_pts - 3)
                    continue;
                const size_t first = trim_l;
                const size_t last = n_pts - 1 - trim_r;
                if (first > seed_seg || last < seed_seg + 1 || last - first < 3)
                    continue;
                std::vector<Vec3d> sub_path(path.begin() + first, path.begin() + last + 1);
                std::vector<Vec3d> sub_normals(strip_normals.begin() + first, strip_normals.begin() + last);
                double sub_err = std::numeric_limits<double>::max();
                auto sub_fit = fit_arc(sub_path, &sub_err);
                if (sub_fit && is_meridional_arc(*sub_fit, sub_normals) && sub_err < error) {
                    fit = std::move(sub_fit);
                    error = sub_err;
                    fit_pts_count = sub_path.size();
                }
            }
        }
        // Polygon offsets are defined perpendicular to each chord. In that
        // case the mid-strip profile is circular and the vertex profile isn't.
        for (const auto& [other, opposite] : profiles) {
            if (other.from == edge.from || other.from == edge.to || other.to == edge.from ||
                other.to == edge.to || opposite.size() != path.size())
                continue;
            // Ensure `opposite` actually runs parallel along the same strip (not a
            // transverse circumferential path, whose midpoint with `path` shrinks to R/2).
            bool parallel_strip = true;
            for (size_t i = 1; i < path.size(); ++i) {
                const Vec3d dp = path[i] - path[i - 1];
                const Vec3d do_ = opposite[path.size() - 1 - i] - opposite[path.size() - i];
                const double lp = dp.norm(), lo = do_.norm();
                if (lp < 1e-9 || lo < 1e-9 || (dp / lp).dot(do_ / lo) < 0.7) {
                    parallel_strip = false;
                    break;
                }
            }
            if (!parallel_strip)
                continue;
            std::vector<Vec3d> middle(path.size());
            for (size_t i = 0; i < path.size(); ++i)
                middle[i] = 0.5 * (path[i] + opposite[path.size()-1-i]);
            double mid_error;
            auto mid = fit_arc(middle, &mid_error);
            if (mid && is_meridional_arc(*mid, strip_normals) && mid_error < error * 0.5) {
                fit = mid;
                error = mid_error;
                fit_pts_count = middle.size();
                if (mid_error < best_error * 0.5)
                    closest = std::numeric_limits<double>::max();
            }
        }
        profiles.emplace_back(edge, std::move(path));
        if (fit) {
            const auto [center, radius, normal] = fit->get_circle();
            const double distance = std::abs(normal.dot(point-center));
            if ((error < best_error * 0.5) || (error <= best_error * 2.0 && distance < closest)) {
                result = fit;
                closest = distance;
                best_error = error;
                best_path_size = fit_pts_count;
            }
        }
    }
    if (result && out_prov) {
        out_prov->kind           = GeometryRecognition::ProvenanceKind::MeshFit;
        out_prov->local_residual = best_error;
        out_prov->max_residual   = best_error;
        out_prov->segment_count  = uint16_t(std::min<size_t>(best_path_size > 1 ? best_path_size - 1 : 0, std::numeric_limits<uint16_t>::max()));
        out_prov->partial_arc    = true;
    }
    return result;
}

std::optional<SurfaceFeature> MeasuringImpl::get_fillet_arc(size_t face_idx, const Vec3d& point)
{
    auto res = get_fillet_arc_with_provenance(face_idx, point);
    return res ? std::make_optional(std::move(res->feature)) : std::nullopt;
}

std::optional<FeatureWithProvenance> MeasuringImpl::get_fillet_arc_with_provenance(size_t face_idx, const Vec3d& point)
{
    if (face_idx >= m_face_to_plane.size())
        return std::nullopt;
    // When analytical STEP topology identifies a partial cylindrical fillet (< 180 deg), return its exact radius.
    if (m_step_topo) {
        const uint32_t fid = m_step_topo->face_id_for_triangle(face_idx);
        const OCCTFaceTopology* ft = (fid < m_step_topo->faces.size()) ? &m_step_topo->faces[fid] : nullptr;
        if (ft && ft->kind == OCCTSurfaceKind::Cylinder && ft->radius > 0.) {
            double sweep = 0., h_min = 0., h_max = 0.;
            uint16_t seg_count = 0;
            if (step_cylinder_span(fid, *ft, sweep, h_min, h_max, &seg_count) && sweep < PI) {
                const Vec3d orig(ft->origin[0], ft->origin[1], ft->origin[2]);
                const Vec3d ax = Vec3d(ft->axis[0], ft->axis[1], ft->axis[2]).normalized();
                const double h = (point - orig).dot(ax);
                GeometryRecognition::GeometryProvenance prov;
                prov.kind           = GeometryRecognition::ProvenanceKind::StepAnalytical;
                prov.local_residual = 0.;
                prov.max_residual   = 0.;
                prov.segment_count  = seg_count;
                prov.partial_arc    = true;
                return FeatureWithProvenance{
                    SurfaceFeature(SurfaceFeatureType::Circle, orig + h * ax, ax, std::nullopt, ft->radius),
                    prov
                };
            }
        }
    }
    const size_t id = m_face_to_plane[face_idx];
    // Fast O(1) rejection for already-cached cylindrical bore/boss planes.
    if (id < m_plane_to_cylinder.size() && m_plane_to_cylinder[id] >= 0)
        return std::nullopt;
    const auto &plane = m_planes[id];
    GeometryRecognition::GeometryProvenance prov;
    if (auto direct = surface_fillet(id, point, &prov)) {
        // On a true cylinder, surface_fillet can only curve around the cylinder's own
        // axis; verify only that single axis (<< 1 us on revolved fillets, caches the
        // entire cylinder on the 1st bore face so all remaining bore faces reject in O(1)).
        const Vec3d arc_ax = std::get<2>(direct->get_circle()).normalized();
        if (id < m_plane_to_cylinder.size() && m_plane_to_cylinder[id] == -2 &&
            try_cylinder_axis(id, arc_ax) != nullptr)
            return std::nullopt;
        return FeatureWithProvenance{*direct, prov};
    }
    // Tiny Boolean sliver triangles (1-4 facets) on a fillet band can have normals
    // slightly outside is_same_normal (0.05-1.0 deg, or slightly more at large world
    // coordinates where float32 ULP is coarser). Follow longest shared edges within
    // 1.0 deg (same band only), or up to 12 deg for coplanar microscopic needle slivers.
    if (plane.facets.size() <= 4) {
        const Vec3d seed_n = plane.normal;
        auto facet_altitude = [&](int f) -> double {
            const auto &t = m_its.indices[f];
            const Vec3d p0 = m_its.vertices[t[0]].cast<double>();
            const Vec3d p1 = m_its.vertices[t[1]].cast<double>();
            const Vec3d p2 = m_its.vertices[t[2]].cast<double>();
            const double max_e = std::max({(p1 - p0).norm(), (p2 - p1).norm(), (p0 - p2).norm()});
            return max_e > 1e-12 ? ((p1 - p0).cross(p2 - p0).norm() / max_e) : 0.;
        };
        double seed_max_alt = 0.;
        double seed_max_coord = 1.;
        for (int f : plane.facets) {
            seed_max_alt = std::max(seed_max_alt, facet_altitude(f));
            for (int k = 0; k < 3; ++k)
                seed_max_coord = std::max(seed_max_coord, m_its.vertices[m_its.indices[f][k]].cast<double>().cwiseAbs().maxCoeff());
        }
        const bool micro_sliver = (seed_max_alt < 0.005);
        const double cos_strict_band = std::cos(1.0 * PI / 180.);
        const double cos_same_band = std::cos((micro_sliver ? 12.0 : 1.0) * PI / 180.);
        const double sliver_plane_tol = std::max(5e-5, 2e-6 * seed_max_coord);
        auto seed_coplanar_with = [&](size_t np) -> bool {
            const Vec3d& nn = m_planes[np].normal;
            const Vec3d ref_pt = m_its.vertices[m_its.indices[m_planes[np].facets.front()][0]].cast<double>();
            for (int f : plane.facets)
                for (int k = 0; k < 3; ++k)
                    if (std::abs(nn.dot(m_its.vertices[m_its.indices[f][k]].cast<double>() - ref_pt)) > sliver_plane_tol)
                        return false;
            return true;
        };
        std::vector<size_t> queue{id};
        std::unordered_set<size_t> seen{id};
        for (size_t qi = 0; qi < queue.size() && seen.size() <= 8; ++qi) {
            const size_t cur = queue[qi];
            std::vector<std::pair<double, size_t>> nbs;
            for (int f : m_planes[cur].facets) {
                const auto &tri = m_its.indices[f];
                for (int i = 0; i < 3; ++i) {
                    const int other = m_face_neighbors[f][i];
                    if (other < 0)
                        continue;
                    const size_t np = m_face_to_plane[other];
                    if (np == cur || seen.count(np) || m_planes[np].facets.empty())
                        continue;
                    const double nd = m_planes[np].normal.dot(seed_n);
                    if (nd < cos_same_band)
                        continue;
                    if (micro_sliver && nd < cos_strict_band && !seed_coplanar_with(np))
                        continue;
                    const Vec3d ea = m_its.vertices[tri[i]].cast<double>();
                    const Vec3d eb = m_its.vertices[tri[(i + 1) % 3]].cast<double>();
                    nbs.emplace_back((eb - ea).squaredNorm(), np);
                }
            }
            std::sort(nbs.begin(), nbs.end(), [](const auto &a, const auto &b) { return a.first > b.first; });
            for (const auto &[len2, np] : nbs) {
                if (!seen.insert(np).second)
                    continue;
                GeometryRecognition::GeometryProvenance sliver_prov;
                if (auto arc = surface_fillet(np, point, &sliver_prov)) {
                    const auto [center, radius, arc_n] = arc->get_circle();
                    const Vec3d arc_nu = arc_n.normalized();
                    if (np < m_plane_to_cylinder.size()) {
                        if (m_plane_to_cylinder[np] >= 0)
                            continue;
                        if (m_plane_to_cylinder[np] == -2 && try_cylinder_axis(np, arc_nu) != nullptr)
                            continue;
                    }
                    const Vec3d dp = point - center;
                    const double axial_err = std::abs(arc_nu.dot(dp));
                    const double radial_err = std::abs((dp - arc_nu.dot(dp) * arc_nu).norm() - radius);
                    const double max_arc_ndot = micro_sliver ? 0.25 : 0.14;
                    if (std::abs(arc_nu.dot(seed_n)) <= max_arc_ndot &&
                        axial_err <= feature_hover_limit &&
                        radial_err <= std::max(0.015, 0.03 * radius))
                        return FeatureWithProvenance{*arc, sliver_prov};
                }
                if (m_planes[np].facets.size() <= 4 && seen.size() < 8)
                    queue.push_back(np);
            }
        }
    }
    if (get_cylinder(id) != nullptr)
        return std::nullopt;
    if (!m_planes[id].features_extracted)
        extract_features(int(id));
    const std::vector<Vec3d> *border = nullptr;
    size_t border_idx = 0;
    int hit = 0;
    double best = feature_hover_limit * feature_hover_limit;
    for (size_t bi = 0; bi < plane.borders.size(); ++bi) {
        const auto &loop = plane.borders[bi];
        for (size_t i = 0; i < loop.size(); ++i) {
            const Vec3d d = loop[(i+1)%loop.size()] - loop[i];
            if (d.squaredNorm() < 1e-14)
                continue;
            const Vec3d delta = point - loop[i];
            const double dist = (delta - std::clamp(delta.dot(d) / d.squaredNorm(), 0., 1.) * d).squaredNorm();
            if (dist < best) {
                best = dist;
                border = &loop;
                border_idx = bi;
                hit = int(i);
            }
        }
    }
    if (!border || border->size() < 4)
        return std::nullopt;
    const int n = int(border->size());
    auto at = [&](int i) -> const Vec3d& { return (*border)[(i + n) % n]; };
    auto turn = [&](int i) {
        const Vec3d a = at(i) - at(i-1), b = at(i+1) - at(i);
        return std::atan2(plane.normal.dot(a.cross(b)), a.dot(b));
    };
    const double sign = std::abs(turn(hit)) < std::abs(turn(hit+1)) ? turn(hit) : turn(hit+1);
    auto smooth = [&](int i) {
        const double angle = turn(i);
        return angle * sign > 0. && std::abs(angle) < PI / 5. + 1e-4;
    };
    int lo = hit, hi = hit + 1;
    while (hi - lo < n - 1 && smooth(lo)) --lo;
    while (hi - lo < n - 1 && smooth(hi)) ++hi;
    // A tangent straight segment can be part of the same turning run.
    for (int trim = 0; trim <= 2; ++trim)
        for (int left = 0; left <= 1 && left <= trim; ++left) {
            const int first = lo + left, last = hi - (trim - left);
            if (trim - left > 1 || first > hit || last <= hit || last - first < 3)
                continue;
            std::vector<Vec3d> samples;
            for (int i = first; i <= last; ++i)
                samples.push_back(at(i));
            double fit_err = 0.;
            if (auto circle = fit_arc(samples, &fit_err)) {
                const bool is_open = m_allow_open_boundaries &&
                    ((border_idx < plane.border_is_open.size() && plane.border_is_open[border_idx]) || plane.has_open_boundary);
                GeometryRecognition::GeometryProvenance cap_prov;
                cap_prov.kind           = is_open ? GeometryRecognition::ProvenanceKind::SectionCut : GeometryRecognition::ProvenanceKind::MeshFit;
                cap_prov.local_residual = fit_err;
                cap_prov.max_residual   = fit_err;
                cap_prov.segment_count  = uint16_t(std::min<size_t>(samples.size() > 1 ? samples.size() - 1 : 0, std::numeric_limits<uint16_t>::max()));
                cap_prov.partial_arc    = true;
                return FeatureWithProvenance{*circle, cap_prov};
            }
        }
    return std::nullopt;
}

static std::optional<std::tuple<Vec3d, double, Vec3d>> fit_closed_circle(const std::vector<Vec3d>& points)
{
    if (points.size() < 8)
        return {};
    const auto fit = GeometryRecognition::fit_circle_pca_2d(points);
    if (!fit || fit->radius < 1e-4)
        return {};
    const double tol = std::max(0.005, fit->radius * 0.008);
    const double plane_tol = std::max(0.005, fit->radius * 0.005);
    for (const Vec3d& p : points) {
        const Vec3d r = p - fit->center;
        if (std::abs(r.norm() - fit->radius) > tol || std::abs(fit->normal.dot(r)) > plane_tol)
            return {};
    }
    return std::make_tuple(fit->center, fit->radius, fit->normal);
}

std::optional<ChamferMeasurement> MeasuringImpl::conical_chamfer(size_t id) const
{
    if (m_planes[id].facets.empty() || m_planes[id].facets.size() > 256)
        return {};
    auto vertex = [&](int idx) -> Vec3d { return m_its.vertices[idx].cast<double>(); };

    auto face_normal = [&](int f) -> Vec3d {
        const auto& t = m_its.indices[f];
        const Vec3d n = (vertex(t[1]) - vertex(t[0])).cross(vertex(t[2]) - vertex(t[0]));
        const double len = n.norm();
        return len > 1e-18 ? Vec3d(n / len) : m_planes[m_face_to_plane[f]].normal;
    };
    auto face_area = [&](int f) -> double {
        const auto& t = m_its.indices[f];
        return 0.5 * (vertex(t[1]) - vertex(t[0])).cross(vertex(t[2]) - vertex(t[0])).norm();
    };

    // Scale-invariant cone region collector operating directly on triangles so
    // high-density (> 512 seg) and Boolean-split sectors with tiny turn angles
    // or > 2 neighbor planes are preserved intact.
    bool saw_coarse_edge = false;
    bool closed_two_loops = false;
    auto try_collect = [&](double max_step_deg) -> std::optional<ChamferMeasurement> {
        const double cos_max_step = std::cos(max_step_deg * PI / 180.);
        const double cos_coarse_hi = std::cos(6.0 * PI / 180.);
        const double cos_coarse_lo = std::cos(35.0 * PI / 180.);
        const size_t max_facets = std::min<size_t>(m_its.indices.size(), 250000);
        std::vector<int> ring_facets;
        std::unordered_set<int> in_ring;
        ring_facets.reserve(std::max<size_t>(64, m_planes[id].facets.size() * 8));
        for (int f : m_planes[id].facets) {
            in_ring.insert(f);
            ring_facets.push_back(f);
        }
        const Vec3d seed_n = m_planes[id].normal;
        double min_dot_seed = 1.;
        for (size_t qi = 0; qi < ring_facets.size(); ++qi) {
            const int f = ring_facets[qi];
            const Vec3d nf = m_planes[m_face_to_plane[f]].normal;
            for (int i = 0; i < 3; ++i) {
                const int other = m_face_neighbors[f][i];
                if (other < 0 || in_ring.count(other))
                    continue;
                const size_t np = m_face_to_plane[other];
                const Vec3d& nn = m_planes[np].normal;
                if (np != id) {
                    const double d = nf.dot(nn);
                    if (d < cos_max_step) {
                        if (d >= cos_coarse_lo && d < cos_coarse_hi)
                            saw_coarse_edge = true;
                        continue;
                    }
                }
                in_ring.insert(other);
                ring_facets.push_back(other);
                min_dot_seed = std::min(min_dot_seed, nn.dot(seed_n));
                if (ring_facets.size() > max_facets)
                    return {};
            }
        }
        // Reject flat faces and tiny patches quickly.
        if (ring_facets.size() < 16 || min_dot_seed > std::cos(8. * PI / 180.))
            return {};

        // Heal isolated single-triangle interior pinholes (e.g. a microscopic
        // Boolean sliver triangle with perturbed normal surrounded by the cone).
        bool healed = true;
        while (healed) {
            healed = false;
            std::vector<int> to_add;
            for (int f : ring_facets) {
                for (int i = 0; i < 3; ++i) {
                    const int other = m_face_neighbors[f][i];
                    if (other < 0 || in_ring.count(other))
                        continue;
                    int ring_nbs = 0;
                    for (int j = 0; j < 3; ++j)
                        if (m_face_neighbors[other][j] >= 0 && in_ring.count(m_face_neighbors[other][j]))
                            ++ring_nbs;
                    if (ring_nbs == 3) {
                        to_add.push_back(other);
                        in_ring.insert(other);
                    }
                }
            }
            if (!to_add.empty()) {
                ring_facets.insert(ring_facets.end(), to_add.begin(), to_add.end());
                healed = true;
            }
        }

        // Gather all boundary half-edges exiting the collected cone region.
        struct BEdge { int u, v; int facet; int nb_face; };
        std::vector<BEdge> rim_edges;
        rim_edges.reserve(ring_facets.size());
        for (int f : ring_facets) {
            const auto& tri = m_its.indices[f];
            for (int i = 0; i < 3; ++i) {
                const int other = m_face_neighbors[f][i];
                if (other >= 0 && in_ring.count(other))
                    continue;
                rim_edges.push_back({tri[i], tri[(i + 1) % 3], f, other});
            }
        }
        if (rim_edges.size() < 16)
            return {};

        // Trace exiting boundary half-edges into closed loops (must be exactly 2).
        std::unordered_map<int, std::vector<size_t>> out_map;
        out_map.reserve(rim_edges.size() * 2);
        for (size_t i = 0; i < rim_edges.size(); ++i)
            out_map[rim_edges[i].u].push_back(i);
        std::vector<uint8_t> used(rim_edges.size(), 0);
        std::vector<std::vector<Vec3d>> loops;
        std::vector<std::vector<double>> loop_bends;
        std::vector<std::vector<int>> loop_nb_faces;
        for (size_t start = 0; start < rim_edges.size(); ++start) {
            if (used[start])
                continue;
            std::vector<Vec3d> loop;
            std::vector<double> bends;
            std::vector<int> nbs;
            size_t idx = start;
            bool ok = true;
            while (!used[idx]) {
                used[idx] = 1;
                const auto& e = rim_edges[idx];
                loop.push_back(vertex(e.u));
                if (e.nb_face >= 0) {
                    const double ang = std::acos(std::clamp(
                        m_planes[m_face_to_plane[e.facet]].normal.dot(m_planes[m_face_to_plane[e.nb_face]].normal), -1., 1.));
                    bends.push_back(ang);
                    nbs.push_back(e.nb_face);
                }
                const auto it = out_map.find(e.v);
                if (it == out_map.end()) { ok = false; break; }
                size_t next_idx = size_t(-1);
                for (size_t cand : it->second)
                    if (!used[cand]) { next_idx = cand; break; }
                if (next_idx == size_t(-1)) {
                    if (e.v != rim_edges[start].u) ok = false;
                    break;
                }
                idx = next_idx;
            }
            if (!ok || loop.size() < 8)
                return {};
            loops.push_back(std::move(loop));
            loop_bends.push_back(std::move(bends));
            loop_nb_faces.push_back(std::move(nbs));
            if (loops.size() > 2)
                return {};
        }
        if (loops.size() != 2 || loop_bends[0].empty() || loop_bends[1].empty())
            return {};
        closed_two_loops = true;

        auto median_val = [](std::vector<double>& v) {
            const size_t mid = v.size() / 2;
            std::nth_element(v.begin(), v.begin() + mid, v.end());
            return v[mid];
        };
        const double bend_0 = median_val(loop_bends[0]);
        const double bend_1 = median_val(loop_bends[1]);
        // Reject smooth curved fillet strips whose rim transitions are gentle (< 12 deg)
        // or whose total corner turn is too small for a chamfer (e.g. 4-5 seg fillets).
        if (bend_0 < 12. * PI / 180. || bend_1 < 12. * PI / 180.)
            return {};
        if (bend_0 + bend_1 < 55. * PI / 180.)
            return {};

        const auto fit_a = fit_closed_circle(loops[0]);
        const auto fit_b = fit_closed_circle(loops[1]);
        if (!fit_a || !fit_b)
            return {};
        const auto [c_a, r_a, n_a] = *fit_a;
        const auto [c_b, r_b, n_b] = *fit_b;
        if (std::abs(n_a.dot(n_b)) < std::cos(2. * PI / 180.))
            return {};
        const Vec3d axis = n_a.normalized();
        const Vec3d dc = c_b - c_a;
        const double coaxial_tol = std::max(0.01, 0.01 * std::max(r_a, r_b));
        if (dc.cross(axis).norm() > coaxial_tol)
            return {};
        const double dr = std::abs(r_a - r_b);
        const double dz = std::abs(dc.dot(axis));
        if (dr < 0.01 || dz < 0.01)
            return {};
        const double angle_to_face = std::atan2(dz, dr);
        if (angle_to_face < 10. * PI / 180. || angle_to_face > 80. * PI / 180.)
            return {};

        // Reject the middle band of a 3-segment fillet (e.g. 15°/45°/75° -> 30°+30°),
        // where both adjacent bands are intermediate-tilt torus rings rather than a
        // flat face (|n.axis|~1) or cylindrical wall (|n.axis|~0).
        auto median_abs_ndot = [&](const std::vector<int>& nbs) {
            std::vector<double> vals;
            vals.reserve(nbs.size());
            for (int nf : nbs)
                vals.push_back(std::abs(m_planes[m_face_to_plane[nf]].normal.dot(axis)));
            return vals.empty() ? 0. : median_val(vals);
        };
        if (bend_0 < 35. * PI / 180. && bend_1 < 35. * PI / 180. &&
            std::abs(bend_0 - bend_1) < 8. * PI / 180.) {
            const double t0 = median_abs_ndot(loop_nb_faces[0]);
            const double t1 = median_abs_ndot(loop_nb_faces[1]);
            if (t0 > 0.12 && t0 < 0.985 && t1 > 0.12 && t1 < 0.985)
                return {};
        }

        // Verify area-weighted conicality: nearly all surface area must match the
        // cone slope implied by the two fitted rim circles.
        const double expected_abs_ndot = dr / std::hypot(dr, dz);
        double total_area = 0., matching_area = 0.;
        for (int f : ring_facets) {
            const double a = face_area(f);
            total_area += a;
            const double nd = std::abs(face_normal(f).dot(axis));
            if (std::abs(nd - expected_abs_ndot) <= 0.08)
                matching_area += a;
        }
        if (total_area <= 0. || matching_area < 0.95 * total_area)
            return {};

        ChamferMeasurement out;
        out.conical = true;
        out.center = (r_a >= r_b) ? c_a : c_b;
        out.axis = axis;
        out.outer_radius = std::max(r_a, r_b);
        out.inner_radius = std::min(r_a, r_b);
        out.setback_a = dr;
        out.setback_b = dz;
        out.width = std::hypot(dr, dz);
        out.angle_a = angle_to_face;
        out.angle_b = 0.5 * PI - angle_to_face;
        out.included_angle = 2.0 * out.angle_b;
        out.corner_angle = 0.5 * PI;
        out.plane_idx = int(id);
        out.facets = std::move(ring_facets);
        return out;
    };

    // Pass 1: tight step (6 deg) separates fine/medium cones from even 10-seg R5 fillets (9 deg/step).
    if (auto res = try_collect(6.0))
        return res;
    // Pass 2: coarse step (35 deg) handles low-segment (12-48 seg) conical chamfers,
    // but skip it if Pass 1 already isolated a closed 2-loop band (e.g. a fillet ring or cylinder wall).
    if (!closed_two_loops && saw_coarse_edge)
        return try_collect(35.0);
    return {};
}

std::optional<ChamferMeasurement> MeasuringImpl::get_chamfer(size_t face_idx) const
{
    if (face_idx >= m_face_to_plane.size())
        return {};
    const size_t id = m_face_to_plane[face_idx];
    const auto& plane = m_planes[id];
    const Vec3d& nc = plane.normal;

    // Try conical chamfer first when hovering a narrow frustum sector.
    if (plane.facets.size() <= 256) {
        if (auto conical = conical_chamfer(id))
            return conical;
    }

    // Straight planar chamfer: group boundary segments by neighbor plane.
    struct Seg { int u, v; };
    std::unordered_map<size_t, std::vector<Seg>> by_neighbor;
    std::vector<int> plane_verts;
    for (int f : plane.facets) {
        const auto& tri = m_its.indices[f];
        for (int i = 0; i < 3; ++i) {
            plane_verts.push_back(tri[i]);
            const int other = m_face_neighbors[f][i];
            if (other < 0)
                continue;
            const size_t np = m_face_to_plane[other];
            if (np != id)
                by_neighbor[np].push_back({tri[i], tri[(i + 1) % 3]});
        }
    }
    if (by_neighbor.size() < 2)
        return {};

    auto vertex = [&](int idx) -> Vec3d { return m_its.vertices[idx].cast<double>(); };

    struct NeighborEdge {
        size_t plane_id;
        Vec3d normal;
        Vec3d start, end, dir;
        double length;
        double bend_angle;
    };

    auto plane_span_perp = [&](size_t pid, const Vec3d& axis_dir) -> double {
        const Vec3d& n = m_planes[pid].normal;
        const Vec3d perp = axis_dir.cross(n).normalized();
        double lo = std::numeric_limits<double>::infinity();
        double hi = -std::numeric_limits<double>::infinity();
        for (int f : m_planes[pid].facets) {
            const auto& t = m_its.indices[f];
            for (int k = 0; k < 3; ++k) {
                const double s = perp.dot(vertex(t[k]));
                lo = std::min(lo, s);
                hi = std::max(hi, s);
            }
        }
        return hi - lo;
    };

    std::vector<NeighborEdge> candidates;
    for (const auto& [np, segs] : by_neighbor) {
        const Vec3d& nn = m_planes[np].normal;
        const double bend = std::acos(std::clamp(nc.dot(nn), -1., 1.));
        if (bend < 12. * PI / 180. || bend > 78. * PI / 180.)
            continue;
        // Find the line direction along the shared boundary segments.
        Vec3d dir = Vec3d::Zero();
        Vec3d p0 = vertex(segs.front().u);
        double max_len2 = 0.;
        for (const Seg& s : segs) {
            const Vec3d d = vertex(s.v) - vertex(s.u);
            if (d.squaredNorm() > max_len2) {
                max_len2 = d.squaredNorm();
                dir = d;
            }
        }
        if (max_len2 < 1e-8)
            continue;
        dir.normalize();
        // Verify all boundary vertices are collinear along dir.
        double t_min = std::numeric_limits<double>::infinity();
        double t_max = -std::numeric_limits<double>::infinity();
        bool collinear = true;
        for (const Seg& s : segs) {
            for (int vi : {s.u, s.v}) {
                const Vec3d rel = vertex(vi) - p0;
                const double t = rel.dot(dir);
                const double off = (rel - t * dir).norm();
                if (off > 0.01) {
                    collinear = false;
                    break;
                }
                t_min = std::min(t_min, t);
                t_max = std::max(t_max, t);
            }
            if (!collinear)
                break;
        }
        if (!collinear || t_max - t_min < 0.05)
            continue;
        candidates.push_back({np, nn, p0 + t_min * dir, p0 + t_max * dir, dir, t_max - t_min, bend});
    }
    if (candidates.size() < 2)
        return {};

    // Sort longest shared boundaries first.
    std::sort(candidates.begin(), candidates.end(),
        [](const NeighborEdge& a, const NeighborEdge& b) { return a.length > b.length; });

    for (size_t i = 0; i < candidates.size(); ++i) {
        const auto& ea = candidates[i];
        for (size_t j = i + 1; j < candidates.size(); ++j) {
            const auto& eb = candidates[j];
            if (std::abs(ea.dir.dot(eb.dir)) < std::cos(3. * PI / 180.))
                continue;
            const double corner = std::acos(std::clamp(ea.normal.dot(eb.normal), -1., 1.));
            if (corner < 30. * PI / 180. || corner > 165. * PI / 180.)
                continue;
            if (std::abs((ea.bend_angle + eb.bend_angle) - corner) > 3. * PI / 180.)
                continue;
            // Ensure nc lies strictly between ea.normal and eb.normal (convex blend).
            const Vec3d cross_ab = ea.normal.cross(eb.normal);
            if (cross_ab.squaredNorm() < 1e-6)
                continue;
            const Vec3d axis = cross_ab.normalized();
            const double w_dir_sign = (ea.dir.dot(axis) >= 0.) ? 1. : -1.;
            const Vec3d edge_axis = w_dir_sign * axis;

            // Reject wide main faces bounded on both sides by narrow chamfers.
            const double width_c = plane_span_perp(id, edge_axis);
            const double span_a = plane_span_perp(ea.plane_id, edge_axis);
            const double span_b = plane_span_perp(eb.plane_id, edge_axis);
            if (width_c < 0.01)
                continue;
            if (width_c >= 0.95 * std::max(span_a, span_b))
                continue;

            // Ensure all vertices of this chamfer plane lie within the strip [edge_a, edge_b].
            const Vec3d w_dir = edge_axis.cross(nc).normalized();
            const double wa = w_dir.dot(ea.start);
            const double wb = w_dir.dot(eb.start);
            const double w_lo = std::min(wa, wb) - 0.01;
            const double w_hi = std::max(wa, wb) + 0.01;
            bool inside_strip = true;
            for (int vi : plane_verts) {
                const double wv = w_dir.dot(vertex(vi));
                if (wv < w_lo || wv > w_hi) {
                    inside_strip = false;
                    break;
                }
            }
            if (!inside_strip)
                continue;

            // Compute exact virtual sharp edge by intersecting planes A and B perpendicular to edge_axis.
            const Vec3d u = edge_axis.cross(ea.normal).normalized();
            const Vec3d v = edge_axis.cross(u).normalized();
            const Vec3d pa = 0.5 * (ea.start + ea.end);
            const Vec3d pb = 0.5 * (eb.start + eb.end);
            const Vec3d origin = 0.5 * (pa + pb);
            Eigen::Matrix2d mat;
            mat(0, 0) = ea.normal.dot(u); mat(0, 1) = ea.normal.dot(v);
            mat(1, 0) = eb.normal.dot(u); mat(1, 1) = eb.normal.dot(v);
            if (std::abs(mat.determinant()) < 1e-6)
                continue;
            const Vec2d rhs(ea.normal.dot(pa - origin), eb.normal.dot(pb - origin));
            const Vec2d x2 = mat.inverse() * rhs;
            const Vec3d virtual_mid = origin + x2.x() * u + x2.y() * v;
            const Vec3d pa_proj = pa - edge_axis * edge_axis.dot(pa - origin);
            const Vec3d pb_proj = pb - edge_axis * edge_axis.dot(pb - origin);
            const double setback_a = (pa_proj - virtual_mid).norm();
            const double setback_b = (pb_proj - virtual_mid).norm();
            if (setback_a < 0.005 || setback_b < 0.005)
                continue;

            const double t0 = std::max(edge_axis.dot(ea.start - origin), edge_axis.dot(eb.start - origin));
            const double t1 = std::min(edge_axis.dot(ea.end - origin), edge_axis.dot(eb.end - origin));
            const double length = std::max(ea.length, eb.length);

            ChamferMeasurement out;
            out.conical = false;
            out.center = origin;
            out.axis = edge_axis;
            out.edge_a_start = ea.start;
            out.edge_a_end = ea.end;
            out.edge_b_start = eb.start;
            out.edge_b_end = eb.end;
            out.virtual_start = virtual_mid + edge_axis * std::min(t0, t1);
            out.virtual_end = virtual_mid + edge_axis * std::max(t0, t1);
            out.width = std::abs(wb - wa);
            out.setback_a = setback_a;
            out.setback_b = setback_b;
            out.angle_a = ea.bend_angle;
            out.angle_b = eb.bend_angle;
            out.corner_angle = corner;
            out.length = length;
            out.plane_idx = int(id);
            out.facets = plane.facets;
            return out;
        }
    }
    return {};
}

std::optional<SurfaceFeature> MeasuringImpl::get_plane(size_t face_idx) const
{
    if (face_idx >= m_face_to_plane.size())
        return std::nullopt;
    const size_t plane_idx = m_face_to_plane[face_idx];
    if (plane_idx >= m_planes.size())
        return std::nullopt;
    const Vec3d anchor = m_its.vertices[m_its.indices[face_idx][0]].cast<double>();
    return SurfaceFeature(SurfaceFeatureType::Plane, m_planes[plane_idx].normal, anchor,
        std::nullopt, double(plane_idx));
}

GeometryRecognition::GeometryProvenance MeasuringImpl::get_chamfer_provenance(const ChamferMeasurement& ch) const
{
    GeometryRecognition::GeometryProvenance prov;
    if (ch.facets.empty())
        return prov;

    auto vertex = [&](int idx) -> Vec3d { return m_its.vertices[size_t(idx)].cast<double>(); };

    if (m_step_topo) {
        bool all_match = true;
        for (int fi : ch.facets) {
            if (fi < 0 || size_t(fi) >= m_its.indices.size()) {
                all_match = false;
                break;
            }
            const OCCTFaceTopology* ft = m_step_topo->face_for_triangle(size_t(fi));
            if (!ft || (ch.conical ? (ft->kind != OCCTSurfaceKind::Cone || ft->semi_angle <= 0.)
                                   : (ft->kind != OCCTSurfaceKind::Plane))) {
                all_match = false;
                break;
            }
        }
        if (all_match) {
            prov.kind           = GeometryRecognition::ProvenanceKind::StepAnalytical;
            prov.local_residual = 0.;
            prov.max_residual   = 0.;
            prov.partial_arc    = false;
            if (ch.conical && ch.axis.squaredNorm() > 1e-12) {
                const Vec3d ax = ch.axis.normalized();
                const auto basis = orthonormal_basis(ax);
                std::vector<double> angles;
                angles.reserve(ch.facets.size() * 3u);
                for (int fi : ch.facets) {
                    const auto& t = m_its.indices[size_t(fi)];
                    for (int k = 0; k < 3; ++k) {
                        const Vec3d d = vertex(t[k]) - ch.center;
                        const Vec3d r = d - d.dot(ax) * ax;
                        if (r.squaredNorm() > 1e-12)
                            angles.push_back(std::atan2(r.dot(basis[1]), r.dot(basis[0])));
                    }
                }
                if (angles.size() >= 2) {
                    std::sort(angles.begin(), angles.end());
                    size_t distinct = ((angles.front() + 2. * PI) - angles.back() > 5e-4) ? 1u : 0u;
                    for (size_t i = 1; i < angles.size(); ++i)
                        if (angles[i] - angles[i - 1] > 5e-4)
                            ++distinct;
                    prov.segment_count = uint16_t(std::min<size_t>(distinct, std::numeric_limits<uint16_t>::max()));
                }
            }
            return prov;
        }
    }

    prov.kind        = GeometryRecognition::ProvenanceKind::MeshFit;
    prov.partial_arc = false;

    if (ch.conical && ch.axis.squaredNorm() > 1e-12) {
        const Vec3d ax = ch.axis.normalized();
        const auto basis = orthonormal_basis(ax);
        std::vector<int> verts;
        verts.reserve(ch.facets.size() * 3u);
        for (int fi : ch.facets) {
            if (fi < 0 || size_t(fi) >= m_its.indices.size())
                continue;
            const auto& t = m_its.indices[size_t(fi)];
            verts.push_back(t[0]);
            verts.push_back(t[1]);
            verts.push_back(t[2]);
        }
        std::sort(verts.begin(), verts.end());
        verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
        double h_min = std::numeric_limits<double>::infinity();
        double h_max = -std::numeric_limits<double>::infinity();
        for (int vi : verts) {
            const double h = (vertex(vi) - ch.center).dot(ax);
            h_min = std::min(h_min, h);
            h_max = std::max(h_max, h);
        }
        const double h_inner = (std::abs(h_max) >= std::abs(h_min)) ? h_max : h_min;
        std::vector<double> angles;
        angles.reserve(verts.size());
        double max_err = 0.;
        for (int vi : verts) {
            const Vec3d d = vertex(vi) - ch.center;
            const double h = d.dot(ax);
            const Vec3d rv = d - h * ax;
            const double r = rv.norm();
            if (r > 1e-9)
                angles.push_back(std::atan2(rv.dot(basis[1]), rv.dot(basis[0])));
            const double t = std::abs(h_inner) > 1e-9 ? std::clamp(h / h_inner, 0., 1.) : 0.;
            const double r_exp = (1. - t) * ch.outer_radius + t * ch.inner_radius;
            max_err = std::max(max_err, std::abs(r - r_exp));
        }
        if (angles.size() >= 2) {
            std::sort(angles.begin(), angles.end());
            size_t distinct = ((angles.front() + 2. * PI) - angles.back() > 5e-4) ? 1u : 0u;
            for (size_t i = 1; i < angles.size(); ++i)
                if (angles[i] - angles[i - 1] > 5e-4)
                    ++distinct;
            prov.segment_count = uint16_t(std::min<size_t>(distinct, std::numeric_limits<uint16_t>::max()));
        }
        double local_err = max_err;
        if (ch.plane_idx >= 0 && size_t(ch.plane_idx) < m_planes.size()) {
            local_err = 0.;
            for (int fi : m_planes[size_t(ch.plane_idx)].facets) {
                const auto& tri = m_its.indices[size_t(fi)];
                for (int k = 0; k < 3; ++k) {
                    const Vec3d d = vertex(tri[k]) - ch.center;
                    const double h = d.dot(ax);
                    const double r = (d - h * ax).norm();
                    const double t = std::abs(h_inner) > 1e-9 ? std::clamp(h / h_inner, 0., 1.) : 0.;
                    const double r_exp = (1. - t) * ch.outer_radius + t * ch.inner_radius;
                    local_err = std::max(local_err, std::abs(r - r_exp));
                }
            }
        }
        prov.local_residual = local_err;
        prov.max_residual   = max_err;
        return prov;
    }

    // Straight planar chamfer.
    Vec3d plane_n = Vec3d::Zero();
    if (ch.plane_idx >= 0 && size_t(ch.plane_idx) < m_planes.size())
        plane_n = m_planes[size_t(ch.plane_idx)].normal;
    else if (!ch.facets.empty()) {
        const auto& t = m_its.indices[size_t(ch.facets.front())];
        plane_n = (vertex(t[1]) - vertex(t[0])).cross(vertex(t[2]) - vertex(t[0])).normalized();
    }
    double max_err = 0.;
    if (plane_n.squaredNorm() > 1e-12) {
        for (int fi : ch.facets) {
            if (fi < 0 || size_t(fi) >= m_its.indices.size())
                continue;
            const auto& t = m_its.indices[size_t(fi)];
            for (int k = 0; k < 3; ++k)
                max_err = std::max(max_err, std::abs(plane_n.dot(vertex(t[k]) - ch.center)));
        }
    }
    prov.local_residual = max_err;
    prov.max_residual   = max_err;
    return prov;
}

GeometryRecognition::PickDiagnostic MeasuringImpl::diagnose_pick_miss(size_t face_idx, const Vec3d& point, bool want_circle)
{
    using Reason = GeometryRecognition::PickMissReason;
    GeometryRecognition::PickDiagnostic diag;
    if (face_idx >= m_face_to_plane.size()) {
        diag.reason = Reason::UnsupportedGeometry;
        return diag;
    }

    const size_t plane_id = m_face_to_plane[face_idx];
    const PlaneData& plane = m_planes[plane_id];

    auto is_step_cyl_tri = [&](size_t ti) -> bool {
        if (!m_step_topo)
            return false;
        const OCCTFaceTopology* ft = m_step_topo->face_for_triangle(ti);
        return ft && ft->kind == OCCTSurfaceKind::Cylinder && ft->radius > 0.;
    };

    if (want_circle) {
        // 1. Check if face_idx is on a coarse (< 24 seg) cylindrical bore/boss wall without STEP cylinder.
        if (!is_step_cyl_tri(face_idx) && !plane.facets.empty() && plane.facets.size() <= 256 &&
            (plane_id >= m_plane_to_cylinder.size() || m_plane_to_cylinder[plane_id] < 0)) {
            const Vec3d seed_n = plane.normal;
            const double cos_coarse = std::cos(65.0 * PI / 180.);
            Vec3d cand_ax = Vec3d::Zero();
            double best_len2 = 0.;
            for (int f : plane.facets) {
                const auto& t = m_its.indices[size_t(f)];
                for (int k = 0; k < 3; ++k) {
                    const int other = m_face_neighbors[size_t(f)][k];
                    if (other < 0)
                        continue;
                    const size_t np = m_face_to_plane[size_t(other)];
                    if (np == plane_id || m_planes[np].facets.empty())
                        continue;
                    const Vec3d& nn = m_planes[np].normal;
                    if (seed_n.dot(nn) < cos_coarse)
                        continue;
                    const Vec3d e = m_its.vertices[size_t(t[(k + 1) % 3])].cast<double>() - m_its.vertices[size_t(t[k])].cast<double>();
                    const double len2 = e.squaredNorm();
                    if (len2 > best_len2) {
                        const Vec3d eu = e / std::sqrt(len2);
                        if (std::abs(eu.dot(seed_n)) <= 0.05 && std::abs(eu.dot(nn)) <= 0.05) {
                            best_len2 = len2;
                            cand_ax = eu;
                        }
                    }
                }
            }
            if (best_len2 > 1e-10) {
                const uint32_t fgen = next_facet_gen();
                const uint32_t pgen = next_plane_gen();
                auto& cyl_facets = m_cyl_facets_buf;
                auto& cyl_planes = m_cyl_planes_buf;
                cyl_facets.clear();
                cyl_planes.clear();
                m_plane_stamp[plane_id] = pgen;
                cyl_planes.push_back(plane_id);
                for (int f : plane.facets) {
                    m_facet_stamp[size_t(f)] = fgen;
                    cyl_facets.push_back(f);
                }
                for (size_t qi = 0; qi < cyl_facets.size() && cyl_facets.size() <= 4096; ++qi) {
                    const int f = cyl_facets[qi];
                    const size_t pf = m_face_to_plane[size_t(f)];
                    const Vec3d& nf = m_planes[pf].normal;
                    for (int k = 0; k < 3; ++k) {
                        const int other = m_face_neighbors[size_t(f)][k];
                        if (other < 0 || m_facet_stamp[size_t(other)] == fgen)
                            continue;
                        const size_t np = m_face_to_plane[size_t(other)];
                        if (np != pf) {
                            const Vec3d& nn = m_planes[np].normal;
                            if (std::abs(nn.dot(cand_ax)) > 0.04 || nf.dot(nn) < cos_coarse)
                                continue;
                            if (m_plane_stamp[np] != pgen) {
                                m_plane_stamp[np] = pgen;
                                cyl_planes.push_back(np);
                            }
                        }
                        m_facet_stamp[size_t(other)] = fgen;
                        cyl_facets.push_back(other);
                    }
                }
                if (cyl_planes.size() >= 3 && cyl_planes.size() < 24) {
                    std::vector<int> verts;
                    verts.reserve(cyl_facets.size() * 3);
                    for (int f : cyl_facets) {
                        const auto& t = m_its.indices[size_t(f)];
                        verts.push_back(t[0]);
                        verts.push_back(t[1]);
                        verts.push_back(t[2]);
                    }
                    std::sort(verts.begin(), verts.end());
                    verts.erase(std::unique(verts.begin(), verts.end()), verts.end());
                    std::vector<Vec3d> ring_pts;
                    for (int vi : verts) {
                        const Vec3d p = m_its.vertices[size_t(vi)].cast<double>();
                        const Vec3d proj = p - p.dot(cand_ax) * cand_ax;
                        if (std::none_of(ring_pts.begin(), ring_pts.end(), [&](const Vec3d& q) { return (q - proj).squaredNorm() < 1e-8; }))
                            ring_pts.push_back(proj);
                    }
                    if (ring_pts.size() >= 3 && ring_pts.size() < 24) {
                        if (auto fit = GeometryRecognition::fit_circle_pca_2d(ring_pts, &cand_ax)) {
                            if (fit->radius >= 0.02 && fit->max_residual <= std::max(0.05, 0.05 * fit->radius)) {
                                std::vector<double> angs;
                                angs.reserve(ring_pts.size());
                                const auto basis = orthonormal_basis(cand_ax);
                                for (const Vec3d& p : ring_pts) {
                                    const Vec3d d = p - fit->center;
                                    angs.push_back(std::atan2(d.dot(basis[1]), d.dot(basis[0])));
                                }
                                std::sort(angs.begin(), angs.end());
                                double max_gap = (angs.front() + 2. * PI) - angs.back();
                                for (size_t i = 1; i < angs.size(); ++i)
                                    max_gap = std::max(max_gap, angs[i] - angs[i - 1]);
                                if (2. * PI - max_gap >= 1.5 * PI) {
                                    diag.reason = Reason::InsufficientTessellation;
                                    diag.candidate_count = 1;
                                    diag.min_segment_count = uint16_t(ring_pts.size());
                                    return diag;
                                }
                            }
                        }
                    }
                }
            }
        }

        // 2. Inspect planar boundary loops around `point` on `plane_id`.
        if (!plane.features_extracted)
            extract_features(int(plane_id));

        const double loop_search_limit = std::max(feature_hover_limit * 4.0, 2.0);
        uint16_t min_coarse_corners = std::numeric_limits<uint16_t>::max();
        size_t coarse_loop_count = 0;

        for (const std::vector<Vec3d>& border : plane.borders) {
            if (border.size() < 3)
                continue;
            double min_seg_dist2 = std::numeric_limits<double>::max();
            const Vec3d& b_orig = border.front();
            Vec3d area_vec = Vec3d::Zero();
            for (size_t i = 0; i < border.size(); ++i) {
                const Vec3d& a = border[i];
                const Vec3d& b = border[(i + 1) % border.size()];
                area_vec += (a - b_orig).cross(b - b_orig);
                const Vec3d ab = b - a;
                const double len2 = ab.squaredNorm();
                const double t = len2 > 1e-14 ? std::clamp((point - a).dot(ab) / len2, 0., 1.) : 0.;
                min_seg_dist2 = std::min(min_seg_dist2, (point - (a + t * ab)).squaredNorm());
            }
            if (min_seg_dist2 > loop_search_limit * loop_search_limit)
                continue;

            const std::vector<Vec3d> corners = GeometryRecognition::extract_loop_corners(border, 5e-4);
            if (corners.size() < 3 || corners.size() >= 24)
                continue;

            bool has_step_cyl = false;
            if (m_step_topo) {
                const double p_dist_tol = 1e-3;
                for (int fi : plane.facets) {
                    const auto& tri = m_its.indices[size_t(fi)];
                    for (int k = 0; k < 3; ++k) {
                        const int nb = m_face_neighbors[size_t(fi)][k];
                        if (nb < 0 || m_face_to_plane[size_t(nb)] == plane_id)
                            continue;
                        const Vec3d p0 = m_its.vertices[size_t(tri[k])].cast<double>();
                        const Vec3d p1 = m_its.vertices[size_t(tri[(k + 1) % 3])].cast<double>();
                        for (size_t bi = 0; bi < border.size(); ++bi) {
                            const Vec3d& ba = border[bi];
                            const Vec3d& bb = border[(bi + 1) % border.size()];
                            if (((p0 - ba).squaredNorm() <= p_dist_tol * p_dist_tol && (p1 - bb).squaredNorm() <= p_dist_tol * p_dist_tol) ||
                                ((p0 - bb).squaredNorm() <= p_dist_tol * p_dist_tol && (p1 - ba).squaredNorm() <= p_dist_tol * p_dist_tol)) {
                                if (is_step_cyl_tri(size_t(nb))) {
                                    has_step_cyl = true;
                                    break;
                                }
                            }
                        }
                        if (has_step_cyl)
                            break;
                    }
                    if (has_step_cyl)
                        break;
                }
            }
            if (has_step_cyl)
                continue;

            const bool is_inner = area_vec.dot(plane.normal) < 0.;
            bool regular_small_poly = false;
            if (is_inner && (corners.size() == 3 || corners.size() == 4)) {
                auto approx_len = [](double a, double b) {
                    const double m = std::max(a, b);
                    return m > 1e-9 && std::abs(a - b) <= std::max(1e-4, 0.05 * m);
                };
                const double len0 = (corners.front() - corners.back()).norm();
                regular_small_poly = true;
                for (size_t i = 1; i < corners.size(); ++i) {
                    if (!approx_len((corners[i] - corners[i - 1]).norm(), len0)) {
                        regular_small_poly = false;
                        break;
                    }
                }
            }
            if ((is_inner && (corners.size() >= 5 || regular_small_poly)) || (!is_inner && corners.size() >= 5)) {
                if (auto fit = GeometryRecognition::fit_circle_pca_2d(corners, &plane.normal)) {
                    if (fit->radius >= 0.02 && fit->max_residual <= std::max(0.05, 0.05 * fit->radius)) {
                        ++coarse_loop_count;
                        min_coarse_corners = std::min<uint16_t>(min_coarse_corners, uint16_t(corners.size()));
                    }
                }
            }
        }
        if (coarse_loop_count > 0) {
            diag.reason = Reason::InsufficientTessellation;
            diag.candidate_count = coarse_loop_count;
            diag.min_segment_count = min_coarse_corners;
            return diag;
        }

        // 3. Check for ambiguous competing features near `point`.
        const SurfaceFeature point_sf(point);
        std::vector<std::pair<double, SurfaceFeatureType>> close_feats;
        for (size_t i = 0; i + 1 < plane.surface_features.size(); ++i) {
            const MeasurementResult res = get_measurement(plane.surface_features[i], point_sf);
            if (res.distance_strict && res.distance_strict->dist < feature_hover_limit)
                close_feats.emplace_back(res.distance_strict->dist, plane.surface_features[i].get_type());
        }
        std::sort(close_feats.begin(), close_feats.end(), [](const auto& a, const auto& b) { return a.first < b.first; });
        size_t circle_cands = 0;
        for (const auto& [d, t] : close_feats)
            if (t == SurfaceFeatureType::Circle)
                ++circle_cands;
        if (circle_cands >= 2 || (close_feats.size() >= 2 && (close_feats[1].first - close_feats[0].first) < 0.15)) {
            diag.reason = Reason::AmbiguousCandidates;
            diag.candidate_count = close_feats.size();
            return diag;
        }

        diag.reason = Reason::UnsupportedGeometry;
        return diag;
    }

    // want_circle == false (e.g., Chamfer pick miss)
    if (!plane.features_extracted)
        extract_features(int(plane_id));
    const SurfaceFeature point_sf(point);
    size_t close_edges = 0;
    for (size_t i = 0; i + 1 < plane.surface_features.size(); ++i) {
        if (plane.surface_features[i].get_type() == SurfaceFeatureType::Edge) {
            const MeasurementResult res = get_measurement(plane.surface_features[i], point_sf);
            if (res.distance_strict && res.distance_strict->dist < feature_hover_limit)
                ++close_edges;
        }
    }
    if (close_edges >= 2) {
        diag.reason = Reason::AmbiguousCandidates;
        diag.candidate_count = close_edges;
        return diag;
    }
    diag.reason = Reason::UnsupportedGeometry;
    return diag;
}

std::optional<SurfaceFeature> Measuring::get_plane(size_t face_idx) const
{
    return priv->get_plane(face_idx);
}


int Measuring::get_num_of_planes() const
{
    return priv->get_num_of_planes();
}


const std::vector<int>& Measuring::get_plane_triangle_indices(int idx) const
{
    return priv->get_plane_triangle_indices(idx);
}

const std::vector<SurfaceFeature>& Measuring::get_plane_features(unsigned int plane_id) const
{
    return priv->get_plane_features(plane_id);
}

const indexed_triangle_set& Measuring::get_its() const
{
    return priv->get_its();
}

const AngleAndEdges AngleAndEdges::Dummy = { 0.0, Vec3d::Zero(), { Vec3d::Zero(), Vec3d::Zero() }, { Vec3d::Zero(), Vec3d::Zero() }, 0.0, true };

static AngleAndEdges angle_edge_edge(const std::pair<Vec3d, Vec3d>& e1, const std::pair<Vec3d, Vec3d>& e2)
{
    if (are_parallel(e1, e2))
        return AngleAndEdges::Dummy;

    Vec3d e1_unit = edge_direction(e1.first, e1.second);
    Vec3d e2_unit = edge_direction(e2.first, e2.second);

    // project edges on the plane defined by them
    Vec3d normal = e1_unit.cross(e2_unit).normalized();
    const Eigen::Hyperplane<double, 3> plane(normal, e1.first);
    Vec3d e11_proj = plane.projection(e1.first);
    Vec3d e12_proj = plane.projection(e1.second);
    Vec3d e21_proj = plane.projection(e2.first);
    Vec3d e22_proj = plane.projection(e2.second);

    const bool coplanar = (e2.first - e21_proj).norm() < EPSILON && (e2.second - e22_proj).norm() < EPSILON;

    // rotate the plane to become the XY plane
    auto qp = Eigen::Quaternion<double>::FromTwoVectors(normal, Vec3d::UnitZ());
    auto qp_inverse = qp.inverse();
    const Vec3d e11_rot = qp * e11_proj;
    const Vec3d e12_rot = qp * e12_proj;
    const Vec3d e21_rot = qp * e21_proj;
    const Vec3d e22_rot = qp * e22_proj;

    // discard Z
    const Vec2d e11_rot_2d = Vec2d(e11_rot.x(), e11_rot.y());
    const Vec2d e12_rot_2d = Vec2d(e12_rot.x(), e12_rot.y());
    const Vec2d e21_rot_2d = Vec2d(e21_rot.x(), e21_rot.y());
    const Vec2d e22_rot_2d = Vec2d(e22_rot.x(), e22_rot.y());

    // find intersection (arc center) of edges in XY plane
    const Eigen::Hyperplane<double, 2> e1_rot_2d_line = Eigen::Hyperplane<double, 2>::Through(e11_rot_2d, e12_rot_2d);
    const Eigen::Hyperplane<double, 2> e2_rot_2d_line = Eigen::Hyperplane<double, 2>::Through(e21_rot_2d, e22_rot_2d);
    const Vec2d center_rot_2d = e1_rot_2d_line.intersection(e2_rot_2d_line);

    // arc center in original coordinate
    const Vec3d center = qp_inverse * Vec3d(center_rot_2d.x(), center_rot_2d.y(), e11_rot.z());

    // ensure the edges are pointing away from the center
    std::pair<Vec3d, Vec3d> out_e1 = e1;
    std::pair<Vec3d, Vec3d> out_e2 = e2;
    if ((center_rot_2d - e11_rot_2d).squaredNorm() > (center_rot_2d - e12_rot_2d).squaredNorm()) {
        std::swap(e11_proj, e12_proj);
        std::swap(out_e1.first, out_e1.second);
        e1_unit = -e1_unit;
    }
    if ((center_rot_2d - e21_rot_2d).squaredNorm() > (center_rot_2d - e22_rot_2d).squaredNorm()) {
        std::swap(e21_proj, e22_proj);
        std::swap(out_e2.first, out_e2.second);
        e2_unit = -e2_unit;
    }

    // arc angle
    const double angle = std::acos(std::clamp(e1_unit.dot(e2_unit), -1.0, 1.0));
    // arc radius
    const Vec3d e1_proj_mid = 0.5 * (e11_proj + e12_proj);
    const Vec3d e2_proj_mid = 0.5 * (e21_proj + e22_proj);
    const double radius = std::min((center - e1_proj_mid).norm(), (center - e2_proj_mid).norm());

    return { angle, center, out_e1, out_e2, radius, coplanar };
}

static AngleAndEdges angle_edge_plane(const std::pair<Vec3d, Vec3d>& e, const std::tuple<int, Vec3d, Vec3d>& p)
{
    const auto& [idx, normal, origin] = p;
    Vec3d e1e2_unit = edge_direction(e);
    if (are_perpendicular(e1e2_unit, normal))
        return AngleAndEdges::Dummy;

    // ensure the edge is pointing away from the intersection
    // 1st calculate instersection between edge and plane
    const Eigen::Hyperplane<double, 3> plane(normal, origin);
    const Eigen::ParametrizedLine<double, 3> line = Eigen::ParametrizedLine<double, 3>::Through(e.first, e.second);
    const Vec3d inters = line.intersectionPoint(plane);

    // then verify edge direction and revert it, if needed
    Vec3d e1 = e.first;
    Vec3d e2 = e.second;
    if ((e1 - inters).squaredNorm() > (e2 - inters).squaredNorm()) {
        std::swap(e1, e2);
        e1e2_unit = -e1e2_unit;
    }

    if (are_parallel(e1e2_unit, normal)) {
        const std::array<Vec3d, 3> basis = orthonormal_basis(e1e2_unit);
        const double radius = (0.5 * (e1 + e2) - inters).norm();
        const Vec3d edge_on_plane_dir = (basis[1].dot(origin - inters) >= 0.0) ? basis[1] : -basis[1];
        std::pair<Vec3d, Vec3d> edge_on_plane = std::make_pair(inters, inters + radius * edge_on_plane_dir);
        if (!inters.isApprox(e1)) {
            edge_on_plane.first  += radius * edge_on_plane_dir;
            edge_on_plane.second += radius * edge_on_plane_dir;
        }
        return AngleAndEdges(0.5 * double(PI), inters, std::make_pair(e1, e2), edge_on_plane, radius, inters.isApprox(e1));
    }

    const Vec3d e1e2 = e2 - e1;
    const double e1e2_len = e1e2.norm();

    // calculate 2nd edge (on the plane)
    const Vec3d temp = normal.cross(e1e2);
    const Vec3d edge_on_plane_unit = normal.cross(temp).normalized();
    std::pair<Vec3d, Vec3d> edge_on_plane = { origin, origin + e1e2_len * edge_on_plane_unit };

    // ensure the 2nd edge is pointing in the correct direction
    const Vec3d test_edge = (edge_on_plane.second - edge_on_plane.first).cross(e1e2);
    if (test_edge.dot(temp) < 0.0)
        edge_on_plane = { origin, origin - e1e2_len * edge_on_plane_unit };

    AngleAndEdges ret = angle_edge_edge({ e1, e2 }, edge_on_plane);
    ret.radius = (inters - 0.5 * (e1 + e2)).norm();
    return ret;
}

static AngleAndEdges angle_plane_plane(const std::tuple<int, Vec3d, Vec3d>& p1, const std::tuple<int, Vec3d, Vec3d>& p2)
{
    const auto& [idx1, normal1, origin1] = p1;
    const auto& [idx2, normal2, origin2] = p2;

    // are planes parallel ?
    if (are_parallel(normal1, normal2))
        return AngleAndEdges::Dummy;

    auto intersection_plane_plane = [](const Vec3d& n1, const Vec3d& o1, const Vec3d& n2, const Vec3d& o2) {
        Eigen::MatrixXd m(2, 3);
        m << n1.x(), n1.y(), n1.z(), n2.x(), n2.y(), n2.z();
        Eigen::VectorXd b(2);
        b << o1.dot(n1), o2.dot(n2);
        Eigen::VectorXd x = m.colPivHouseholderQr().solve(b);
        return std::make_pair(n1.cross(n2).normalized(), Vec3d(x(0), x(1), x(2)));
    };

    // Calculate intersection line between planes
    const auto [intersection_line_direction, intersection_line_origin] = intersection_plane_plane(normal1, origin1, normal2, origin2);

    // Project planes' origin on intersection line
    const Eigen::ParametrizedLine<double, 3> intersection_line = Eigen::ParametrizedLine<double, 3>(intersection_line_origin, intersection_line_direction);
    const Vec3d origin1_proj = intersection_line.projection(origin1);
    const Vec3d origin2_proj = intersection_line.projection(origin2);

    // Calculate edges on planes
    const Vec3d edge_on_plane1_unit = (origin1 - origin1_proj).normalized();
    const Vec3d edge_on_plane2_unit = (origin2 - origin2_proj).normalized();
    const double radius = std::max(10.0, std::max((origin1 - origin1_proj).norm(), (origin2 - origin2_proj).norm()));
    const std::pair<Vec3d, Vec3d> edge_on_plane1 = { origin1_proj + radius * edge_on_plane1_unit, origin1_proj + 2.0 * radius * edge_on_plane1_unit };
    const std::pair<Vec3d, Vec3d> edge_on_plane2 = { origin2_proj + radius * edge_on_plane2_unit, origin2_proj + 2.0 * radius * edge_on_plane2_unit };

    AngleAndEdges ret = angle_edge_edge(edge_on_plane1, edge_on_plane2);
    ret.radius = radius;
    return ret;
}







MeasurementResult get_measurement(const SurfaceFeature& a, const SurfaceFeature& b, const Measuring* measuring)
{
    assert(a.get_type() != SurfaceFeatureType::Undef && b.get_type() != SurfaceFeatureType::Undef);

    const bool swap = int(a.get_type()) > int(b.get_type());
    const SurfaceFeature& f1 = swap ? b : a;
    const SurfaceFeature& f2 = swap ? a : b;

    MeasurementResult result;

    ///////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////
    if (f1.get_type() == SurfaceFeatureType::Point) {
        if (f2.get_type() == SurfaceFeatureType::Point) {
            Vec3d diff = (f2.get_point() - f1.get_point());
            result.distance_strict = std::make_optional(DistAndPoints{diff.norm(), f1.get_point(), f2.get_point()});
            result.distance_xyz = diff.cwiseAbs();

    ///////////////////////////////////////////////////////////////////////////
        } else if (f2.get_type() == SurfaceFeatureType::Edge) {
            const auto [s,e] = f2.get_edge();
            const Eigen::ParametrizedLine<double, 3> line(s, (e-s).normalized());
            const double dist_inf = line.distance(f1.get_point());
            const Vec3d proj = line.projection(f1.get_point());
            const double len_sq = (e-s).squaredNorm();
            const double dist_start_sq = (proj-s).squaredNorm();
            const double dist_end_sq = (proj-e).squaredNorm();
            if (dist_start_sq < len_sq && dist_end_sq < len_sq) {
                // projection falls on the line - the strict distance is the same as infinite
                result.distance_strict = std::make_optional(DistAndPoints{dist_inf, f1.get_point(), proj});
            } else { // the result is the closer of the endpoints
                const bool s_is_closer = dist_start_sq < dist_end_sq;
                result.distance_strict = std::make_optional(DistAndPoints{std::sqrt(std::min(dist_start_sq, dist_end_sq) + sqr(dist_inf)), f1.get_point(), s_is_closer ? s : e});
            }
            result.distance_infinite = std::make_optional(DistAndPoints{dist_inf, f1.get_point(), proj});
    ///////////////////////////////////////////////////////////////////////////
        } else if (f2.get_type() == SurfaceFeatureType::Circle) {
            // Find a plane containing normal, center and the point.
            const auto [c, radius, n] = f2.get_circle();
            const Eigen::Hyperplane<double, 3> circle_plane(n, c);
            const Vec3d proj = circle_plane.projection(f1.get_point());
            const Vec3d radial = proj - c;
            const Vec3d direction = radial.isZero() ? get_orthogonal(n, true) : Vec3d(radial.normalized());
            const Vec3d p_on_circle = c + radius * direction;
            result.distance_strict.emplace((f1.get_point() - p_on_circle).norm(), f1.get_point(), p_on_circle);
    ///////////////////////////////////////////////////////////////////////////
        } else if (f2.get_type() == SurfaceFeatureType::Plane) {
            const auto [idx, normal, pt] = f2.get_plane();
            Eigen::Hyperplane<double, 3> plane(normal, pt);
            result.distance_infinite = std::make_optional(DistAndPoints{plane.absDistance(f1.get_point()), f1.get_point(), plane.projection(f1.get_point())}); // TODO
            // TODO: result.distance_strict =
        }
    ///////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////
    }
    else if (f1.get_type() == SurfaceFeatureType::Edge) {
        if (f2.get_type() == SurfaceFeatureType::Edge) {
            std::vector<DistAndPoints> distances;

            auto add_point_edge_distance = [&distances](const Vec3d& v, const std::pair<Vec3d, Vec3d>& e) {
                const MeasurementResult res = get_measurement(SurfaceFeature(v), SurfaceFeature(SurfaceFeatureType::Edge, e.first, e.second));
                double distance = res.distance_strict->dist;
                Vec3d v2 = res.distance_strict->to;

                const Vec3d e1e2 = e.second - e.first;
                const Vec3d e1v2 = v2 - e.first;
                if (e1v2.dot(e1e2) >= 0.0 && e1v2.norm() < e1e2.norm())
                    distances.emplace_back(distance, v, v2);
            };

            std::pair<Vec3d, Vec3d> e1 = f1.get_edge();
            std::pair<Vec3d, Vec3d> e2 = f2.get_edge();

            distances.emplace_back((e2.first - e1.first).norm(), e1.first, e2.first);
            distances.emplace_back((e2.second - e1.first).norm(), e1.first, e2.second);
            distances.emplace_back((e2.first - e1.second).norm(), e1.second, e2.first);
            distances.emplace_back((e2.second - e1.second).norm(), e1.second, e2.second);
            add_point_edge_distance(e1.first, e2);
            add_point_edge_distance(e1.second, e2);
            add_point_edge_distance(e2.first, e1);
            add_point_edge_distance(e2.second, e1);
            // For crossing or skew edges both closest points may lie in the interiors.
            const Vec3d u = e1.second - e1.first;
            const Vec3d v = e2.second - e2.first;
            const Vec3d cross = u.cross(v);
            const double denom = cross.squaredNorm();
            if (denom > std::numeric_limits<double>::epsilon() * u.squaredNorm() * v.squaredNorm()) {
                const Vec3d delta = e2.first - e1.first;
                const double s = delta.cross(v).dot(cross) / denom;
                const double t = delta.cross(u).dot(cross) / denom;
                if (s > 0. && s < 1. && t > 0. && t < 1.) {
                    const Vec3d p = e1.first + s * u;
                    const Vec3d q = e2.first + t * v;
                    distances.emplace_back((q - p).norm(), p, q);
                }
            }
            auto it = std::min_element(distances.begin(), distances.end(),
                [](const DistAndPoints& item1, const DistAndPoints& item2) {
                    return item1.dist < item2.dist;
                });
            result.distance_infinite = std::make_optional(*it);

            result.angle = angle_edge_edge(f1.get_edge(), f2.get_edge());
    ///////////////////////////////////////////////////////////////////////////
        } else if (f2.get_type() == SurfaceFeatureType::Circle) {
            const std::pair<Vec3d, Vec3d> e = f1.get_edge();
            const auto& [center, radius, normal] = f2.get_circle();
            const Vec3d e1e2 = (e.second - e.first);
            const Vec3d e1e2_unit = e1e2.normalized();

            std::vector<DistAndPoints> distances;
            distances.emplace_back(*get_measurement(SurfaceFeature(e.first), f2).distance_strict);
            distances.emplace_back(*get_measurement(SurfaceFeature(e.second), f2).distance_strict);

            const Eigen::Hyperplane<double, 3> plane(e1e2_unit, center);
            const Eigen::ParametrizedLine<double, 3> line = Eigen::ParametrizedLine<double, 3>::Through(e.first, e.second);
            const Vec3d inter = line.intersectionPoint(plane);
            const Vec3d e1inter = inter - e.first;
            if (e1inter.dot(e1e2) >= 0.0 && e1inter.norm() < e1e2.norm())
                distances.emplace_back(*get_measurement(SurfaceFeature(inter), f2).distance_strict);

            auto it = std::min_element(distances.begin(), distances.end(),
                [](const DistAndPoints& item1, const DistAndPoints& item2) {
                    return item1.dist < item2.dist;
                });
            result.distance_infinite = std::make_optional(DistAndPoints{it->dist, it->from, it->to});
    ///////////////////////////////////////////////////////////////////////////
        } else if (f2.get_type() == SurfaceFeatureType::Plane) {
            assert(measuring != nullptr);

            const auto [from, to] = f1.get_edge();
            const auto [idx, normal, origin] = f2.get_plane();

            const Vec3d edge_unit = (to - from).normalized();
            if (are_perpendicular(edge_unit, normal)) {
                std::vector<DistAndPoints> distances;
                const Eigen::Hyperplane<double, 3> plane(normal, origin);
                distances.push_back(DistAndPoints{ plane.absDistance(from), from, plane.projection(from) });
                distances.push_back(DistAndPoints{ plane.absDistance(to), to, plane.projection(to) });
                auto it = std::min_element(distances.begin(), distances.end(),
                    [](const DistAndPoints& item1, const DistAndPoints& item2) {
                        return item1.dist < item2.dist;
                    });
                result.distance_infinite = std::make_optional(DistAndPoints{ it->dist, it->from, it->to });
            }
            else {
                const std::vector<SurfaceFeature>& plane_features = measuring->get_plane_features(idx);
                std::vector<DistAndPoints> distances;
                for (const SurfaceFeature& sf : plane_features) {
                    if (sf.get_type() == SurfaceFeatureType::Edge) {
                        const auto m = get_measurement(sf, f1);
                        if (!m.distance_infinite.has_value()) {
                            distances.clear();
                            break;
                        }
                        else
                            distances.push_back(*m.distance_infinite);
                    }
                }
                if (!distances.empty()) {
                    auto it = std::min_element(distances.begin(), distances.end(),
                        [](const DistAndPoints& item1, const DistAndPoints& item2) {
                            return item1.dist < item2.dist;
                        });
                    result.distance_infinite = std::make_optional(DistAndPoints{ it->dist, it->from, it->to });
                }
            }
            result.angle = angle_edge_plane(f1.get_edge(), f2.get_plane());
        }
    ///////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////
    } else if (f1.get_type() == SurfaceFeatureType::Circle) {
        if (f2.get_type() == SurfaceFeatureType::Circle) {
            const auto [c0, r0, n0] = f1.get_circle();
            const auto [c1, r1, n1] = f2.get_circle();

            // The following code is an adaptation of the algorithm found in: 
            // https://github.com/davideberly/GeometricTools/blob/master/GTE/Mathematics/DistCircle3Circle3.h
            // and described in:
            // https://www.geometrictools.com/Documentation/DistanceToCircle3.pdf

            struct ClosestInfo
            {
                double sqrDistance{ 0.0 };
                Vec3d circle0Closest{ Vec3d::Zero() };
                Vec3d circle1Closest{ Vec3d::Zero() };

                inline bool operator < (const ClosestInfo& other) const { return sqrDistance < other.sqrDistance; }
            };
            std::array<ClosestInfo, 16> candidates{};

            const double zero = 0.0;

            const Vec3d D = c1 - c0;

            if (!are_parallel(n0, n1)) {
                // Get parameters for constructing the degree-8 polynomial phi.
                const double one = 1.0;
                const double two = 2.0;
                const double  r0sqr = sqr(r0);
                const double  r1sqr = sqr(r1);

                // Compute U1 and V1 for the plane of circle1.
                const std::array<Vec3d, 3> basis = orthonormal_basis(n1);
                const Vec3d U1 = basis[0];
                const Vec3d V1 = basis[1];

                // Construct the polynomial phi(cos(theta)).
                const Vec3d N0xD = n0.cross(D);
                const Vec3d N0xU1 = n0.cross(U1);
                const Vec3d N0xV1 = n0.cross(V1);
                const double a0 = r1 * D.dot(U1);
                const double a1 = r1 * D.dot(V1);
                const double a2 = N0xD.dot(N0xD);
                const double a3 = r1 * N0xD.dot(N0xU1);
                const double a4 = r1 * N0xD.dot(N0xV1);
                const double a5 = r1sqr * N0xU1.dot(N0xU1);
                const double a6 = r1sqr * N0xU1.dot(N0xV1);
                const double a7 = r1sqr * N0xV1.dot(N0xV1);
                Polynomial1 p0{ a2 + a7, two * a3, a5 - a7 };
                Polynomial1 p1{ two * a4, two * a6 };
                Polynomial1 p2{ zero, a1 };
                Polynomial1 p3{ -a0 };
                Polynomial1 p4{ -a6, a4, two * a6 };
                Polynomial1 p5{ -a3, a7 - a5 };
                Polynomial1 tmp0{ one, zero, -one };
                Polynomial1 tmp1 = p2 * p2 + tmp0 * p3 * p3;
                Polynomial1 tmp2 = two * p2 * p3;
                Polynomial1 tmp3 = p4 * p4 + tmp0 * p5 * p5;
                Polynomial1 tmp4 = two * p4 * p5;
                Polynomial1 p6 = p0 * tmp1 + tmp0 * p1 * tmp2 - r0sqr * tmp3;
                Polynomial1 p7 = p0 * tmp2 + p1 * tmp1 - r0sqr * tmp4;

                // Parameters for polynomial root finding. The roots[] array
                // stores the roots. We need only the unique ones, which is
                // the responsibility of the set uniqueRoots. The pairs[]
                // array stores the (cosine,sine) information mentioned in the
                // PDF. TODO: Choose the maximum number of iterations for root
                // finding based on specific polynomial data?
                const uint32_t maxIterations = 128;
                int32_t degree = 0;
                size_t numRoots = 0;
                std::array<double, 8> roots{};
                std::set<double> uniqueRoots{};
                size_t numPairs = 0;
                std::array<std::pair<double, double>, 16> pairs{};
                double temp = zero;
                double sn = zero;

                if (p7.GetDegree() > 0 || p7[0] != zero) {
                    // H(cs,sn) = p6(cs) + sn * p7(cs)
                    Polynomial1 phi = p6 * p6 - tmp0 * p7 * p7;
                    degree = static_cast<int32_t>(phi.GetDegree());
                    assert(degree > 0);
                    numRoots = RootsPolynomial::Find(degree, &phi[0], maxIterations, roots.data());
                    for (size_t i = 0; i < numRoots; ++i) {
                        uniqueRoots.insert(roots[i]);
                    }

                    for (auto const& cs : uniqueRoots) {
                        if (std::fabs(cs) <= one) {
                            temp = p7(cs);
                            if (temp != zero) {
                                sn = -p6(cs) / temp;
                                pairs[numPairs++] = std::make_pair(cs, sn);
                            }
                            else {
                                temp = std::max(one - sqr(cs), zero);
                                sn = std::sqrt(temp);
                                pairs[numPairs++] = std::make_pair(cs, sn);
                                if (sn != zero)
                                    pairs[numPairs++] = std::make_pair(cs, -sn);
                            }
                        }
                    }
                }
                else {
                    // H(cs,sn) = p6(cs)
                    degree = static_cast<int32_t>(p6.GetDegree());
                    assert(degree > 0);
                    numRoots = RootsPolynomial::Find(degree, &p6[0], maxIterations, roots.data());
                    for (size_t i = 0; i < numRoots; ++i) {
                        uniqueRoots.insert(roots[i]);
                    }

                    for (auto const& cs : uniqueRoots) {
                        if (std::fabs(cs) <= one) {
                            temp = std::max(one - sqr(cs), zero);
                            sn = std::sqrt(temp);
                            pairs[numPairs++] = std::make_pair(cs, sn);
                            if (sn != zero)
                                pairs[numPairs++] = std::make_pair(cs, -sn);
                        }
                    }
                }

                for (size_t i = 0; i < numPairs; ++i) {
                    ClosestInfo& info = candidates[i];
                    Vec3d delta = D + r1 * (pairs[i].first * U1 + pairs[i].second * V1);
                    info.circle1Closest = c0 + delta;
                    const double N0dDelta = n0.dot(delta);
                    const double lenN0xDelta = n0.cross(delta).norm();
                    if (lenN0xDelta > 0.0) {
                        const double diff = lenN0xDelta - r0;
                        info.sqrDistance = sqr(N0dDelta) + sqr(diff);
                        delta -= N0dDelta * n0;
                        delta.normalize();
                        info.circle0Closest = c0 + r0 * delta;
                    }
                    else {
                        const Vec3d r0U0 = r0 * get_orthogonal(n0, true);
                        const Vec3d diff = delta - r0U0;
                        info.sqrDistance = diff.dot(diff);
                        info.circle0Closest = c0 + r0U0;
                    }
                }

                std::sort(candidates.begin(), candidates.begin() + numPairs);
            }
            else {
                ClosestInfo& info = candidates[0];
            
                const double N0dD = n0.dot(D);
                const Vec3d normProj = N0dD * n0;
                const Vec3d compProj = D - normProj;
                Vec3d U = compProj;
                const double d = U.norm();
                U.normalize();

                // The configuration is determined by the relative location of the
                // intervals of projection of the circles on to the D-line.
                // Circle0 projects to [-r0,r0] and circle1 projects to
                // [d-r1,d+r1].
                const double dmr1 = d - r1;
                double distance;
                if (dmr1 >= r0) {
                    // d >= r0 + r1
                    // The circles are separated (d > r0 + r1) or tangent with one
                    // outside the other (d = r0 + r1).
                    distance = dmr1 - r0;
                    info.circle0Closest = c0 + r0 * U;
                    info.circle1Closest = c1 - r1 * U;
                }
                else {
                    // d < r0 + r1
                    // The cases implicitly use the knowledge that d >= 0.
                    const double dpr1 = d + r1;
                    if (dpr1 <= r0) {
                        // Circle1 is inside circle0.
                        distance = r0 - dpr1;
                        if (d > 0.0) {
                            info.circle0Closest = c0 + r0 * U;
                            info.circle1Closest = c1 + r1 * U;
                        }
                        else {
                            // The circles are concentric, so U = (0,0,0).
                            // Construct a vector perpendicular to N0 to use for
                            // closest points.
                            U = get_orthogonal(n0, true);
                            info.circle0Closest = c0 + r0 * U;
                            info.circle1Closest = c1 + r1 * U;
                        }
                    }
                    else if (dmr1 <= -r0) {
                        // Circle0 is inside circle1.
                        distance = -r0 - dmr1;
                        if (d > 0.0) {
                            info.circle0Closest = c0 - r0 * U;
                            info.circle1Closest = c1 - r1 * U;
                        }
                        else {
                            // The circles are concentric, so U = (0,0,0).
                            // Construct a vector perpendicular to N0 to use for
                            // closest points.
                            U = get_orthogonal(n0, true);
                            info.circle0Closest = c0 + r0 * U;
                            info.circle1Closest = c1 + r1 * U;
                        }
                    }
                    else {
                        // The projected rims intersect. Only their axial separation remains.
                        const double x = (d * d + (r0 - r1) * (r0 + r1)) / (2. * d);
                        const double y = std::sqrt(std::max(0., r0 * r0 - x * x));
                        distance = 0.;
                        info.circle0Closest = c0 + x * U + y * n0.cross(U);
                        info.circle1Closest = info.circle0Closest + normProj;
                    }
                }

                info.sqrDistance = distance * distance + N0dD * N0dD;
            }

            result.distance_infinite = std::make_optional(DistAndPoints{ std::sqrt(candidates[0].sqrDistance), candidates[0].circle0Closest, candidates[0].circle1Closest }); // TODO
    ///////////////////////////////////////////////////////////////////////////
        } else if (f2.get_type() == SurfaceFeatureType::Plane) {
            assert(measuring != nullptr);

            const auto [center, radius, normal1] = f1.get_circle();
            const auto [idx2, normal2, origin2] = f2.get_plane();

            const bool coplanar = are_parallel(normal1, normal2) && Eigen::Hyperplane<double, 3>(normal1, center).absDistance(origin2) < EPSILON;
            if (!coplanar) {
                const std::vector<SurfaceFeature>& plane_features = measuring->get_plane_features(idx2);
                std::vector<DistAndPoints> distances;
                for (const SurfaceFeature& sf : plane_features) {
                    if (sf.get_type() == SurfaceFeatureType::Edge) {
                        const auto m = get_measurement(sf, f1);
                        if (!m.distance_infinite.has_value()) {
                            distances.clear();
                            break;
                        }
                        else
                            distances.push_back(*m.distance_infinite);
                    }
                }
                if (!distances.empty()) {
                    auto it = std::min_element(distances.begin(), distances.end(),
                        [](const DistAndPoints& item1, const DistAndPoints& item2) {
                            return item1.dist < item2.dist;
                        });
                    result.distance_infinite = std::make_optional(DistAndPoints{ it->dist, it->from, it->to });
                }
            }
        }
    ///////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////
    ///////////////////////////////////////////////////////////////////////////
    } else if (f1.get_type() == SurfaceFeatureType::Plane) {
        const auto [idx1, normal1, pt1] = f1.get_plane();
        const auto [idx2, normal2, pt2] = f2.get_plane();

        if (are_parallel(normal1, normal2)) {
            // The planes are parallel, calculate distance.
            const Eigen::Hyperplane<double, 3> plane(normal1, pt1);
            result.distance_infinite = std::make_optional(DistAndPoints{ plane.absDistance(pt2), pt2, plane.projection(pt2) }); // TODO
        }
        else
            result.angle = angle_plane_plane(f1.get_plane(), f2.get_plane());
    }
    
    return result;
}








} // namespace Measure
} // namespace Slic3r

