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
    explicit MeasuringImpl(const indexed_triangle_set& its, bool allow_open_boundaries);
    struct PlaneData {
        std::vector<int> facets;
        std::vector<std::vector<Vec3d>> borders; // FIXME: should be in fact local in update_planes()
        std::vector<SurfaceFeature> surface_features;
        Vec3d normal;
        float area;
        bool features_extracted = false;
    };

    std::optional<SurfaceFeature> get_feature(size_t face_idx, const Vec3d& point);
    std::optional<SurfaceFeature> get_fillet_arc(size_t face_idx, const Vec3d& point);
    std::optional<ChamferMeasurement> get_chamfer(size_t face_idx, const Vec3d& point) const;
    std::optional<ChamferMeasurement> conical_chamfer(size_t plane_id) const;
    std::optional<SurfaceFeature> surface_fillet(size_t plane_id, const Vec3d& point) const;
    std::optional<SurfaceFeature> get_plane(size_t face_idx) const;
    int get_num_of_planes() const;
    const std::vector<int>& get_plane_triangle_indices(int idx) const;
    const std::vector<SurfaceFeature>& get_plane_features(unsigned int plane_id);
    const indexed_triangle_set& get_its() const;

private:
    void update_planes(bool allow_open_boundaries);
    void extract_plane_borders(size_t plane_id);
    void extract_features(int plane_idx);
    
    std::vector<PlaneData> m_planes;
    std::vector<size_t>    m_face_to_plane;
    std::vector<Vec3i>     m_face_neighbors;
    bool                   m_allow_open_boundaries = false;
    indexed_triangle_set   m_its;
};






MeasuringImpl::MeasuringImpl(const indexed_triangle_set& its, bool allow_open_boundaries)
: m_its(its)
{
    update_planes(allow_open_boundaries);

    // Extracting features will be done as needed.
    // To extract all planes at once, run the following:
#if DEBUG_EXTRACT_ALL_FEATURES_AT_ONCE
    for (int i=0; i<int(m_planes.size()); ++i)
        extract_features(i);
#endif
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


    // First go through all the triangles and fill in m_planes vector. For each "plane"
    // detected on the model, it will contain list of facets that are part of it.
    // We will also fill in m_face_to_plane, which contains index into m_planes
    // for each of the source facets.
    for (size_t seed = 0; seed < num_of_facets; ++seed) {
        if (m_face_to_plane[seed] != size_t(-1))
            continue;
        const size_t plane_idx = m_planes.size();
        PlaneData& plane = m_planes.emplace_back();
        plane.normal = face_normals[seed].cast<double>().normalized();
        plane.facets.push_back(int(seed));
        m_face_to_plane[seed] = plane_idx;
        // Mark on enqueue so two paths around a hole cannot add the same facet twice.
        for (size_t i = 0; i < plane.facets.size(); ++i) {
            const Vec3i& neighbors = face_neighbors[plane.facets[i]];
            for (int j = 0; j < 3; ++j) {
                const int neighbor = neighbors[j];
                if (neighbor >= 0 && m_face_to_plane[neighbor] == size_t(-1) &&
                    is_same_normal(face_normals[neighbor], face_normals[seed])) {
                    m_face_to_plane[neighbor] = plane_idx;
                    plane.facets.push_back(neighbor);
                }
            }
        }
        std::sort(plane.facets.begin(), plane.facets.end());
    }
    
    // Check that each facet is part of one of the planes.
    assert(std::none_of(m_face_to_plane.begin(), m_face_to_plane.end(), [](size_t val) { return val == size_t(-1); }));
    m_planes.shrink_to_fit();
}

void MeasuringImpl::extract_plane_borders(size_t plane_id)
{
    const auto& facets = m_planes[plane_id].facets;
    auto& borders = m_planes[plane_id].borders;
    borders.clear();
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

    for (int face_id = 0; face_id < int(facets.size()); ++face_id) {
        assert(m_face_to_plane[facets[face_id]] == plane_id);

        for (int edge_id = 0; edge_id < 3; ++edge_id) {
            const int neighbor_idx = m_face_neighbors[facets[face_id]][edge_id];
            if (neighbor_idx == -1 && !m_allow_open_boundaries) {
                borders.clear();
                return;
            }
            if (visited[face_id][edge_id] || (neighbor_idx >= 0 && m_face_to_plane[neighbor_idx] == plane_id)) {
                visited[face_id][edge_id] = true;
                continue;
            }

            HalfEdge he{facets[face_id], edge_id};
            const HalfEdge he_start = he;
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
                            borders.clear();
                            return;
                        }
                        he = next;
                        break;
                    }
                    if (m_face_to_plane[opposite.face] != plane_id || opposite == he_orig) {
                        he = next;
                        break;
                    }
                    if (std::find(he_seen.begin(), he_seen.end(), opposite) != he_seen.end()) {
                        borders.clear();
                        return;
                    }
                    he_seen.emplace_back(opposite);
                    he = opposite;
                }

                auto face_it = std::lower_bound(facets.begin(), facets.end(), he.face);
                if (face_it == facets.end() || *face_it != he.face) {
                    borders.clear();
                    return;
                }
                if (visited[face_it - facets.begin()][he.side] && he != he_start) {
                    last_border.resize(1);
                    break;
                }
                visited[face_it - facets.begin()][he.side] = true;
                last_border.emplace_back(m_its.vertices[source_v(he)].cast<double>());

                if (last_border.size() > 3 * facets.size() + 1) {
                    borders.clear();
                    return;
                }
            } while (he != he_start);

            if (last_border.size() == 1)
                borders.pop_back();
            else {
                assert(last_border.front() == last_border.back());
                last_border.pop_back();
            }
        }
    }
}






void MeasuringImpl::extract_features(int plane_idx)
{
    assert(! m_planes[plane_idx].features_extracted);

    extract_plane_borders(size_t(plane_idx));
    PlaneData& plane = m_planes[plane_idx];
    plane.surface_features.clear();
    const Vec3d& normal = plane.normal;

    Eigen::Quaterniond q;
    q.setFromTwoVectors(plane.normal, Vec3d::UnitZ());
    Transform3d trafo = Transform3d::Identity();
    trafo.rotate(q);
    const Transform3d trafo_inv = trafo.inverse();

    std::vector<double> angles; // placed in outer scope to prevent reallocations
    std::vector<double> lengths;

    for (const std::vector<Vec3d>& border : plane.borders) {
        if (border.size() <= 1)
            continue;

        bool done = false;

        if (border.size() > 4) {
            const auto& [center, radius, err] = get_center_and_radius(border, trafo, trafo_inv);

            if (err < 0.05) {
                // The whole border is one circle. Just add it into the list of features
                // and we are done.

                bool is_polygon = border.size()>4 && border.size()<=8;
                bool lengths_match = std::all_of(border.begin()+2, border.end(), [is_polygon](const Vec3d& pt) {
                        return Slic3r::is_approx((pt - *((&pt)-1)).squaredNorm(), (*((&pt)-1) - *((&pt)-2)).squaredNorm(), is_polygon ? 0.01 : 0.01);
                    });

                if (lengths_match && (is_polygon || border.size() > 8)) {
                    if (is_polygon) {
                        // This is a polygon, add the separate edges with the center.
                        for (int j=0; j<int(border.size()); ++j)
                            plane.surface_features.emplace_back(SurfaceFeature(SurfaceFeatureType::Edge,
                                border[j==0 ? border.size()-1 : j-1], border[j],
                                std::make_optional(center)));
                    } else {
                        // The fit went well and it has more than 8 points - let's consider this a circle.
                        plane.surface_features.emplace_back(SurfaceFeature(SurfaceFeatureType::Circle, center, plane.normal, std::nullopt, radius));
                    }
                    done = true;
                }
            }
        }

        if (! done) {
            // In this case, the border is not a circle and may contain circular
            // segments. Try to find them and then add all remaining edges as edges.

            auto are_angles_same  = [](double a, double b) { return Slic3r::is_approx(a,b,0.01); };
            auto are_lengths_same = [](double a, double b) { return Slic3r::is_approx(a,b,0.01); };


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
            std::vector<SurfaceFeature> edges;
            std::vector<std::pair<int, int>> circles_idxs;
            //std::vector<double> circles_lengths;
            std::vector<Vec3d> single_circle; // could be in loop-scope, but reallocations
            double single_circle_length = 0.;
            int first_pt_idx = offset_to_index(first_different_angle_idx, 1);
            int i = first_pt_idx;
            while (i != first_pt_idx || first_iter) {
                if (are_angles_same(angles[i], angles[offset_to_index(i,-1)])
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

                            // Check that the fit went well. The tolerance is high, only to
                            // reject complete failures.
                            accept_circle &= err < 0.05;

                            // If the segment subtends less than 90 degrees, throw it away.
                            accept_circle &= single_circle_length / radius > 0.9*M_PI/2.;

                            if (accept_circle) {
                                // Add the circle and remember indices into borders.
                                circles_idxs.emplace_back(start_idx, i);
                                circles.emplace_back(SurfaceFeature(SurfaceFeatureType::Circle, center, plane.normal, std::nullopt, radius));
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
            plane.surface_features.insert(plane.surface_features.end(), std::make_move_iterator(edges.begin()),
                std::make_move_iterator(edges.end()));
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

    // Section triangulation may split a single chord into several segments.
    for (auto &loop : plane.borders) {
        std::vector<Vec3d> corners;
        for (size_t i = 0; i < loop.size(); ++i) {
            const Vec3d a = loop[i] - loop[(i + loop.size() - 1) % loop.size()];
            const Vec3d b = loop[(i + 1) % loop.size()] - loop[i];
            if (a.dot(b) <= 0. || a.cross(b).norm() > 2e-5 * (a + b).norm())
                corners.push_back(loop[i]);
        }
        loop.swap(corners);
    }

    plane.features_extracted = true;
}








std::optional<SurfaceFeature> MeasuringImpl::get_feature(size_t face_idx, const Vec3d& point)
{
    if (face_idx >= m_face_to_plane.size())
        return std::optional<SurfaceFeature>();

    const PlaneData& plane = m_planes[m_face_to_plane[face_idx]];

    if (! plane.features_extracted)
        extract_features(m_face_to_plane[face_idx]);
    
    size_t closest_feature_idx = size_t(-1);
    double min_dist = std::numeric_limits<double>::max();

    MeasurementResult res;
    SurfaceFeature point_sf(point);

    assert(plane.surface_features.empty() || plane.surface_features.back().get_type() == SurfaceFeatureType::Plane);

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
        if (f.get_type() == SurfaceFeatureType::Edge) {
            // If this is an edge, check if we are not close to the endpoint. If so,
            // we will include the endpoint as well. Close = 10% of the lenghth of
            // the edge, clamped between 0.025 and 0.5 mm.
            const auto& [sp, ep] = f.get_edge();
            double len_sq = (ep-sp).squaredNorm();
            double limit_sq = std::max(0.025*0.025, std::min(0.5*0.5, 0.1 * 0.1 * len_sq));

            if ((point-sp).squaredNorm() < limit_sq)
                return std::make_optional(SurfaceFeature(sp));
            if ((point-ep).squaredNorm() < limit_sq)
                return std::make_optional(SurfaceFeature(ep));
        }
        return std::make_optional(f);
    }

    // Nothing detected, return the plane as a whole.
    assert(plane.surface_features.back().get_type() == SurfaceFeatureType::Plane);
    return std::make_optional(plane.surface_features.back());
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











Measuring::Measuring(const indexed_triangle_set& its, bool allow_open_boundaries)
: priv{std::make_unique<MeasuringImpl>(its, allow_open_boundaries)}
{}

Measuring::~Measuring() {}



std::optional<SurfaceFeature> Measuring::get_feature(size_t face_idx, const Vec3d& point) const
{
    return priv->get_feature(face_idx, point);
}

std::optional<SurfaceFeature> Measuring::get_fillet_arc(size_t face_idx, const Vec3d& point) const
{
    return priv->get_fillet_arc(face_idx, point);
}

std::optional<ChamferMeasurement> Measuring::get_chamfer(size_t face_idx, const Vec3d& point) const
{
    return priv->get_chamfer(face_idx, point);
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
std::optional<SurfaceFeature> MeasuringImpl::surface_fillet(size_t id, const Vec3d& point) const
{
    if (m_planes[id].facets.empty() || m_planes[id].facets.size() > 8)
        return {};
    struct Link { int from, to, neighbor; };
    auto boundary = [&](size_t plane) {
        std::vector<Link> links;
        for (int f : m_planes[plane].facets)
            for (int i = 0; i < 3; ++i) {
                int other = m_face_neighbors[f][i];
                if (other < 0 || m_face_to_plane[other] != plane)
                    links.push_back({m_its.indices[f][i], m_its.indices[f][(i+1)%3], other});
            }
        return links;
    };
    const auto seed = boundary(id);
    auto vertex = [&](int i) -> Vec3d { return m_its.vertices[i].cast<double>(); };
    std::optional<SurfaceFeature> result;
    double closest = std::numeric_limits<double>::max();
    double best_error = std::numeric_limits<double>::max();
    std::vector<std::pair<Link, std::vector<Vec3d>>> profiles;
    for (const Link& edge : seed) {
        const Vec3d a = vertex(edge.from), b = vertex(edge.to);
        const double step = (b-a).norm();
        if (step < 1e-6)
            continue;
        auto extend = [&](int start, int end) {
            std::vector<Vec3d> path;
            size_t plane = id;
            auto links = seed;
            for (int k = 0; k < 256; ++k) {
                const auto crossing = std::find_if(links.begin(), links.end(), [&](const Link& e) {
                    return (e.from == end && e.to != start) || (e.to == end && e.from != start);
                });
                if (crossing == links.end() || crossing->neighbor < 0)
                    break;
                const size_t next = m_face_to_plane[crossing->neighbor];
                if (next == id || m_planes[next].facets.empty() || m_planes[next].facets.size() > 8 ||
                    m_planes[next].normal.dot(m_planes[plane].normal) < 0.80)
                    break;
                const int across = crossing->from == end ? crossing->to : crossing->from;
                links = boundary(next);
                const auto side = std::find_if(links.begin(), links.end(), [&](const Link& e) {
                    return (e.from == end && e.to != across) || (e.to == end && e.from != across);
                });
                if (side == links.end())
                    break;
                start = end;
                end = side->from == start ? side->to : side->from;
                const double length = (vertex(end)-vertex(start)).norm();
                if (length > 2.5 * step || length < 0.4 * step)
                    break;
                path.push_back(vertex(end));
                plane = next;
            }
            return path;
        };
        auto path = extend(edge.to, edge.from);
        std::reverse(path.begin(), path.end());
        path.push_back(a);
        path.push_back(b);
        const auto tail = extend(edge.from, edge.to);
        path.insert(path.end(), tail.begin(), tail.end());
        double error = std::numeric_limits<double>::max();
        auto fit = fit_arc(path, &error);
        // Polygon offsets are defined perpendicular to each chord. In that
        // case the mid-strip profile is circular and the vertex profile isn't.
        for (const auto& [other, opposite] : profiles) {
            if (other.from == edge.from || other.from == edge.to || other.to == edge.from ||
                other.to == edge.to || opposite.size() != path.size())
                continue;
            std::vector<Vec3d> middle(path.size());
            for (size_t i = 0; i < path.size(); ++i)
                middle[i] = 0.5 * (path[i] + opposite[path.size()-1-i]);
            double mid_error;
            auto mid = fit_arc(middle, &mid_error);
            if (mid && mid_error < error * 0.5) {
                fit = mid;
                error = mid_error;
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
            }
        }
    }
    return result;
}

std::optional<SurfaceFeature> MeasuringImpl::get_fillet_arc(size_t face_idx, const Vec3d& point)
{
    if (face_idx >= m_face_to_plane.size())
        return {};
    const size_t id = m_face_to_plane[face_idx];
    if (!m_planes[id].features_extracted)
        extract_features(id);
    const auto &plane = m_planes[id];
    if (plane.facets.size() <= 8)
        if (auto direct = surface_fillet(id, point))
            return direct;
    const std::vector<Vec3d> *border = nullptr;
    int hit = 0;
    double best = feature_hover_limit * feature_hover_limit;
    for (const auto &loop : plane.borders) {
        for (size_t i = 0; i < loop.size(); ++i) {
            const Vec3d d = loop[(i+1)%loop.size()] - loop[i];
            if (d.squaredNorm() < 1e-14)
                continue;
            const Vec3d delta = point - loop[i];
            const double dist = (delta - std::clamp(delta.dot(d) / d.squaredNorm(), 0., 1.) * d).squaredNorm();
            if (dist < best) {
                best = dist;
                border = &loop;
                hit = int(i);
            }
        }
    }
    if (!border || border->size() < 4)
        return {};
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
            if (auto circle = fit_arc(samples))
                return circle;
        }
    return {};
}

static std::optional<std::tuple<Vec3d, double, Vec3d>> fit_closed_circle(const std::vector<Vec3d>& points)
{
    if (points.size() < 8)
        return {};
    Vec3d centroid = Vec3d::Zero();
    for (const Vec3d& p : points)
        centroid += p;
    centroid /= double(points.size());

    // Find best-fit plane normal via smallest eigenvector of 3x3 covariance matrix.
    Eigen::Matrix3d cov3 = Eigen::Matrix3d::Zero();
    for (const Vec3d& p : points) {
        const Vec3d d = p - centroid;
        cov3 += d * d.transpose();
    }
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(cov3);
    if (eig.info() != Eigen::Success)
        return {};
    const Vec3d normal = eig.eigenvectors().col(0).normalized();
    const Vec3d u = eig.eigenvectors().col(2).normalized();
    const Vec3d v = normal.cross(u).normalized();

    Eigen::Matrix2d cov2 = Eigen::Matrix2d::Zero();
    Vec2d rhs = Vec2d::Zero();
    for (const Vec3d& p : points) {
        const Vec3d d = p - centroid;
        if (std::abs(d.dot(normal)) > 0.02)
            return {};
        const Vec2d q(d.dot(u), d.dot(v));
        cov2 += q * q.transpose();
        rhs += q.squaredNorm() * q;
    }
    if (cov2.determinant() <= 1e-10 * cov2.trace() * cov2.trace())
        return {};
    const Vec2d c2 = 0.5 * cov2.inverse() * rhs;
    const Vec3d center = centroid + c2.x() * u + c2.y() * v;
    double radius = 0.;
    for (const Vec3d& p : points)
        radius += (p - center).norm();
    radius /= double(points.size());
    if (!std::isfinite(radius) || radius < 1e-4)
        return {};
    const double tol = std::max(0.005, radius * 0.008);
    double plane_tol = std::max(0.005, radius * 0.005);
    for (const Vec3d& p : points) {
        const Vec3d r = p - center;
        if (std::abs(r.norm() - radius) > tol || std::abs(normal.dot(r)) > plane_tol)
            return {};
    }
    return std::make_tuple(center, radius, normal);
}

std::optional<ChamferMeasurement> MeasuringImpl::conical_chamfer(size_t id) const
{
    if (m_planes[id].facets.empty() || m_planes[id].facets.size() > 16)
        return {};
    auto vertex = [&](int idx) -> Vec3d { return m_its.vertices[idx].cast<double>(); };

    // Collect distinct neighbor planes around the cone sector that gently turn
    // around the axis (similar tilt). Works for 1, 2, 4+ triangles per sector.
    const double cos_min_step = std::cos(35. * PI / 180.);
    const double cos_max_step = std::cos(0.3 * PI / 180.);
    auto cone_neighbors = [&](size_t pid) {
        std::vector<size_t> nbs;
        for (int f : m_planes[pid].facets)
            for (int i = 0; i < 3; ++i) {
                const int other = m_face_neighbors[f][i];
                if (other < 0)
                    continue;
                const size_t np = m_face_to_plane[other];
                if (np == pid || m_planes[np].facets.empty() || m_planes[np].facets.size() > 16)
                    continue;
                const double d = m_planes[np].normal.dot(m_planes[pid].normal);
                if (d > cos_min_step && d < cos_max_step &&
                    std::find(nbs.begin(), nbs.end(), np) == nbs.end())
                    nbs.push_back(np);
            }
        return nbs;
    };

    const auto start_nbs = cone_neighbors(id);
    if (start_nbs.size() != 2)
        return {};

    // Walk around the closed frustum ring of sector planes.
    std::vector<size_t> ring_planes;
    std::unordered_set<size_t> in_ring;
    ring_planes.push_back(id);
    in_ring.insert(id);
    size_t prev = id;
    size_t cur = start_nbs[0];
    bool closed = false;
    for (int step = 0; step < 512; ++step) {
        if (cur == id) {
            closed = (ring_planes.size() >= 8);
            break;
        }
        if (in_ring.count(cur))
            break;
        const auto nbs = cone_neighbors(cur);
        if (nbs.size() != 2)
            break;
        const size_t next = (nbs[0] == prev) ? nbs[1] : (nbs[1] == prev ? nbs[0] : size_t(-1));
        if (next == size_t(-1))
            break;
        in_ring.insert(cur);
        ring_planes.push_back(cur);
        prev = cur;
        cur = next;
    }
    if (!closed || ring_planes.size() < 8)
        return {};

    // Gather all triangles and all boundary half-edges exiting the ring.
    struct BEdge { int u, v; size_t plane_id; int nb_face; };
    std::vector<int> ring_facets;
    std::vector<BEdge> rim_edges;
    for (size_t pid : ring_planes) {
        for (int f : m_planes[pid].facets) {
            ring_facets.push_back(f);
            const auto& tri = m_its.indices[f];
            for (int i = 0; i < 3; ++i) {
                const int other = m_face_neighbors[f][i];
                if (other >= 0 && in_ring.count(m_face_to_plane[other]))
                    continue;
                rim_edges.push_back({tri[i], tri[(i + 1) % 3], pid, other});
            }
        }
    }
    if (rim_edges.size() < 16)
        return {};

    // Trace exiting boundary half-edges into closed loops (must be exactly 2: inner and outer rim).
    std::unordered_map<int, std::vector<size_t>> out_map;
    for (size_t i = 0; i < rim_edges.size(); ++i)
        out_map[rim_edges[i].u].push_back(i);
    std::vector<uint8_t> used(rim_edges.size(), 0);
    std::vector<std::vector<Vec3d>> loops;
    std::vector<double> loop_max_bend;
    for (size_t start = 0; start < rim_edges.size(); ++start) {
        if (used[start])
            continue;
        std::vector<Vec3d> loop;
        double max_bend = 0.;
        size_t idx = start;
        bool ok = true;
        while (!used[idx]) {
            used[idx] = 1;
            const auto& e = rim_edges[idx];
            loop.push_back(vertex(e.u));
            if (e.nb_face >= 0) {
                const double ang = std::acos(std::clamp(
                    m_planes[e.plane_id].normal.dot(m_planes[m_face_to_plane[e.nb_face]].normal), -1., 1.));
                max_bend = std::max(max_bend, ang);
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
        loop_max_bend.push_back(max_bend);
        if (loops.size() > 2)
            return {};
    }
    if (loops.size() != 2)
        return {};
    // Reject smooth curved fillet strips whose rim transitions are gentle (< 12 deg).
    if (loop_max_bend[0] < 12. * PI / 180. || loop_max_bend[1] < 12. * PI / 180.)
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
}

std::optional<ChamferMeasurement> MeasuringImpl::get_chamfer(size_t face_idx, const Vec3d& point) const
{
    (void)point;
    if (face_idx >= m_face_to_plane.size())
        return {};
    const size_t id = m_face_to_plane[face_idx];
    const auto& plane = m_planes[id];
    const Vec3d& nc = plane.normal;

    // Try conical chamfer first when hovering a narrow frustum sector.
    if (plane.facets.size() <= 16) {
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
        double max_span;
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
        candidates.push_back({np, nn, p0 + t_min * dir, p0 + t_max * dir, dir, t_max - t_min, bend, 0.});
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

