///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "libslic3r/ProjectRelease.hpp"
#include "libslic3r/Measure.hpp"
#include "libslic3r/MeshEdgeFinish.hpp"
#include "libslic3r/TriangleMesh.hpp"

#include <cmath>
#include <iostream>
#include <stdexcept>

using namespace Slic3r;
using namespace Slic3r::Measure;

namespace {
void require(bool condition, const char* reason)
{
    if (!condition)
        throw std::runtime_error(reason);
}

bool close(double actual, double expected)
{
    return std::abs(actual - expected) < 1e-7;
}
}

int main(int argc, char **argv)
{
    try {
        if (argc == 3 && std::string(argv[1]) == "--check-r5") {
            TriangleMesh part;
            require(part.ReadSTLFile(argv[2]), "read R5 test ring");
            Measuring measured(part.its);
            size_t hits = 0;
            double max_error = 0.;
            for (size_t f = 0; f < part.its.indices.size(); f += 13) {
                const auto &t = part.its.indices[f];
                const Vec3d p = (part.its.vertices[t[0]] + part.its.vertices[t[1]] + part.its.vertices[t[2]]).cast<double>() / 3.;
                const auto circle = measured.get_fillet_arc(f,p);
                if (p.z() > 3.01 && p.z() < 7.99 && p.head<2>().norm() > 15.) {
                    require(bool(circle), "R5 fillet missed");
                    ++hits;
                    max_error = std::max(max_error, std::abs(std::get<1>(circle->get_circle()) - 5.));
                } else if (p.z() < 2.99)
                    require(!circle, "cylindrical wall is not a fillet");
            }
            std::cout << "STL picks " << hits << " max radius error " << max_error << " mm\n";
            require(hits > 100 && max_error < 0.001, "R5 STL profile accuracy");
        }
        if (argc == 3 && std::string(argv[1]) == "--round-ring") {
            namespace EF = Slic3r::MeshEdgeFinish;
            TriangleMesh part;
            require(part.ReadSTLFile(argv[2]), "read ring");
            const auto run = [] { return false; };
            auto shape = EF::analyze(part.its, Eigen::Matrix3d::Identity(), run);
            require(bool(shape), "analyze ring");
            for (bool outer : {false, true}) {
                std::vector<size_t> edges;
                for (size_t i = 0; i < shape->edges.size(); ++i) {
                    const auto &e = shape->edges[i];
                    if (e.kind == EF::Kind::Rim && e.outer_rim == outer && e.normal.z() > 0.99)
                        edges.push_back(i);
                }
                const auto result = EF::finish(*shape, edges, EF::Operation::Fillet, 5., 0.45, run);
                require(result.error == EF::Error::None, "fillet ring R5");
                Measuring measured(result.mesh);
                size_t hits = 0, total = 0;
                double max_error = 0.;
                for (size_t i = 0; i < result.cut_faces.size(); ++i) {
                    if (!result.cut_faces[i]) continue;
                    const auto &t = result.mesh.indices[i];
                    const Vec3d p = (result.mesh.vertices[t[0]] + result.mesh.vertices[t[1]] + result.mesh.vertices[t[2]]).cast<double>() / 3.;
                    if (p.z() < 4. || p.z() > 7.) continue;
                    ++total;
                    if (auto c = measured.get_fillet_arc(i, p)) {
                        ++hits;
                        max_error = std::max(max_error, std::abs(std::get<1>(c->get_circle()) - 5.));
                    }
                    require(!measured.get_chamfer(i, p), "curved fillet must not be detected as chamfer");
                }
                std::cout << "outer=" << outer << " picks " << hits << "/" << total << " error " << max_error << " mm\n";
                require(hits > 0 && hits == total && max_error < 0.001, "round and remeasure R5");
            }
            // Also verify conical chamfer detection & measurement on both inner bore and outer rim.
            for (bool outer : {false, true}) {
                std::vector<size_t> edges;
                for (size_t i = 0; i < shape->edges.size(); ++i) {
                    const auto &e = shape->edges[i];
                    if (e.kind == EF::Kind::Rim && e.outer_rim == outer && e.normal.z() > 0.99)
                        edges.push_back(i);
                }
                const auto result = EF::finish(*shape, edges, EF::Operation::Fillet, 0.5, 0.45, run);
                require(result.error == EF::Error::None, "fillet ring R0.5");
                Measuring measured(result.mesh);
                size_t hits = 0, total = 0;
                double max_error = 0.;
                for (size_t i = 0; i < result.cut_faces.size(); ++i) {
                    if (!result.cut_faces[i]) continue;
                    const auto &t = result.mesh.indices[i];
                    const Vec3d p = (result.mesh.vertices[t[0]] + result.mesh.vertices[t[1]] + result.mesh.vertices[t[2]]).cast<double>() / 3.;
                    if (p.z() < 7.51 || p.z() > 7.99) continue;
                    ++total;
                    if (auto c = measured.get_fillet_arc(i, p)) {
                        ++hits;
                        max_error = std::max(max_error, std::abs(std::get<1>(c->get_circle()) - 0.5));
                    }
                }
                std::cout << "R0.5 outer=" << outer << " picks " << hits << "/" << total << " error " << max_error << " mm\n";
                require(hits > 0 && hits == total && max_error < 0.01, "round and remeasure R0.5");
            }
            for (bool outer : {false, true}) {
                std::vector<size_t> edges;
                for (size_t i = 0; i < shape->edges.size(); ++i) {
                    const auto &e = shape->edges[i];
                    if (e.kind == EF::Kind::Rim && e.outer_rim == outer && e.normal.z() > 0.99)
                        edges.push_back(i);
                }
                const auto result = EF::finish(*shape, edges, EF::Operation::Chamfer, 1.25, 0.45, run);
                require(result.error == EF::Error::None, "chamfer ring 1.25");
                Measuring measured(result.mesh);
                size_t hits = 0, total = 0;
                for (size_t i = 0; i < result.cut_faces.size(); ++i) {
                    if (!result.cut_faces[i]) continue;
                    ++total;
                    const auto &t = result.mesh.indices[i];
                    const Vec3d p = (result.mesh.vertices[t[0]] + result.mesh.vertices[t[1]] + result.mesh.vertices[t[2]]).cast<double>() / 3.;
                    auto ch = measured.get_chamfer(i, p);
                    if (ch && ch->conical) {
                        ++hits;
                        require(std::abs(ch->setback_a - 1.25) < 0.01 && std::abs(ch->setback_b - 1.25) < 0.01,
                            "conical chamfer setbacks");
                        require(std::abs(ch->angle_a - 0.25 * PI) < 0.02, "conical chamfer angle");
                    } else if (hits == 0 && total == 1) {
                        std::cout << "  miss sample facet=" << i << " p=" << p.transpose()
                                  << " n=" << (result.mesh.vertices[t[1]]-result.mesh.vertices[t[0]]).cross(result.mesh.vertices[t[2]]-result.mesh.vertices[t[0]]).normalized().transpose() << "\n";
                    }
                }
                std::cout << "conical outer=" << outer << " hits " << hits << "/" << total << "\n";
                require(hits > 0 && hits == total, "detect all conical chamfer faces");
            }
        }
        // Straight chamfer detection: C1.0 symmetric chamfer and 0.4x0.8 asymmetric chamfer on a 20x20x10 block.
        {
            auto check_block_chamfer = [](double sa, double sb) {
                indexed_triangle_set box;
                // Profile in XZ extruded along Y in [0, 20]:
                // (0,0)-(20,0)-(20, 10-sb)-(20-sa, 10)-(0,10)
                const std::vector<Vec2f> prof{{0.f, 0.f}, {20.f, 0.f}, {20.f, float(10. - sb)}, {float(20. - sa), 10.f}, {0.f, 10.f}};
                const int n = int(prof.size());
                for (float y : {0.f, 20.f})
                    for (const auto &p : prof)
                        box.vertices.emplace_back(p.x(), y, p.y());
                for (int i = 0; i < n; ++i) {
                    const int j = (i + 1) % n;
                    box.indices.emplace_back(i, j, n + j);
                    box.indices.emplace_back(i, n + j, n + i);
                }
                for (int i = 1; i + 1 < n; ++i) {
                    box.indices.emplace_back(0, i + 1, i);
                    box.indices.emplace_back(n, n + i, n + i + 1);
                }
                Measuring m(box);
                // Side quad i=2 connects (20, 10-sb) to (20-sa, 10): faces 4 and 5.
                const auto &t = box.indices[4];
                const Vec3d p = (box.vertices[t[0]] + box.vertices[t[1]] + box.vertices[t[2]]).cast<double>() / 3.;
                auto ch = m.get_chamfer(4, p);
                require(ch && !ch->conical, "detect straight chamfer");
                const double lo = std::min(ch->setback_a, ch->setback_b);
                const double hi = std::max(ch->setback_a, ch->setback_b);
                require(std::abs(lo - std::min(sa, sb)) < 0.005, "straight chamfer setback min");
                require(std::abs(hi - std::max(sa, sb)) < 0.005, "straight chamfer setback max");
                require(std::abs(ch->width - std::hypot(sa, sb)) < 0.005, "straight chamfer width");
                require(std::abs(ch->corner_angle - 0.5 * PI) < 0.01, "straight chamfer corner angle");
                require(std::abs(ch->length - 20.) < 0.005, "straight chamfer length");
                // Main flat faces (bottom face 0, top face 8, left face 6) must NOT be detected as chamfers.
                for (size_t f : {size_t(0), size_t(6), size_t(8)})
                    require(!m.get_chamfer(f, box.vertices[box.indices[f][0]].cast<double>()), "reject main flat face as chamfer");
            };
            check_block_chamfer(1.0, 1.0);
            check_block_chamfer(0.4, 0.8);
        }
        // A section cap with an unevenly sampled R5 fillet and split chords.
        indexed_triangle_set cap;
        cap.vertices.emplace_back(110.f, 100.f, 3.f);
        for (double deg : {0., 8., 21., 32., 46., 61., 70., 82., 90.}) {
            const double angle = deg * PI / 180.;
            Vec3f p(110.f + float(5. * std::cos(angle)), 100.f, 3.f + float(5. * std::sin(angle)));
            if (cap.vertices.size() > 1)
                cap.vertices.emplace_back((cap.vertices.back() + p).eval() * 0.5f);
            cap.vertices.push_back(p);
        }
        for (int i = 2; i < int(cap.vertices.size()); ++i)
            cap.indices.emplace_back(0, i - 1, i);
        Measuring section(cap, true);
        const auto fillet = section.get_fillet_arc(7, cap.vertices[9].cast<double>());
        require(fillet && std::abs(std::get<1>(fillet->get_circle()) - 5.) < 0.001, "section R5 arc");
        require(!section.get_fillet_arc(0, Vec3d(112., 100., 3.)), "ignore straight section boundary");
        // Small R0.5 fillets: 3-segment (30°/step), 4-segment with noise, split quad strip, and 3-segment section cap.
        auto make_edge_fillet_box = [](int segs, double noise_mm, bool split_mid_quad) {
            // 2D XZ profile of a 10x10 block with R0.5 rounded top-right corner, extruded along Y in [0, 20].
            std::vector<Vec2d> prof{{0., 0.}, {10., 0.}, {10., 9.5}};
            for (int i = 1; i < segs; ++i) {
                const double a = 0.5 * PI * i / segs;
                const double r = 0.5 + ((i % 2 == 1) ? noise_mm : -noise_mm);
                prof.emplace_back(9.5 + r * std::cos(a), 9.5 + r * std::sin(a));
            }
            prof.emplace_back(9.5, 10.);
            prof.emplace_back(0., 10.);
            indexed_triangle_set box;
            const int n = int(prof.size());
            for (double y : {0., 20.})
                for (const auto &p : prof)
                    box.vertices.emplace_back(float(p.x()), float(y), float(p.y()));
            const int mid_strip = 2 + segs / 2;
            for (int i = 0; i < n; ++i) {
                const int j = (i + 1) % n;
                if (split_mid_quad && i == mid_strip) {
                    const int v_mid = int(box.vertices.size());
                    box.vertices.emplace_back(0.5f * (box.vertices[i] + box.vertices[n + i]));
                    box.indices.emplace_back(i, j, v_mid);
                    box.indices.emplace_back(v_mid, j, n + j);
                    box.indices.emplace_back(v_mid, n + j, n + i);
                } else {
                    box.indices.emplace_back(i, j, n + j);
                    box.indices.emplace_back(i, n + j, n + i);
                }
            }
            for (int i = 1; i + 1 < n; ++i) {
                box.indices.emplace_back(0, i + 1, i);
                box.indices.emplace_back(n, n + i, n + i + 1);
            }
            return std::make_pair(box, 2 * mid_strip);
        };
        for (const auto &[segs, noise, split] : std::vector<std::tuple<int, double, bool>>{
                 {8, 0.0, false}, {4, 0.0, false}, {3, 0.0, false}, {4, 0.0015, false}, {6, 0.0, true}}) {
            const auto [box, face_idx] = make_edge_fillet_box(segs, noise, split);
            Measuring m(box);
            const auto &t = box.indices[face_idx];
            const Vec3d p = (box.vertices[t[0]] + box.vertices[t[1]] + box.vertices[t[2]]).cast<double>() / 3.;
            const auto f = m.get_fillet_arc(face_idx, p);
            const double max_err = noise > 0. ? 0.005 : 0.0005;
            require(bool(f) && std::abs(std::get<1>(f->get_circle()) - 0.5) < max_err, "detect R0.5 edge fillet");
            // Flat bottom face (0) must still be rejected.
            require(!m.get_fillet_arc(0, Vec3d(5., 10., 0.)), "reject flat face as R0.5 fillet");
        }
        // 2-segment bevel (3 vertices) must NOT be misclassified as a fillet.
        {
            const auto [bevel, face_idx] = make_edge_fillet_box(2, 0.0, false);
            Measuring m(bevel);
            const auto &t = bevel.indices[face_idx];
            const Vec3d p = (bevel.vertices[t[0]] + bevel.vertices[t[1]] + bevel.vertices[t[2]]).cast<double>() / 3.;
            require(!m.get_fillet_arc(face_idx, p), "reject 2-segment bevel as fillet");
        }
        // 3-segment R0.5 fillet on a section cap (open boundary).
        {
            indexed_triangle_set cap05;
            std::vector<Vec3f> loop{{0.f, 0.f, 0.f}, {5.f, 0.f, 0.f}, {5.f, 0.f, 4.5f}};
            for (int i = 1; i < 3; ++i) {
                const double a = 0.5 * PI * i / 3.;
                loop.emplace_back(float(4.5 + 0.5 * std::cos(a)), 0.f, float(4.5 + 0.5 * std::sin(a)));
            }
            loop.emplace_back(4.5f, 0.f, 5.f);
            loop.emplace_back(0.f, 0.f, 5.f);
            cap05.vertices = loop;
            for (int i = 1; i + 1 < int(loop.size()); ++i)
                cap05.indices.emplace_back(0, i, i + 1);
            Measuring m05(cap05, true);
            const Vec3d hit_pt = 0.5 * (loop[3] + loop[4]).cast<double>();
            const auto f05 = m05.get_fillet_arc(2, hit_pt);
            require(bool(f05) && std::abs(std::get<1>(f05->get_circle()) - 0.5) < 0.005, "section 3-segment R0.5 arc");
        }
        // Direct picks on a revolved fillet must return the small profile radius,
        // even far from the original coordinate axes and without a section.
        for (double radius : {5., 4.992, 2.75}) {
            indexed_triangle_set ring;
            for (int i = 0; i < 64; ++i) {
                const double az = 2. * PI * i / 64;
                for (int j = 0; j <= 10; ++j) {
                    const double t = 0.5 * PI * j / 10;
                    const double radial = 20. - radius * std::cos(t);
                    ring.vertices.emplace_back(float(100 + radial * std::cos(az)),
                        float(110 + radial * std::sin(az)), float(2 + radius * std::sin(t)));
                }
            }
            for (int i = 0; i < 64; ++i)
                for (int j = 0; j < 10; ++j) {
                    const int a = i * 11 + j, b = (i+1)%64 * 11 + j;
                    ring.indices.emplace_back(a,b,b+1);
                    ring.indices.emplace_back(a,b+1,a+1);
                }
            Measuring curved(ring, true);
            for (int face : {0, 9, 19, 217, 1279}) {
                const auto &tri = ring.indices[face];
                const Vec3d pos = (ring.vertices[tri[0]] + ring.vertices[tri[1]] + ring.vertices[tri[2]]).cast<double>() / 3.;
                const auto direct = curved.get_fillet_arc(face, pos);
                require(direct && std::abs(std::get<1>(direct->get_circle()) - radius) < 0.0001,
                    "direct fillet pick must preserve non-integer radii");
            }
        }
        const auto reference = circle_from_three_points({5, 0, 0}, {0, 5, 0}, {-5, 0, 0});
        const auto current = circle_from_three_points({30, 0, 3.2}, {24, -6, 3.2}, {18, 0, 3.2});
        require(reference && current, "fit both circular rims");
        const CircleComparison comparison = compare_circles(*reference, *current);
        require(comparison.delta.isApprox(Vec3d(24, 0, 3.2)) &&
            close(comparison.center_distance, std::hypot(24., 3.2)) && close(comparison.radial_offset, 24.) &&
            close(comparison.axial_offset, 3.2) && close(comparison.diameter_difference, 2.) &&
            close(comparison.normal_angle, 0.), "distinguish 3D and plane pitch with opposing circle normals");
        const auto swapped = compare_circles(*current, *reference);
        require(swapped.delta.isApprox(-comparison.delta) && close(swapped.diameter_difference, -2.) &&
            close(swapped.center_distance, comparison.center_distance), "swapping changes signed quantities");

        const double tilt = PI / 45.;
        const SurfaceFeature tilted(SurfaceFeatureType::Circle, {0, 0, 8},
            {std::sin(tilt), 0, std::cos(tilt)}, std::nullopt, 5.);
        const auto tilted_result = compare_circles(*reference, tilted);
        require(close(tilted_result.radial_offset, 0.) && close(tilted_result.normal_angle, tilt),
            "zero center offset must not hide a tilted circle");

        const double sample_tilt = PI / 9.;
        const Vec3d sample_center(28., 4., 2.);
        const Vec3d rim_x(6. * std::cos(sample_tilt), 0., -6. * std::sin(sample_tilt));
        const Vec3d rim_y(0., 6., 0.);
        const auto sample = circle_from_three_points(sample_center + rim_x, sample_center + rim_y, sample_center - rim_x);
        require(sample.has_value(), "fit the tilted sample from points on its rim");
        const auto sample_result = compare_circles(*reference, *sample);
        const auto sample_reversed = compare_circles(*sample, *reference);
        require(sample_result.delta.isApprox(sample_center) && sample_reversed.delta.isApprox(-sample_center) &&
            close(sample_result.center_distance, std::sqrt(804.)) &&
            close(sample_result.normal_angle, sample_tilt) && close(sample_reversed.normal_angle, sample_tilt),
            "separate signed world-axis dimensions from the winding-independent normal angle");
        require(!circle_from_three_points({0, 0, 0}, {1, 0, 0}, {2, 0, 0}), "reject collinear picks");
        const Vec3d above_center(0., 0., 12.);
        const auto axial = get_measurement(SurfaceFeature(above_center), *reference).distance_strict;
        require(axial && close(axial->dist, 13.) && axial->from.isApprox(above_center) &&
            close(axial->to.norm(), 5.) && close(axial->to.z(), 0.), "include axial height in point-to-rim distance");
        const SurfaceFeature offset_rim(SurfaceFeatureType::Circle, {6, 0, 8}, {0, 0, -1}, std::nullopt, 5.);
        const auto rim_gap = get_measurement(*reference, offset_rim).distance_infinite;
        require(rim_gap && close(rim_gap->dist, 8.) && close(rim_gap->from.norm(), 5.) &&
            close((rim_gap->to - Vec3d(6, 0, 8)).norm(), 5.) && (rim_gap->to - rim_gap->from).isApprox(Vec3d(0, 0, 8)) &&
            close(compare_circles(*reference, offset_rim).center_distance, 10.), "distinguish overlapping rim projections from center distance");

        const SurfaceFeature horizontal(SurfaceFeatureType::Edge, {-4, 0, 0}, {4, 0, 0});
        const SurfaceFeature skew(SurfaceFeatureType::Edge, {1, -2, 3}, {1, 5, 3});
        const auto nearest = get_measurement(horizontal, skew).distance_infinite;
        require(nearest && close(nearest->dist, 3.) && nearest->from.isApprox(Vec3d(1, 0, 0)) &&
            nearest->to.isApprox(Vec3d(1, 0, 3)), "measure the common perpendicular inside both edges");
        const SurfaceFeature crossing(SurfaceFeatureType::Edge, {1, -2, 0}, {1, 5, 0});
        require(close(get_measurement(horizontal, crossing).distance_infinite->dist, 0.), "crossing edges have zero separation");
        const SurfaceFeature beyond_end(SurfaceFeatureType::Edge, {7, -2, 0}, {7, 5, 0});
        require(close(get_measurement(horizontal, beyond_end).distance_infinite->dist, 3.),
            "an intersection on an extension does not shorten the distance between finite edges");
        const auto point_edge = get_measurement(SurfaceFeature(Vec3d(7, 4, 0)), horizontal);
        require(close(point_edge.distance_infinite->dist, 4.) && close(point_edge.distance_strict->dist, 5.),
            "point-to-line projection and point-to-segment distance remain distinct");
        const SurfaceFeature reversed(SurfaceFeatureType::Edge, {3, 2, 0}, {1, 2, 0});
        const SurfaceFeature unit(SurfaceFeatureType::Edge, {0, 0, 0}, {1, 0, 0});
        const SurfaceFeature diagonal(SurfaceFeatureType::Edge, {0, 0, 0}, {1, 1, 0});
        require(are_parallel(horizontal.get_edge(), reversed.get_edge()) &&
            !are_parallel(unit.get_edge(), diagonal.get_edge()),
            "parallelism is independent of edge length and winding");

        indexed_triangle_set patch;
        patch.vertices = {{0, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0}};
        patch.indices = {{0, 1, 2}, {0, 2, 3}};
        const Measuring measuring(patch, true);
        const auto plane = measuring.get_plane(1);
        require(plane && measuring.get_plane_triangle_indices(std::get<0>(plane->get_plane())).size() == 2 &&
            !measuring.get_plane(2), "reuse the full coplanar patch");
        const Measuring open_patch(patch);
        const auto fallback = open_patch.get_feature(0, {1, 1, 0});
        require(fallback && fallback->get_type() == SurfaceFeatureType::Plane &&
            std::get<2>(fallback->get_plane()).allFinite(), "keep a finite plane anchor when no closed border is available");
        patch.vertices.emplace_back(1, 1, 0);
        patch.indices = {{0, 1, 4}, {1, 2, 4}, {2, 3, 4}, {3, 0, 4}};
        const Measuring fan(patch, true);
        require(fan.get_num_of_planes() == 1 && fan.get_plane_triangle_indices(0) == std::vector<int>{0, 1, 2, 3},
            "visit each facet once when coplanar neighbors form a cycle");

        // Subdivided straight edge crossing the first border vertex must merge into one full edge.
        indexed_triangle_set split_edge_rect;
        split_edge_rect.vertices = {{1, 0, 0}, {2, 0, 0}, {2, 2, 0}, {0, 2, 0}, {0, 0, 0}};
        split_edge_rect.indices = {{0, 1, 2}, {0, 2, 3}, {4, 0, 3}};
        const Measuring split_measuring(split_edge_rect, true);
        const auto& rect_features = split_measuring.get_plane_features(0);
        int edge_count = 0;
        for (const auto& feat : rect_features)
            if (feat.get_type() == SurfaceFeatureType::Edge)
                ++edge_count;
        require(edge_count == 4, "merge collinear border segments across the loop start vertex");
        const auto measure = [&](const Vec3d& point) {
            return get_measurement(SurfaceFeature(point), *plane).distance_infinite.value();
        };
        const auto first = measure({5, 6, 3.2});
        const auto second = measure({5, 8, -4.});
        require(close(first.dist, 3.2) && first.to.isApprox(Vec3d(5, 6, 0)) &&
            close(second.dist, 4.), "reuse the same datum, including when the projection lands outside the face");

        require(close(overhang_slope({0, 0, -1}).value(), 0.) &&
            close(overhang_slope({2, 0, -2}).value(), PI / 4.) &&
            close(overhang_slope({1, 0, -0.00001}).value(), std::atan2(1., 0.00001)) &&
            !overhang_slope(Vec3d::UnitX()) && !overhang_slope(Vec3d::UnitZ()) &&
            !overhang_slope(Vec3d::Zero()), "use support settings' slope convention on downward facets");
        TriangleMesh transformed(patch);
        Transform3d pose = Transform3d::Identity();
        pose.linear() = Eigen::AngleAxisd(PI * 0.75, Vec3d::UnitY()).toRotationMatrix() *
            Vec3d(-2., 3., 0.5).asDiagonal();
        transformed.transform(pose, true);
        const auto& vertices = transformed.its.vertices;
        const Vec3i& face = transformed.its.indices.front();
        const Vec3d world_normal = (vertices[face[1]] - vertices[face[0]]).cast<double>().cross(
            (vertices[face[2]] - vertices[face[0]]).cast<double>());
        require(close(overhang_slope(world_normal).value(), PI / 4.), "derive the slope in world space with mirrored winding");

        using ProjectRelease::parse_version;
        const auto local = parse_version("2.9.7.13");
        const auto old = parse_version("v2.9.7.12-three-point-circle");
        const auto update = parse_version("v2.9.7.14-three-point-circle");
        require(local && old && update && *old < *local && *update > *local, "compare all four version components");
        require(parse_version("v2.9.7.13") == local, "plain release tag matches the local version");
        require(!parse_version("2.9.7") && !parse_version("v2.9.7.14-alpha") &&
            !parse_version("v2.9.7.14.") && !parse_version("2.9.7.99999999999999999"),
            "reject upstream, prerelease and malformed versions");

        std::cout << "Measurement reference and slope checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
