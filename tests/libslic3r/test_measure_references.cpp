///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "libslic3r/ProjectRelease.hpp"
#include "libslic3r/Measure.hpp"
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

int main()
{
    try {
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
