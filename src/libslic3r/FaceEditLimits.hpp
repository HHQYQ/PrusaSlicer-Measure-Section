///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#pragma once
#include "MeshFaceEdit.hpp"
#include "libslic3r.h"
#include <algorithm>
#include <cmath>
#include <limits>
#include <set>

namespace Slic3r::MeshFaceEdit {
// First angle at which a neighboring plane becomes parallel or a
// boundary corner on a supporting patch is crossed.
inline std::pair<double, double> rotation_limits(const Analysis &data, int selected, const std::array<int, 2> &edge)
{
    const auto &a = *data.geometry;
    const auto &loops = data.patches[selected].loops;
    if (loops.size() != 1) return {0., 0.};
    const Vec3 origin = a.mesh.vertices[edge[0]];
    const Vec3 axis = (a.mesh.vertices[edge[1]] - origin).normalized();
    const Vec3 n = a.patch_normals[selected], tangent = axis.cross(n);
    double lo = -180., hi = 180.;
    const auto bound = [&](double angle) {
        double positive = std::fmod(angle * 180. / PI + 180., 180.);
        if (positive > 1.e-6 && positive < 180. - 1.e-6) {
            hi = std::min(hi, positive);
            lo = std::max(lo, positive - 180.);
        }
    };
    std::set<int> supports;
    for (const auto &e : loops.front())
        supports.insert(a.face_patch[e.outside]);
    for (int id : supports) {
        const auto &other = a.patch_normals[id];
        if (std::abs(axis.dot(other)) < 1.e-6)
            bound(std::atan2(other.dot(tangent), other.dot(n)));
        for (const auto &loop : data.patches[id].loops)
            for (const auto &e : loop) {
                const Vec3 d = a.mesh.vertices[e.from] - origin;
                if (std::abs(n.dot(d)) > 4. * a.tolerance)
                    bound(std::atan2(-n.dot(d), tangent.dot(d)));
            }
    }
    return {std::min(0., lo + .001), std::max(0., hi - .001)};
}

// The opening contours bound a single-stage bore in its own plane.
// A moving center first touches either a segment interior or an endpoint.
inline std::pair<double, double> opening_limits(const Analysis &data, const Hole &hole,
    bool move, Vec3 direction)
{
    const auto &a = *data.geometry;
    const auto in_hole_plane = [](const Vec3 &v, const Vec3 &n) -> Vec3 { return v - v.dot(n) * n; };
    const double margin = 4. * a.tolerance;
    const double radius = .5 * hole.diameters.front() + margin;
    double lo = move ? -std::numeric_limits<double>::infinity() : margin;
    double hi = std::numeric_limits<double>::infinity();
    direction -= direction.dot(hole.axis) * hole.axis;
    if (move && direction.norm() < 1.e-8)
        return {lo, hi};
    if (move) direction.normalize();
    const Vec3 side = hole.axis.cross(direction);
    const auto limit = [&](double x) {
        if (x < 0.) lo = std::max(lo, x);
        else hi = std::min(hi, x);
    };
    for (int patch : hole.openings) {
        for (const auto &loop : data.patches[patch].loops) {
            if (loop.empty() || std::find(hole.faces.begin(), hole.faces.end(), loop.front().outside) != hole.faces.end())
                continue;
            for (const auto &e : loop) {
                const Vec3 p = in_hole_plane(a.mesh.vertices[e.from] - hole.center, hole.axis);
                const Vec3 d = in_hole_plane(a.mesh.vertices[e.to] - a.mesh.vertices[e.from], hole.axis);
                const double len2 = d.squaredNorm();
                if (len2 <= 1.e-18) continue;
                if (!move) {
                    const double dist = (p + std::clamp(-p.dot(d) / len2, 0., 1.) * d).norm();
                    hi = std::min(hi, 2. * (dist - margin));
                    continue;
                }
                const double y = side.dot(p);
                if (std::abs(y) <= radius) {
                    const double dx = std::sqrt(std::max(0., radius * radius - y * y));
                    limit(direction.dot(p) - dx);
                    limit(direction.dot(p) + dx);
                }
                const Vec3 n = hole.axis.cross(d).normalized();
                if (std::abs(n.dot(direction)) < 1.e-10) continue;
                for (double offset : {-radius, radius}) {
                    const double x = (n.dot(p) + offset) / n.dot(direction);
                    const double t = (x * direction - p).dot(d) / len2;
                    if (t >= 0. && t <= 1.) limit(x);
                }
            }
        }
    }
    return {lo, hi};
}

}
