///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "libslic3r/MeshEdgeFinish.hpp"
#ifdef EDGE_FINISH_TEST_PRINT_CONFIG
#include "libslic3r/Flow.hpp"
#include "libslic3r/PrintConfig.hpp"
#endif

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <functional>
#include <iostream>
#include <map>
#include <set>
#include <stdexcept>

namespace {
using namespace Slic3r::MeshEdgeFinish;

constexpr double pi = 3.14159265358979323846;
const auto never_cancel = [] { return false; };

void check(bool ok, const char *message)
{
    if (!ok)
        throw std::runtime_error(message);
}

void quad(indexed_triangle_set &mesh, int a, int b, int c, int d)
{
    mesh.indices.emplace_back(a, b, c);
    mesh.indices.emplace_back(a, c, d);
}

indexed_triangle_set prism(const std::vector<Eigen::Vector2f> &profile)
{
    indexed_triangle_set mesh;
    const int n = int(profile.size());
    for (float z : {0.f, 10.f, 20.f})
        for (const auto &p : profile)
            mesh.vertices.emplace_back(p.x(), p.y(), z);
    for (int i = 0; i < n; ++i) {
        const int j = (i + 1) % n;
        quad(mesh, i, j, n + j, n + i);
        quad(mesh, n + i, n + j, 2 * n + j, 2 * n + i);
    }
    for (int i = 1; i + 1 < n; ++i) {
        mesh.indices.emplace_back(0, i + 1, i);
        mesh.indices.emplace_back(2 * n, 2 * n + i, 2 * n + i + 1);
    }
    return mesh;
}

indexed_triangle_set plate(int n, bool through)
{
    indexed_triangle_set mesh;
    for (int ring = 0; ring < 4; ++ring)
        for (int i = 0; i < n; ++i) {
            const double t = 2. * pi * i / n;
            const double x = std::cos(t), y = std::sin(t);
            const double r = ring < 2 ? 16. / std::max(std::abs(x), std::abs(y)) : 5.;
            mesh.vertices.emplace_back(float(r * x), float(r * y), ring == 0 ? 0.f : ring == 3 ? (through ? 0.f : 2.f) : 6.f);
        }
    for (int i = 0; i < n; ++i) {
        const int j = (i + 1) % n;
        quad(mesh, i, j, n + j, n + i);
        quad(mesh, n + i, n + j, 2 * n + j, 2 * n + i);
        quad(mesh, 2 * n + i, 2 * n + j, 3 * n + j, 3 * n + i);
        if (through)
            quad(mesh, j, i, 3 * n + i, 3 * n + j);
    }
    if (!through)
        for (int i = 1; i + 1 < n; ++i) {
            mesh.indices.emplace_back(3 * n, 3 * n + i, 3 * n + i + 1);
        }
    if (!through) {
        const int center = int(mesh.vertices.size());
        mesh.vertices.emplace_back(0.f, 0.f, 0.f);
        for (int i = 0; i < n; ++i)
            mesh.indices.emplace_back(center, (i + 1) % n, i);
    }
    return mesh;
}

std::vector<size_t> rims(const Analysis &a)
{
    std::vector<size_t> ids;
    for (size_t i = 0; i < a.edges.size(); ++i)
        if (a.edges[i].kind == Kind::Rim)
            ids.push_back(i);
    return ids;
}

size_t upright_at(const Analysis &a, double x, double y)
{
    for (size_t i = 0; i < a.edges.size(); ++i) {
        const Edge &e = a.edges[i];
        const Vec3 p = a.mesh.vertices[e.corners.front()], q = a.mesh.vertices[e.corners.back()];
        if (e.kind == Kind::Straight && std::abs(p.x() - x) < 1e-6 && std::abs(p.y() - y) < 1e-6 &&
            (p - q).head<2>().norm() < 1e-6 && std::abs(p.z() - q.z()) > 19.)
            return i;
    }
    throw std::runtime_error("missing vertical straight edge");
}

void check_geometry()
{
    const auto box = prism({{0.f, 0.f}, {40.f, 0.f}, {40.f, 30.f}, {0.f, 30.f}});
    const auto a = analyze(box, Eigen::Matrix3d::Identity(), never_cancel);
    check(a && a->edges.size() == 12, "box must have 12 edges despite triangle diagonals and subdivisions");
    const size_t first = upright_at(*a, 0., 0.);
    check(a->edges[first].segments.size() == 2, "two collinear mesh segments must be one edge");
    check(points_span_edge(*a, first, {{0., 0., 4.}, {0., 0., 16.}}), "spaced points on straight edge");
    check(!points_span_edge(*a, first, {{0., 0., 4.}, {0., 0., 4.1}}), "reject near-duplicate points");
    check(std::abs(limits(*a, {first}, Operation::Fillet).maximum - 30.) < 0.001, "box setback limit");
    const auto skew = prism({{0.f, 0.f}, {3.f, 0.f}, {1.5f, float(1.5 * std::sqrt(3.))}});
    const auto skew_a = analyze(skew, Eigen::Matrix3d::Identity(), never_cancel);
    check(skew_a && std::abs(skew_a->edges[upright_at(*skew_a, 0., 0.)].angle - pi / 3.) < 1e-6, "acute corner angle");
    const auto wire = analyze(plate(24, true), Eigen::Matrix3d::Identity(), never_cancel);
    check(wire && rims(*wire).size() == 2, "24-segment through hole has independently selectable rims");
    const auto ids = rims(*wire);
    const Limits paired_limit = limits(*wire, ids, Operation::Fillet);
    check(std::abs(paired_limit.maximum - 3.) < 0.001 && paired_limit.other_edge == ids.front(),
        "paired rims share the usable bore depth and report both edges");
    const auto &rim = wire->edges[ids.front()];
    check(points_span_edge(*wire, ids.front(), {wire->mesh.vertices[rim.corners[0]], wire->mesh.vertices[rim.corners[8]],
        wire->mesh.vertices[rim.corners[16]]}), "three separated points on a hole");
    check(!points_span_edge(*wire, ids.front(), {wire->mesh.vertices[rim.corners[0]], wire->mesh.vertices[rim.corners[1]],
        wire->mesh.vertices[rim.corners[2]]}), "reject neighboring samples within a short arc");
    const auto blind = analyze(plate(64, false), Eigen::Matrix3d::Identity(), never_cancel);
    check(blind && rims(*blind).size() == 1, "blind hole floor is not an opening");
    check(std::abs(limits(*blind, rims(*blind), Operation::Chamfer).maximum - 4.) < 0.001, "blind hole axial limit");
    const auto hex = analyze(plate(6, true), Eigen::Matrix3d::Identity(), never_cancel);
    check(hex && rims(*hex).empty(), "reject hexagon despite exact circumcircle");
    const Eigen::Matrix3d stretch = Eigen::Vector3d(1., 2., 1.).asDiagonal();
    const auto ellipse = analyze(plate(64, true), stretch, never_cancel);
    check(ellipse && rims(*ellipse).empty(), "reject physically elliptical hole after scaling");
    const Eigen::Matrix3d reflected = Eigen::Vector3d(-2., 2., 1.).asDiagonal();
    const auto mirror = analyze(box, reflected, never_cancel);
    check(mirror && mirror->mirrored && std::abs(limits(*mirror, {upright_at(*mirror, 0., 0.)}, Operation::Chamfer).maximum - 60.) < 0.001,
        "mirrored scaled coordinates use actual printing dimensions");
    auto open = box;
    open.indices.pop_back();
    check(!analyze(open, Eigen::Matrix3d::Identity(), never_cancel), "reject open mesh");
}

#ifndef EDGE_FINISH_GEOMETRY_ONLY
double volume(const indexed_triangle_set &mesh)
{
    double sum = 0.;
    for (const auto &f : mesh.indices) {
        const Vec3 a = mesh.vertices[f[0]].cast<double>(), b = mesh.vertices[f[1]].cast<double>(), c = mesh.vertices[f[2]].cast<double>();
        sum += a.dot(b.cross(c));
    }
    return sum / 6.;
}

double bore(const indexed_triangle_set &mesh, double z)
{
    const Vec3 origin(0., 0.321, z);
    double first = std::numeric_limits<double>::infinity();
    for (const auto &f : mesh.indices) {
        const Vec3 a = mesh.vertices[f[0]].cast<double>(), u = mesh.vertices[f[1]].cast<double>() - a,
            v = mesh.vertices[f[2]].cast<double>() - a;
        const Vec3 normal = u.cross(v);
        if (std::abs(normal.x()) < 1e-10)
            continue;
        const double x = normal.dot(a - origin) / normal.x();
        if (x <= 0. || x >= first)
            continue;
        const Vec3 disp = origin + x * Vec3::UnitX() - a;
        const double s = disp.cross(v).dot(normal) / normal.squaredNorm();
        const double t = u.cross(disp).dot(normal) / normal.squaredNorm();
        if (s >= -1e-9 && t >= -1e-9 && s + t <= 1. + 1e-9)
            first = x;
    }
    return first;
}

Result require_finish(const Analysis &a, const std::vector<size_t> &edges, Operation op, double size, double ref = 0.)
{
    Result result = finish(a, edges, op, size, ref, never_cancel);
    if (result.error != Error::None)
        throw std::runtime_error("unexpected machining failure " + std::to_string(int(result.error)) + " on edge " + std::to_string(result.edge));
    return result;
}

void check_booleans()
{
    std::vector<Eigen::Vector2f> circle;
    for (int i = 0; i < 32; ++i)
        circle.emplace_back(float(5. * std::cos(i * pi / 16.)), float(5. * std::sin(i * pi / 16.)));
    const auto cylinder = analyze(prism(circle), Eigen::Matrix3d::Identity(), never_cancel);
    check(cylinder && rims(*cylinder).size() == 2, "recognize both exterior cylinder rims");
    const auto outside = rims(*cylinder);
    check(limits(*cylinder, outside, Operation::Fillet).maximum < 5., "outer fillet cannot cross the axis");
    const auto rounded = finish(*cylinder, outside, Operation::Fillet, 0.6, 0.45, never_cancel);
    check(rounded.error == Error::None && valid_edited_mesh(rounded.mesh, cylinder->euler),
        "paired outer fillets produce a closed cylinder");
    const auto stretched = analyze(prism(circle), Eigen::Vector3d(2., 1., 1.).asDiagonal().toDenseMatrix(), never_cancel);
    check(stretched && rims(*stretched).empty(), "reject elliptical outer rim");
    auto washer_mesh = plate(64, true);
    for (size_t i = 0; i < washer_mesh.vertices.size(); ++i) {
        auto &p = washer_mesh.vertices[i];
        p.head<2>() = p.head<2>().normalized() * (i < 128 ? 15.f : 6.f);
        if (p.z() > 0.f)
            p.z() = 8.f;
    }
    const auto washer = analyze(washer_mesh, Eigen::Matrix3d::Identity(), never_cancel);
    check(washer && rims(*washer).size() == 4, "washer has four independent circular edges");
    std::vector<size_t> top_rims;
    for (size_t id : rims(*washer))
        if (washer->edges[id].normal.z() > 0.99)
            top_rims.push_back(id);
    check(top_rims.size() == 2 && washer->edges[top_rims[0]].outer_rim != washer->edges[top_rims[1]].outer_rim,
        "distinguish concentric inner and outer rims");
    const auto pair = finish(*washer, top_rims, Operation::Fillet, 0.6, 0.45, never_cancel);
    check(pair.error == Error::None && valid_edited_mesh(pair.mesh, washer->euler),
        "inner and outer fillets preserve the through hole");
    std::reverse(top_rims.begin(), top_rims.end());
    const auto reversed = finish(*washer, top_rims, Operation::Fillet, 0.6, 0.45, never_cancel);
    check(reversed.error == Error::None && valid_edited_mesh(reversed.mesh, washer->euler),
        "concentric fillets also work in reverse selection order");
    const auto box = prism({{0.f, 0.f}, {40.f, 0.f}, {40.f, 30.f}, {0.f, 30.f}});
    const auto a = analyze(box, Eigen::Matrix3d::Identity(), never_cancel);
    const size_t first = upright_at(*a, 0., 0.), opposite = upright_at(*a, 40., 30.);
    const auto chamfer = require_finish(*a, {first, opposite}, Operation::Chamfer, 2.);
    check(std::abs(volume(box) - volume(chamfer.mesh) - 80.) < 0.001, "two 2 mm chamfers remove two known triangular prisms");
    for (const auto &input : {box, plate(64, true)}) {
        const auto solid = analyze(input, Eigen::Matrix3d::Identity(), never_cancel);
        const bool is_box = input.indices.size() == box.indices.size();
        const double top_z = is_box ? 20. : 6.;
        std::vector<size_t> perimeter;
        for (size_t i = 0; i < solid->edges.size(); ++i) {
            const Edge &edge = solid->edges[i];
            if (edge.kind == Kind::Straight && std::all_of(edge.corners.begin(), edge.corners.end(), [&](int corner) {
                return std::abs(solid->mesh.vertices[corner].z() + solid->local_origin.z() - top_z) < 1e-6;
            }))
                perimeter.push_back(i);
        }
        check(perimeter.size() == 4, "rectangular top has four straight edges");
        const double size = is_box ? 2. : 0.5;
        check(limits(*solid, perimeter, Operation::Chamfer).planar_joints.size() == 4, "allow four chamfer miters on one face");
        check(limits(*solid, perimeter, Operation::Fillet).planar_joints.size() == 4, "allow four fillet miters on one face");
        if (is_box) {
            auto three_way_corner = perimeter;
            three_way_corner.push_back(first);
            check(limits(*solid, three_way_corner, Operation::Chamfer).error == Error::Adjacent,
                "reject a triple chamfer at one corner");
            check(limits(*solid, three_way_corner, Operation::Fillet).error == Error::Adjacent,
                "reject a triple fillet at one corner");
        }
        auto batch = require_finish(*solid, perimeter, Operation::Chamfer, size);
        const double removed = (is_box ? 70. : 64.) * size * size - (4. / 3.) * size * size * size;
        check(std::abs(volume(input) - volume(batch.mesh) - removed) < 0.003, "perimeter chamfers meet in equal-setback miters");
        check(batch.cut_faces.size() == batch.mesh.indices.size() &&
            std::find(batch.cut_faces.begin(), batch.cut_faces.end(), true) != batch.cut_faces.end() &&
            std::find(batch.cut_faces.begin(), batch.cut_faces.end(), false) != batch.cut_faces.end(),
            "chamfer triangles and retained faces are tagged separately");
        double differently_shaded_area = 0.;
        for (size_t f = 0; f < batch.mesh.indices.size(); ++f) {
            const auto &triangle = batch.mesh.indices[f];
            const auto &p = batch.mesh.vertices[triangle[0]];
            const Vec3 twice_area = (batch.mesh.vertices[triangle[1]] - p).cast<double>()
                .cross((batch.mesh.vertices[triangle[2]] - p).cast<double>());
            const Vec3 n = twice_area.normalized();
            const bool is_miter = std::abs(n.z()) > 1e-5 && n.head<2>().norm() > 1e-5;
            if (batch.cut_faces[f] != is_miter)
                differently_shaded_area += 0.5 * twice_area.norm();
        }
        // Very small corner triangles can change normal when their vertices round to float.
        if (differently_shaded_area >= 0.001)
            throw std::runtime_error("perimeter preview color disagrees with the chamfer area by " + std::to_string(differently_shaded_area));
        const auto rounded = require_finish(*solid, perimeter, Operation::Fillet, size);
        const double lengths = 2. * (is_box ? 70. : 64.);
        const double exact_removed = lengths * size * size * (1. - pi / 4.) - 4. * size * size * size * (5. / 3. - pi / 2.);
        const double rounded_removed = volume(input) - volume(rounded.mesh);
        check(rounded_removed >= exact_removed - 0.001 && rounded_removed <= exact_removed + lengths * size * 0.02,
            "four radius profiles meet at miters within the tessellation tolerance");
        check(std::find(rounded.cut_faces.begin(), rounded.cut_faces.end(), true) != rounded.cut_faces.end(),
            "mark the four fillet bands for preview");
        if (!is_box) {
            for (auto part : {input, batch.mesh}) {
                const auto setup = analyze(part, Eigen::Matrix3d::Identity(), never_cancel);
                const auto bottom = std::find_if(setup->edges.begin(), setup->edges.end(), [&](const Edge &edge) {
                    return edge.kind == Kind::Straight && std::all_of(edge.corners.begin(), edge.corners.end(), [&](int v) {
                        return std::abs(setup->mesh.vertices[v].z() + setup->local_origin.z()) < 1e-6;
                    });
                });
                check(bottom != setup->edges.end(), "recognize the bottom outer edge after machining the top");
                const auto cut = require_finish(*setup, {size_t(bottom - setup->edges.begin())}, Operation::Fillet, 2., 0.42);
                const double removed = volume(part) - volume(cut.mesh);
                const double exact_removed = 32. * 4. * (1. - pi / 4.);
                check(removed >= exact_removed - 0.001 && removed <= exact_removed + 32. * 2. * 0.02,
                    "store the requested 2 mm single-edge radius as a solid");
                check(std::abs(bore(cut.mesh, 3.25) - bore(part, 3.25)) < 1e-5, "single-edge repair preserves the bore");
            }
        }
    }
    const auto fillet = require_finish(*a, {first}, Operation::Fillet, 2.);
    check(std::abs(volume(box) - volume(fillet.mesh) - 80. * (1. - pi / 4.)) < 0.7, "straight round matches a 2 mm radius");
    const Eigen::Matrix3d rotation = Eigen::AngleAxisd(0.43, Eigen::Vector3d(1., 2., 3.).normalized()).toRotationMatrix();
    const Eigen::Matrix3d pose = rotation * Eigen::Vector3d(-2., 2., 1.).asDiagonal();
    const auto posed_box = analyze(box, pose, never_cancel);
    const auto vertical = std::find_if(posed_box->edges.begin(), posed_box->edges.end(), [&](const Edge &e) {
        return e.kind == Kind::Straight && e.segments.size() == 2 &&
            (posed_box->mesh.vertices[e.corners[0]].norm() < 1e-8 || posed_box->mesh.vertices[e.corners[1]].norm() < 1e-8);
    });
    check(vertical != posed_box->edges.end(), "rotated reflected straight edge");
    const auto posed_cut = require_finish(*posed_box, {size_t(vertical - posed_box->edges.begin())}, Operation::Chamfer, 2.);
    check(std::abs(volume(box) - volume(posed_cut.mesh) - 10.) < 0.003, "2 mm remains 2 mm in rotated scaled mirrored instance");
    for (double s : {0., -1., std::numeric_limits<double>::infinity(), std::numeric_limits<double>::quiet_NaN()})
        check(finish(*a, {first}, Operation::Chamfer, s, 0., never_cancel).error == Error::InvalidSize, "reject invalid size");
    const double limit = limits(*a, {first}, Operation::Chamfer).maximum;
    const double near_limit = limit - 5. * a->tolerance;
    const auto large = require_finish(*a, {first}, Operation::Chamfer, near_limit);
    check(std::abs(volume(box) - volume(large.mesh) - 10. * near_limit * near_limit) < 0.01,
        "a legal cut just below the upper limit uses its submitted size");
    check(finish(*a, {first}, Operation::Chamfer, limit + a->tolerance, 0., never_cancel).error == Error::TooLarge,
        "reject a size just above the limit");
    check(finish(*a, {first}, Operation::Chamfer, 30., 0., never_cancel).error == Error::TooLarge, "reject protected wall width");
    check(finish(*a, {first, first}, Operation::Chamfer, 1., 0., never_cancel).error == Error::Adjacent, "reject intersecting selection");
    check(finish(*a, {first}, Operation::Chamfer, 1., 0., [] { return true; }).error == Error::Cancelled, "cancel without result");
    const auto small = analyze(prism({{0.f, 0.f}, {6.f, 0.f}, {6.f, 6.f}, {0.f, 6.f}}), Eigen::Matrix3d::Identity(), never_cancel);
    check(finish(*small, {upright_at(*small, 0., 0.), upright_at(*small, 6., 0.)}, Operation::Chamfer, 3.2, 0., never_cancel).error == Error::Overlap,
        "reject intersecting cuts on edges that do not share endpoints");
    for (bool through : {false, true})
        for (int segments : {24, 64}) {
            const auto input = plate(segments, through);
            const auto ring = analyze(input, Eigen::Matrix3d::Identity(), never_cancel);
            const auto picks = rims(*ring);
            for (Operation op : {Operation::Chamfer, Operation::Fillet}) {
                const Result edited = require_finish(*ring, picks, op, 1.);
                check(std::find(edited.cut_faces.begin(), edited.cut_faces.end(), true) != edited.cut_faces.end(),
                    "tag the hole chamfer or fillet band");
                check(volume(edited.mesh) < volume(input), "hole treatment removes material");
                check(std::abs(bore(edited.mesh, 3.25) - bore(input, 3.25)) < 1e-5, "the bore outside the cut stays the original polygon");
                check(bore(edited.mesh, 5.95) > bore(input, 5.95) + 0.5, "hole mouth widens");
            }
        }
    const auto blind = analyze(plate(64, false), Eigen::Matrix3d::Identity(), never_cancel);
    const auto soft = require_finish(*blind, rims(*blind), Operation::Chamfer, 3.8, 0.42);
    check(soft.thin_wall, "thin material gives a warning without blocking Apply");
    const auto tilted_input = plate(32, true);
    const auto tilted = analyze(tilted_input, rotation, never_cancel);
    check(tilted && rims(*tilted).size() == 2, "a rotated hole retains its two rims");
    const auto tilted_round = require_finish(*tilted, rims(*tilted), Operation::Fillet, 1.);
    check(std::abs(bore(tilted_round.mesh, 3.25) - bore(tilted_input, 3.25)) < 1e-5, "rotated rim does not change lower bore");
}
#endif

indexed_triangle_set make_voxel_solid(const std::vector<float> &xs, const std::vector<float> &ys,
    const std::vector<float> &zs, const std::function<bool(int, int, int)> &occupied)
{
    const int nx = int(xs.size()), ny = int(ys.size()), nz = int(zs.size());
    indexed_triangle_set raw;
    auto vid = [&](int ix, int iy, int iz) { return (iz * ny + iy) * nx + ix; };
    std::vector<int> remap(size_t(nx * ny * nz), -1);
    auto get_v = [&](int ix, int iy, int iz) {
        const int id = vid(ix, iy, iz);
        if (remap[id] < 0) {
            remap[id] = int(raw.vertices.size());
            raw.vertices.emplace_back(xs[ix], ys[iy], zs[iz]);
        }
        return remap[id];
    };
    for (int iz = 0; iz + 1 < nz; ++iz)
        for (int iy = 0; iy + 1 < ny; ++iy)
            for (int ix = 0; ix + 1 < nx; ++ix) {
                if (!occupied(ix, iy, iz))
                    continue;
                if (iz == 0 || !occupied(ix, iy, iz - 1))
                    quad(raw, get_v(ix, iy, iz), get_v(ix, iy + 1, iz), get_v(ix + 1, iy + 1, iz), get_v(ix + 1, iy, iz));
                if (iz + 2 == nz || !occupied(ix, iy, iz + 1))
                    quad(raw, get_v(ix, iy, iz + 1), get_v(ix + 1, iy, iz + 1), get_v(ix + 1, iy + 1, iz + 1), get_v(ix, iy + 1, iz + 1));
                if (iy == 0 || !occupied(ix, iy - 1, iz))
                    quad(raw, get_v(ix, iy, iz), get_v(ix + 1, iy, iz), get_v(ix + 1, iy, iz + 1), get_v(ix, iy, iz + 1));
                if (iy + 2 == ny || !occupied(ix, iy + 1, iz))
                    quad(raw, get_v(ix + 1, iy + 1, iz), get_v(ix, iy + 1, iz), get_v(ix, iy + 1, iz + 1), get_v(ix + 1, iy + 1, iz + 1));
                if (ix == 0 || !occupied(ix - 1, iy, iz))
                    quad(raw, get_v(ix, iy + 1, iz), get_v(ix, iy, iz), get_v(ix, iy, iz + 1), get_v(ix, iy + 1, iz + 1));
                if (ix + 2 == nx || !occupied(ix + 1, iy, iz))
                    quad(raw, get_v(ix + 1, iy, iz), get_v(ix + 1, iy + 1, iz), get_v(ix + 1, iy + 1, iz + 1), get_v(ix + 1, iy, iz + 1));
            }
    return raw;
}

indexed_triangle_set multi_hole_plate_d3(int n, int count)
{
    auto tile = plate(n, true);
    for (int i = 2 * n; i < 4 * n; ++i) {
        tile.vertices[i].x() *= 0.3f;
        tile.vertices[i].y() *= 0.3f;
    }
    if (count <= 1)
        return tile;
    indexed_triangle_set mesh;
    std::map<std::array<int, 3>, int> verts;
    for (int i = 0; i < count; ++i) {
        for (const auto &t : tile.indices) {
            auto at = [&](float x) {
                for (int j = 0; j < 3; ++j)
                    if (std::abs(tile.vertices[t[j]].x() - x) > 1e-5f)
                        return false;
                return true;
            };
            if ((i > 0 && at(-16.f)) || (i + 1 < count && at(16.f)))
                continue;
            stl_triangle_vertex_indices out;
            for (int j = 0; j < 3; ++j) {
                auto p = tile.vertices[t[j]];
                p.x() += 32.f * float(i);
                std::array<int, 3> key{
                    int(std::lround(double(p.x()) * 10000.)),
                    int(std::lround(double(p.y()) * 10000.)),
                    int(std::lround(double(p.z()) * 10000.))};
                auto [it, ok] = verts.try_emplace(key, int(mesh.vertices.size()));
                if (ok)
                    mesh.vertices.emplace_back(float(key[0]) / 10000.f, float(key[1]) / 10000.f, float(key[2]) / 10000.f);
                out[j] = it->second;
            }
            mesh.indices.push_back(out);
        }
    }
    return mesh;
}

void check_bed_contact_selection()
{
    using Affine3d = Eigen::Transform<double, 3, Eigen::Affine>;
    using Affine3dDontAlign = Eigen::Transform<double, 3, Eigen::Affine, Eigen::DontAlign>;

    // 1. Flat plate on Z = 0 with circular through-hole (N = 32).
    const auto p32 = plate(32, true);
    const auto a32 = analyze(p32, Eigen::Matrix3d::Identity(), never_cancel);
    check(bool(a32), "analyze N=32 through-hole plate");
    const BedContactSelection flat_sel = analyze_bed_contact_edges(*a32, Affine3d::Identity());
    check(flat_sel.status == BedContactStatus::Ok, "flat plate on Z=0 status Ok");
    check(std::abs(flat_sel.world_min_z) < 1e-6, "flat plate world_min_z == 0");
    check(flat_sel.bed_patches.size() == 1, "flat plate has 1 bed patch");
    check(flat_sel.outer_contour_edges.size() == 4, "flat plate has 4 outer contour bed edges");
    check(flat_sel.inner_hole_rims.size() == 1, "flat plate selects only bottom Z=0 circular hole rim");
    check(flat_sel.inner_cutout_straight_edges.empty(), "flat circular-hole plate has no inner straight cutout edges");
    check(flat_sel.skipped.count_coarse_circle == 0 && flat_sel.skipped.count_non_circular == 0 &&
          flat_sel.skipped.count_limit_zero == 0, "flat N=32 plate skips zero loops");

    // Verify DontAlign Transform3d overload returns identical selection.
    Affine3dDontAlign unaligned_id = Affine3dDontAlign::Identity();
    const BedContactSelection flat_unaligned = analyze_bed_contact_edges(*a32, unaligned_id);
    check(flat_unaligned.status == BedContactStatus::Ok &&
          flat_unaligned.outer_contour_edges == flat_sel.outer_contour_edges &&
          flat_unaligned.inner_hole_rims == flat_sel.inner_hole_rims,
          "DontAlign Transform3d overload matches aligned Affine3d");

    // 2. Rotated + scaled + flipped + mirrored instances (verifying scale is NEVER applied twice!).
    {
        // Upside-down (180 deg around X) + Z scale 2.5 (local z=6 -> -15, shifted +15 to Z=0) + XY rotation + uniform XY scale 1.8.
        Affine3d flipped = Affine3d::Identity();
        const Eigen::Matrix3d rot_z = Eigen::AngleAxisd(0.61, Eigen::Vector3d::UnitZ()).toRotationMatrix();
        const Eigen::Matrix3d flip_x = Eigen::AngleAxisd(pi, Eigen::Vector3d::UnitX()).toRotationMatrix();
        flipped.linear() = rot_z * flip_x * Eigen::Vector3d(1.8, 1.8, 2.5).asDiagonal();
        flipped.translation() = Eigen::Vector3d(42., -19., 15.);
        const auto a_flip = analyze(p32, flipped.linear(), never_cancel);
        check(bool(a_flip), "analyze upside-down scaled rotated plate");
        const BedContactSelection sel_flip = analyze_bed_contact_edges(*a_flip, flipped);
        check(sel_flip.status == BedContactStatus::Ok, "upside-down scaled plate on Z=0 status Ok (no double scale)");
        check(std::abs(sel_flip.world_min_z) < 1e-5, "upside-down scaled plate world_min_z == 0");
        check(sel_flip.outer_contour_edges.size() == 4 && sel_flip.inner_hole_rims.size() == 1,
            "upside-down scaled plate selects former top perimeter and rim now resting on Z=0");

        // Mirrored in X (det = -6 < 0): X * -2.0, Y * 2.0, Z * 1.5, local z=0 sits on Z=0.
        Affine3d mirrored = Affine3d::Identity();
        mirrored.linear() = rot_z * Eigen::Vector3d(-2.0, 2.0, 1.5).asDiagonal();
        mirrored.translation() = Eigen::Vector3d(-30., 55., 0.);
        const auto a_mir = analyze(p32, mirrored.linear(), never_cancel);
        check(a_mir && a_mir->mirrored, "analyze X-mirrored scaled rotated plate");
        const BedContactSelection sel_mir = analyze_bed_contact_edges(*a_mir, mirrored);
        check(sel_mir.status == BedContactStatus::Ok && std::abs(sel_mir.world_min_z) < 1e-5,
            "X-mirrored scaled rotated plate on Z=0 status Ok");
        check(sel_mir.outer_contour_edges.size() == 4 && sel_mir.inner_hole_rims.size() == 1,
            "X-mirrored scaled rotated plate selects 4 outer edges and 1 bottom rim");

        // Mirrored in Z (det = -6 < 0): X * 2.0, Y * 2.0, Z * -1.5 + translated +9.0 so local z=6 sits on Z=0.
        Affine3d mirrored_z = Affine3d::Identity();
        mirrored_z.linear() = rot_z * Eigen::Vector3d(2.0, 2.0, -1.5).asDiagonal();
        mirrored_z.translation() = Eigen::Vector3d(15., -25., 9.0);
        const auto a_mir_z = analyze(p32, mirrored_z.linear(), never_cancel);
        check(a_mir_z && a_mir_z->mirrored, "analyze Z-mirrored scaled rotated plate");
        const BedContactSelection sel_mir_z = analyze_bed_contact_edges(*a_mir_z, mirrored_z);
        check(sel_mir_z.status == BedContactStatus::Ok && std::abs(sel_mir_z.world_min_z) < 1e-5,
            "Z-mirrored scaled rotated plate on Z=0 status Ok");
        check(sel_mir_z.outer_contour_edges.size() == 4 && sel_mir_z.inner_hole_rims.size() == 1,
            "Z-mirrored scaled rotated plate selects former top 4 edges and 1 rim now on Z=0");
    }

    // 3. Square hole cutout + U-tabbed inner cutout: inner straight edges NEVER mixed into outer_contour_edges.
    {
        const auto sq_hole_plate = make_voxel_solid(
            {-20.f, -6.f, 6.f, 20.f},
            {-20.f, -6.f, 6.f, 20.f},
            {0.f, 8.f},
            [](int ix, int iy, int) { return !(ix == 1 && iy == 1); });
        const auto a_sq = analyze(sq_hole_plate, Eigen::Matrix3d::Identity(), never_cancel);
        check(bool(a_sq), "analyze square-hole plate");
        const BedContactSelection sel_sq = analyze_bed_contact_edges(*a_sq, Affine3d::Identity());
        check(sel_sq.status == BedContactStatus::Ok, "square-hole plate status Ok");
        check(sel_sq.outer_contour_edges.size() == 4, "square-hole plate has 4 outer contour edges");
        check(sel_sq.inner_hole_rims.empty(), "square hole is not a circular rim");
        check(sel_sq.inner_cutout_straight_edges.empty(), "concave 4-corner square hole has no standalone straight cutters");
        check(sel_sq.skipped.count_non_circular == 1 && sel_sq.skipped.count_coarse_circle == 0,
            "square hole counted as 1 non-circular skipped bed loop");

        // U-shaped inner cutout with a protruding rectangular tab whose tip edge at y = -2, z = 0 is a selectable straight edge.
        const auto tabbed_cutout_plate = make_voxel_solid(
            {-20.f, -10.f, -4.f, 4.f, 10.f, 20.f},
            {-20.f, -10.f, -2.f, 10.f, 20.f},
            {0.f, 8.f},
            [](int ix, int iy, int) {
                const bool in_upper_slot = (ix >= 1 && ix <= 3 && iy == 2);
                const bool in_side_arms  = ((ix == 1 || ix == 3) && iy == 1);
                return !(in_upper_slot || in_side_arms);
            });
        const auto a_tab = analyze(tabbed_cutout_plate, Eigen::Matrix3d::Identity(), never_cancel);
        check(bool(a_tab), "analyze U-tabbed cutout plate");
        const BedContactSelection sel_tab = analyze_bed_contact_edges(*a_tab, Affine3d::Identity());
        check(sel_tab.status == BedContactStatus::Ok, "U-tabbed cutout plate status Ok");
        check(sel_tab.outer_contour_edges.size() == 4, "U-tabbed cutout plate keeps exactly 4 outer contour edges");
        check(sel_tab.inner_cutout_straight_edges.size() == 1,
            "protruding tab edge inside inner cutout classified into inner_cutout_straight_edges");
        check(std::find(sel_tab.outer_contour_edges.begin(), sel_tab.outer_contour_edges.end(),
                        sel_tab.inner_cutout_straight_edges.front()) == sel_tab.outer_contour_edges.end(),
            "inner cutout straight edge is never mixed into outer_contour_edges");
        check(sel_tab.skipped.count_non_circular == 1, "U-tabbed cutout loop recorded in count_non_circular");
    }

    // 4. Coarse N = 16 circular hole count (single-hole and 4-hole plates).
    {
        const auto p16 = multi_hole_plate_d3(16, 1);
        const auto a16 = analyze(p16, Eigen::Matrix3d::Identity(), never_cancel);
        check(bool(a16), "analyze H1-N16 plate");
        const BedContactSelection sel16 = analyze_bed_contact_edges(*a16, Affine3d::Identity());
        check(sel16.status == BedContactStatus::Ok && sel16.outer_contour_edges.size() == 4 &&
              sel16.inner_hole_rims.empty() && sel16.skipped.count_coarse_circle == 1 &&
              sel16.skipped.count_non_circular == 0,
              "H1-N16 reports 1 skipped coarse circular hole and 4 outer edges");

        const auto h4_16 = multi_hole_plate_d3(16, 4);
        const auto ah4_16 = analyze(h4_16, Eigen::Matrix3d::Identity(), never_cancel);
        check(bool(ah4_16), "analyze H4-N16 plate");
        const BedContactSelection sel4_16 = analyze_bed_contact_edges(*ah4_16, Affine3d::Identity());
        check(sel4_16.status == BedContactStatus::Ok && sel4_16.outer_contour_edges.size() == 4 &&
              sel4_16.inner_hole_rims.empty() && sel4_16.skipped.count_coarse_circle == 4,
              "H4-N16 reports 4 skipped coarse circular holes");
    }

    // 5. Floating above bed & 6. Sinking below bed.
    {
        Affine3d floating = Affine3d::Identity();
        floating.translation() = Eigen::Vector3d(0., 0., 0.25);
        const BedContactSelection sel_float = analyze_bed_contact_edges(*a32, floating);
        check(sel_float.status == BedContactStatus::FloatingAboveBed &&
              std::abs(sel_float.world_min_z - 0.25) < 1e-6 &&
              sel_float.bed_patches.empty() && sel_float.outer_contour_edges.empty() &&
              sel_float.inner_hole_rims.empty(),
              "reject floating part above Z=0 bed");

        Affine3d sinking = Affine3d::Identity();
        sinking.translation() = Eigen::Vector3d(0., 0., -0.15);
        const BedContactSelection sel_sink = analyze_bed_contact_edges(*a32, sinking);
        check(sel_sink.status == BedContactStatus::SinkingBelowBed &&
              std::abs(sel_sink.world_min_z + 0.15) < 1e-6 &&
              sel_sink.bed_patches.empty() && sel_sink.outer_contour_edges.empty() &&
              sel_sink.inner_hole_rims.empty(),
              "reject sinking part below Z=0 bed");
    }

    // 7. 100 mm plate tilted 1 deg (and 0.3 deg!) with low edge touching Z = 0 -> rejected (high end ~1.745 mm / ~0.524 mm).
    {
        const auto long_plate = prism({{0.f, 0.f}, {100.f, 0.f}, {100.f, 30.f}, {0.f, 30.f}});
        for (double deg : {1.0, 0.3}) {
            const double rad = deg * pi / 180.;
            // Rotate around Y by -rad so (x=0, z=0) stays at Z=0 and (x=100, z=0) rises to +100*sin(rad) > 0.
            Affine3d tilt = Affine3d::Identity();
            tilt.linear() = Eigen::AngleAxisd(-rad, Eigen::Vector3d::UnitY()).toRotationMatrix();
            const auto a_tilt = analyze(long_plate, tilt.linear(), never_cancel);
            check(bool(a_tilt), "analyze tilted 100mm plate");
            const BedContactSelection sel_tilt = analyze_bed_contact_edges(*a_tilt, tilt);
            check(sel_tilt.status == BedContactStatus::NoFlatBedFace &&
                  std::abs(sel_tilt.world_min_z) < 1e-5 &&
                  sel_tilt.bed_patches.empty() && sel_tilt.outer_contour_edges.empty(),
                  "reject 100mm plate tilted off Z=0 bed even when low edge touches Z=0");
        }
    }

    // 8. Stepped block with foot on Z = 0 and elevated horizontal step at Z = 2.0 mm.
    {
        const auto stepped = make_voxel_solid(
            {0.f, 12.f, 40.f},
            {0.f, 30.f},
            {0.f, 2.f, 10.f},
            [](int ix, int, int iz) { return !(ix == 1 && iz == 0); });
        const auto a_step = analyze(stepped, Eigen::Matrix3d::Identity(), never_cancel);
        check(bool(a_step), "analyze stepped block");
        const BedContactSelection sel_step = analyze_bed_contact_edges(*a_step, Affine3d::Identity());
        check(sel_step.status == BedContactStatus::Ok && sel_step.bed_patches.size() == 1 &&
              sel_step.outer_contour_edges.size() == 4,
              "stepped block selects only the Z=0 foot patch and its 4 bottom edges");
        for (size_t eid : sel_step.outer_contour_edges) {
            const Edge &e = a_step->edges[eid];
            for (int c : e.corners) {
                const Vec3 local = a_step->local_origin + a_step->from_work * a_step->mesh.vertices[c];
                check(std::abs(local.z()) < 1e-5 && local.x() <= 12.001,
                    "elevated Z=2mm step edges are excluded from bed contact selection");
            }
        }
    }
}

#ifndef EDGE_FINISH_GEOMETRY_ONLY
void check_source_facets_provenance(const Analysis &a, const Result &res)
{
    check(res.error == Error::None, "provenance check requires successful result");
    check(res.source_facets.size() == res.mesh.indices.size() &&
          res.cut_faces.size() == res.mesh.indices.size(),
          "source_facets and cut_faces match output triangle count");
    const uint32_t orig_count = static_cast<uint32_t>(a.mesh.indices.size());
    size_t cut_count = 0, retained_count = 0;
    for (size_t f = 0; f < res.mesh.indices.size(); ++f) {
        const uint32_t sf = res.source_facets[f];
        if (res.cut_faces[f]) {
            check(sf == UINT32_MAX, "newly machined cut face must have source_facets == UINT32_MAX");
            ++cut_count;
        } else {
            check(sf < orig_count, "retained/subdivided face must reference a valid 0-based original facet");
            const auto &orig_tri = a.mesh.indices[sf];
            const Vec3 oa = a.original_vertices[orig_tri[0]].cast<double>();
            const Vec3 ob = a.original_vertices[orig_tri[1]].cast<double>();
            const Vec3 oc = a.original_vertices[orig_tri[2]].cast<double>();
            const Vec3 orig_n = (ob - oa).cross(oc - oa).normalized();

            const auto &new_tri = res.mesh.indices[f];
            const Vec3 na = res.mesh.vertices[new_tri[0]].cast<double>();
            const Vec3 nb = res.mesh.vertices[new_tri[1]].cast<double>();
            const Vec3 nc = res.mesh.vertices[new_tri[2]].cast<double>();
            const Vec3 new_n = (nb - na).cross(nc - na).normalized();

            check(orig_n.dot(new_n) > 0.999, "retained triangle normal matches referenced source facet");
            const double plane_tol = std::max(1e-3, 4. * a.tolerance);
            check(std::abs((na - oa).dot(orig_n)) <= plane_tol &&
                  std::abs((nb - oa).dot(orig_n)) <= plane_tol &&
                  std::abs((nc - oa).dot(orig_n)) <= plane_tol,
                  "retained triangle vertices lie on referenced source facet plane");
            ++retained_count;
        }
    }
    check(cut_count > 0 && retained_count > 0, "both machined and retained source facets present");
}

void check_combined_outer_and_rims()
{
    using Affine3d = Eigen::Transform<double, 3, Eigen::Affine>;
    // Test single-hole (N=24, 32, 64) and quantized 4-hole (H4-N32, H4-N64) plates in BOTH outer+rims and rims+outer orders!
    struct Case { int n; int holes; };
    for (const Case tc : {Case{24, 1}, Case{32, 1}, Case{64, 1}, Case{32, 4}, Case{64, 4}}) {
        const auto input = multi_hole_plate_d3(tc.n, tc.holes);
        const auto a = analyze(input, Eigen::Matrix3d::Identity(), never_cancel);
        check(bool(a), "analyze multi_hole_plate_d3 baseline");
        const BedContactSelection sel = analyze_bed_contact_edges(*a, Affine3d::Identity());
        check(sel.status == BedContactStatus::Ok &&
              sel.outer_contour_edges.size() == 4 &&
              int(sel.inner_hole_rims.size()) == tc.holes,
              "bed contact finds 4 outer edges and all bottom hole rims");

        std::vector<size_t> outer_plus_rims = sel.outer_contour_edges;
        outer_plus_rims.insert(outer_plus_rims.end(), sel.inner_hole_rims.begin(), sel.inner_hole_rims.end());

        std::vector<size_t> rims_plus_outer = sel.inner_hole_rims;
        rims_plus_outer.insert(rims_plus_outer.end(), sel.outer_contour_edges.begin(), sel.outer_contour_edges.end());

        const Result only_outer = require_finish(*a, sel.outer_contour_edges, Operation::Chamfer, 0.4, 0.45);
        const Result only_rims  = require_finish(*a, sel.inner_hole_rims, Operation::Chamfer, 0.4, 0.45);
        const Result res_ab     = require_finish(*a, outer_plus_rims, Operation::Chamfer, 0.4, 0.45);
        const Result res_ba     = require_finish(*a, rims_plus_outer, Operation::Chamfer, 0.4, 0.45);

        check_source_facets_provenance(*a, only_outer);
        check_source_facets_provenance(*a, only_rims);
        check_source_facets_provenance(*a, res_ab);
        check_source_facets_provenance(*a, res_ba);

        const double v0 = volume(input);
        const double expected_removed = (v0 - volume(only_outer.mesh)) + (v0 - volume(only_rims.mesh));
        check(std::abs((v0 - volume(res_ab.mesh)) - expected_removed) < 1e-3,
            "outer+rims removed volume equals sum of disjoint outer and rim chamfers");
        check(std::abs(volume(res_ab.mesh) - volume(res_ba.mesh)) < 1e-3,
            "outer+rims and rims+outer produce identical machined volume");

        // Every successful result MUST be 100% re-analyzable by MeshEdgeFinish::analyze!
        const auto re_ab = analyze(res_ab.mesh, Eigen::Matrix3d::Identity(), never_cancel);
        const auto re_ba = analyze(res_ba.mesh, Eigen::Matrix3d::Identity(), never_cancel);
        check(re_ab && re_ab->euler == a->euler, "outer+rims output is 100% re-analyzable with preserved Euler characteristic");
        check(re_ba && re_ba->euler == a->euler, "rims+outer output is 100% re-analyzable with preserved Euler characteristic");
    }
}
void check_validation_cache_isolation()
{
    // Verify valid_edited_mesh() and valid_edited_mesh_incremental() do not collide
    // when sharing the same MeshValidationCache instance.
    const auto box = prism({{0.f, 0.f}, {20.f, 0.f}, {20.f, 20.f}, {0.f, 20.f}});
    const auto other = prism({{0.f, 0.f}, {10.f, 0.f}, {10.f, 10.f}, {0.f, 10.f}});
    const auto a = analyze(box, Eigen::Matrix3d::Identity(), never_cancel);
    check(bool(a), "analyze box for validation cache isolation");

    auto cache = make_mesh_validation_cache();
    check(valid_edited_mesh(other, 2, cache.get()), "seed full cache with unrelated valid mesh");

    indexed_triangle_set tweaked = box;
    std::vector<size_t> changed;
    std::vector<char> excluded(box.indices.size(), 0);
    for (size_t vi = 0; vi < tweaked.vertices.size(); ++vi)
        if (tweaked.vertices[vi].z() > 19.f)
            tweaked.vertices[vi].z() += 0.5f;
    for (size_t fi = 0; fi < tweaked.indices.size(); ++fi) {
        const auto &t = tweaked.indices[fi];
        if (box.vertices[t[0]].z() > 19.f || box.vertices[t[1]].z() > 19.f || box.vertices[t[2]].z() > 19.f) {
            changed.push_back(fi);
            excluded[fi] = 1;
        }
    }
    check(valid_edited_mesh_incremental(tweaked, *a, changed, excluded, nullptr, true, cache.get()),
          "incremental validation succeeds after full cache was seeded by another mesh");

    indexed_triangle_set self_hit = box;
    for (size_t vi = 0; vi < self_hit.vertices.size(); ++vi)
        if (self_hit.vertices[vi].z() > 19.f)
            self_hit.vertices[vi].z() = -5.f;
    check(!valid_edited_mesh_incremental(self_hit, *a, changed, excluded, nullptr, true, cache.get()),
          "incremental validation rejects inverted self-intersecting top face");
    check(valid_edited_mesh(other, 2, cache.get()),
          "full cache remains intact after incremental validation");
}

void check_rim_three_point_never_bypasses_limits_and_finish()
{
    // 3-point / rim pick mode only resolves an existing Rim edge ID from Analysis::edges
    // and must never bypass EF::limits() or EF::finish() safety rejections.
    const auto input = plate(32, true); // 6 mm tall plate with R5 through bore, outer 32x32
    const auto a = analyze(input, Eigen::Matrix3d::Identity(), never_cancel);
    check(bool(a), "analyze plate for rim limit/finish checks");
    const auto r_ids = rims(*a);
    check(r_ids.size() == 2, "expected 2 rims (top and bottom)");
    const size_t rim0 = r_ids[0];
    const size_t rim1 = r_ids[1];

    // 1. InvalidSize
    for (double bad_sz : {0., -0.5, std::numeric_limits<double>::quiet_NaN()})
        check(finish(*a, {rim0}, Operation::Fillet, bad_sz, 0., never_cancel).error == Error::InvalidSize,
              "rim selection rejects InvalidSize");

    // 2. TooLarge (single rim exceeding bore depth, and paired opposite rims exceeding half bore depth)
    const Limits single_lim = limits(*a, {rim0}, Operation::Fillet);
    check(single_lim.error == Error::None && single_lim.maximum > 5.5 && single_lim.maximum < 6.1,
          "single rim limit bounded by bore depth");
    check(finish(*a, {rim0}, Operation::Fillet, single_lim.maximum + 0.25, 0., never_cancel).error == Error::TooLarge,
          "rim selection rejects TooLarge above single-rim limit");

    const Limits pair_lim = limits(*a, {rim0, rim1}, Operation::Chamfer);
    check(pair_lim.error == Error::None && pair_lim.other_edge == rim0 && pair_lim.maximum < 3.1,
          "paired opposite rims limit bounded by half bore depth");
    check(finish(*a, {rim0, rim1}, Operation::Chamfer, pair_lim.maximum + 0.25, 0., never_cancel).error == Error::TooLarge,
          "paired rim selection rejects TooLarge above half-bore limit");

    // 3. Adjacent (duplicate rim selection)
    check(limits(*a, {rim0, rim0}, Operation::Chamfer).error == Error::Adjacent,
          "duplicate rim selection rejected with Error::Adjacent");
    check(finish(*a, {rim0, rim0}, Operation::Chamfer, 0.5, 0., never_cancel).error == Error::Adjacent,
          "finish rejects duplicate rim selection with Error::Adjacent");

    // 4. ProtectedFace / TooLarge on thin blind floor
    const auto blind_input = plate(32, false); // floor at z=2, top at z=6 => depth = 4.0 mm
    const auto a_blind = analyze(blind_input, Eigen::Matrix3d::Identity(), never_cancel);
    check(bool(a_blind) && rims(*a_blind).size() == 1, "blind hole has 1 rim");
    const size_t blind_rim = rims(*a_blind).front();
    const Limits blind_lim = limits(*a_blind, {blind_rim}, Operation::Chamfer);
    check(blind_lim.error == Error::None && blind_lim.maximum < 4.1,
          "blind hole rim limit respects floor depth");
    check(finish(*a_blind, {blind_rim}, Operation::Chamfer, 4.5, 0., never_cancel).error == Error::TooLarge,
          "blind hole rim rejects TooLarge breaching floor");

    // 5. Overlap when rim cut collides with adjacent outer edge cut across a thin 2.2 mm wall
    auto thin_ring = plate(32, true);
    for (int i = 0; i < 64; ++i) {
        thin_ring.vertices[i].x() *= 0.45f; // outer [-7.2, +7.2], inner R5 => 2.2 mm wall
        thin_ring.vertices[i].y() *= 0.45f;
    }
    const auto a_thin = analyze(thin_ring, Eigen::Matrix3d::Identity(), never_cancel);
    check(bool(a_thin), "analyze thin-wall ring for rim overlap check");
    size_t thin_top_rim = SIZE_MAX, thin_top_outer = SIZE_MAX;
    for (size_t id = 0; id < a_thin->edges.size(); ++id) {
        const Edge &e = a_thin->edges[id];
        if (e.kind == Kind::Rim && e.normal.z() > 0.9)
            thin_top_rim = id;
        else if (e.kind == Kind::Straight && thin_top_outer == SIZE_MAX &&
                 std::all_of(e.corners.begin(), e.corners.end(), [&](int v) {
                     return std::abs((a_thin->local_origin + a_thin->from_work * a_thin->mesh.vertices[v]).z() - 6.0) < 1e-4;
                 }))
            thin_top_outer = id;
    }
    check(thin_top_rim != SIZE_MAX && thin_top_outer != SIZE_MAX, "locate top rim and top outer edge on thin ring");
    const Error overlap_err = finish(*a_thin, {thin_top_rim, thin_top_outer}, Operation::Chamfer, 1.5, 0., never_cancel).error;
    check(overlap_err == Error::Overlap || overlap_err == Error::TooLarge,
          "rim + outer edge with overlapping 1.5 mm cuts across 2.2 mm wall must be rejected");
}
#endif
} // namespace

void check_fine_small_hole_rim()
{
    // Reproduce a large plate (200x200x6, diag ~283 mm) with a fine 720-segment Ø2.5 mm hole:
    // edge_len * sin(0.5°) ≈ 0.000095 mm < part tolerance (~0.00027 mm).
    constexpr int n = 720;
    auto fine = plate(n, true);
    for (int i = 0; i < 2 * n; ++i) {
        fine.vertices[i].x() *= 6.25f;
        fine.vertices[i].y() *= 6.25f;
    }
    for (int i = 2 * n; i < 4 * n; ++i) {
        fine.vertices[i].x() *= 0.25f;
        fine.vertices[i].y() *= 0.25f;
    }
    const auto a = analyze(fine, Eigen::Matrix3d::Identity(), never_cancel);
    check(bool(a), "analyze fine Ø2.5 mm hole on 200x200 plate");
    int rim_count = 0;
    for (const Edge &e : a->edges)
        if (e.kind == Kind::Rim && !e.outer_rim)
            ++rim_count;
    check(rim_count == 2, "recognize both top and bottom rims of fine 720-segment Ø2.5 mm hole");
    const BedContactSelection bed = analyze_bed_contact_edges(*a, Eigen::Transform<double, 3, Eigen::Affine>::Identity());
    check(bed.status == BedContactStatus::Ok && bed.inner_hole_rims.size() == 1,
          "bed contact recognizes fine 720-segment Ø2.5 mm hole rim on 200x200 plate");
}

#ifndef EDGE_FINISH_GEOMETRY_ONLY
void check_large_bore_chamfer()
{
    constexpr int n = 720;
    auto mesh = plate(n, true);
    for (int i = 0; i < 4*n; ++i) {
        auto &p = mesh.vertices[i];
        p.head<2>() *= i < 2*n ? 3.f : 3.5f;
        if (p.z() > 0.f)
            p.z() = 6.5f;
    }
    const auto a = analyze(mesh, Eigen::Matrix3d::Identity(), never_cancel);
    check(a && rims(*a).size() == 2, "35 mm through bore");
    const size_t id = rims(*a).front();
    const auto cut = require_finish(*a, {id}, Operation::Chamfer, 2., .45);
    check(valid_edited_mesh(cut.mesh, a->euler), "C2 on fine 35 mm rim is closed");
    const double z = a->edges[id].normal.z() > 0. ? 5.5 : 1.;
    check(std::abs(bore(cut.mesh, z) - bore(mesh, z) - 1.) < .001, "C2 mid-slope setback");
    check(std::abs(bore(cut.mesh, 3.) - bore(mesh, 3.)) < .001, "C2 preserves bore below setback");
    check_source_facets_provenance(*a, cut);
}
#endif

void check_staggered_walls()
{
    for (int n : {180, 360, 720}) {
        auto mesh = plate(n, true);
        // Stagger the bottom tessellation so the two triangles of a wall strip
        // can land in different planar patches despite the constant radius.
        for (int i = 0; i < n; ++i) {
            const double t = 2. * pi * (i + 0.33) / n;
            mesh.vertices[3*n+i] = stl_vertex(float(5.*cos(t)), float(5.*sin(t)), 0.f);
        }
        const auto a = analyze(mesh, Eigen::Matrix3d::Identity(), never_cancel);
        check(a && rims(*a).size() == 2, "staggered cylinder rims");
        const auto ids = rims(*a);
        for (auto op : {Operation::Chamfer, Operation::Fillet}) {
            for (size_t id : ids)
                check(std::abs(limits(*a, {id}, op).maximum - 6.) < 0.001, "ignore diagonal across cylinder wall");
            check(std::abs(limits(*a, ids, op).maximum - 3.) < 0.001, "staggered paired wall depth");
        }
        std::vector<Eigen::Vector2f> circle;
        for (int i = 0; i < n; ++i)
            circle.emplace_back(mesh.vertices[2*n+i].head<2>());
        auto boss = prism(circle);
        for (int i = 0; i < n; ++i)
            boss.vertices[n+i].head<2>() = mesh.vertices[3*n+i].head<2>();
        const auto outer = analyze(boss, Eigen::Matrix3d::Identity(), never_cancel);
        check(outer && rims(*outer).size() == 2, "staggered external cylinder");
        for (size_t id : rims(*outer))
            check(std::abs(outer->edges[id].depth - 20.) < 0.001, "external wall crosses staggered middle ring");
    }
}

int main()
{
    try {
        check_geometry();
        check_staggered_walls();
        check_fine_small_hole_rim();
        check_bed_contact_selection();
#ifdef EDGE_FINISH_TEST_PRINT_CONFIG
        const std::string width_key = "external_perimeter_extrusion_width";
        const Slic3r::DynamicPrintConfig viewport_config;
        bool width_missing = false;
        try {
            Slic3r::Flow::extrusion_width(width_key, viewport_config, 0);
        } catch (const Slic3r::FlowErrorMissingVariable &) {
            width_missing = true;
        }
        check(width_missing, "a viewport config without the advisory width raises a recoverable error");
        const auto print_config = Slic3r::DynamicPrintConfig::full_print_config_with(width_key, "0.45");
        check(std::abs(Slic3r::Flow::extrusion_width(width_key, print_config, 0) - 0.45) < 1e-6,
            "a complete print config provides the selected advisory width");
#endif
#ifndef EDGE_FINISH_GEOMETRY_ONLY
        check_large_bore_chamfer();
        check_booleans();
        check_combined_outer_and_rims();
        check_validation_cache_isolation();
        check_rim_three_point_never_bypasses_limits_and_finish();
#endif
        std::cout << "Mesh edge finishing checks passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
