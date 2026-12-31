///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "libslic3r/MeshFaceEdit.hpp"
#include "libslic3r/HoleDimensions.hpp"
#include "libslic3r/ChamferOffsetLimits.hpp"
#include "libslic3r/FaceEditLimits.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/libslic3r.h"

#include <chrono>
#include <cmath>
#include <map>
#include <filesystem>
#include <iostream>
#include <stdexcept>

namespace {
using namespace Slic3r::MeshFaceEdit;
const auto run = [] { return false; };
constexpr int n = 32;

void check(bool ok, const std::string &message)
{
    if (!ok)
        throw std::runtime_error(message);
}

void near(double expected, double actual, const char *message)
{
    check(std::abs(expected - actual) < 0.001, std::string(message) + ": " + std::to_string(actual));
}

void quad(indexed_triangle_set &m, int a, int b, int c, int d)
{
    m.indices.emplace_back(a, b, c);
    m.indices.emplace_back(a, c, d);
}

indexed_triangle_set plate(const std::vector<std::pair<float, float>> &profile, bool through)
{
    indexed_triangle_set m;
    const auto ring = [&](float z, float radius, bool square) {
        for (int i = 0; i < n; ++i) {
            const double a = 2. * PI * i / n;
            const double x = std::cos(a), y = std::sin(a);
            const double r = square ? radius / std::max(std::abs(x), std::abs(y)) : radius;
            m.vertices.emplace_back(float(r * x), float(r * y), z);
        }
    };
    ring(0.f, 16.f, true);
    ring(10.f, 16.f, true);
    for (const auto &[z, radius] : profile)
        ring(z, radius, false);
    const int last = int(m.vertices.size()) - n;
    for (int i = 0; i < n; ++i) {
        const int j = (i + 1) % n;
        quad(m, i, j, n + j, n + i);
        for (int r = n; r < last; r += n)
            quad(m, r + i, r + j, r + n + j, r + n + i);
        if (through)
            quad(m, j, i, last + i, last + j);
    }
    if (!through) {
        const int center = int(m.vertices.size());
        m.vertices.emplace_back(0.f, 0.f, 0.f);
        for (int i = 0; i < n; ++i)
            m.indices.emplace_back(center, (i + 1) % n, i);
        for (int i = 1; i + 1 < n; ++i)
            m.indices.emplace_back(last, last + i, last + i + 1);
    }
    return m;
}

indexed_triangle_set boss()
{
    indexed_triangle_set m;
    for (const auto &[size, z] : {std::pair{10.f, 0.f}, {10.f, 5.f}, {3.f, 5.f}, {3.f, 8.f}})
        for (const auto &[x, y] : {std::pair{-1.f, -1.f}, {1.f, -1.f}, {1.f, 1.f}, {-1.f, 1.f}})
            m.vertices.emplace_back(size * x, size * y, z);
    for (int r = 0; r < 12; r += 4)
        for (int i = 0; i < 4; ++i) {
            const int j = (i + 1) % 4;
            quad(m, r + i, r + j, r + 4 + j, r + 4 + i);
        }
    quad(m, 0, 3, 2, 1);
    quad(m, 12, 13, 14, 15);
    return m;
}

std::shared_ptr<Analysis> prepare(const indexed_triangle_set &m, double sx = 1.)
{
    Eigen::Matrix3d metric = Eigen::Matrix3d::Identity();
    metric(0, 0) = sx;
    auto a = analyze(m, metric, run);
    check(bool(a), "analyze solid");
    return a;
}

int planar(const Analysis &a, const Vec3 &normal, double world_z)
{
    const auto &mesh = *a.geometry;
    for (int p = 0; p < int(a.patches.size()); ++p)
        if (mesh.patch_normals[p].dot(normal) > .999 &&
            std::abs((mesh.mesh.vertices[mesh.mesh.indices[a.patches[p].faces.front()][0]] + mesh.local_origin).z() - world_z) < .001)
            return p;
    throw std::runtime_error("missing plane");
}

std::shared_ptr<Hole> locate_hole(const Analysis &a)
{
    for (int f = 0; f < int(a.geometry->mesh.indices.size()); ++f)
        if (auto hole = find_hole(a, f, run))
            return hole;
    throw std::runtime_error("hole identification");
}

double top(const indexed_triangle_set &m)
{
    return std::max_element(m.vertices.begin(), m.vertices.end(), [](const auto &a, const auto &b) { return a.z() < b.z(); })->z();
}

void fixtures(const std::filesystem::path &directory, const char *name, const indexed_triangle_set &m)
{
    if (!directory.empty())
        check(Slic3r::its_write_stl_binary((directory / (std::string(name) + ".stl")).string().c_str(), name, m), "write specimen");
}

void hole_cases(const std::filesystem::path &directory)
{
    const std::vector<std::pair<const char *, std::vector<std::pair<float, float>>>> profiles{
        {"through", {{10.f, 2.5f}, {0.f, 2.5f}}},
        {"blind", {{10.f, 2.5f}, {2.f, 2.5f}}},
        {"counterbore", {{10.f, 5.f}, {7.f, 5.f}, {7.f, 2.5f}, {0.f, 2.5f}}},
        {"countersink", {{10.f, 5.f}, {7.5f, 2.5f}, {0.f, 2.5f}}},
        {"stepped", {{10.f, 6.f}, {8.f, 6.f}, {8.f, 4.5f}, {5.f, 4.5f}, {5.f, 3.f}, {0.f, 3.f}}}
    };
    for (const auto &[name, profile] : profiles) {
        std::cout << name << std::endl;
        const bool through = std::string(name) != "blind";
        const auto original = plate(profile, through);
        if (profile.front().second == profile[1].second) {
            namespace EF = Slic3r::MeshEdgeFinish;
            const auto edges = EF::analyze(original, Eigen::Matrix3d::Identity(), run);
            check(bool(edges), "analyze bore for edge finish");
            bool found = false;
            for (const auto &edge : edges->edges)
                if (edge.kind == EF::Kind::Rim && edge.normal.z() > 0.99 &&
                    std::abs((edge.center + edges->local_origin).z() - profile.front().first) < 0.001) {
                    near(profile.front().first - profile[1].first, edge.depth, "stop at first shoulder or floor");
                    found = true;
                }
            check(found, "top bore rim");
        }
        fixtures(directory, name, original);
        auto a = prepare(original);
        auto hole = locate_hole(*a);
        check(hole->openings.size() == (through ? 2 : 1), "opening count");
        const size_t expected_stages = profile.size() == 2 ? 1 : profile.size() == 6 ? 3 : 2;
        check(hole->diameters.size() == expected_stages, "stage count");
        Request r;
        r.hole = hole;
        r.operation = Operation::Diameter;
        if (expected_stages == 1) {
            const auto diameter = opening_limits(*a, *hole, false, Vec3::Zero());
            const auto move = opening_limits(*a, *hole, true, Vec3::UnitX());
            check(diameter.first > 0. && diameter.second > hole->diameters.front() && std::isfinite(diameter.second), "bore limits");
            check(move.first < -3. && move.second > 3. && std::isfinite(move.first) && std::isfinite(move.second), "move limits");
        }
        for (const double increment : {1., -1.}) {
            r.value = hole->diameters.front() + increment;
            const auto edited = edit(*a, r, run);
            check(edited.error == Error::None, "resize result " + std::to_string(int(edited.error)));
            const auto actual = locate_hole(*prepare(edited.mesh));
            check(actual->diameters.size() == expected_stages, "stage count after resize");
            for (size_t i = 0; i < expected_stages; ++i)
                near(hole->diameters[i] + (i == 0 ? increment : 0.), actual->diameters[i], "independent diameter");
            for (const auto &[z, radius] : profile)
                check(std::any_of(edited.mesh.vertices.begin(), edited.mesh.vertices.end(), [&](const auto &point) {
                    return std::abs(point.z() - z) < .001 &&
                        std::abs(std::hypot(point.x(), point.y()) - radius -
                            (std::abs(2. * radius - hole->diameters.front()) < .001 ? increment / 2. : 0.)) < .001;
                }), "keep the axial position of every profile ring");
            if (std::string(name) == "countersink" && increment > 0.)
                fixtures(directory, "edited-countersink", edited.mesh);
        }
        if (expected_stages > 1) {
            r.diameter_targets = hole->diameters;
            r.diameter_targets.front() += 1.;
            r.diameter_targets.back() -= 1.;
            const auto edited = edit(*a, r, run);
            check(edited.error == Error::None, "different amounts for two diameter stages");
            const auto result = locate_hole(*prepare(edited.mesh));
            near(r.diameter_targets.front(), result->diameters.front(), "smaller stage");
            near(r.diameter_targets.back(), result->diameters.back(), "larger stage");
            r.diameter_targets.clear();
        }
        r.value = -1.;
        check(edit(*a, r, run).error == Error::InvalidSize, "collapsed radius");
        r.operation = Operation::MoveHole;
        r.direction = Vec3::UnitX();
        r.value = 3.;
        auto moved = edit(*a, r, run);
        check(moved.error == Error::None, "relative hole move result " + std::to_string(int(moved.error)));
        const auto updated = prepare(moved.mesh);
        const auto rel = locate_hole(*updated);
        const Vec3 before = a->geometry->local_origin + hole->center;
        const Vec3 after = updated->geometry->local_origin + rel->center;
        near(before.x() + 3., after.x(), "relative hole position");
        near(before.y(), after.y(), "relative transverse coordinate");
        near(hole->diameters.front(), rel->diameters.front(), "moved diameter");
        r.value = 30.;
        check(edit(*a, r, run).error != Error::None, "reject crossing wall");

        const int opening = planar(*a, Vec3::UnitZ(), 10.);
        for (const auto &loop : a->patches[opening].loops)
            for (const auto &e : loop)
                if (std::abs(a->geometry->mesh.vertices[e.from].x() + a->geometry->local_origin.x() + 16.) < .001 &&
                    std::abs(a->geometry->mesh.vertices[e.to].x() + a->geometry->local_origin.x() + 16.) < .001)
                    r.edge = std::array{e.from, e.to};
        check(bool(r.edge), "datum edge");
        r.value = 19.;
        const auto datum = edit(*a, r, run);
        check(datum.error == Error::None, "datum hole move");
        const auto datum_analysis = prepare(datum.mesh);
        const auto datum_hole = locate_hole(*datum_analysis);
        near(after.x(), (datum_hole->center + datum_analysis->geometry->local_origin).x(), "absolute hole position");

        r = {};
        r.patches = {opening};
        r.value = 2.;
        const auto extended = edit(*a, r, run);
        check(extended.error == Error::None, "extend hole opening " + std::to_string(int(extended.error)));
        near(12., top(extended.mesh), "raised opening");
        if (std::string(name) == "countersink")
            near(14., locate_hole(*prepare(extended.mesh))->diameters.back(), "extended cone opening diameter");
        if (!through)
            check(std::any_of(extended.mesh.vertices.begin(), extended.mesh.vertices.end(), [](const auto &p) {
                return std::abs(p.z() - 2.f) < .0001f;
            }), "bottom stays in place");
        r.operation = Operation::Rotate;
        r.edge = std::array{a->patches[opening].loops.front().front().from, a->patches[opening].loops.front().front().to};
        r.value = 5.;
        check(edit(*a, r, run).error == Error::RoundOpening, "oblique hole opening must be rejected");
    }
}

void subdivide(indexed_triangle_set &mesh, int rounds);

void planar_cases(const std::filesystem::path &directory)
{
    const auto original = boss();
    fixtures(directory, "boss", original);
    const auto a = prepare(original, 1.5);
    const int cap = planar(*a, Vec3::UnitZ(), 8.);
    const int bottom = planar(*a, -Vec3::UnitZ(), 0.);
    const auto hinge = a->patches[cap].loops.front().front();
    const auto bounds = rotation_limits(*a, cap, {hinge.from, hinge.to});
    check(bounds.first < 0. && bounds.second > 0. && bounds.second - bounds.first < 180., "rotation limits");
    Request r;
    r.patches = {cap};
    r.value = 2.;
    auto result = edit(*a, r, run);
    check(result.error == Error::None, "offset cap");
    near(10., top(result.mesh), "cap offset");
    r.value = -1.;
    result = edit(*a, r, run);
    check(result.error == Error::None, "negative offset");
    near(7., top(result.mesh), "negative cap offset");

    auto distant = original;
    for (auto &vertex : distant.vertices)
        vertex.z() += 10000000.f;
    const auto distant_analysis = prepare(distant);
    Request small_move;
    small_move.patches = {planar(*distant_analysis, Vec3::UnitZ(), 10000008.)};
    small_move.value = .25;
    check(edit(*distant_analysis, small_move, run).error == Error::Precision, "reject a displacement lost to float rounding");
    small_move.value = 1.;
    const auto exact_move = edit(*distant_analysis, small_move, run);
    check(exact_move.error == Error::None, "representable offset far from the origin");
    near(10000009., top(exact_move.mesh), "stored offset far from the origin");

    r.operation = Operation::Align;
    r.reference_patch = bottom;
    r.value = 12.;
    result = edit(*a, r, run);
    check(result.error == Error::None, "parallel alignment");
    near(12., top(result.mesh), "aligned thickness");
    r.operation = Operation::Rotate;
    const auto &pivot = a->patches[cap].loops.front().front();
    r.edge = std::array{pivot.from, pivot.to};
    r.value = 5.;
    result = edit(*a, r, run);
    check(result.error == Error::None, "rotate around straight edge");
    const Vec3 axis = (a->geometry->mesh.vertices[pivot.to] - a->geometry->mesh.vertices[pivot.from]).normalized();
    const Vec3 expected = Eigen::AngleAxisd(5. * PI / 180., axis) * Vec3::UnitZ();
    const auto rotated = prepare(result.mesh, 1.5);
    check(std::any_of(rotated->geometry->patch_normals.begin(), rotated->geometry->patch_normals.end(), [&](const Vec3 &n) {
        return expected.dot(n) > 1. - 1e-9;
    }), "rotated plane normal matches the requested 5 degrees");

    r = {};
    r.operation = Operation::Translate;
    r.direction = Vec3::UnitX();
    r.value = 4.;
    for (int p = 0; p < int(a->patches.size()); ++p) {
        const auto &t = a->geometry->mesh.indices[a->patches[p].faces.front()];
        if (std::any_of(t.data(), t.data() + t.size(), [&](int id) { return a->geometry->mesh.vertices[id].z() > 5.1; }))
            r.patches.push_back(p);
    }
    check(r.patches.size() == 5, "five selected faces");
    result = edit(*a, r, run);
    check(result.error == Error::None, "translate connected feature");
    for (const auto &v : result.mesh.vertices)
        if (v.z() > 5.1)
            check(std::abs(std::abs(v.x() - 4. / 1.5) - 3.) < .001, "physical feature translation");
    r.feature_angle = 30.;
    result = edit(*a, r, run);
    check(result.error == Error::None, "rotate the translated face group");
    const Vec3 corner = Eigen::AngleAxisd(PI / 6., Vec3::UnitZ()) * Vec3(4.5, 3., 8.) + Vec3(4., 0., 0.);
    check(std::any_of(result.mesh.vertices.begin(), result.mesh.vertices.end(), [&](const auto &v) {
        return (Vec3(1.5 * v.x(), v.y(), v.z()) - corner).norm() < .001;
    }), "rotate the feature around the attachment center");
    r.patches.pop_back();
    check(edit(*a, r, run).error != Error::None, "incomplete selection");
    check(edit(*a, r, [] { return true; }).error == Error::Cancelled, "cancelled edit");

    indexed_triangle_set wedge;
    for (const auto &[width, height] : {std::pair{10.f, 0.f}, {8.f, 10.f}})
        for (const auto &[x, y] : {std::pair{-1.f, -1.f}, {1.f, -1.f}, {1.f, 1.f}, {-1.f, 1.f}})
            wedge.vertices.emplace_back(width * x, 10.f * y, height);
    for (int i = 0; i < 4; ++i) {
        const int j = (i + 1) % 4;
        quad(wedge, i, j, 4 + j, 4 + i);
    }
    quad(wedge, 0, 3, 2, 1);
    quad(wedge, 4, 5, 6, 7);
    fixtures(directory, "sloped-plate", wedge);
    const auto angled = prepare(wedge);
    r = {};
    r.patches = {planar(*angled, Vec3::UnitZ(), 10.)};
    r.value = 2.;
    result = edit(*angled, r, run);
    check(result.error == Error::None, "offset of sloped-walled plate");
    for (const auto &v : result.mesh.vertices)
        if (v.z() > 1.f)
            near(7.6, std::abs(v.x()), "sloped plane is preserved");
    r.value = 50.;
    check(edit(*angled, r, run).error != Error::None, "reject crossing the sloped side walls");

    indexed_triangle_set chamfered;
    for (const auto &[w, z] : {std::pair{10.f, 0.f}, {10.f, 9.f}, {9.f, 10.f}})
        for (const auto &[x, y] : {std::pair{-1.f, -1.f}, {1.f, -1.f}, {1.f, 1.f}, {-1.f, 1.f}})
            chamfered.vertices.emplace_back(w * x, w * y, z);
    for (int ring = 0; ring < 8; ring += 4)
        for (int i = 0; i < 4; ++i) {
            const int j = (i + 1) % 4;
            quad(chamfered, ring + i, ring + j, ring + 4 + j, ring + 4 + i);
        }
    quad(chamfered, 0, 3, 2, 1);
    quad(chamfered, 8, 9, 10, 11);
    fixtures(directory, "chamfered-plate", chamfered);
    const auto beveled = prepare(chamfered);
    const int beveled_top = planar(*beveled, Vec3::UnitZ(), 10.);
    check(attached_chamfers(*beveled, beveled_top).size() == 4, "detect four attached bevel faces");
    const int slope = attached_chamfers(*beveled, beveled_top).front().first;
    const auto range = chamfer_offset_limits(*beveled, slope, OffsetAxis::Normal);
    check(range && std::abs(range->second - std::sqrt(.5)) < .001 &&
        std::abs(range->first + 9. * std::sqrt(.5)) < .001, "chamfer normal offset bounds");
    check(!chamfer_offset_limits(*beveled, beveled_top, OffsetAxis::Normal), "no bevel bounds on flat top");
    r = {};
    r.patches = {beveled_top};
    r.offset_axis = OffsetAxis::X;
    check(edit(*beveled, r, run).error == Error::OffsetDirection, "X is parallel to the top");
    r.patches = {int(std::max_element(beveled->geometry->patch_normals.begin(), beveled->geometry->patch_normals.end(),
        [](const Vec3 &a, const Vec3 &b) { return a.x() < b.x(); }) - beveled->geometry->patch_normals.begin())};
    r.value = 1.;
    r.follow_chamfers = true;
    check(edit(*beveled, r, run).error == Error::None, "offset the side along X");
    r.patches = {beveled_top};
    r.offset_axis = OffsetAxis::Z;
    // Default follow_chamfers == false: offsetting the top face leaves the bevel planes fixed (lower bevel vertices stay at z = 9).
    r.follow_chamfers = false;
    check(!Request{}.follow_chamfers, "follow_chamfers defaults to false");
    r.value = -0.5;
    result = edit(*beveled, r, run);
    check(result.error == Error::None, "offset top without following perimeter chamfers");
    for (const auto &p : result.mesh.vertices) {
        if (p.z() < .001)
            continue;
        near(std::abs(p.x()) > 9.75 ? 9. : 9.5, p.z(), "bevel plane stays fixed when follow_chamfers is false");
    }
    // Opt-in follow_chamfers == true: perimeter chamfers follow the selected top face.
    r.follow_chamfers = true;
    for (double displacement : {2., -2.}) {
        r.value = displacement;
        result = edit(*beveled, r, run);
        check(result.error == Error::None, "move the chamfer with the selected top");
        for (const auto &p : result.mesh.vertices) {
            if (p.z() < .001)
                continue;
            near(std::abs(p.x()) > 9.5 ? 9. + displacement : 10. + displacement, p.z(), "preserve chamfer width and angle");
        }
    }

    subdivide(chamfered, 1);
    const auto refined = prepare(chamfered);
    const int refined_top = planar(*refined, Vec3::UnitZ(), 10.);
    check(attached_chamfers(*refined, refined_top).size() == 4, "subdivided bevel seams are still straight");
    r.patches = {refined_top};
    r.value = 2.;
    result = edit(*refined, r, run);
    check(result.error == Error::None, "move subdivided chamfers with the top face");
    near(12., top(result.mesh), "raised subdivided plate");
    for (const auto &v : result.mesh.vertices) {
        const double extent = std::max(std::abs(v.x()), std::abs(v.y()));
        if (extent >= 9. && v.z() > 8.)
            near(21., extent + v.z(), "preserve the 1 mm bevel after subdivision");
    }
    r.operation = Operation::Align;
    r.reference_patch = planar(*refined, -Vec3::UnitZ(), 0.);
    r.value = 12.;
    const auto aligned = edit(*refined, r, run);
    check(aligned.error == Error::None && aligned.mesh.vertices == result.mesh.vertices,
        "alignment carries the same subdivided bevel as an equivalent offset");

    // Rotating a subdivided planar face with sloped neighbors must keep seam subdivisions ordered.
    auto subdivided_wedge = wedge;
    subdivide(subdivided_wedge, 2);
    const auto refined_wedge = prepare(subdivided_wedge);
    const int wedge_top = planar(*refined_wedge, Vec3::UnitZ(), 10.);
    Request rot_req;
    rot_req.operation = Operation::Rotate;
    rot_req.patches = {wedge_top};
    const auto &wedge_pivot = refined_wedge->patches[wedge_top].loops.front().front();
    rot_req.edge = std::array{wedge_pivot.from, wedge_pivot.to};
    rot_req.value = 12.;
    check(edit(*refined_wedge, rot_req, run).error == Error::None,
        "rotate subdivided face on sloped walls without seam folding");
}
void subdivide(indexed_triangle_set &mesh, int rounds)
{
    for (int round = 0; round < rounds; ++round) {
        std::map<std::pair<int, int>, int> midpoints;
        const auto midpoint = [&](int a, int b) {
            const auto [it, inserted] = midpoints.try_emplace(std::minmax(a, b), int(mesh.vertices.size()));
            if (inserted) {
                const Slic3r::Vec3f position = .5f * (mesh.vertices[a] + mesh.vertices[b]);
                mesh.vertices.push_back(position);
            }
            return it->second;
        };
        decltype(mesh.indices) faces;
        faces.reserve(mesh.indices.size() * 4);
        for (const auto &face : mesh.indices) {
            const int a = midpoint(face[0], face[1]);
            const int b = midpoint(face[1], face[2]);
            const int c = midpoint(face[2], face[0]);
            faces.emplace_back(face[0], a, c);
            faces.emplace_back(a, face[1], b);
            faces.emplace_back(c, b, face[2]);
            faces.emplace_back(a, b, c);
        }
        mesh.indices.swap(faces);
    }
}

void refine_quad(indexed_triangle_set &mesh, size_t first)
{
    decltype(mesh.indices) region{mesh.indices[first], mesh.indices[first + 1]};
    mesh.indices.erase(mesh.indices.begin() + first, mesh.indices.begin() + first + 2);
    for (int round = 0; round < 8; ++round) {
        decltype(mesh.indices) refined;
        refined.reserve(region.size() * 3);
        for (const auto &face : region) {
            const int center = int(mesh.vertices.size());
            const Slic3r::Vec3f point = (mesh.vertices[face[0]] + mesh.vertices[face[1]] + mesh.vertices[face[2]]) / 3.f;
            mesh.vertices.push_back(point);
            for (int i = 0; i < 3; ++i)
                refined.emplace_back(face[i], face[(i + 1) % 3], center);
        }
        region.swap(refined);
    }
    mesh.indices.insert(mesh.indices.end(), region.begin(), region.end());
}

indexed_triangle_set dense_base()
{
    auto mesh = boss();
    refine_quad(mesh, 24);
    return mesh;
}

void cached_validation_cases()
{
    const auto mesh = dense_base();
    const auto local = prepare(mesh);
    const auto full = prepare(mesh);
    full->validation_cache.reset();
    Request edit_request;
    edit_request.patches = {planar(*local, Vec3::UnitZ(), 8.)};
    for (const double amount : {1., -1., -5., 2.}) {
        edit_request.value = amount;
        const auto reference = edit(*full, edit_request, run);
        const auto actual = edit(*local, edit_request, run);
        check(reference.error == actual.error, "local and full validation agree");
        check((amount == -5.) == (actual.error != Error::None), "reject folded boss");
        if (actual.error == Error::None) {
            check(actual.mesh.indices == reference.mesh.indices, "identical indices after local validation");
            check(actual.mesh.vertices == reference.mesh.vertices, "identical positions after local validation");
        }
    }

    // Lower the blind hole floor through the base without folding any wall triangles.
    // Refining a distant side keeps this edit small enough to use the local check.
    auto blind = plate({{10.f, 2.5f}, {2.f, 2.5f}}, false);
    refine_quad(blind, 0);
    const auto cached_hole = prepare(blind);
    const auto full_hole = prepare(blind);
    full_hole->validation_cache.reset();
    edit_request.patches = {planar(*cached_hole, Vec3::UnitZ(), 2.)};
    for (const double amount : {-3., 1., -4., -.5, 1., -2., 2.}) {
        edit_request.value = amount;
        const auto reference = edit(*full_hole, edit_request, run);
        const auto actual = edit(*cached_hole, edit_request, run);
        check(reference.error == actual.error, "cached and full validation agree after crossing the base");
        check(actual.error == (amount <= -2. ? Error::OffsetIntersection : Error::None), "reject a pierced blind hole");
        if (actual.error == Error::None) {
            check(actual.mesh.indices == reference.mesh.indices, "unchanged topology after a rejected preview");
            check(actual.mesh.vertices == reference.mesh.vertices, "restore cached positions after a rejected preview");
        }
    }
}

void benchmark_cached_validation()
{
    using Clock = std::chrono::steady_clock;
    const auto mesh = dense_base();
    std::cout << "path,triangles,trial,preview_geometry_ms,output_faces\n";
    for (bool enable_cache : {false, true}) {
        auto analysis = prepare(mesh);
        if (!enable_cache)
            analysis->validation_cache.reset();
        Request request;
        request.patches = {planar(*analysis, Vec3::UnitZ(), 8.)};
        for (int trial = 0; trial < 21; ++trial) {
            request.value = trial % 2 == 0 ? 1. : 2.;
            const auto start = Clock::now();
            auto result = edit(*analysis, request, run);
            const auto ms = std::chrono::duration<double, std::milli>(Clock::now() - start).count();
            check(result.error == Error::None, "benchmark local validation");
            std::cout << (enable_cache ? "cached" : "full") << ',' << mesh.indices.size() << ',' << trial
                << ',' << ms << ',' << result.mesh.indices.size() << '\n';
        }
    }
}

void check_feed_base(const char *path, const std::filesystem::path &directory)
{
    Slic3r::TriangleMesh mesh;
    check(mesh.ReadSTLFile(path), "load feed base STL");
    const auto analysis = prepare(mesh.its);
    const auto &geometry = *analysis->geometry;
    int matched = 0;
    bool valid = true;
    for (size_t id = 0; id < analysis->patches.size(); ++id) {
        const auto &normal = geometry.patch_normals[id];
        const auto &patch = analysis->patches[id];
        const Vec3 point = geometry.local_origin + geometry.mesh.vertices[geometry.mesh.indices[patch.faces.front()][0]];
        if (std::abs(normal.x()) > .001 || std::abs(normal.z() - std::sqrt(.5)) > .001 || point.z() < 104.)
            continue;
        ++matched;
        Request request;
        request.patches = {int(id)};
        const auto limits = chamfer_offset_limits(*analysis, int(id), OffsetAxis::Normal);
        const auto along = chamfer_offset_limits(*analysis, int(id), OffsetAxis::Y);
        check(limits && along && limits->first < -2. && limits->first > -15. && limits->second > .05,
            "feed base chamfer limits");
        near(limits->first, normal.y() * (normal.y() < 0. ? along->second : along->first), "signed axis limit");
        for (double endpoint : {limits->first, limits->second}) {
            request.value = endpoint;
            const auto preview = edit(*analysis, request, run);
            std::cout << "offset endpoint " << endpoint << " error=" << int(preview.error) << std::endl;
            check(preview.error == Error::None, "feed base limit must preview");
        }
        std::cout << "offset bounds " << limits->first << " .. " << limits->second << std::endl;
        request.value = -2.;
        const auto result = edit(*analysis, request, run);
        std::cout << "chamfer " << id << " Y=" << point.y() << " error=" << int(result.error) << std::endl;
        valid &= result.error == Error::None;
        if (result.error == Error::None) {
            const double target = normal.dot(point) - 2.;
            int boundary_points = 0;
            for (const auto &p : result.mesh.vertices)
                if (std::abs(normal.dot(p.cast<double>()) - target) < .001)
                    ++boundary_points;
            check(boundary_points >= 4, "offset chamfer lies on the requested parallel plane");
            fixtures(directory, normal.y() > 0. ? "feed-base-chamfer-positive-y" : "feed-base-chamfer-negative-y", result.mesh);
            request.offset_axis = OffsetAxis::Y;
            request.value = -2. / normal.y();
            const auto along_y = edit(*analysis, request, run);
            check(along_y.error == Error::None, "axis distance produces same chamfer offset");
            check(along_y.mesh.indices == result.mesh.indices, "axis and normal offsets match topology");
            check(along_y.mesh.vertices.size() == result.mesh.vertices.size(), "axis and normal offsets match vertex count");
            for (size_t vertex = 0; vertex < result.mesh.vertices.size(); ++vertex)
                check((result.mesh.vertices[vertex] - along_y.mesh.vertices[vertex]).norm() < .001f,
                    "axis and normal offsets match positions");
            request.offset_axis = OffsetAxis::Z;
            request.value = -2. / normal.z();
            check(edit(*analysis, request, run).error == Error::None, "offset with Z axis");
            request.offset_axis = OffsetAxis::X;
            check(edit(*analysis, request, run).error == Error::OffsetDirection, "reject parallel axis");
            request.offset_axis = OffsetAxis::Normal;
            request.value = .05;
            check(edit(*analysis, request, run).error == Error::None, "small outward chamfer movement");
            request.value = -15.;
            check(edit(*analysis, request, run).error != Error::None, "reject offset reaching protected geometry");
        }
    }
    check(matched == 2 && valid, "offset both feed base chamfers by -2 mm");
}

void check_multiple_holes(const std::filesystem::path &directory)
{
    constexpr int count = 24;
    const auto tile = plate({{10.f, 2.5f}, {0.f, 2.5f}}, true);
    indexed_triangle_set mesh;
    std::map<std::array<int, 3>, int> vertices;
    std::vector<int> picks;
    for (int i = 0; i < count; ++i) {
        for (size_t face = 0; face < tile.indices.size(); ++face) {
            const auto &source = tile.indices[face];
            const auto at_side = [&](float x) {
                for (int id : source)
                    if (std::abs(tile.vertices[id].x() - x) > 1e-5f)
                        return false;
                return true;
            };
            if ((i > 0 && at_side(-16.f)) || (i + 1 < count && at_side(16.f)))
                continue;
            if (face == 4)
                picks.push_back(int(mesh.indices.size()));
            stl_triangle_vertex_indices result;
            for (int j = 0; j < 3; ++j) {
                auto vertex = tile.vertices[source[j]];
                vertex.x() += 32.f * i;
                const std::array key{int(std::lround(vertex.x() * 10000.)),
                    int(std::lround(vertex.y() * 10000.)), int(std::lround(vertex.z() * 10000.))};
                const auto [found, inserted] = vertices.try_emplace(key, int(mesh.vertices.size()));
                if (inserted)
                    mesh.vertices.emplace_back(key[0] / 10000.f, key[1] / 10000.f, key[2] / 10000.f);
                result[j] = found->second;
            }
            mesh.indices.push_back(result);
        }
    }
    const auto analysis = prepare(mesh);
    check(picks.size() == count, "all hole walls picked");
    for (int i = count - 1; i >= 0; --i) {
        const auto selected = find_hole(*analysis, picks[i], run);
        check(bool(selected), "find selected hole on shared plate");
        near(32. * i, selected->center.x() + analysis->geometry->local_origin.x(), "not an adjacent hole");
        near(5., selected->diameters.front(), "multi-hole diameter");
    }
    fixtures(directory, "multi-hole-row", mesh);
}

enum class InnerShape { Circle, Hexagon, Square };

indexed_triangle_set custom_tile(int sides, float half_w, float height,
    const std::vector<std::pair<float, float>> &profile, bool through,
    InnerShape shape = InnerShape::Circle)
{
    indexed_triangle_set m;
    const auto add_ring = [&](float z, float radius, InnerShape kind) {
        for (int i = 0; i < sides; ++i) {
            if (kind == InnerShape::Hexagon && (sides % 6) == 0) {
                const int per_side = sides / 6;
                const int c0 = i / per_side;
                const int c1 = (c0 + 1) % 6;
                const double f = double(i % per_side) / double(per_side);
                const double a0 = 2. * PI * c0 / 6., a1 = 2. * PI * c1 / 6.;
                const double x = (1. - f) * radius * std::cos(a0) + f * radius * std::cos(a1);
                const double y = (1. - f) * radius * std::sin(a0) + f * radius * std::sin(a1);
                m.vertices.emplace_back(float(x), float(y), z);
            } else {
                const double a = 2. * PI * i / sides;
                const double x = std::cos(a), y = std::sin(a);
                const double r = (kind == InnerShape::Square) ? radius / std::max(std::abs(x), std::abs(y)) : radius;
                m.vertices.emplace_back(float(r * x), float(r * y), z);
            }
        }
    };
    add_ring(0.f, half_w, InnerShape::Square);
    add_ring(height, half_w, InnerShape::Square);
    for (const auto &[z, radius] : profile)
        add_ring(z, radius, shape);
    const int last = int(m.vertices.size()) - sides;
    for (int i = 0; i < sides; ++i) {
        const int j = (i + 1) % sides;
        quad(m, i, j, sides + j, sides + i);
        for (int r = sides; r < last; r += sides)
            quad(m, r + i, r + j, r + sides + j, r + sides + i);
        if (through)
            quad(m, j, i, last + i, last + j);
    }
    if (!through) {
        const int center = int(m.vertices.size());
        m.vertices.emplace_back(0.f, 0.f, 0.f);
        for (int i = 0; i < sides; ++i)
            m.indices.emplace_back(center, (i + 1) % sides, i);
        for (int i = 1; i + 1 < sides; ++i)
            m.indices.emplace_back(last, last + i, last + i + 1);
    }
    return m;
}

indexed_triangle_set weld_tiles_x(const std::vector<indexed_triangle_set> &tiles, float half_w, float pitch)
{
    if (tiles.size() == 1)
        return tiles.front();
    indexed_triangle_set mesh;
    std::map<std::array<int64_t, 3>, int> vertices;
    for (size_t i = 0; i < tiles.size(); ++i) {
        const auto &tile = tiles[i];
        for (const auto &source : tile.indices) {
            const auto at_side = [&](float x) {
                for (int id : source)
                    if (std::abs(tile.vertices[id].x() - x) > 1e-4f)
                        return false;
                return true;
            };
            if ((i > 0 && at_side(-half_w)) || (i + 1 < tiles.size() && at_side(half_w)))
                continue;
            stl_triangle_vertex_indices result;
            for (int j = 0; j < 3; ++j) {
                auto vertex = tile.vertices[source[j]];
                vertex.x() += pitch * float(i);
                const std::array<int64_t, 3> key{
                    int64_t(std::llround(double(vertex.x()) * 100000.)),
                    int64_t(std::llround(double(vertex.y()) * 100000.)),
                    int64_t(std::llround(double(vertex.z()) * 100000.))
                };
                const auto [found, inserted] = vertices.try_emplace(key, int(mesh.vertices.size()));
                if (inserted)
                    mesh.vertices.push_back(vertex);
                result[j] = found->second;
            }
            mesh.indices.push_back(result);
        }
    }
    return mesh;
}

void collect_bottom_edges(const Slic3r::MeshEdgeFinish::Analysis &ef, const indexed_triangle_set &m,
    std::vector<size_t> &outer, std::vector<size_t> &rims)
{
    outer.clear();
    rims.clear();
    for (size_t i = 0; i < ef.edges.size(); ++i) {
        const auto &e = ef.edges[i];
        bool on_bottom = !e.corners.empty();
        for (int v : e.corners)
            on_bottom &= std::abs(double(m.vertices[v].z())) < 1e-4;
        if (on_bottom)
            (e.kind == Slic3r::MeshEdgeFinish::Kind::Rim ? rims : outer).push_back(i);
    }
}

void check_bidirectional_chamfer_and_resize()
{
    namespace EF = Slic3r::MeshEdgeFinish;
    const Eigen::Matrix3d id_mat = Eigen::Matrix3d::Identity();

    struct Specimen {
        const char *label;
        int sides;
        int hole_count;
    };
    const std::vector<Specimen> specimens{
        {"H1-N24", 24, 1},
        {"H1-N32", 32, 1},
        {"H2-N32", 32, 2}
    };

    for (const auto &sp : specimens) {
        std::vector<indexed_triangle_set> tiles(size_t(sp.hole_count),
            custom_tile(sp.sides, 16.f, 6.f, {{6.f, 1.5f}, {0.f, 1.5f}}, true));
        const indexed_triangle_set base = weld_tiles_x(tiles, 16.f, 32.f);

        // Order A: Chamfer (outer, rims, outer+rims, rims+outer) -> FaceEdit analyze & DeltaOffset +0.15 mm resize
        const auto ef_base = EF::analyze(base, id_mat, run);
        check(bool(ef_base), std::string(sp.label) + " EF analyze baseline");
        std::vector<size_t> outer, rims;
        collect_bottom_edges(*ef_base, base, outer, rims);
        check(outer.size() == 4 && int(rims.size()) == sp.hole_count,
            std::string(sp.label) + " baseline bottom edges");

        std::vector<size_t> outer_plus_rims = outer;
        outer_plus_rims.insert(outer_plus_rims.end(), rims.begin(), rims.end());
        std::vector<size_t> rims_plus_outer = rims;
        rims_plus_outer.insert(rims_plus_outer.end(), outer.begin(), outer.end());

        const std::array<std::pair<const char *, std::vector<size_t>>, 4> combos{{
            {"outer", outer},
            {"rims", rims},
            {"outer+rims", outer_plus_rims},
            {"rims+outer", rims_plus_outer}
        }};

        for (const auto &[mode_name, sel_edges] : combos) {
            const std::string tag = std::string(sp.label) + " [chamfer->resize " + mode_name + "]";
            const auto cut = EF::finish(*ef_base, sel_edges, EF::Operation::Chamfer, 0.4, 0.45, run);
            check(cut.error == EF::Error::None, tag + " EF finish err=" + std::to_string(int(cut.error)));
            check(Slic3r::TriangleMesh(cut.mesh).stats().open_edges == 0, tag + " open edges after chamfer");

            const auto fe = prepare(cut.mesh);
            auto holes = find_all_holes(*fe, run);
            check(int(holes.size()) == sp.hole_count, tag + " find_all_holes count=" + std::to_string(holes.size()));
            std::sort(holes.begin(), holes.end(), [&](const auto &a, const auto &b) {
                return (fe->geometry->local_origin + a->center).x() < (fe->geometry->local_origin + b->center).x();
            });

            const bool rim_chamfered = std::string(mode_name) != "outer";
            const double expected_outer_d = 3.0 + 2. * (0.4 / std::cos(PI / double(sp.sides)));
            for (const auto &h : holes) {
                check(h->profile.opening_count == 2, tag + " opening_count");
                check(h->profile.min_gon_sides == uint16_t(sp.sides), tag + " min_gon_sides");
                near(6.0, h->profile.total_depth, (tag + " total_depth").c_str());
                near(3.0, h->diameters.front(), (tag + " bore diameter").c_str());
                if (rim_chamfered) {
                    check(h->diameters.size() == 2, tag + " chamfered stage count");
                    near(expected_outer_d, h->diameters.back(), (tag + " chamfer outer diameter").c_str());
                    check(h->profile.segments.size() == 2, tag + " segment count");
                    check(h->profile.segments[0].kind == HoleSegmentKind::ConicalBevel, tag + " primary bevel segment");
                    near(0.4, h->profile.segments[0].axial_len, (tag + " bevel axial_len").c_str());
                    check(h->profile.segments[1].kind == HoleSegmentKind::Cylinder, tag + " bore cylinder segment");
                    near(5.6, h->profile.segments[1].axial_len, (tag + " bore axial_len").c_str());
                } else {
                    check(h->diameters.size() == 1, tag + " unchamfered stage count");
                }
            }

            // On multi-hole plate, verify single-hole resize leaves unselected hole untouched.
            if (sp.hole_count > 1) {
                Request single_req;
                single_req.operation = Operation::Diameter;
                single_req.use_batch_targets = true;
                single_req.target_holes = {holes.front()};
                single_req.diameter_mode = DiameterEditMode::DeltaOffset;
                single_req.value = 0.15;
                const auto one_res = edit(*fe, single_req, run);
                check(one_res.error == Error::None, tag + " single hole resize");
                check(one_res.edited_holes.size() == 1, tag + " edited_holes count 1");
                check(one_res.source_facets.size() == one_res.mesh.indices.size(), tag + " source_facets size");
                const auto fe_one = prepare(one_res.mesh);
                auto after_one = find_all_holes(*fe_one, run);
                check(int(after_one.size()) == sp.hole_count, tag + " hole count after single resize");
                std::sort(after_one.begin(), after_one.end(), [&](const auto &a, const auto &b) {
                    return (fe_one->geometry->local_origin + a->center).x() < (fe_one->geometry->local_origin + b->center).x();
                });
                near(3.15, after_one[0]->diameters.front(), (tag + " resized hole 0 bore").c_str());
                near(3.00, after_one[1]->diameters.front(), (tag + " untouched hole 1 bore").c_str());
            }

            // Batch resize all holes by +0.15 mm and verify preserved 0.4 mm x 45-deg chamfer leg.
            Request batch_req;
            batch_req.operation = Operation::Diameter;
            batch_req.use_batch_targets = true;
            for (const auto &h : holes)
                batch_req.target_holes.push_back(h);
            batch_req.diameter_mode = DiameterEditMode::DeltaOffset;
            batch_req.value = 0.15;
            const auto resized = edit(*fe, batch_req, run);
            check(resized.error == Error::None, tag + " batch resize err=" + std::to_string(int(resized.error)));
            check(Slic3r::TriangleMesh(resized.mesh).stats().open_edges == 0, tag + " open edges after resize");
            check(int(resized.edited_holes.size()) == sp.hole_count, tag + " edited_holes batch count");
            check(resized.source_facets.size() == resized.mesh.indices.size(), tag + " batch source_facets");
            check(bool(EF::analyze(resized.mesh, id_mat, run)), tag + " EF re-analyze after resize");

            const auto fe_after = prepare(resized.mesh);
            const auto holes_after = find_all_holes(*fe_after, run);
            check(int(holes_after.size()) == sp.hole_count, tag + " re-find_all_holes after resize");
            for (const auto &h : holes_after) {
                near(3.15, h->diameters.front(), (tag + " resized bore 3.15").c_str());
                if (rim_chamfered) {
                    near(expected_outer_d + 0.15, h->diameters.back(), (tag + " preserved chamfer outer leg").c_str());
                    near(0.4, h->profile.segments[0].axial_len, (tag + " preserved chamfer axial depth 0.4").c_str());
                }
            }
        }

        // Order B: FaceEdit DeltaOffset +0.15 mm resize -> EdgeFinish analyze & 0.4 mm chamfer across all 4 combos
        const auto fe_orig = prepare(base);
        const auto orig_holes = find_all_holes(*fe_orig, run);
        check(int(orig_holes.size()) == sp.hole_count, std::string(sp.label) + " orig hole count");
        Request pre_req;
        pre_req.operation = Operation::Diameter;
        pre_req.use_batch_targets = true;
        for (const auto &h : orig_holes)
            pre_req.target_holes.push_back(h);
        pre_req.diameter_mode = DiameterEditMode::DeltaOffset;
        pre_req.value = 0.15;
        const auto pre_resized = edit(*fe_orig, pre_req, run);
        check(pre_resized.error == Error::None, std::string(sp.label) + " Order B pre-resize");

        const auto ef_after_resize = EF::analyze(pre_resized.mesh, id_mat, run);
        check(bool(ef_after_resize), std::string(sp.label) + " Order B EF analyze");
        std::vector<size_t> b_outer, b_rims;
        collect_bottom_edges(*ef_after_resize, pre_resized.mesh, b_outer, b_rims);
        check(b_outer.size() == 4 && int(b_rims.size()) == sp.hole_count,
            std::string(sp.label) + " Order B bottom edges recognized after resize");

        std::vector<size_t> b_outer_rims = b_outer;
        b_outer_rims.insert(b_outer_rims.end(), b_rims.begin(), b_rims.end());
        std::vector<size_t> b_rims_outer = b_rims;
        b_rims_outer.insert(b_rims_outer.end(), b_outer.begin(), b_outer.end());

        const std::array<std::pair<const char *, std::vector<size_t>>, 4> b_combos{{
            {"outer", b_outer},
            {"rims", b_rims},
            {"outer+rims", b_outer_rims},
            {"rims+outer", b_rims_outer}
        }};
        for (const auto &[mode_name, sel_edges] : b_combos) {
            const std::string tag = std::string(sp.label) + " [resize->chamfer " + mode_name + "]";
            const auto cut = EF::finish(*ef_after_resize, sel_edges, EF::Operation::Chamfer, 0.4, 0.45, run);
            check(cut.error == EF::Error::None, tag + " EF finish err=" + std::to_string(int(cut.error)));
            check(Slic3r::TriangleMesh(cut.mesh).stats().open_edges == 0, tag + " open edges");
            const auto fe_final = prepare(cut.mesh);
            const auto final_holes = find_all_holes(*fe_final, run);
            check(int(final_holes.size()) == sp.hole_count, tag + " final hole count");
            for (const auto &h : final_holes)
                near(3.15, h->diameters.front(), (tag + " final bore 3.15").c_str());
        }
    }
}

void check_hole_spec_matrix_and_batch(const std::filesystem::path &directory)
{
    // 9-tile plate along X (pitch = 24 mm, half_w = 12 mm, height = 10 mm):
    // 0: Ø3.00 through-hole (x = 0)
    // 1: Ø3.00 through-hole #2 (x = 24)
    // 2: Ø3.04 dowel through-hole (x = 48)
    // 3: Ø3.00 flat-bottom blind hole (x = 72, z = 2..10)
    // 4: Ø6/Ø3 shallow cylindrical counterbore (x = 96, depth = 2.0 mm)
    // 5: Ø6/Ø3 deep cylindrical counterbore (x = 120, depth = 4.0 mm)
    // 6: Ø6/Ø3 1.5 mm cylindrical counterbore (x = 144, depth = 1.5 mm)
    // 7: Ø6/Ø3 top forward 90-deg countersink (x = 168, depth = 1.5 mm)
    // 8: Ø6/Ø3 bottom reverse 90-deg countersink (x = 192, depth = 1.5 mm)
    const std::vector<indexed_triangle_set> tiles{
        custom_tile(32, 12.f, 10.f, {{10.f, 1.50f}, {0.f, 1.50f}}, true),
        custom_tile(32, 12.f, 10.f, {{10.f, 1.50f}, {0.f, 1.50f}}, true),
        custom_tile(32, 12.f, 10.f, {{10.f, 1.52f}, {0.f, 1.52f}}, true),
        custom_tile(32, 12.f, 10.f, {{10.f, 1.50f}, {2.f, 1.50f}}, false),
        custom_tile(32, 12.f, 10.f, {{10.f, 3.00f}, {8.f, 3.00f}, {8.f, 1.50f}, {0.f, 1.50f}}, true),
        custom_tile(32, 12.f, 10.f, {{10.f, 3.00f}, {6.f, 3.00f}, {6.f, 1.50f}, {0.f, 1.50f}}, true),
        custom_tile(32, 12.f, 10.f, {{10.f, 3.00f}, {8.5f, 3.00f}, {8.5f, 1.50f}, {0.f, 1.50f}}, true),
        custom_tile(32, 12.f, 10.f, {{10.f, 3.00f}, {8.5f, 1.50f}, {0.f, 1.50f}}, true),
        custom_tile(32, 12.f, 10.f, {{10.f, 1.50f}, {1.5f, 1.50f}, {0.f, 3.00f}}, true)
    };
    const indexed_triangle_set mesh = weld_tiles_x(tiles, 12.f, 24.f);
    fixtures(directory, "nine-hole-specs", mesh);
    const auto a = prepare(mesh);
    SkippedHoleInfo skipped;
    auto holes = find_all_holes(*a, run, &skipped);
    check(holes.size() == 9, "9 distinct recognized holes");
    check(skipped.coarse_polygon_openings == 0 && skipped.non_closed_or_irregular == 0, "no skipped holes on clean spec plate");

    std::sort(holes.begin(), holes.end(), [&](const auto &x, const auto &y) {
        return (a->geometry->local_origin + x->center).x() < (a->geometry->local_origin + y->center).x();
    });

    const auto x_index = [&](const Hole &h) {
        return int(std::lround((a->geometry->local_origin + h.center).x() / 24.));
    };
    for (int i = 0; i < 9; ++i)
        check(x_index(*holes[i]) == i, "hole X slot index");

    // 1. Ø3.00 through-hole matches ONLY tiles 0 & 1 (strictly rejects Ø3.04, blind, counterbores, countersinks)
    const auto m_single = match_same_spec_holes(*a, holes, *holes[0], HoleMatchScope::Single);
    check(m_single.size() == 1 && x_index(*m_single[0]) == 0, "Single scope matches only reference");
    for (auto scope : {HoleMatchScope::ParallelSameSpec, HoleMatchScope::AllSameSpec}) {
        const auto m = match_same_spec_holes(*a, holes, *holes[0], scope);
        check(m.size() == 2 && x_index(*m[0]) == 0 && x_index(*m[1]) == 1,
            "Ø3.00 through-hole matches only the two Ø3.00 through-holes");
    }

    // 2. Ø3.04 dowel hole never matches Ø3.00
    check(match_same_spec_holes(*a, holes, *holes[2], HoleMatchScope::AllSameSpec).size() == 1,
        "Ø3.04 strictly isolated from Ø3.00");

    // 3. Ø3.00 blind hole never matches through-holes
    check(holes[3]->profile.opening_count == 1 && holes[3]->profile.segments.back().kind == HoleSegmentKind::FlatBottomCap,
        "blind hole profile has FlatBottomCap");
    check(match_same_spec_holes(*a, holes, *holes[3], HoleMatchScope::AllSameSpec).size() == 1,
        "blind hole strictly isolated from through-holes");

    // 4. Shallow (2.0 mm) vs deep (4.0 mm) vs 1.5 mm counterbore never cross-match
    for (int cb_idx : {4, 5, 6})
        check(match_same_spec_holes(*a, holes, *holes[cb_idx], HoleMatchScope::AllSameSpec).size() == 1,
            "counterbores of different depths or vs countersink strictly isolated");

    // 5. Top forward 90-deg countersink (tile 7) vs bottom reverse 90-deg countersink (tile 8)
    const auto cs_parallel = match_same_spec_holes(*a, holes, *holes[7], HoleMatchScope::ParallelSameSpec);
    check(cs_parallel.size() == 1 && x_index(*cs_parallel[0]) == 7,
        "ParallelSameSpec rejects reverse countersink and cylindrical counterbore");
    const auto cs_all = match_same_spec_holes(*a, holes, *holes[7], HoleMatchScope::AllSameSpec);
    check(cs_all.size() == 2 && x_index(*cs_all[0]) == 7 && x_index(*cs_all[1]) == 8,
        "AllSameSpec matches opposite-facing countersink of identical spec while rejecting counterbores");

    // 6. CRITICAL: Empty target_holes with use_batch_targets == true MUST return Error::Selection (never fall back to request.hole!)
    Request empty_batch;
    empty_batch.operation = Operation::Diameter;
    empty_batch.use_batch_targets = true;
    empty_batch.hole = holes[0];
    empty_batch.value = 3.5;
    check(edit(*a, empty_batch, run).error == Error::Selection, "empty batch target_holes must not fall back to request.hole");

    // Duplicate hole in target_holes must return Error::Boundary
    Request dup_batch = empty_batch;
    dup_batch.target_holes = {holes[0], holes[0]};
    check(edit(*a, dup_batch, run).error == Error::Boundary, "duplicate shared-vertex target_holes rejected");

    // 7. Atomic batch edit on the two Ø3.00 through-holes leaves Ø3.04 and all other features untouched
    Request batch;
    batch.operation = Operation::Diameter;
    batch.use_batch_targets = true;
    batch.target_holes = {holes[0], holes[1]};
    Request move = batch;
    move.operation = Operation::MoveHole;
    move.direction = Vec3::UnitY();
    move.value = 1.25;
    const auto shifted = edit(*a, move, run);
    check(shifted.error == Error::None && shifted.edited_holes.size() == 2, "move two holes together");
    auto moved = prepare(shifted.mesh);
    const auto moved_holes = find_all_holes(*moved, run);
    check(moved_holes.size() == 9, "batch move preserves all holes");
    for (const auto &h : moved_holes) {
        const Vec3 c = moved->geometry->local_origin + h->center;
        near(c.x() < 36. ? 1.25 : 0., c.y(), "only selected holes move");
    }
    move.target_holes.clear();
    move.hole = holes[0];
    check(edit(*a, move, run).error == Error::Selection, "empty move does not move the seed");
    batch.diameter_mode = DiameterEditMode::DeltaOffset;
    batch.diameter_deltas = {0.30};
    const auto res = edit(*a, batch, run);
    check(res.error == Error::None, "atomic batch resize of two Ø3.00 holes");
    check(res.edited_holes.size() == 2, "edited_holes records both batch targets");
    check(res.source_facets.size() == res.mesh.indices.size(), "source_facets populated for batch resize");
    near(0., res.edited_holes[0].new_center.x(), "edited_holes[0] local center X");
    near(24., res.edited_holes[1].new_center.x(), "edited_holes[1] local center X");
    near(3.30, res.edited_holes[0].new_diameters.front(), "edited_holes[0] new diameter");

    const auto a_after = prepare(res.mesh);
    auto after_holes = find_all_holes(*a_after, run);
    check(after_holes.size() == 9, "all 9 holes remain valid after batch resize");
    std::sort(after_holes.begin(), after_holes.end(), [&](const auto &x, const auto &y) {
        return (a_after->geometry->local_origin + x->center).x() < (a_after->geometry->local_origin + y->center).x();
    });
    near(3.30, after_holes[0]->diameters.front(), "tile 0 resized to Ø3.30");
    near(3.30, after_holes[1]->diameters.front(), "tile 1 resized to Ø3.30");
    near(3.04, after_holes[2]->diameters.front(), "tile 2 Ø3.04 untouched");
    near(3.00, after_holes[3]->diameters.front(), "tile 3 blind Ø3.00 untouched");
    near(3.00, after_holes[4]->diameters.front(), "tile 4 counterbore untouched");
    near(3.00, after_holes[7]->diameters.front(), "tile 7 countersink untouched");
}

void check_wall_breach_skipped_and_provenance()
{
    // 1. Adjacent-hole wall-breach self-intersection rejection:
    // Two Ø4.0 through-holes separated by 4.6 mm pitch (half_w = 2.3 mm -> 0.6 mm separating wall).
    const std::vector<indexed_triangle_set> close_tiles{
        custom_tile(32, 2.3f, 6.f, {{6.f, 2.0f}, {0.f, 2.0f}}, true),
        custom_tile(32, 2.3f, 6.f, {{6.f, 2.0f}, {0.f, 2.0f}}, true)
    };
    const auto close_mesh = weld_tiles_x(close_tiles, 2.3f, 4.6f);
    const auto close_a = prepare(close_mesh);
    const auto close_holes = find_all_holes(*close_a, run);
    check(close_holes.size() == 2, "two close holes recognized");

    Request safe_expand;
    safe_expand.operation = Operation::Diameter;
    safe_expand.use_batch_targets = true;
    safe_expand.target_holes = {close_holes[0], close_holes[1]};
    safe_expand.diameter_mode = DiameterEditMode::DeltaOffset;
    safe_expand.value = 0.20; // Ø4.0 -> Ø4.2, remaining wall = 0.4 mm
    check(edit(*close_a, safe_expand, run).error == Error::None, "safe adjacent hole expansion succeeds");

    Request breach_expand = safe_expand;
    breach_expand.value = 0.80; // Ø4.0 -> Ø4.8, radii sum 2.4 + 2.4 = 4.8 > 4.6 pitch -> wall breach!
    check(edit(*close_a, breach_expand, run).error == Error::Boundary,
        "adjacent-hole wall-breach self-intersection must be rejected");

    // 2. SkippedHoleInfo reporting for < 8-gon coarse circular opening (hexagon) and non-circular cutout (square)
    const std::vector<indexed_triangle_set> mixed_tiles{
        custom_tile(24, 10.f, 6.f, {{6.f, 2.0f}, {0.f, 2.0f}}, true, InnerShape::Circle),
        custom_tile(24, 10.f, 6.f, {{6.f, 2.0f}, {0.f, 2.0f}}, true, InnerShape::Hexagon),
        custom_tile(24, 10.f, 6.f, {{6.f, 2.0f}, {0.f, 2.0f}}, true, InnerShape::Square)
    };
    const auto mixed_mesh = weld_tiles_x(mixed_tiles, 10.f, 20.f);
    const auto mixed_a = prepare(mixed_mesh);
    SkippedHoleInfo skipped;
    const auto valid_holes = find_all_holes(*mixed_a, run, &skipped);
    check(valid_holes.size() == 1 && valid_holes[0]->profile.min_gon_sides == 24, "only 24-gon circular hole accepted");
    check(skipped.coarse_polygon_openings == 2, "6-gon through-hole reports 2 coarse polygon openings");
    check(skipped.non_closed_or_irregular == 2, "square through-cutout reports 2 non-circular openings");

    // 3. EditedPlaneMap & source_facets provenance on planar offset
    const auto b_mesh = boss();
    const auto b_a = prepare(b_mesh);
    const int cap = planar(*b_a, Vec3::UnitZ(), 8.);
    Request offset_req;
    offset_req.patches = {cap};
    offset_req.value = 2.5;
    const auto off_res = edit(*b_a, offset_req, run);
    check(off_res.error == Error::None, "boss offset provenance");
    check(off_res.edited_planes.size() == 1 && off_res.edited_planes[0].old_patch == cap, "EditedPlaneMap recorded");
    near(8.0, off_res.edited_planes[0].old_origin.z(), "old plane Z");
    near(10.5, off_res.edited_planes[0].new_origin.z(), "new plane Z");
    check(off_res.source_facets.size() == off_res.mesh.indices.size(), "planar offset source_facets size");
    for (uint32_t sf : off_res.source_facets)
        check(sf < b_mesh.indices.size(), "valid source_facet index");
}

void check_hole_table_dimensions(const std::filesystem::path &directory)
{
    namespace HT = Slic3r::HoleTable;
    using Type = HT::HoleTypeKind;
    std::vector<indexed_triangle_set> tiles;
    auto inspect = [&](const indexed_triangle_set &mesh, Type expected) {
        if (tiles.size() < 6)
            tiles.push_back(mesh);
        const auto holes = HT::extract_hole_entries(mesh, Eigen::Matrix3d::Identity(), {});
        check(holes.size() == 1, "one physical hole per row");
        check(holes.front().type == expected, std::string("wrong hole type: ") + HT::hole_type_label(holes.front().type));
        return HT::format_csv_utf8(holes);
    };
    const auto cb = inspect(plate({{10,5.5f},{9.5f,5},{7,5},{7,2.5f},{0,2.5f}}, true), Type::Counterbore);
    check(cb.find("CounterboreDiameter_mm,CounterboreDepth_mm") != std::string::npos &&
          cb.find(",10.000,3.000,") != std::string::npos, "counterbore depth includes the rim break");
    check(cb.find("Chamfer") != std::string::npos, "separate chamfer");
    check(cb.find("Chamfer,Entrance,0.000,0.500,11.000,10.000,0.500,45.000,90.000,") != std::string::npos,
          "chamfer radii and angles");
    const auto both = inspect(plate({{10,3.5f},{9,2.5f},{0.5f,2.5f},{0,3}}, true), Type::Through);
    check(both.find(",2,0,Chamfer,Entrance") != std::string::npos && both.find("Chamfer,Exit") != std::string::npos,
          "20% inclusive and both rims");
    const auto blind = inspect(plate({{10,3},{9.5f,2.5f},{2,2.5f}}, false), Type::Blind);
    check(blind.find(",Blind,7.500,") != std::string::npos && blind.find("FlatBottom,Interior,8.000") != std::string::npos,
          "blind floor and straight bore");
    {
        // 118-deg conical drill-tip blind hole (Ø2.5, straight bore 7.5 mm, drill tip ~0.751 mm, total depth ~8.251 mm)
        indexed_triangle_set drilled = plate({{10.f, 1.25f}, {2.5f, 1.25f}}, false);
        const double tip_len = 1.25 / std::tan(59. * PI / 180.);
        const float z_apex = float(2.5 - tip_len);
        const int last = int(drilled.vertices.size()) - 1 - n; // last ring before bottom center vertex
        drilled.indices.erase(drilled.indices.end() - (n - 2), drilled.indices.end());
        const int apex = int(drilled.vertices.size());
        drilled.vertices.emplace_back(0.f, 0.f, z_apex);
        for (int i = 0; i < n; ++i)
            drilled.indices.emplace_back(apex, last + i, last + (i + 1) % n);
        const auto drill_holes = HT::extract_hole_entries(drilled, Eigen::Matrix3d::Identity(), {});
        check(drill_holes.size() == 1 && drill_holes.front().type == Type::Blind, "conical drill-tip blind hole recognized");
        const std::string dcsv = HT::format_csv_utf8(drill_holes);
        check(dcsv.find(",Blind,2.500,8.251,2,") != std::string::npos &&
              dcsv.find(",Blind,7.500,,,0,0,Cylinder,Entrance,0.000,7.500,2.500,2.500,,,,,ConicalBottom,Interior,7.500,0.751,2.500,0.000,1.250,59.000,118.000,") != std::string::npos,
              "conical drill-tip CSV dimensions: " + dcsv);
        // Verify Hole Edit Diameter & MoveHole work cleanly on a conical drill-tip blind hole
        auto da = prepare(drilled);
        auto dh = find_all_holes(*da, run);
        check(dh.size() == 1 && dh.front()->diameters.size() == 1, "conical drill-tip FE::find_all_holes");
        Request req_d;
        req_d.operation = Operation::Diameter;
        req_d.hole = dh.front();
        req_d.value = 3.0;
        const auto rd = edit(*da, req_d, run);
        check(rd.error == Error::None, "conical drill-tip Diameter edit");
        Request req_m;
        req_m.operation = Operation::MoveHole;
        req_m.hole = dh.front();
        req_m.direction = Vec3(1., 0., 0.);
        req_m.value = 1.0;
        const auto rm = edit(*da, req_m, run);
        check(rm.error == Error::None, "conical drill-tip MoveHole edit");
        // Verify datum plane switch + idempotent reconcile preserves hole ID
        HT::VolumeHoleMap dmap;
        const auto r1 = HT::reconcile_hole_map(dmap, drill_holes, 42);
        Slic3r::EngineeringDatum::VolumeDatum side_datum;
        side_datum.is_custom = true;
        side_datum.z_axis = Vec3(1., 0., 0.);
        side_datum.x_axis = Vec3(0., 1., 0.);
        side_datum.orthonormalize();
        const auto det_side = HT::extract_hole_entries(drilled, Eigen::Matrix3d::Identity(), side_datum);
        const auto r2 = HT::reconcile_hole_map(dmap, det_side, 42);
        check(r2.size() == 1 && r2.front().id == r1.front().id && r2.front().is_tilted,
              "datum switch + reconcile preserves hole ID");
        // Verify multi-face distinct prefixes (H for datum, A/B for distinct non-datum faces) & bilingual CSV with UTF-8 BOM
        HT::HoleEntry h_z = drill_holes.front();
        h_z.is_tilted = false; h_z.tilt_deg = 0.; h_z.local_axis = Vec3(0., 0., 1.); h_z.local_center = Vec3(10., 10., 0.);
        HT::HoleEntry h_x = drill_holes.front();
        h_x.is_tilted = true;  h_x.tilt_deg = 90.; h_x.local_axis = Vec3(-1., 0., 0.); h_x.local_center = Vec3(0., 20., 5.);
        HT::HoleEntry h_y1 = drill_holes.front();
        h_y1.is_tilted = true; h_y1.tilt_deg = 90.; h_y1.local_axis = Vec3(0., 1., 0.); h_y1.local_center = Vec3(30., 7., 5.);
        HT::HoleEntry h_y2 = drill_holes.front();
        h_y2.is_tilted = true; h_y2.tilt_deg = 90.; h_y2.local_axis = Vec3(0., 1., 0.); h_y2.local_center = Vec3(40., 7., 5.);
        HT::VolumeHoleMap mf_map;
        const auto mf_rows = HT::reconcile_hole_map(mf_map, {h_z, h_y1, h_y2, h_x}, 99);
        check(mf_rows.size() == 4 && mf_rows[0].id == "H1" && mf_rows[1].id == "A1" &&
              mf_rows[2].id == "A2" && mf_rows[3].id == "B1",
              "distinct faces get distinct prefixes (H, A, B)");
        std::string enc_mf = mf_map.encode_3mf();
        HT::VolumeHoleMap dec_mf;
        check(HT::VolumeHoleMap::decode_3mf(enc_mf, dec_mf) && dec_mf.records.size() == 4,
              "multi-face A/B prefixes round-trip in 3MF v1");
        const auto faces = HT::classify_hole_faces(mf_rows, Eigen::Matrix3d::Identity(), {});
        check(faces.size() == 4 && faces[0].key == "Datum_Z" && faces[1].key == "Side_+Y" && faces[3].key == "Side_-X",
              "classify_hole_faces assigns distinct face keys");
        const std::string bi_csv = HT::format_csv_bilingual_utf8(mf_rows, faces);
        check(bi_csv.rfind("\xEF\xBB\xBF", 0) == 0 &&
              bi_csv.find("(ID)") != std::string::npos &&
              bi_csv.find("(Face)") != std::string::npos &&
              bi_csv.find("(Blind)") != std::string::npos &&
              bi_csv.find("(ConicalBottom)") != std::string::npos &&
              bi_csv.find("Side (-X)") != std::string::npos,
              "bilingual CSV has UTF-8 BOM, headers, face labels, and ConicalBottom");
    }
    const auto sink = inspect(plate({{10,5},{7.5f,2.5f},{0,2.5f}}, true), Type::Countersink);
    check(sink.find("Countersink,Entrance,0.000,2.500,10.000,5.000,2.500,45.000,90.000,") != std::string::npos,
          "countersink diameter, depth and included angle");
    const auto stepped = inspect(plate({{10,6},{8,6},{8,4},{5,4},{5,2},{0,2}}, true), Type::Stepped);
    check(stepped.find("Cylinder,Interior,2.000,3.000,8.000,8.000") != std::string::npos &&
          stepped.find("Cylinder,Exit,5.000,5.000,4.000,4.000") != std::string::npos, "all step depths");
    for (int count : {3, 4, 12, 24}) {
        std::vector<std::pair<float, float>> profile;
        for (int i = 0; i <= count; ++i) {
            const double angle = i * PI / (2 * count);
            profile.emplace_back(float(9.5 + 0.5 * std::cos(angle)), float(5.5 - 0.5 * std::sin(angle)));
        }
        profile.insert(profile.end(), {{7,5},{7,2.5f},{0,2.5f}});
        std::cout << "R0.5 counterbore: " << count << " segments\n";
        const auto rounded = inspect(custom_tile(count == 12 ? 720 : n, 16, 10, profile, true), Type::Counterbore);
        check(rounded.find(",10.000,3.000,0,1,Fillet,Entrance,0.000,0.500,11.000,10.000,0.500,,,0.500,") != std::string::npos,
              "fillet must not consume counterbore diameter or depth: " + rounded);
    }
    const auto mixed = weld_tiles_x(tiles, 16, 32);
    const auto holes = HT::extract_hole_entries(mixed, Eigen::Matrix3d::Identity(), {});
    check(holes.size() == tiles.size(), "mixed plate preserves all holes");
    HT::VolumeHoleMap map;
    const auto rows = HT::reconcile_hole_map(map, holes, 1);
    const std::string csv = HT::format_csv_utf8(rows);
    const auto columns = std::count(csv.begin(), csv.begin() + csv.find('\n'), ',');
    for (size_t pos = csv.find('\n') + 1; pos < csv.size();) {
        const auto end = csv.find('\n', pos);
        check(end != std::string::npos && std::count(csv.begin() + pos, csv.begin() + end, ',') == columns,
              "every CSV row has the full set of columns");
        pos = end + 1;
    }
    if (!directory.empty()) {
        fixtures(directory, "hole-dimensions", mixed);
        check(HT::export_csv_utf8((directory / "hole-dimensions.csv").string(), rows), "export mixed hole table");
    }
}

void benchmark()
{
    using Clock = std::chrono::steady_clock;
    std::cout << "specimen,triangles,trial,analyze_ms,hole_pick_ms,preview_geometry_ms,mesh_stats_ms,hull_ms,output_faces,volume\n";
    for (int specimen = 0; specimen < 3; ++specimen) {
        auto mesh = specimen == 0 ? boss() : plate(specimen == 1 ?
            std::vector<std::pair<float, float>>{{10.f, 5.f}, {7.f, 5.f}, {7.f, 2.5f}, {0.f, 2.5f}} :
            std::vector<std::pair<float, float>>{{10.f, 14.f}, {0.f, 14.f}}, true);
        const size_t picked_face = 4;
        subdivide(mesh, specimen == 0 ? 6 : 0);
        for (int trial = 0; trial < 21; ++trial) {
            Request request;
            const auto start = Clock::now();
            const auto analysis = prepare(mesh);
            const auto analyzed = Clock::now();
            if (specimen != 0) {
                request.hole = find_hole(*analysis, int(picked_face), run);
                check(bool(request.hole), "benchmark hole");
                request.operation = Operation::MoveHole;
                request.direction = Vec3::UnitX();
                request.value = specimen == 1 ? 2. : .5;
            } else {
                request.patches = {planar(*analysis, Vec3::UnitZ(), 8.)};
                request.value = 1.;
            }
            const auto picked = Clock::now();
            auto result = edit(*analysis, request, run);
            const auto edited = Clock::now();
            check(result.error == Error::None, "benchmark edit");
            Slic3r::TriangleMesh output(std::move(result.mesh));
            const auto constructed = Clock::now();
            auto hull = output.convex_hull_3d();
            const auto finished = Clock::now();
            check(!hull.empty(), "benchmark hull");
            const auto ms = [](auto from, auto to) { return std::chrono::duration<double, std::milli>(to - from).count(); };
            std::cout << (specimen == 0 ? "dense-boss" : specimen == 1 ? "counterbore" : "thin-wall")
                << ',' << mesh.indices.size() << ',' << trial << ',' << ms(start, analyzed) << ',' << ms(analyzed, picked)
                << ',' << ms(picked, edited) << ',' << ms(edited, constructed) << ',' << ms(constructed, finished)
                << ',' << output.its.indices.size() << ',' << output.volume() << '\n';
        }
    }
}
} // namespace

int main(int argc, char **argv)
try {
    if (argc == 2 && std::string(argv[1]) == "--benchmark") {
        benchmark();
        return 0;
    }
    if (argc == 2 && std::string(argv[1]) == "--benchmark-cache") {
        benchmark_cached_validation();
        return 0;
    }
    if (argc == 4 && std::string(argv[1]) == "--check-feed-base") {
        check_feed_base(argv[2], argv[3]);
        return 0;
    }
    std::filesystem::path directory;
    if (argc > 1) {
        directory = argv[1];
        std::filesystem::create_directories(directory);
    }
    planar_cases(directory);
    hole_cases(directory);
    check_hole_table_dimensions(directory);
    cached_validation_cases();
    check_multiple_holes(directory);
    check_bidirectional_chamfer_and_resize();
    check_hole_spec_matrix_and_batch(directory);
    check_wall_breach_skipped_and_provenance();
    std::cout << "Face edit cases passed\n";
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
