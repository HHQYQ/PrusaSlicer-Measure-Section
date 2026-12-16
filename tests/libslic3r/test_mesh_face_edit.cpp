///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "libslic3r/MeshFaceEdit.hpp"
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
        fixtures(directory, name, original);
        auto a = prepare(original);
        auto hole = locate_hole(*a);
        check(hole->openings.size() == (through ? 2 : 1), "opening count");
        const size_t expected_stages = profile.size() == 2 ? 1 : profile.size() == 6 ? 3 : 2;
        check(hole->diameters.size() == expected_stages, "stage count");
        Request r;
        r.hole = hole;
        r.operation = Operation::Diameter;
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
    r = {};
    r.patches = {beveled_top};
    r.offset_axis = OffsetAxis::X;
    check(edit(*beveled, r, run).error == Error::OffsetDirection, "X is parallel to the top");
    r.patches = {int(std::max_element(beveled->geometry->patch_normals.begin(), beveled->geometry->patch_normals.end(),
        [](const Vec3 &a, const Vec3 &b) { return a.x() < b.x(); }) - beveled->geometry->patch_normals.begin())};
    r.value = 1.;
    check(edit(*beveled, r, run).error == Error::None, "offset the side along X");
    r.patches = {beveled_top};
    r.offset_axis = OffsetAxis::Z;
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
    cached_validation_cases();
    check_multiple_holes(directory);
    std::cout << "Face edit cases passed\n";
    return 0;
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
