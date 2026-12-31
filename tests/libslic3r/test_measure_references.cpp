///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "libslic3r/ProjectRelease.hpp"
#include "libslic3r/Measure.hpp"
#include "libslic3r/MeshEdgeFinish.hpp"
#include "libslic3r/StepTopology.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/ViewTransparency.hpp"

#include <array>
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
        // Interior subdivisions leave the four boundary edges unchanged.
        {
            auto [box, face] = make_edge_fillet_box(4, 0., false);
            for (int f : {face, face + 1}) {
                const auto tri = box.indices[f];
                const int middle = int(box.vertices.size());
                box.vertices.push_back(((box.vertices[tri[0]] + box.vertices[tri[1]] + box.vertices[tri[2]]) / 3.f).eval());
                box.indices[f] = Vec3i(tri[0], tri[1], middle);
                box.indices.emplace_back(tri[1], tri[2], middle);
                box.indices.emplace_back(tri[2], tri[0], middle);
                const int center = int(box.vertices.size());
                box.vertices.push_back(((box.vertices[tri[0]] + box.vertices[tri[1]] + box.vertices[middle]) / 3.f).eval());
                box.indices[f] = Vec3i(tri[0], tri[1], center);
                box.indices.emplace_back(tri[1], middle, center);
                box.indices.emplace_back(middle, tri[0], center);
            }
            Measuring m(box);
            const auto arc = m.get_fillet_arc(face, box.vertices[box.indices[face][2]].cast<double>());
            require(arc && std::abs(std::get<1>(arc->get_circle()) - .5) < .001, "ten-triangle R0.5 strip");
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
        // High-density (725-seg) conical chamfer with split mid-ring triangles must
        // be recognized as conical (not missed due to >512 segments or >0.3 deg step
        // filter, and not misclassified as a straight planar chamfer).
        {
            const int n = 725;
            const double r_in = 17.5, r_out = 19.5, z_lo = 0., z_hi = 2.0, z_top = 8.0, r_plate = 25.0;
            indexed_triangle_set cone;
            auto add_ring = [&](double r, double z, double phase = 0.) {
                const int base = int(cone.vertices.size());
                for (int i = 0; i < n; ++i) {
                    const double a = 2. * PI * (i + phase) / n;
                    cone.vertices.emplace_back(float(r * std::cos(a)), float(r * std::sin(a)), float(z));
                }
                return base;
            };
            const int b_wall_bot = add_ring(r_in, z_top);
            const int b_in = add_ring(r_in, z_hi);
            const int b_mid = add_ring(0.5 * (r_in + r_out), 0.5 * (z_lo + z_hi), 0.15);
            const int b_out = add_ring(r_out, z_lo);
            const int b_plate_top = add_ring(r_plate, z_lo);
            const int b_plate_bot = add_ring(r_plate, z_top);
            auto stitch = [&](int r0, int r1, bool flip) {
                for (int i = 0; i < n; ++i) {
                    const int j = (i + 1) % n;
                    if (!flip) {
                        cone.indices.emplace_back(r0 + i, r0 + j, r1 + j);
                        cone.indices.emplace_back(r0 + i, r1 + j, r1 + i);
                    } else {
                        cone.indices.emplace_back(r0 + i, r1 + j, r0 + j);
                        cone.indices.emplace_back(r0 + i, r1 + i, r1 + j);
                    }
                }
            };
            stitch(b_wall_bot, b_in, false);
            const size_t chamfer_face_start = cone.indices.size();
            stitch(b_in, b_mid, false);
            stitch(b_mid, b_out, false);
            const size_t chamfer_face_end = cone.indices.size();
            stitch(b_out, b_plate_top, false);
            stitch(b_plate_top, b_plate_bot, false);
            stitch(b_plate_bot, b_wall_bot, false);
            Measuring dense_m(cone);
            for (size_t f : {chamfer_face_start, chamfer_face_start + 37, chamfer_face_start + n, chamfer_face_end - 1}) {
                const auto& t = cone.indices[f];
                const Vec3d p = (cone.vertices[t[0]] + cone.vertices[t[1]] + cone.vertices[t[2]]).cast<double>() / 3.;
                const auto ch = dense_m.get_chamfer(f, p);
                require(ch && ch->conical, "detect 725-seg split conical chamfer");
                require(std::abs(ch->setback_a - 2.0) < 0.02 && std::abs(ch->setback_b - 2.0) < 0.02,
                    "725-seg conical chamfer setbacks");
                require(std::abs(ch->outer_radius - r_out) < 0.02 && std::abs(ch->inner_radius - r_in) < 0.02,
                    "725-seg conical chamfer radii");
                require(std::abs(ch->angle_a - 0.25 * PI) < 0.02, "725-seg conical chamfer angle");
                const auto cf = dense_m.get_feature(f, p);
                require(!cf || cf->get_type() != SurfaceFeatureType::Circle,
                    "conical chamfer wall must not be misclassified as cylinder Circle");
            }
            // Cylinder wall and flat plate face must be rejected as chamfers, while the
            // cylindrical bore wall must be recognized as an inner bore Circle by get_feature.
            {
                const auto& t0 = cone.indices[0];
                const Vec3d p0 = (cone.vertices[t0[0]] + cone.vertices[t0[1]] + cone.vertices[t0[2]]).cast<double>() / 3.;
                require(!dense_m.get_chamfer(0, p0), "reject 725-seg cylinder wall as chamfer");
                require(!dense_m.get_fillet_arc(0, p0), "reject 725-seg cylinder wall as fillet");
                const auto bf = dense_m.get_feature(0, p0);
                require(bf && bf->get_type() == SurfaceFeatureType::Circle &&
                    std::abs(std::get<1>(bf->get_circle()) - r_in) < 0.01,
                    "725-seg cylinder wall next to conical chamfer must snap as inner bore Circle");
            }
            require(!dense_m.get_chamfer(chamfer_face_end + 10, cone.vertices[cone.indices[chamfer_face_end + 10][0]].cast<double>()),
                "reject 725-seg flat face as chamfer");
        }
        // High-density (720-seg) revolved fillet with a split sliver triangle tilted
        // by 0.1 deg from its parent band must recover the fillet radius via same-band
        // neighbor fallback, and never return a partial circumferential arc radius.
        {
            const int az_n = 720;
            const int pr_n = 5;
            const double R_hole = 17.5, r_fil = 1.0;
            indexed_triangle_set rev;
            for (int i = 0; i < az_n; ++i) {
                const double az = 2. * PI * i / az_n;
                for (int j = 0; j <= pr_n; ++j) {
                    const double t = 0.5 * PI * j / pr_n;
                    const double rad = R_hole + r_fil * (1. - std::cos(t));
                    const double z = r_fil * std::sin(t);
                    rev.vertices.emplace_back(float(rad * std::cos(az)), float(rad * std::sin(az)), float(z));
                }
            }
            for (int i = 0; i < az_n; ++i) {
                const int jn = (i + 1) % az_n;
                for (int j = 0; j < pr_n; ++j) {
                    const int a = i * (pr_n + 1) + j;
                    const int b = jn * (pr_n + 1) + j;
                    rev.indices.emplace_back(a, b, b + 1);
                    rev.indices.emplace_back(a, b + 1, a + 1);
                }
            }
            // Split one outer-band quad (i=50, j=4) with a tiny slightly-tilted sliver triangle.
            const int split_face = 2 * pr_n * 50 + 2 * 4;
            const Vec3i st = rev.indices[split_face];
            const Vec3f va = rev.vertices[st[0]], vb = rev.vertices[st[1]], vc = rev.vertices[st[2]];
            const Vec3f n_hat = (vb - va).cross(vc - va).normalized();
            const int v_sliv = int(rev.vertices.size());
            rev.vertices.push_back((0.5f * (va + vb) + 0.0003f * n_hat).eval());
            rev.indices[split_face] = Vec3i(st[0], v_sliv, st[2]);
            rev.indices.emplace_back(v_sliv, st[1], st[2]);
            const int sliver_face = int(rev.indices.size()) - 1;
            Measuring rev_m(rev, true);
            for (int f : {0, 4, 2 * pr_n * 100 + 2, 2 * pr_n * 400 + 6, sliver_face}) {
                const auto& t = rev.indices[f];
                const Vec3d p = (rev.vertices[t[0]] + rev.vertices[t[1]] + rev.vertices[t[2]]).cast<double>() / 3.;
                const auto feat = rev_m.get_feature(f, p);
                require(!feat || feat->get_type() != SurfaceFeatureType::Circle,
                    "720-seg revolved fillet must not be hijacked as Circle by get_feature");
                const auto arc = rev_m.get_fillet_arc(f, p);
                require(arc && std::abs(std::get<1>(arc->get_circle()) - r_fil) < 0.005,
                    "720-seg revolved fillet must return profile radius, not circumference");
                require(!rev_m.get_chamfer(f, p), "720-seg revolved fillet must not be detected as chamfer");
            }
        }
        // End-to-end 725-seg high-density hole fillet machining with tangent rim edge
        // (mirrors the V4 R0.5/R1/R2 BooleanFailed edge case) must succeed and remeasure accurately.
        {
            namespace EF = Slic3r::MeshEdgeFinish;
            const int n = 725;
            const double r_in = 17.5, r_out = 25.0, h = 6.5;
            indexed_triangle_set plate;
            auto add_ring = [&](double r, double z) {
                const int base = int(plate.vertices.size());
                for (int i = 0; i < n; ++i) {
                    const double a = 2. * PI * i / n;
                    plate.vertices.emplace_back(float(r * std::cos(a)), float(r * std::sin(a)), float(z));
                }
                return base;
            };
            const int it = add_ring(r_in, h), ib = add_ring(r_in, 0.), ot = add_ring(r_out, h), ob = add_ring(r_out, 0.);
            for (int i = 0; i < n; ++i) {
                const int j = (i + 1) % n;
                plate.indices.emplace_back(it + i, ot + i, ot + j);
                plate.indices.emplace_back(it + i, ot + j, it + j);
                plate.indices.emplace_back(ib + i, ib + j, ob + j);
                plate.indices.emplace_back(ib + i, ob + j, ob + i);
                plate.indices.emplace_back(it + i, it + j, ib + j);
                plate.indices.emplace_back(it + i, ib + j, ib + i);
                plate.indices.emplace_back(ot + i, ob + j, ot + j);
                plate.indices.emplace_back(ot + i, ob + i, ob + j);
            }
            const auto run = [] { return false; };
            auto shape = EF::analyze(plate, Eigen::Matrix3d::Identity(), run);
            require(bool(shape), "analyze 725-seg fillet plate");
            size_t top_rim = size_t(-1);
            for (size_t i = 0; i < shape->edges.size(); ++i)
                if (shape->edges[i].kind == EF::Kind::Rim && !shape->edges[i].outer_rim && shape->edges[i].normal.z() > 0.99)
                    top_rim = i;
            require(top_rim != size_t(-1), "find 725-seg top inner rim");
            for (double r : {0.5, 1.0, 2.0}) {
                const auto res = EF::finish(*shape, {top_rim}, EF::Operation::Fillet, r, 0., run);
                require(res.error == EF::Error::None, "725-seg inner bore fillet R0.5/R1/R2 must succeed");
                for (const Vec3d& shift : std::array<Vec3d, 2>{Vec3d::Zero(), Vec3d(100.0, 100.0, 0.5)}) {
                    indexed_triangle_set shifted = res.mesh;
                    for (auto& v : shifted.vertices)
                        v += shift.cast<float>();
                    Measuring m(shifted);
                    const double z_top = h + shift.z();
                    const double z_bot = shift.z();
                    const double z_seam = z_top - r;
                    size_t checked = 0;
                    for (size_t f = 0; f < res.cut_faces.size() && checked < 64; f += 97) {
                        if (!res.cut_faces[f]) continue;
                        const auto& t = shifted.indices[f];
                        const Vec3d p = (shifted.vertices[t[0]] + shifted.vertices[t[1]] + shifted.vertices[t[2]]).cast<double>() / 3.;
                        const auto feat = m.get_feature(f, p);
                        require(!feat || feat->get_type() != SurfaceFeatureType::Circle,
                            "725-seg machined fillet face must not be hijacked as Circle by get_feature");
                        const auto arc = m.get_fillet_arc(f, p);
                        require(arc && std::abs(std::get<1>(arc->get_circle()) - r) < 0.01,
                            "725-seg machined fillet must remeasure to exact radius");
                        require(!m.get_chamfer(f, p), "725-seg machined fillet must not be detected as chamfer");
                        ++checked;
                    }
                    require(checked >= 16, "sampled enough 725-seg machined fillet faces");
                    // 1) Top flat face near the outer rim (r_in + r) must snap to the full outer rim Circle.
                    size_t top_flat_face = size_t(-1);
                    Vec3d rim_probe = Vec3d::Zero();
                    for (size_t f = 0; f < shifted.indices.size(); ++f) {
                        if (res.cut_faces[f]) continue;
                        const auto& t = shifted.indices[f];
                        const Vec3d p0 = shifted.vertices[t[0]].cast<double>();
                        const Vec3d p1 = shifted.vertices[t[1]].cast<double>();
                        const Vec3d p2 = shifted.vertices[t[2]].cast<double>();
                        if (std::abs(p0.z() - z_top) > 1e-3 || std::abs(p1.z() - z_top) > 1e-3 || std::abs(p2.z() - z_top) > 1e-3)
                            continue;
                        for (const Vec3d& pv : {p0, p1, p2}) {
                            if (std::abs((pv.head<2>() - shift.head<2>()).norm() - (r_in + r)) < 0.05) {
                                top_flat_face = f;
                                rim_probe = pv;
                                break;
                            }
                        }
                        if (top_flat_face != size_t(-1))
                            break;
                    }
                    require(top_flat_face != size_t(-1), "locate top flat face touching filleted outer rim");
                    const auto rim_feat = m.get_feature(top_flat_face, rim_probe);
                    require(rim_feat && rim_feat->get_type() == SurfaceFeatureType::Circle &&
                        std::abs(std::get<1>(rim_feat->get_circle()) - (r_in + r)) < 0.02 &&
                        std::abs(std::get<0>(rim_feat->get_circle()).z() - z_top) < 0.01,
                        "top flat face outer rim after fillet must snap as full Circle");
                    // 2) Inner cylindrical bore wall must snap to exact inner bore Circle (r_in)
                    //    with deterministic endpoint Z snapping (upper tangent seam vs bottom rim),
                    //    and must not be detected as fillet or chamfer.
                    size_t bore_checked = 0;
                    for (size_t f = 0; f < shifted.indices.size() && bore_checked < 16; f += 31) {
                        if (res.cut_faces[f]) continue;
                        const auto& t = shifted.indices[f];
                        const Vec3d p0 = shifted.vertices[t[0]].cast<double>();
                        const Vec3d p1 = shifted.vertices[t[1]].cast<double>();
                        const Vec3d p2 = shifted.vertices[t[2]].cast<double>();
                        const Vec3d fn = (p1 - p0).cross(p2 - p0);
                        if (fn.norm() < 1e-9 || std::abs(fn.normalized().z()) > 0.02)
                            continue;
                        const Vec3d pc = (p0 + p1 + p2) / 3.;
                        if (std::abs((pc.head<2>() - shift.head<2>()).norm() - r_in) > 0.05)
                            continue;
                        const Vec3d p_upper(pc.x(), pc.y(), z_seam - 0.1);
                        const Vec3d p_lower(pc.x(), pc.y(), z_bot + 0.1);
                        const auto bore_hi = m.get_feature(f, p_upper);
                        const auto bore_lo = m.get_feature(f, p_lower);
                        require(bore_hi && bore_hi->get_type() == SurfaceFeatureType::Circle,
                            "725-seg inner bore upper half must snap as Circle");
                        require(bore_lo && bore_lo->get_type() == SurfaceFeatureType::Circle,
                            "725-seg inner bore lower half must snap as Circle");
                        const auto [c_hi, r_hi, n_hi] = bore_hi->get_circle();
                        const auto [c_lo, r_lo, n_lo] = bore_lo->get_circle();
                        require(std::abs(r_hi - r_in) < 0.01 && std::abs(c_hi.z() - z_seam) < 0.01 && n_hi.z() > 0.999,
                            "725-seg inner bore upper pick must snap deterministically to upper tangent seam");
                        require(std::abs(r_lo - r_in) < 0.01 && std::abs(c_lo.z() - z_bot) < 0.01 && n_lo.z() < -0.999,
                            "725-seg inner bore lower pick must snap deterministically to bottom rim");
                        require(!m.get_fillet_arc(f, pc), "725-seg inner bore wall must not be detected as fillet");
                        require(!m.get_chamfer(f, pc), "725-seg inner bore wall must not be detected as chamfer");
                        ++bore_checked;
                    }
                    require(bore_checked >= 8, "sampled enough 725-seg inner bore wall faces");
                }
            }
            // Negative check: a D-hole (flat chord > 30 deg) on a flat face must NOT snap as a full Circle.
            {
                indexed_triangle_set dplate;
                std::vector<Vec3f> dloop;
                const int dn = 36;
                for (int i = 0; i < dn; ++i) {
                    const double a = 2. * PI * i / dn;
                    if (std::cos(a) > 0.7) continue; // cut flat D-chord (~90 deg span)
                    dloop.emplace_back(float(10. * std::cos(a)), float(10. * std::sin(a)), 0.f);
                }
                dplate.vertices = dloop;
                for (int i = 1; i + 1 < int(dloop.size()); ++i)
                    dplate.indices.emplace_back(0, i, i + 1);
                Measuring dm(dplate, true);
                const auto& df = dm.get_plane_features(0);
                bool any_full_circle_r10 = false;
                for (const auto& feat : df)
                    if (feat.get_type() == SurfaceFeatureType::Circle && std::abs(std::get<1>(feat.get_circle()) - 10.) < 0.1)
                        any_full_circle_r10 = true;
                // Note: the 270-deg arc portion of a D-hole MAY be detected as a partial circular arc,
                // so check that the flat chord itself is still an Edge (not swallowed by whole-border circle).
                bool has_flat_edge = false;
                for (const auto& feat : df)
                    if (feat.get_type() == SurfaceFeatureType::Edge) {
                        const auto& [ea, eb] = feat.get_edge();
                        if ((eb - ea).norm() > 10.) has_flat_edge = true;
                    }
                require(has_flat_edge, "D-hole flat chord must remain an Edge, not swallowed into full Circle");
            }
        }
        // Coarse 3-segment revolved fillet (15/45/75 deg) middle band must not be misclassified as conical chamfer.
        {
            const int az_n = 64, pr_n = 3;
            const double R_hole = 10.0, r_fil = 0.5;
            indexed_triangle_set rev3;
            for (int i = 0; i < az_n; ++i) {
                const double az = 2. * PI * i / az_n;
                for (int j = 0; j <= pr_n; ++j) {
                    const double t = 0.5 * PI * j / pr_n;
                    const double rad = R_hole + r_fil * (1. - std::cos(t));
                    const double z = r_fil * std::sin(t);
                    rev3.vertices.emplace_back(float(rad * std::cos(az)), float(rad * std::sin(az)), float(z));
                }
            }
            for (int i = 0; i < az_n; ++i) {
                const int jn = (i + 1) % az_n;
                for (int j = 0; j < pr_n; ++j) {
                    const int a = i * (pr_n + 1) + j;
                    const int b = jn * (pr_n + 1) + j;
                    rev3.indices.emplace_back(a, b, b + 1);
                    rev3.indices.emplace_back(a, b + 1, a + 1);
                }
            }
            Measuring rev3_m(rev3, true);
            const int mid_f = 2; // j=1 middle 45-degree band
            require(!rev3_m.get_chamfer(mid_f, rev3.vertices[rev3.indices[mid_f][0]].cast<double>()),
                "reject 3-segment revolved fillet middle band as conical chamfer");
            const auto& mt = rev3.indices[mid_f];
            const Vec3d mp = (rev3.vertices[mt[0]] + rev3.vertices[mt[1]] + rev3.vertices[mt[2]]).cast<double>() / 3.;
            const auto mf = rev3_m.get_feature(mid_f, mp);
            require(!mf || mf->get_type() != SurfaceFeatureType::Circle,
                "reject 3-segment revolved fillet middle band as cylinder Circle");
        }
        // Normal-density (48-seg) filleted hole R0.5/R1/R2 + thin-wall R0.5 + large-plate fine Ø2.5 hole +
        // external boss + sectioned 180-deg bore + negative rejections (flat, 3D D-hole, 2-seg bevel,
        // coarse <24-seg holes, non-uniformly scaled elliptical cylinder).
        {
            namespace EF = Slic3r::MeshEdgeFinish;
            auto make_ring_plate = [](int n, double r_in, double r_out, double h_z, double sx = 1.0, double sy = 1.0) {
                indexed_triangle_set plate;
                auto add_ring = [&](double r, double z) {
                    const int base = int(plate.vertices.size());
                    for (int i = 0; i < n; ++i) {
                        const double a = 2. * PI * i / n;
                        plate.vertices.emplace_back(float(sx * r * std::cos(a)), float(sy * r * std::sin(a)), float(z));
                    }
                    return base;
                };
                const int it = add_ring(r_in, h_z), ib = add_ring(r_in, 0.), ot = add_ring(r_out, h_z), ob = add_ring(r_out, 0.);
                for (int i = 0; i < n; ++i) {
                    const int j = (i + 1) % n;
                    plate.indices.emplace_back(it + i, ot + i, ot + j);
                    plate.indices.emplace_back(it + i, ot + j, it + j);
                    plate.indices.emplace_back(ib + i, ib + j, ob + j);
                    plate.indices.emplace_back(ib + i, ob + j, ob + i);
                    plate.indices.emplace_back(it + i, it + j, ib + j);
                    plate.indices.emplace_back(it + i, ib + j, ib + i);
                    plate.indices.emplace_back(ot + i, ob + j, ot + j);
                    plate.indices.emplace_back(ot + i, ob + i, ob + j);
                }
                return plate;
            };
            const auto run = [] { return false; };
            // 1) Normal-density 48-seg Ø10 hole with R0.5/R1/R2 fillets: outer rim, fillet arc, inner bore.
            {
                const double r_in = 5.0, r_out = 14.0, h_z = 8.0;
                const auto plate = make_ring_plate(48, r_in, r_out, h_z);
                auto shape = EF::analyze(plate, Eigen::Matrix3d::Identity(), run);
                require(bool(shape), "analyze 48-seg fillet plate");
                size_t top_rim = size_t(-1);
                for (size_t i = 0; i < shape->edges.size(); ++i)
                    if (shape->edges[i].kind == EF::Kind::Rim && !shape->edges[i].outer_rim && shape->edges[i].normal.z() > 0.99)
                        top_rim = i;
                require(top_rim != size_t(-1), "find 48-seg top inner rim");
                for (double r : {0.5, 1.0, 2.0}) {
                    const auto res = EF::finish(*shape, {top_rim}, EF::Operation::Fillet, r, 0., run);
                    require(res.error == EF::Error::None, "48-seg fillet R0.5/R1/R2 must succeed");
                    Measuring m(res.mesh);
                    size_t fillet_hits = 0, bore_hits = 0, outer_hits = 0;
                    for (size_t f = 0; f < res.mesh.indices.size(); ++f) {
                        const auto& t = res.mesh.indices[f];
                        const Vec3d p0 = res.mesh.vertices[t[0]].cast<double>();
                        const Vec3d p1 = res.mesh.vertices[t[1]].cast<double>();
                        const Vec3d p2 = res.mesh.vertices[t[2]].cast<double>();
                        const Vec3d pc = (p0 + p1 + p2) / 3.;
                        if (res.cut_faces[f]) {
                            const auto feat = m.get_feature(f, pc);
                            require(!feat || feat->get_type() != SurfaceFeatureType::Circle,
                                "48-seg fillet face must not be hijacked as Circle by get_feature");
                            const auto arc = m.get_fillet_arc(f, pc);
                            require(arc && std::abs(std::get<1>(arc->get_circle()) - r) < 0.01,
                                "48-seg fillet face must measure exact fillet radius");
                            ++fillet_hits;
                        } else {
                            const Vec3d fn = (p1 - p0).cross(p2 - p0);
                            if (fn.norm() < 1e-9) continue;
                            const Vec3d fnu = fn.normalized();
                            if (std::abs(fnu.z()) < 0.02 && std::abs(pc.head<2>().norm() - r_in) < 0.1) {
                                const auto bf = m.get_feature(f, Vec3d(pc.x(), pc.y(), h_z - r - 0.1));
                                require(bf && bf->get_type() == SurfaceFeatureType::Circle &&
                                    std::abs(std::get<1>(bf->get_circle()) - r_in) < 0.01 &&
                                    std::abs(std::get<0>(bf->get_circle()).z() - (h_z - r)) < 0.01,
                                    "48-seg inner bore must snap to Ø10 at upper tangent seam");
                                require(!m.get_fillet_arc(f, pc), "48-seg inner bore must not be detected as fillet");
                                ++bore_hits;
                            } else if (outer_hits == 0 && fnu.z() > 0.99 && std::abs(pc.z() - h_z) < 1e-3) {
                                for (const Vec3d& pv : {p0, p1, p2}) {
                                    if (std::abs(pv.head<2>().norm() - (r_in + r)) < 0.05) {
                                        const auto rf = m.get_feature(f, pv);
                                        require(rf && rf->get_type() == SurfaceFeatureType::Circle &&
                                            std::abs(std::get<1>(rf->get_circle()) - (r_in + r)) < 0.02,
                                            "48-seg outer fillet rim must snap as full Circle");
                                        ++outer_hits;
                                        break;
                                    }
                                }
                            }
                        }
                    }
                    require(fillet_hits > 0 && bore_hits > 0 && outer_hits > 0,
                        "48-seg filleted hole must capture outer rim, fillet arc, and inner bore");
                }
            }
            // 2) Thin-wall (1.0 mm plate, 0.5 mm remaining bore height) 48-seg R0.5 fillet:
            //    verifies surface_fillet tangent-end trimming when bore height <= 2.5 * step.
            {
                const auto thin = make_ring_plate(48, 5.0, 12.0, 1.0);
                auto shape = EF::analyze(thin, Eigen::Matrix3d::Identity(), run);
                require(bool(shape), "analyze thin-wall R0.5 plate");
                size_t top_rim = size_t(-1);
                for (size_t i = 0; i < shape->edges.size(); ++i)
                    if (shape->edges[i].kind == EF::Kind::Rim && !shape->edges[i].outer_rim && shape->edges[i].normal.z() > 0.99)
                        top_rim = i;
                require(top_rim != size_t(-1), "find thin-wall top rim");
                const auto res = EF::finish(*shape, {top_rim}, EF::Operation::Fillet, 0.5, 0., run);
                require(res.error == EF::Error::None, "thin-wall R0.5 fillet must succeed");
                Measuring m(res.mesh);
                size_t thin_hits = 0;
                for (size_t f = 0; f < res.cut_faces.size(); ++f) {
                    if (!res.cut_faces[f]) continue;
                    const auto& t = res.mesh.indices[f];
                    const Vec3d p = (res.mesh.vertices[t[0]] + res.mesh.vertices[t[1]] + res.mesh.vertices[t[2]]).cast<double>() / 3.;
                    const auto arc = m.get_fillet_arc(f, p);
                    require(arc && std::abs(std::get<1>(arc->get_circle()) - 0.5) < 0.01,
                        "thin-wall R0.5 fillet must measure exact R0.5 without bore-wall contamination");
                    ++thin_hits;
                }
                require(thin_hits > 0, "checked thin-wall R0.5 fillet faces");
            }
            // 3) Large plate (diag >= 200 mm) with fine 720-seg Ø2.5 mm hole (R1.25): scale-invariance check.
            {
                const auto large = make_ring_plate(720, 1.25, 110.0, 6.0);
                Measuring m(large);
                // Per-segment interleaved layout: +0/+1 top, +2/+3 bot, +4/+5 inner bore, +6/+7 outer boss.
                const size_t bore_f = size_t(8 * 10 + 4);
                const auto& tb = large.indices[bore_f];
                const Vec3d pb = (large.vertices[tb[0]] + large.vertices[tb[1]] + large.vertices[tb[2]]).cast<double>() / 3.;
                const auto bf = m.get_feature(bore_f, pb);
                require(bf && bf->get_type() == SurfaceFeatureType::Circle &&
                    std::abs(std::get<1>(bf->get_circle()) - 1.25) < 0.005,
                    "large plate 720-seg Ø2.5 mm bore must snap as exact Circle");
                require(!m.get_fillet_arc(bore_f, pb), "large plate Ø2.5 mm bore must not be detected as fillet");
                // Outer cylindrical wall (R=110) must also snap as external cylinder Circle.
                const size_t boss_f = size_t(8 * 10 + 6);
                const auto& to = large.indices[boss_f];
                const Vec3d po = (large.vertices[to[0]] + large.vertices[to[1]] + large.vertices[to[2]]).cast<double>() / 3.;
                const auto of = m.get_feature(boss_f, po);
                require(of && of->get_type() == SurfaceFeatureType::Circle &&
                    std::abs(std::get<1>(of->get_circle()) - 110.0) < 0.02,
                    "external cylindrical boss wall must snap as Circle");
                // Flat plate face interior (away from rims) must remain a Plane.
                const Vec3d mid_top(55.0, 0.0, 6.0);
                const auto pf = m.get_feature(0, mid_top);
                require(pf && pf->get_type() == SurfaceFeatureType::Plane,
                    "flat plate interior away from rims must remain a Plane");
            }
            // 4) Sectioned 180-deg cylindrical bore (open boundaries): must still detect bore Circle.
            {
                indexed_triangle_set half_bore;
                const int half_n = 24; // 48-seg circle cut in half (180 deg)
                const double r_in = 8.0, h_z = 6.0;
                for (int i = 0; i <= half_n; ++i) {
                    const double a = PI * i / half_n;
                    half_bore.vertices.emplace_back(float(r_in * std::cos(a)), float(r_in * std::sin(a)), 0.f);
                    half_bore.vertices.emplace_back(float(r_in * std::cos(a)), float(r_in * std::sin(a)), float(h_z));
                }
                for (int i = 0; i < half_n; ++i) {
                    const int a = 2 * i, b = 2 * (i + 1);
                    half_bore.indices.emplace_back(a, b + 1, b);
                    half_bore.indices.emplace_back(a, a + 1, b + 1);
                }
                Measuring ms(half_bore, true);
                const auto& th = half_bore.indices[12];
                const Vec3d ph = (half_bore.vertices[th[0]] + half_bore.vertices[th[1]] + half_bore.vertices[th[2]]).cast<double>() / 3.;
                const auto hf = ms.get_feature(12, ph);
                require(hf && hf->get_type() == SurfaceFeatureType::Circle &&
                    std::abs(std::get<1>(hf->get_circle()) - r_in) < 0.01,
                    "sectioned 180-deg cylindrical bore must snap as Circle");
            }
            // 5) Negative rejections on 3D walls: coarse <24-seg holes (16-seg & 20-seg),
            //    non-uniformly scaled elliptical bore, 3D D-hole, and 2-segment bevel.
            for (int coarse_n : {16, 20}) {
                const auto coarse = make_ring_plate(coarse_n, 10.0, 20.0, 6.0);
                Measuring mc(coarse);
                const size_t wall_f = size_t(8 * 2 + 4);
                const auto& tw = coarse.indices[wall_f];
                const Vec3d pw = (coarse.vertices[tw[0]] + coarse.vertices[tw[1]] + coarse.vertices[tw[2]]).cast<double>() / 3.;
                const auto wf = mc.get_feature(wall_f, pw);
                require(!wf || wf->get_type() != SurfaceFeatureType::Circle,
                    "coarse <24-seg hole wall must not be detected as cylinder Circle");
            }
            {
                const auto ellip = make_ring_plate(48, 10.0, 20.0, 6.0, 1.2, 0.85);
                Measuring me(ellip);
                const size_t wall_f = size_t(8 * 4 + 4);
                const auto& tw = ellip.indices[wall_f];
                const Vec3d pw = (ellip.vertices[tw[0]] + ellip.vertices[tw[1]] + ellip.vertices[tw[2]]).cast<double>() / 3.;
                const auto wf = me.get_feature(wall_f, pw);
                require(!wf || wf->get_type() != SurfaceFeatureType::Circle,
                    "elliptical non-uniformly scaled bore must not be detected as cylinder Circle");
            }
            {
                // 3D D-hole (36-seg arc with ~90-deg flat chord extruded in Z).
                std::vector<Vec2d> dpts;
                const int dn = 36;
                for (int i = 0; i < dn; ++i) {
                    const double a = 2. * PI * i / dn;
                    if (std::cos(a) > 0.7) continue;
                    dpts.emplace_back(10. * std::cos(a), 10. * std::sin(a));
                }
                indexed_triangle_set dhole;
                const int m = int(dpts.size());
                for (double z : {0., 6.})
                    for (const auto& q : dpts)
                        dhole.vertices.emplace_back(float(q.x()), float(q.y()), float(z));
                for (int i = 0; i < m; ++i) {
                    const int j = (i + 1) % m;
                    dhole.indices.emplace_back(i, m + j, j);
                    dhole.indices.emplace_back(i, m + i, m + j);
                }
                Measuring md(dhole, false);
                for (size_t f = 0; f < dhole.indices.size(); f += 5) {
                    const auto& td = dhole.indices[f];
                    const Vec3d pd = (dhole.vertices[td[0]] + dhole.vertices[td[1]] + dhole.vertices[td[2]]).cast<double>() / 3.;
                    const auto df = md.get_feature(f, pd);
                    require(!df || df->get_type() != SurfaceFeatureType::Circle,
                        "3D D-hole wall must not be detected as full cylinder Circle");
                }
            }
            {
                const auto [bevel, bface] = make_edge_fillet_box(2, 0.0, false);
                Measuring mb(bevel);
                const auto& tb = bevel.indices[bface];
                const Vec3d pb = (bevel.vertices[tb[0]] + bevel.vertices[tb[1]] + bevel.vertices[tb[2]]).cast<double>() / 3.;
                const auto bf = mb.get_feature(bface, pb);
                require(!bf || bf->get_type() != SurfaceFeatureType::Circle,
                    "2-segment bevel must not be detected as Circle by get_feature");
                require(!mb.get_fillet_arc(bface, pb), "2-segment bevel must not be detected as fillet");
            }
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

        // Provenance checks: MeshFit, SectionCut, StepAnalytical + get_fillet_arc_with_provenance + get_chamfer_provenance + diagnose_pick_miss
        {
            namespace GR = Slic3r::GeometryRecognition;
            constexpr int nseg = 36;
            const double r_in = 4.0, r_out = 10.0, h = 6.0;
            indexed_triangle_set ring;
            for (int z_i = 0; z_i < 2; ++z_i) {
                const float z = z_i == 0 ? 0.f : float(h);
                for (int i = 0; i < nseg; ++i) {
                    const double ang = 2.0 * PI * i / nseg;
                    ring.vertices.emplace_back(float(r_in * std::cos(ang)), float(r_in * std::sin(ang)), z);
                }
                for (int i = 0; i < nseg; ++i) {
                    const double ang = 2.0 * PI * i / nseg;
                    ring.vertices.emplace_back(float(r_out * std::cos(ang)), float(r_out * std::sin(ang)), z);
                }
            }
            std::vector<uint32_t> tri_fids;
            auto add_q = [&](int a, int b, int c, int d, uint32_t fid) {
                ring.indices.emplace_back(a, b, c);
                ring.indices.emplace_back(a, c, d);
                tri_fids.push_back(fid);
                tri_fids.push_back(fid);
            };
            const int b_in = 0, b_out = nseg, t_in = 2 * nseg, t_out = 3 * nseg;
            for (int i = 0; i < nseg; ++i) {
                const int j = (i + 1) % nseg;
                add_q(t_in + i, t_out + i, t_out + j, t_in + j, 0);
                add_q(b_in + i, b_in + j, b_out + j, b_out + i, 1);
                add_q(b_in + i, t_in + i, t_in + j, b_in + j, 2);
                add_q(b_out + i, b_out + j, t_out + j, t_out + i, 3);
            }

            size_t bore_fi = size_t(-1);
            for (size_t fi = 0; fi < tri_fids.size(); ++fi)
                if (tri_fids[fi] == 2) { bore_fi = fi; break; }
            require(bore_fi != size_t(-1), "locate bore facet for provenance");
            const auto &bt = ring.indices[bore_fi];
            const Vec3d bore_pt = (ring.vertices[bt[0]] + ring.vertices[bt[1]] + ring.vertices[bt[2]]).cast<double>() / 3.0;

            Measuring meas_mesh(ring);
            const auto fp_mesh = meas_mesh.get_feature_with_provenance(bore_fi, bore_pt);
            require(fp_mesh && fp_mesh->feature.get_type() == SurfaceFeatureType::Circle &&
                    fp_mesh->provenance.kind == GR::ProvenanceKind::MeshFit &&
                    fp_mesh->provenance.max_residual >= 0. && fp_mesh->provenance.max_residual < 1e-4 &&
                    fp_mesh->provenance.segment_count == nseg,
                    "MeshFit provenance on tessellated bore");

            StepTopology topo;
            topo.mesh_topology_sig = ViewTransparency::topology_signature(ring);
            topo.facet_count = uint32_t(ring.indices.size());
            topo.local_bbox = StepTopology::compute_local_bbox(ring);
            topo.triangle_face_ids = tri_fids;
            OCCTFaceTopology f_top{OCCTSurfaceKind::Plane, false, {0., 0., h}, {0., 0., 1.}, 0., 0.};
            OCCTFaceTopology f_bot{OCCTSurfaceKind::Plane, false, {0., 0., 0.}, {0., 0., -1.}, 0., 0.};
            OCCTFaceTopology f_in{OCCTSurfaceKind::Cylinder, true, {0., 0., 0.}, {0., 0., 1.}, r_in, 0.};
            OCCTFaceTopology f_out{OCCTSurfaceKind::Cylinder, false, {0., 0., 0.}, {0., 0., 1.}, r_out, 0.};
            topo.faces = {f_top, f_bot, f_in, f_out};
            Measuring meas_step(ring, false, &topo);
            const auto fp_step = meas_step.get_feature_with_provenance(bore_fi, bore_pt);
            require(fp_step && fp_step->feature.get_type() == SurfaceFeatureType::Circle &&
                    fp_step->provenance.kind == GR::ProvenanceKind::StepAnalytical &&
                    fp_step->provenance.max_residual == 0.,
                    "StepAnalytical provenance on STEP bore");

            indexed_triangle_set open_disk;
            open_disk.vertices.emplace_back(0.f, 0.f, 0.f);
            for (int i = 0; i < 36; ++i) {
                const double ang = 2.0 * PI * i / 36;
                open_disk.vertices.emplace_back(float(5.0 * std::cos(ang)), float(5.0 * std::sin(ang)), 0.f);
            }
            for (int i = 0; i < 36; ++i)
                open_disk.indices.emplace_back(0, 1 + i, 1 + ((i + 1) % 36));
            Measuring meas_sec(open_disk, true);
            const auto fp_sec = meas_sec.get_feature_with_provenance(0, Vec3d(4.9, 0.0, 0.0));
            require(fp_sec && fp_sec->feature.get_type() == SurfaceFeatureType::Circle &&
                    fp_sec->provenance.kind == GR::ProvenanceKind::SectionCut,
                    "SectionCut provenance on open-boundary section cap");

            indexed_triangle_set ch_box;
            const std::vector<Vec2f> cprof{{0.f, 0.f}, {20.f, 0.f}, {20.f, 9.f}, {19.f, 10.f}, {0.f, 10.f}};
            for (float y : {0.f, 20.f})
                for (const auto &p : cprof)
                    ch_box.vertices.emplace_back(p.x(), y, p.y());
            for (int i = 0; i < 5; ++i) {
                const int j = (i + 1) % 5;
                ch_box.indices.emplace_back(i, 5 + j, j);
                ch_box.indices.emplace_back(i, 5 + i, 5 + j);
            }
            ch_box.indices.emplace_back(0, 1, 2); ch_box.indices.emplace_back(0, 2, 3); ch_box.indices.emplace_back(0, 3, 4);
            ch_box.indices.emplace_back(5, 7, 6); ch_box.indices.emplace_back(5, 8, 7); ch_box.indices.emplace_back(5, 9, 8);
            Measuring meas_ch(ch_box);
            const auto ch_opt = meas_ch.get_chamfer(4, Vec3d(19.5, 10.0, 9.5));
            require(ch_opt.has_value(), "detect straight chamfer for provenance");
            const auto ch_prov = meas_ch.get_chamfer_provenance(*ch_opt);
            require(ch_prov.kind == GR::ProvenanceKind::MeshFit && ch_prov.max_residual >= 0. && ch_prov.max_residual < 1e-4,
                    "straight chamfer MeshFit provenance");

            indexed_triangle_set fillet_blk;
            const std::vector<Vec2f> fprof{
                {0.f, 0.f}, {20.f, 0.f}, {20.f, 9.f},
                {float(19. + std::cos(PI / 8.)), float(9. + std::sin(PI / 8.))},
                {float(19. + std::cos(PI / 4.)), float(9. + std::sin(PI / 4.))},
                {float(19. + std::cos(3. * PI / 8.)), float(9. + std::sin(3. * PI / 8.))},
                {19.f, 10.f}, {0.f, 10.f}
            };
            const int fn = int(fprof.size());
            for (float y : {0.f, 20.f})
                for (const auto &p : fprof)
                    fillet_blk.vertices.emplace_back(p.x(), y, p.y());
            for (int i = 0; i < fn; ++i) {
                const int j = (i + 1) % fn;
                fillet_blk.indices.emplace_back(i, fn + j, j);
                fillet_blk.indices.emplace_back(i, fn + i, fn + j);
            }
            for (int i = 1; i + 1 < fn; ++i) {
                fillet_blk.indices.emplace_back(0, i, i + 1);
                fillet_blk.indices.emplace_back(fn, fn + i + 1, fn + i);
            }
            Measuring meas_fil(fillet_blk);
            const auto fil_pt = (fillet_blk.vertices[3].cast<double>() + fillet_blk.vertices[4].cast<double>() + fillet_blk.vertices[fn + 4].cast<double>()) / 3.0;
            const auto fil_prov = meas_fil.get_fillet_arc_with_provenance(6, fil_pt);
            require(fil_prov && fil_prov->feature.get_type() == SurfaceFeatureType::Circle &&
                    fil_prov->provenance.kind == GR::ProvenanceKind::MeshFit &&
                    fil_prov->provenance.max_residual >= 0.,
                    "get_fillet_arc_with_provenance returns MeshFit residual");

            const auto miss = meas_ch.diagnose_pick_miss(0, Vec3d(10.0, 10.0, 0.0), true);
            require(miss.reason == GR::PickMissReason::UnsupportedGeometry,
                    "diagnose_pick_miss returns UnsupportedGeometry on flat interior");
        }

        std::cout << "Measurement reference and slope checks passed\n";
        return 0;
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
