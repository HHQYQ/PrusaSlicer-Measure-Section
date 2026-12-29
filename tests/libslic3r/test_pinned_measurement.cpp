///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/MeshEdgeFinish.hpp"
#include "libslic3r/MeshFaceEdit.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/PinnedMeasurement.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/ViewTransparency.hpp"

#include <cmath>
#include <filesystem>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace PM = Slic3r::PinnedMeasure;
namespace FE = Slic3r::MeshFaceEdit;
namespace EF = Slic3r::MeshEdgeFinish;
namespace fs = std::filesystem;

namespace {

void require(bool cond, const std::string &msg)
{
    if (!cond)
        throw std::runtime_error(msg);
}

bool near(double a, double b, double eps = 1e-3)
{
    return std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= eps;
}

// Build a watertight rectangular plate [0,W] x [0,D] x [0,H] with N circular through-holes along X.
indexed_triangle_set make_plate_with_holes(double w, double d, double h,
                                                    const std::vector<std::tuple<double, double, double>> &holes,
                                                    int segs = 32)
{
    using namespace Slic3r;
    // Simple exact construction using MeshEdgeFinish/MeshFaceEdit primitives? Use triangle fan around single hole,
    // or build a 2-cell plate split vertically along X midpoints between adjacent holes!
    indexed_triangle_set its;
    const size_t nh = holes.size();
    require(nh >= 1, "at least one hole");
    std::vector<double> xs{0.};
    for (size_t i = 0; i + 1 < nh; ++i)
        xs.push_back(0.5 * (std::get<0>(holes[i]) + std::get<0>(holes[i + 1])));
    xs.push_back(w);

    // Build each sub-block [x0, x1] x [0, d] x [0, h] with one centered-ish through-hole.
    // To produce one shared watertight mesh with no internal walls, emit:
    //  - outer box walls (skipping internal X-cut dividers)
    //  - top & bottom rings from each hole to its cell rectangle
    //  - hole cylindrical walls
    //  - weld coincident vertices with its_merge_vertices.
    auto add_quad = [&](const Vec3f &a, const Vec3f &b, const Vec3f &c, const Vec3f &e) {
        const int base = int(its.vertices.size());
        its.vertices.push_back(a);
        its.vertices.push_back(b);
        its.vertices.push_back(c);
        its.vertices.push_back(e);
        its.indices.emplace_back(base, base + 1, base + 2);
        its.indices.emplace_back(base, base + 2, base + 3);
    };

    for (size_t i = 0; i < nh; ++i) {
        const double x0 = xs[i], x1 = xs[i + 1];
        const auto [hx, hy, hr] = holes[i];
        const std::vector<Vec2d> outer{{x0, 0.}, {x1, 0.}, {x1, d}, {x0, d}};

        // Project each ring angle onto the cell rectangle boundary along the ray from (hx, hy).
        std::vector<Vec2d> ring_in, ring_out;
        ring_in.reserve(segs);
        ring_out.reserve(segs);
        for (int k = 0; k < segs; ++k) {
            const double ang = 2.0 * M_PI * k / segs;
            const double dx = std::cos(ang), dy = std::sin(ang);
            ring_in.emplace_back(hx + hr * dx, hy + hr * dy);
            double best_t = 1e9;
            if (dx > 1e-12) best_t = std::min(best_t, (x1 - hx) / dx);
            if (dx < -1e-12) best_t = std::min(best_t, (x0 - hx) / dx);
            if (dy > 1e-12) best_t = std::min(best_t, (d - hy) / dy);
            if (dy < -1e-12) best_t = std::min(best_t, (0. - hy) / dy);
            double ox = hx + best_t * dx, oy = hy + best_t * dy;
            if (std::abs(ox - x0) < 1e-6) ox = x0;
            if (std::abs(ox - x1) < 1e-6) ox = x1;
            if (std::abs(oy - 0.) < 1e-6) oy = 0.;
            if (std::abs(oy - d)  < 1e-6) oy = d;
            ring_out.emplace_back(std::round(ox * 10000.) / 10000., std::round(oy * 10000.) / 10000.);
        }
        (void)outer;

        for (int k = 0; k < segs; ++k) {
            const int kn = (k + 1) % segs;
            // Top face (+Z)
            add_quad(
                Vec3f(float(ring_in[k].x()),  float(ring_in[k].y()),  float(h)),
                Vec3f(float(ring_out[k].x()), float(ring_out[k].y()), float(h)),
                Vec3f(float(ring_out[kn].x()),float(ring_out[kn].y()),float(h)),
                Vec3f(float(ring_in[kn].x()), float(ring_in[kn].y()), float(h)));
            // Bottom face (-Z)
            add_quad(
                Vec3f(float(ring_in[k].x()),  float(ring_in[k].y()),  0.f),
                Vec3f(float(ring_in[kn].x()), float(ring_in[kn].y()), 0.f),
                Vec3f(float(ring_out[kn].x()),float(ring_out[kn].y()),0.f),
                Vec3f(float(ring_out[k].x()), float(ring_out[k].y()), 0.f));
            // Inner bore wall (normal pointing inward toward hole axis)
            add_quad(
                Vec3f(float(ring_in[k].x()),  float(ring_in[k].y()),  0.f),
                Vec3f(float(ring_in[k].x()),  float(ring_in[k].y()),  float(h)),
                Vec3f(float(ring_in[kn].x()), float(ring_in[kn].y()), float(h)),
                Vec3f(float(ring_in[kn].x()), float(ring_in[kn].y()), 0.f));
            // Outer cell walls (only on exterior sides of the plate)
            const Vec2d &a = ring_out[k], &b = ring_out[kn];
            const bool on_y0 = std::abs(a.y()) < 1e-6 && std::abs(b.y()) < 1e-6;
            const bool on_yd = std::abs(a.y() - d) < 1e-6 && std::abs(b.y() - d) < 1e-6;
            const bool on_x0 = (i == 0) && std::abs(a.x() - x0) < 1e-6 && std::abs(b.x() - x0) < 1e-6;
            const bool on_x1 = (i + 1 == nh) && std::abs(a.x() - x1) < 1e-6 && std::abs(b.x() - x1) < 1e-6;
            if (on_y0 || on_yd || on_x0 || on_x1) {
                add_quad(
                    Vec3f(float(a.x()), float(a.y()), 0.f),
                    Vec3f(float(b.x()), float(b.y()), 0.f),
                    Vec3f(float(b.x()), float(b.y()), float(h)),
                    Vec3f(float(a.x()), float(a.y()), float(h)));
            }
        }
    }
    its_merge_vertices(its);
    // Ensure consistent outward orientation and remove exact degenerate triangles if any.
    return its;
}

int find_bore_face(const indexed_triangle_set &mesh, double hx, double hy, double hr, double h)
{
    for (size_t f = 0; f < mesh.indices.size(); ++f) {
        const auto &t = mesh.indices[f];
        const Slic3r::Vec3d c = (mesh.vertices[t[0]] + mesh.vertices[t[1]] + mesh.vertices[t[2]]).cast<double>() / 3.;
        const double r = std::hypot(c.x() - hx, c.y() - hy);
        if (std::abs(r - hr) < 0.05 && c.z() > 0.1 * h && c.z() < 0.9 * h)
            return int(f);
    }
    return -1;
}

} // namespace

int main()
{
    using namespace Slic3r;
    try {
        const auto never_cancel = [] { return false; };

        // 1. Two-hole plate: hole A at (12, 12) D=6, hole B at (36, 12) D=6, plate 48x24x8.
        indexed_triangle_set plate = make_plate_with_holes(48., 24., 8., {{12., 12., 3.}, {36., 12., 3.}}, 32);
        {
            TriangleMesh tm(plate);
            std::cout << "plate facets=" << plate.indices.size() << " verts=" << plate.vertices.size()
                      << " manifold=" << tm.stats().manifold() << " open=" << tm.stats().open_edges << "\n";
        }
        const uint64_t vol_uid = 101;
        const uint64_t topo_sig = ViewTransparency::topology_signature(plate);

        auto anc_a = PM::classify_recognized_hole_circle_on_mesh(vol_uid, plate, Vec3d(12., 12., 8.), Vec3d::UnitZ(), 3.);
        auto anc_b = PM::classify_recognized_hole_circle_on_mesh(vol_uid, plate, Vec3d(36., 12., 8.), Vec3d::UnitZ(), 3.);
        std::cout << "anc_a=" << anc_a.has_value() << " anc_b=" << anc_b.has_value()
                  << " fe_ok=" << bool(FE::analyze(plate, Eigen::Matrix3d::Identity(), never_cancel))
                  << " ef_ok=" << bool(EF::analyze(plate, Eigen::Matrix3d::Identity(), never_cancel)) << "\n";
        require(anc_a.has_value() && anc_b.has_value(), "classify both recognized holes");
        require(anc_a->source_kind == PM::AnchorSourceKind::RecognizedHole, "hole A provenance");
        require(anc_a->hole_role == PM::HoleAnchorRole::OpeningRim, "hole A top opening rim role");

        PM::Item diam_a;
        diam_a.id = 1;
        diam_a.kind = PM::Kind::CircleDiameter;
        diam_a.unit = PM::ValueUnit::Millimeters;
        diam_a.label = "Hole A";
        diam_a.first = *anc_a;
        diam_a.committed_value = 6.0;

        PM::Item dist_ab;
        dist_ab.id = 2;
        dist_ab.kind = PM::Kind::CircleDistance;
        dist_ab.unit = PM::ValueUnit::Millimeters;
        dist_ab.label = "A-B";
        dist_ab.first = *anc_a;
        dist_ab.second = *anc_b;
        dist_ab.committed_value = 24.0;

        PM::Item angle_ab;
        angle_ab.id = 3;
        angle_ab.kind = PM::Kind::CircleDistance;
        angle_ab.unit = PM::ValueUnit::Radians;
        angle_ab.label = "Axis angle";
        angle_ab.first = *anc_a;
        angle_ab.second = *anc_b;
        angle_ab.committed_value = 0.0;

        PM::Item top_height;
        top_height.id = 4;
        top_height.kind = PM::Kind::Perpendicular;
        top_height.unit = PM::ValueUnit::Millimeters;
        top_height.label = "Height";
        top_height.first = PM::make_plane_anchor(vol_uid, topo_sig, Vec3d(24., 12., 0.), -Vec3d::UnitZ());
        top_height.second = PM::make_vertex_anchor(vol_uid, topo_sig, Vec3d(12., 0., 8.));
        top_height.committed_value = 8.0;

        std::vector<PM::Item> items{diam_a, dist_ab, angle_ab, top_height};

        // 2. O(1) evaluation under rigid transform + uniform scale + mirror.
        {
            Transform3d pose = Transform3d::Identity();
            pose.translate(Vec3d(50., -20., 10.));
            pose.rotate(Eigen::AngleAxisd(0.35, Vec3d::UnitZ()));
            pose.scale(Vec3d(2., 2., 2.));
            PM::VolumeEvalInput in{vol_uid, &plate, pose, nullptr, 0., nullptr};
            auto evals = PM::evaluate_items(items, {in});
            require(evals[0].status == PM::EvalStatus::Valid && near(evals[0].value, 12.0, 1e-2), "scaled diameter");
            require(evals[1].status == PM::EvalStatus::Valid && near(evals[1].value, 48.0, 1e-2), "scaled center distance");
            require(evals[2].status == PM::EvalStatus::Valid && near(evals[2].value, 0.0, 1e-4), "axis angle in radians");
            require(evals[3].status == PM::EvalStatus::Valid && near(evals[3].value, 16.0, 1e-2), "scaled height");

            // Non-uniform scaling must invalidate circular anchor instead of showing a fake diameter.
            Transform3d non_uni = Transform3d::Identity();
            non_uni.scale(Vec3d(1., 1.5, 1.));
            PM::VolumeEvalInput nu_in{vol_uid, &plate, non_uni, nullptr, 0., nullptr};
            auto nu_eval = PM::evaluate_item(diam_a, {nu_in});
            require(nu_eval.status == PM::EvalStatus::InvalidatedGeometry, "non-uniform scale invalidates circle");
        }

        // 3. PreviewSyncToken stale rejection.
        {
            const Transform3d id = Transform3d::Identity();
            PM::PreviewSyncToken tok{vol_uid, topo_sig, 7, id, 0.};
            require(tok.matches_active(vol_uid, topo_sig, 7, id, 0.), "matching token");
            require(!tok.matches_active(vol_uid, topo_sig, 8, id, 0.), "stale generation rejected");
            require(!tok.matches_active(vol_uid, topo_sig, 7, id, -0.4), "stale dz rejected");
            require(!tok.matches_active(vol_uid + 1, topo_sig, 7, id, 0.), "stale volume rejected");
            require(!tok.matches_active(vol_uid, topo_sig ^ 1ULL, 7, id, 0.), "stale sig rejected");
        }

        // 4. Tier-1 FaceEdit preview + commit rebind on hole A resize (D=6 -> D=8, delta=+2).
        {
            auto fe_a = FE::analyze(plate, Eigen::Matrix3d::Identity(), never_cancel);
            require(bool(fe_a), "analyze plate for FaceEdit");
            const int bore_face = find_bore_face(plate, 12., 12., 3., 8.);
            require(bore_face >= 0, "find bore face A");
            auto hole_a = FE::find_hole(*fe_a, bore_face, never_cancel);
            require(bool(hole_a), "recognize hole A");

            FE::Request req;
            req.operation = FE::Operation::Diameter;
            req.hole = hole_a;
            req.diameter_mode = FE::DiameterEditMode::TargetDiameter;
            req.diameter_targets = {8.0};

            auto res = FE::edit(*fe_a, req, never_cancel);
            require(res.error == FE::Error::None, "resize hole A to D=8");

            PM::EditCorrespondence corr = PM::EditCorrespondence::from_face_edit(res, fe_a.get());
            PM::VolumeEvalInput pv_in{vol_uid, &plate, Transform3d::Identity(), &res.mesh, 0., &corr};
            auto pv_evals = PM::evaluate_items(items, {pv_in});
            require(pv_evals[0].status == PM::EvalStatus::Valid, "preview diam A valid");
            require(pv_evals[0].has_preview && near(*pv_evals[0].preview_value, 8.0, 0.02), "preview diam A == 8.0");
            require(pv_evals[0].preview_delta.has_value() && near(*pv_evals[0].preview_delta, 2.0, 0.02), "preview delta == +2.0");

            // Commit rebind updates committed value and keeps hole B distance valid at 24.0 mm.
            auto committed = items;
            PM::commit_edit_rebind(committed, vol_uid, res.mesh, corr, &plate);
            PM::VolumeEvalInput after_in{vol_uid, &res.mesh, Transform3d::Identity(), nullptr, 0., nullptr};
            auto after_evals = PM::evaluate_items(committed, {after_in});
            require(after_evals[0].status == PM::EvalStatus::Valid && near(after_evals[0].value, 8.0, 0.02), "committed diam A == 8.0");
            require(after_evals[1].status == PM::EvalStatus::Valid && near(after_evals[1].value, 24.0, 0.02), "committed A-B == 24.0");
        }

        // 5. Tier-1 EdgeFinish chamfering opening rim A invalidates hole A's OpeningRim anchor
        //    while leaving hole B's anchor untouched and valid.
        {
            auto ef_a = EF::analyze(plate, Eigen::Matrix3d::Identity(), never_cancel);
            require(bool(ef_a), "analyze plate for EdgeFinish");
            std::vector<size_t> rim_a_edges;
            for (size_t i = 0; i < ef_a->edges.size(); ++i) {
                const auto &e = ef_a->edges[i];
                const Vec3d lc = ef_a->local_origin + ef_a->from_work * e.center;
                if (e.kind == EF::Kind::Rim && !e.outer_rim && e.normal.z() > 0.99 &&
                    std::hypot(lc.x() - 12., lc.y() - 12.) < 1.0)
                    rim_a_edges.push_back(i);
            }
            require(rim_a_edges.size() == 1, "find unique top rim A");
            auto ef_res = EF::finish(*ef_a, rim_a_edges, EF::Operation::Chamfer, 0.5, 0.45, never_cancel);
            require(ef_res.error == EF::Error::None, "chamfer top rim A");

            PM::EditCorrespondence corr = PM::EditCorrespondence::from_edge_finish(*ef_a, rim_a_edges, ef_res, 0.5);
            auto ef_items = items;
            PM::commit_edit_rebind(ef_items, vol_uid, ef_res.mesh, corr, &plate);
            PM::VolumeEvalInput after_in{vol_uid, &ef_res.mesh, Transform3d::Identity(), nullptr, 0., nullptr};
            auto after_diam_a = PM::evaluate_item(ef_items[0], {after_in});
            require(after_diam_a.status == PM::EvalStatus::InvalidatedGeometry, "chamfered opening rim A invalidated");

            // Check untouched hole B rim stays valid.
            PM::Item diam_b;
            diam_b.id = 10;
            diam_b.kind = PM::Kind::CircleDiameter;
            diam_b.unit = PM::ValueUnit::Millimeters;
            diam_b.first = *anc_b;
            diam_b.committed_value = 6.0;
            std::vector<PM::Item> b_vec{diam_b};
            PM::commit_edit_rebind(b_vec, vol_uid, ef_res.mesh, corr, &plate);
            auto after_b = PM::evaluate_item(b_vec[0], {after_in});
            require(after_b.status == PM::EvalStatus::Valid && near(after_b.value, 6.0, 0.02), "untouched hole B stays valid");
        }

        // 6. Section clipping: real geometry -> HiddenBySection; section-dependent -> InvalidatedBySection.
        {
            const auto sec_hide = PM::SectionSnapshot::from_plane_data(true, {0., 0., 1., 4.}); // -z + 4 >= 0 keeps z <= 4, clips z > 4
            PM::VolumeEvalInput in{vol_uid, &plate, Transform3d::Identity(), nullptr, 0., nullptr};
            auto hid = PM::evaluate_item(diam_a, {in}, sec_hide);
            require(hid.status == PM::EvalStatus::HiddenBySection, "real rim above cut marked HiddenBySection");

            PM::Item sec_item;
            sec_item.id = 20;
            sec_item.kind = PM::Kind::CircleDiameter;
            sec_item.unit = PM::ValueUnit::Millimeters;
            sec_item.first = PM::make_section_dependent_anchor(
                vol_uid, topo_sig,
                Measure::SurfaceFeature(Measure::SurfaceFeatureType::Circle, Vec3d(12., 12., 4.), Vec3d::UnitZ(), std::nullopt, 3.),
                sec_hide);
            sec_item.committed_value = 6.0;
            require(PM::evaluate_item(sec_item, {in}, sec_hide).status == PM::EvalStatus::Valid, "section anchor valid on same cut");
            const auto sec_moved = PM::SectionSnapshot::from_plane_data(true, {0., 0., 1., 5.});
            require(PM::evaluate_item(sec_item, {in}, sec_moved).status == PM::EvalStatus::InvalidatedBySection, "section anchor invalidated on moved cut");
        }

        // 7. Volume deletion & transform fold.
        {
            auto del_items = items;
            PM::on_volume_deleted(del_items, vol_uid, false);
            require(del_items[0].invalidated_permanently, "deleted volume invalidates anchor");

            auto fold_items = items;
            Transform3d fold = Transform3d::Identity();
            fold.rotate(Eigen::AngleAxisd(0.5 * M_PI, Vec3d::UnitZ()));
            PM::on_volume_transform_folded(fold_items, vol_uid, fold, nullptr);
            require(near(fold_items[0].first.p1.x(), -12., 1e-4) && near(fold_items[0].first.p1.y(), 12., 1e-4), "transform fold updates local center");
        }

        // 8. 3MF codec safety (corrupt / unknown version / oversized).
        {
            std::string encoded = PM::encode_3mf(items, 50);
            require(!encoded.empty(), "encode_3mf non-empty");
            std::vector<PM::Item> decoded;
            uint32_t next_id = 0;
            require(PM::decode_3mf(encoded, decoded, next_id), "decode_3mf roundtrip");
            require(decoded.size() == items.size() && next_id == 50, "decoded count and next_id");
            require(!PM::decode_3mf("v99 1 0", decoded, next_id), "reject unknown version");
            require(!PM::decode_3mf("v1 2 5 corrupt", decoded, next_id), "reject corrupt payload");
            std::string huge(PM::kMaxEncoded3mfBytes + 16, ' ');
            require(!PM::decode_3mf(huge, decoded, next_id), "reject oversized payload");
        }

        // 9. Full Model 3MF save + reload roundtrip with volume_uid remapping.
        {
            const fs::path tmp_3mf = fs::temp_directory_path() / "step2_pinned_roundtrip.3mf";
            Model src_model;
            ModelObject *obj = src_model.add_object("plate", "plate.stl", TriangleMesh(plate));
            obj->add_instance();
            const uint64_t orig_uid = obj->volumes.front()->id().id;
            obj->pinned_measurements = items;
            for (auto &it : obj->pinned_measurements) {
                it.first.volume_uid = orig_uid;
                if (it.uses_second_anchor())
                    it.second.volume_uid = orig_uid;
            }
            obj->next_pinned_measurement_id = 42;
            obj->show_pinned_measurements = true;

            require(store_3mf(tmp_3mf.string().c_str(), &src_model, nullptr, false), "store_3mf");

            Model loaded;
            DynamicPrintConfig cfg;
            ConfigSubstitutionContext subs{ForwardCompatibilitySubstitutionRule::Disable};
            boost::optional<Semver> gen_ver;
            require(load_3mf(tmp_3mf.string().c_str(), cfg, subs, &loaded, false, gen_ver), "load_3mf");
            std::error_code ec;
            fs::remove(tmp_3mf, ec);

            require(loaded.objects.size() == 1, "loaded 1 object");
            const ModelObject *lobj = loaded.objects.front();
            require(lobj->pinned_measurements.size() == items.size(), "3MF roundtrip kept all pinned items");
            require(lobj->next_pinned_measurement_id == 42, "3MF roundtrip kept next_id");
            require(lobj->show_pinned_measurements, "3MF roundtrip kept show flag");
            const uint64_t new_uid = lobj->volumes.front()->id().id;
            require(lobj->pinned_measurements[0].first.volume_uid == new_uid, "3MF remapped volume_uid");

            PM::VolumeEvalInput lin{new_uid, &lobj->volumes.front()->mesh().its, Transform3d::Identity(), nullptr, 0., nullptr};
            auto levals = PM::evaluate_items(lobj->pinned_measurements, {lin});
            require(levals[0].status == PM::EvalStatus::Valid && near(levals[0].value, 6.0, 0.02), "reloaded diam A == 6.0");
            require(levals[1].status == PM::EvalStatus::Valid && near(levals[1].value, 24.0, 0.02), "reloaded dist A-B == 24.0");
            require(levals[3].status == PM::EvalStatus::Valid && near(levals[3].value, 8.0, 0.02), "reloaded height == 8.0");
        }

        // 10. Straight C3.0 chamfer & conical chamfer pinning, uniform scaling, and 3MF roundtrip.
        {
            PM::Item straight_c;
            straight_c.id = 60;
            straight_c.kind = PM::Kind::Chamfer;
            straight_c.unit = PM::ValueUnit::Millimeters;
            straight_c.label = "Chamfer C3";
            straight_c.prefer_strict_distance = true;
            straight_c.first = PM::make_plane_anchor(vol_uid, topo_sig, Vec3d(46.5, 1.5, 4.), Vec3d(1., -1., 0.).normalized());
            straight_c.second = PM::make_edge_anchor(vol_uid, topo_sig, Vec3d(45., 0., 4.), Vec3d(48., 3., 4.), false);
            straight_c.committed_value = 3.0;

            PM::Item conical_c;
            conical_c.id = 61;
            conical_c.kind = PM::Kind::Chamfer;
            conical_c.unit = PM::ValueUnit::Millimeters;
            conical_c.label = "Conical C1.25";
            conical_c.prefer_strict_distance = true;
            auto ca1 = PM::make_three_point_circle_anchor(vol_uid, topo_sig,
                {Vec3d(16.25, 12., 8.), Vec3d(12., 16.25, 8.), Vec3d(7.75, 12., 8.)}, false);
            auto ca2 = PM::make_three_point_circle_anchor(vol_uid, topo_sig,
                {Vec3d(15., 12., 6.75), Vec3d(12., 15., 6.75), Vec3d(9., 12., 6.75)}, false);
            require(ca1 && ca2, "build conical chamfer anchors");
            conical_c.first = *ca1;
            conical_c.second = *ca2;
            conical_c.committed_value = 1.25;

            std::vector<PM::Item> ch_items{straight_c, conical_c};
            Transform3d pose2 = Transform3d::Identity();
            pose2.scale(Vec3d(2., 2., 2.));
            PM::VolumeEvalInput ch_in{vol_uid, &plate, pose2, nullptr, 0., nullptr};
            auto ch_evals = PM::evaluate_items(ch_items, {ch_in});
            require(ch_evals[0].status == PM::EvalStatus::Valid && near(ch_evals[0].value, 6.0, 1e-3), "scaled straight C3 -> C6");
            require(ch_evals[1].status == PM::EvalStatus::Valid && near(ch_evals[1].value, 2.5, 1e-3), "scaled conical C1.25 -> C2.5");

            std::string enc = PM::encode_3mf(ch_items, 65);
            std::vector<PM::Item> dec;
            uint32_t next_id = 0;
            require(PM::decode_3mf(enc, dec, next_id) && dec.size() == 2 && dec[0].kind == PM::Kind::Chamfer && dec[1].kind == PM::Kind::Chamfer,
                    "3MF codec roundtrip for Kind::Chamfer");
        }

        // Test CircleDistance ΔX / ΔY / ΔZ component evaluation, orthogonal legs, scaling, and v2/v1 3MF roundtrip.
        {
            const auto ca = PM::make_three_point_circle_anchor(vol_uid, topo_sig,
                {Vec3d(13., 10., 8.), Vec3d(10., 13., 8.), Vec3d(7., 10., 8.)}, false);
            const auto cb = PM::make_three_point_circle_anchor(vol_uid, topo_sig,
                {Vec3d(25., 15., 11.), Vec3d(22., 18., 11.), Vec3d(19., 15., 11.)}, false);
            require(ca && cb, "build circles for ΔXYZ distance test");
            auto make_cd = [&](uint32_t id, PM::CircleDistanceComponent comp, double val, const char *lbl) {
                PM::Item it;
                it.id = id;
                it.kind = PM::Kind::CircleDistance;
                it.unit = PM::ValueUnit::Millimeters;
                it.circle_distance_component = comp;
                it.first = *ca;
                it.second = *cb;
                it.committed_value = val;
                it.label = lbl;
                return it;
            };
            std::vector<PM::Item> xyz_items{
                make_cd(70, PM::CircleDistanceComponent::Center3D, std::sqrt(144. + 25. + 9.), "3D"),
                make_cd(71, PM::CircleDistanceComponent::DeltaX, 12., "dX"),
                make_cd(72, PM::CircleDistanceComponent::DeltaY,  5., "dY"),
                make_cd(73, PM::CircleDistanceComponent::DeltaZ,  3., "dZ"),
            };
            PM::VolumeEvalInput in1{vol_uid, &plate, Transform3d::Identity(), nullptr, 0., nullptr};
            auto ev1 = PM::evaluate_items(xyz_items, {in1});
            require(ev1[0].status == PM::EvalStatus::Valid && near(ev1[0].value, std::sqrt(178.), 1e-6), "CircleDistance Center3D");
            require(ev1[1].status == PM::EvalStatus::Valid && near(ev1[1].value, 12., 1e-6) && ev1[1].world_to.isApprox(Vec3d(22., 10., 8.)), "CircleDistance DeltaX");
            require(ev1[2].status == PM::EvalStatus::Valid && near(ev1[2].value,  5., 1e-6) && ev1[2].world_from.isApprox(Vec3d(22., 10., 8.)) && ev1[2].world_to.isApprox(Vec3d(22., 15., 8.)), "CircleDistance DeltaY");
            require(ev1[3].status == PM::EvalStatus::Valid && near(ev1[3].value,  3., 1e-6) && ev1[3].world_from.isApprox(Vec3d(22., 15., 8.)) && ev1[3].world_to.isApprox(Vec3d(22., 15., 11.)), "CircleDistance DeltaZ");

            Transform3d pose2 = Transform3d::Identity();
            pose2.scale(Vec3d(2., 2., 2.));
            PM::VolumeEvalInput in2{vol_uid, &plate, pose2, nullptr, 0., nullptr};
            auto ev2 = PM::evaluate_items(xyz_items, {in2});
            require(near(ev2[1].value, 24., 1e-6) && near(ev2[2].value, 10., 1e-6) && near(ev2[3].value, 6., 1e-6), "CircleDistance ΔXYZ scaled");

            std::string enc_v2 = PM::encode_3mf(xyz_items, 80);
            require(enc_v2.rfind("v2 ", 0) == 0, "encode_3mf emits v2 when DeltaXYZ used");
            std::vector<PM::Item> dec_v2;
            uint32_t next_id = 0;
            require(PM::decode_3mf(enc_v2, dec_v2, next_id) && dec_v2.size() == 4 &&
                    dec_v2[0].circle_distance_component == PM::CircleDistanceComponent::Center3D &&
                    dec_v2[1].circle_distance_component == PM::CircleDistanceComponent::DeltaX &&
                    dec_v2[2].circle_distance_component == PM::CircleDistanceComponent::DeltaY &&
                    dec_v2[3].circle_distance_component == PM::CircleDistanceComponent::DeltaZ,
                    "3MF v2 roundtrip preserves CircleDistanceComponent");
            std::string enc_v1 = PM::encode_3mf({xyz_items[0]}, 71);
            require(enc_v1.rfind("v1 ", 0) == 0, "encode_3mf stays v1 when only Center3D used");
        }

        // Test scale-invariant Tier-2 circle rebind on a large 200x200x6 plate with a fine 360-seg Ø2.5 mm hole.
        {
            constexpr int n = 360;
            indexed_triangle_set fine;
            for (int ring = 0; ring < 4; ++ring) {
                for (int i = 0; i < n; ++i) {
                    const double t = 2. * 3.14159265358979323846 * i / n;
                    const double x = std::cos(t), y = std::sin(t);
                    const double r = (ring < 2) ? 100. / std::max(std::abs(x), std::abs(y)) : 1.25;
                    fine.vertices.emplace_back(float(r * x), float(r * y), (ring == 0 || ring == 3) ? 0.f : 6.f);
                }
            }
            auto add_q = [&](int a, int b, int c, int d) {
                fine.indices.emplace_back(a, b, c);
                fine.indices.emplace_back(a, c, d);
            };
            for (int i = 0; i < n; ++i) {
                const int j = (i + 1) % n;
                add_q(i, j, n + j, n + i);
                add_q(n + i, n + j, 2 * n + j, 2 * n + i);
                add_q(2 * n + i, 2 * n + j, 3 * n + j, 3 * n + i);
                add_q(j, i, 3 * n + i, 3 * n + j);
            }
            auto anc = PM::classify_recognized_hole_circle_on_mesh(
                vol_uid, fine, Vec3d(0., 0., 6.), Vec3d(0., 0., 1.), 1.25);
            require(anc.has_value() && anc->source_kind == PM::AnchorSourceKind::RecognizedHole,
                    "classify fine 360-seg Ø2.5 mm hole on 200x200 plate");
            PM::Item fine_item;
            fine_item.id = 90;
            fine_item.kind = PM::Kind::CircleDiameter;
            fine_item.unit = PM::ValueUnit::Millimeters;
            fine_item.first = *anc;
            fine_item.committed_value = 2.5;
            std::vector<PM::Item> fine_items{fine_item};
            PM::rebind_items_after_mesh_change(fine_items, vol_uid, fine);
            require(!fine_items.front().invalidated_permanently && near(fine_items.front().committed_value, 2.5, 1e-2),
                    "Tier-2 rebind preserves fine 360-seg Ø2.5 mm hole on 200x200 plate");
        }

        // 11. Filleted-end hole (like V4.STL Ø35): direct cylindrical bore classification + opposite-end fillet arc
        //     must stay valid after chamfering the sharp top rim (Tier-1 and Tier-2), while the chamfered top rim
        //     invalidates with kReasonOpeningChamfered (never kReasonThreePointModified).
        {
            auto ef_base = EF::analyze(plate, Eigen::Matrix3d::Identity(), never_cancel);
            require(bool(ef_base), "analyze plate for bottom R0.5 fillet");
            std::vector<size_t> bot_rim_a;
            for (size_t i = 0; i < ef_base->edges.size(); ++i) {
                const auto &e = ef_base->edges[i];
                const Vec3d lc = ef_base->local_origin + ef_base->from_work * e.center;
                if (e.kind == EF::Kind::Rim && !e.outer_rim && e.normal.z() < -0.99 &&
                    std::hypot(lc.x() - 12., lc.y() - 12.) < 1.0)
                    bot_rim_a.push_back(i);
            }
            require(bot_rim_a.size() == 1, "find unique bottom rim A");
            auto fil_res = EF::finish(*ef_base, bot_rim_a, EF::Operation::Fillet, 0.5, 0.45, never_cancel);
            require(fil_res.error == EF::Error::None, "fillet bottom rim A R0.5");
            const indexed_triangle_set &fil_mesh = fil_res.mesh;
            const uint64_t fil_sig = ViewTransparency::topology_signature(fil_mesh);

            // Classify bore wall (mid-bore & fillet tangent seam) and sharp top rim on filleted-end hole A:
            auto bore_mid_anc = PM::classify_recognized_hole_circle_on_mesh(vol_uid, fil_mesh, Vec3d(12., 12., 4.), Vec3d::UnitZ(), 3.);
            auto bore_seam_anc = PM::classify_recognized_hole_circle_on_mesh(vol_uid, fil_mesh, Vec3d(12., 12., 0.5), Vec3d::UnitZ(), 3.);
            auto top_rim_anc = PM::classify_recognized_hole_circle_on_mesh(vol_uid, fil_mesh, Vec3d(12., 12., 8.), Vec3d::UnitZ(), 3.);
            require(bore_mid_anc && bore_mid_anc->source_kind == PM::AnchorSourceKind::RecognizedHole &&
                    bore_mid_anc->hole_role == PM::HoleAnchorRole::BoreStage,
                    "filleted-end hole bore mid classifies as BoreStage");
            require(bore_seam_anc && bore_seam_anc->source_kind == PM::AnchorSourceKind::RecognizedHole &&
                    bore_seam_anc->hole_role == PM::HoleAnchorRole::BoreStage,
                    "filleted-end hole fillet seam classifies as BoreStage");
            require(top_rim_anc && top_rim_anc->source_kind == PM::AnchorSourceKind::RecognizedHole &&
                    top_rim_anc->hole_role == PM::HoleAnchorRole::OpeningRim,
                    "filleted-end hole sharp top rim classifies as OpeningRim");

            // Measure the bottom R0.5 fillet arc and build an arc-sampled anchor on actual fillet vertex angles:
            Measure::Measuring meas_fil(fil_mesh);
            std::optional<Measure::SurfaceFeature> fillet_arc;
            Vec3d fillet_pick = Vec3d::Zero();
            for (size_t f = 0; f < fil_res.cut_faces.size(); ++f) {
                if (!fil_res.cut_faces[f]) continue;
                const auto &t = fil_mesh.indices[f];
                const Vec3d cen = (fil_mesh.vertices[t[0]] + fil_mesh.vertices[t[1]] + fil_mesh.vertices[t[2]]).cast<double>() / 3.;
                if (auto fa = meas_fil.get_fillet_arc(f, cen)) {
                    if (std::abs(std::get<1>(fa->get_circle()) - 0.5) < 0.02) {
                        fillet_arc = fa;
                        fillet_pick = cen;
                        break;
                    }
                }
            }
            require(fillet_arc.has_value(), "measure bottom R0.5 fillet arc");
            const auto [fc, fr, fn] = fillet_arc->get_circle();
            const Vec3d rel_p = fillet_pick - fc;
            const Vec3d e0 = (rel_p - rel_p.dot(fn) * fn).normalized();
            const Vec3d e1 = fn.cross(e0).normalized();
            std::vector<double> angs;
            auto try_pt = [&](const Vec3d &q) {
                const Vec3d rad = q - fc;
                if (std::abs(rad.norm() - fr) > 0.025) return;
                const double ang = std::atan2(rad.dot(e1), rad.dot(e0));
                if (std::abs(ang) <= 80. * M_PI / 180.)
                    angs.push_back(ang);
            };
            for (const Vec3i &tri : fil_mesh.indices) {
                const Vec3d v[3] = {
                    fil_mesh.vertices[tri[0]].cast<double>(),
                    fil_mesh.vertices[tri[1]].cast<double>(),
                    fil_mesh.vertices[tri[2]].cast<double>()
                };
                const double h[3] = { (v[0] - fc).dot(fn), (v[1] - fc).dot(fn), (v[2] - fc).dot(fn) };
                if ((h[0] > 1e-6 && h[1] > 1e-6 && h[2] > 1e-6) || (h[0] < -1e-6 && h[1] < -1e-6 && h[2] < -1e-6))
                    continue;
                for (int e = 0; e < 3; ++e) {
                    const int en = (e + 1) % 3;
                    if (std::abs(h[e]) <= 1e-6)
                        try_pt(v[e] - h[e] * fn);
                    else if ((h[e] < 0. && h[en] > 0.) || (h[e] > 0. && h[en] < 0.))
                        try_pt(v[e] + (-h[e] / (h[en] - h[e])) * (v[en] - v[e]));
                }
            }
            std::sort(angs.begin(), angs.end());
            std::vector<double> uniq;
            for (double a : angs)
                if (uniq.empty() || a - uniq.back() >= 5. * M_PI / 180.)
                    uniq.push_back(a);
            require(uniq.size() >= 3, "find >=3 fillet arc cross-section angles");
            auto pt_at = [&](double a) -> Vec3d { return fc + fr * (std::cos(a) * e0 + std::sin(a) * e1); };
            auto fil_anc = PM::make_three_point_circle_anchor(
                vol_uid, fil_sig, {pt_at(uniq.front()), pt_at(uniq[uniq.size() / 2]), pt_at(uniq.back())}, false);
            require(fil_anc.has_value(), "build fillet arc anchor");

            // Now chamfer the TOP sharp rim of hole A by 1.0 mm:
            auto ef_fil = EF::analyze(fil_mesh, Eigen::Matrix3d::Identity(), never_cancel);
            require(bool(ef_fil), "analyze filleted plate for top chamfer");
            std::vector<size_t> top_rim_a;
            for (size_t i = 0; i < ef_fil->edges.size(); ++i) {
                const auto &e = ef_fil->edges[i];
                const Vec3d lc = ef_fil->local_origin + ef_fil->from_work * e.center;
                if (e.kind == EF::Kind::Rim && !e.outer_rim && e.normal.z() > 0.99 &&
                    std::hypot(lc.x() - 12., lc.y() - 12.) < 1.0)
                    top_rim_a.push_back(i);
            }
            require(top_rim_a.size() == 1, "find unique top rim A on filleted plate");
            auto ch_res = EF::finish(*ef_fil, top_rim_a, EF::Operation::Chamfer, 1.0, 0.45, never_cancel);
            require(ch_res.error == EF::Error::None, "chamfer top rim A C1.0 on filleted plate");
            PM::EditCorrespondence ch_corr = PM::EditCorrespondence::from_edge_finish(*ef_fil, top_rim_a, ch_res, 1.0);

            PM::Item it_bore_mid;
            it_bore_mid.id = 100; it_bore_mid.kind = PM::Kind::CircleDiameter; it_bore_mid.unit = PM::ValueUnit::Millimeters;
            it_bore_mid.first = *bore_mid_anc; it_bore_mid.committed_value = 6.0;

            PM::Item it_bore_seam = it_bore_mid;
            it_bore_seam.id = 101; it_bore_seam.first = *bore_seam_anc;

            PM::Item it_fillet;
            it_fillet.id = 102; it_fillet.kind = PM::Kind::CircleDiameter; it_fillet.unit = PM::ValueUnit::Millimeters;
            it_fillet.prefer_strict_distance = true;
            it_fillet.first = *fil_anc; it_fillet.committed_value = 2.0 * fr;

            PM::Item it_top_rim = it_bore_mid;
            it_top_rim.id = 103; it_top_rim.first = *top_rim_anc;

            // Tier-1 rebind:
            std::vector<PM::Item> t1_items{it_bore_mid, it_bore_seam, it_fillet, it_top_rim};
            PM::commit_edit_rebind(t1_items, vol_uid, ch_res.mesh, ch_corr, &fil_mesh);
            PM::VolumeEvalInput ch_in{vol_uid, &ch_res.mesh, Transform3d::Identity(), nullptr, 0., nullptr};
            auto t1_evals = PM::evaluate_items(t1_items, {ch_in});
            require(t1_evals[0].status == PM::EvalStatus::Valid && near(t1_evals[0].value, 6.0, 0.02),
                    "Tier-1: bore mid stays valid after top chamfer");
            require(t1_evals[1].status == PM::EvalStatus::Valid && near(t1_evals[1].value, 6.0, 0.02),
                    "Tier-1: bore seam stays valid after top chamfer");
            require(t1_evals[2].status == PM::EvalStatus::Valid && near(t1_evals[2].value, 1.0, 0.02),
                    "Tier-1: untouched bottom R0.5 fillet stays valid after top chamfer");
            require(t1_evals[3].status == PM::EvalStatus::InvalidatedGeometry &&
                    t1_items[3].invalid_reason == "原孔口棱边已倒角变更",
                    "Tier-1: chamfered top sharp rim invalidated with OpeningChamfered reason");

            // Tier-2 rebind (Feature Tree suppress/unsuppress & reload):
            std::vector<PM::Item> t2_items{it_bore_mid, it_bore_seam, it_fillet, it_top_rim};
            PM::rebind_items_after_mesh_change(t2_items, vol_uid, ch_res.mesh);
            auto t2_evals = PM::evaluate_items(t2_items, {ch_in});
            require(t2_evals[0].status == PM::EvalStatus::Valid && near(t2_evals[0].value, 6.0, 0.02),
                    "Tier-2: bore mid stays valid after top chamfer");
            require(t2_evals[1].status == PM::EvalStatus::Valid && near(t2_evals[1].value, 6.0, 0.02),
                    "Tier-2: bore seam stays valid after top chamfer");
            require(t2_evals[2].status == PM::EvalStatus::Valid && near(t2_evals[2].value, 1.0, 0.02),
                    "Tier-2: untouched bottom R0.5 fillet stays valid after top chamfer");
            require(t2_evals[3].status == PM::EvalStatus::InvalidatedGeometry &&
                    t2_items[3].invalid_reason == "原孔口棱边已倒角变更",
                    "Tier-2: chamfered top sharp rim invalidated with OpeningChamfered reason");
        }

        std::cout << "Pinned measurement Step 2 tests passed\n";
        return 0;
    } catch (const std::exception &e) {
        std::cerr << "PINNED_MEASURE_FAIL: " << e.what() << "\n";
        return 1;
    }
}
