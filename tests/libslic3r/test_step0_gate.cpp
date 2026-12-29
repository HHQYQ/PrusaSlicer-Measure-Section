///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef NOMINMAX
#define NOMINMAX
#endif

#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/Format/STEP.hpp"
#include "libslic3r/Format/STL.hpp"
#include "libslic3r/MeshEdgeFinish.hpp"
#include "libslic3r/MeshFaceEdit.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/StepTopology.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/ViewTransparency.hpp"
#include "occt_wrapper/OCCTWrapper.hpp"

#include <cereal/archives/binary.hpp>

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepAlgoAPI_Fuse.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCone.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <STEPControl_Writer.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#ifdef _WIN32
#include <windows.h>
#include <psapi.h>
#endif

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

namespace fs = std::filesystem;
namespace EF = Slic3r::MeshEdgeFinish;
namespace FE = Slic3r::MeshFaceEdit;

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;
const auto never_cancel = []() { return false; };

void require(bool ok, const std::string &msg)
{
    if (!ok)
        throw std::runtime_error("STEP0_GATE_FAIL: " + msg);
}

struct MemorySnapshotMB {
    double working_set_mb      = 0.;
    double peak_working_set_mb = 0.;
};

MemorySnapshotMB sample_process_memory_mb()
{
    MemorySnapshotMB out;
#ifdef _WIN32
    PROCESS_MEMORY_COUNTERS pmc{};
    pmc.cb = sizeof(pmc);
    if (GetProcessMemoryInfo(GetCurrentProcess(), &pmc, sizeof(pmc))) {
        out.working_set_mb      = double(pmc.WorkingSetSize) / (1024.0 * 1024.0);
        out.peak_working_set_mb = double(pmc.PeakWorkingSetSize) / (1024.0 * 1024.0);
    }
#endif
    return out;
}

struct HoleWorldSummary {
    EF::Vec3 center = EF::Vec3::Zero();
    EF::Vec3 axis   = EF::Vec3::UnitZ();
    double   bore_d = 0.;
    bool     has_bevel        = false;
    double   bevel_radial_leg = 0.;
    double   bevel_axial_len  = 0.;
    double   bevel_semi_angle = 0.;
    double   cyl_axial_len    = 0.;
    std::shared_ptr<FE::Hole> hole;
};

HoleWorldSummary summarize_hole_world(
    const FE::Analysis &fe_a,
    const Slic3r::Transform3d &pose,
    const std::shared_ptr<FE::Hole> &h)
{
    HoleWorldSummary s;
    s.hole = h;
    const EF::Vec3 local_c = fe_a.geometry->local_origin + fe_a.geometry->from_work * h->center;
    s.center = pose * local_c;
    s.axis   = (pose.linear() * (fe_a.geometry->from_work * h->axis)).normalized();

    bool found_cyl = false;
    for (const FE::HoleSegmentSpec &seg : h->profile.segments) {
        if (seg.kind == FE::HoleSegmentKind::Cylinder) {
            if (!found_cyl || seg.axial_len > s.cyl_axial_len) {
                s.bore_d        = 0.5 * (seg.d_start + seg.d_end);
                s.cyl_axial_len = seg.axial_len;
                found_cyl       = true;
            }
        } else if (seg.kind == FE::HoleSegmentKind::ConicalBevel) {
            s.has_bevel        = true;
            s.bevel_radial_leg = 0.5 * std::abs(seg.d_end - seg.d_start);
            s.bevel_axial_len  = seg.axial_len;
            s.bevel_semi_angle = seg.semi_angle;
        }
    }
    if (!found_cyl && !h->diameters.empty())
        s.bore_d = *std::min_element(h->diameters.begin(), h->diameters.end());
    return s;
}

double radial_axis_distance(const EF::Vec3 &p, const EF::Vec3 &ref_center, const EF::Vec3 &ref_axis_unit)
{
    const EF::Vec3 d = p - ref_center;
    return (d - d.dot(ref_axis_unit) * ref_axis_unit).norm();
}

const HoleWorldSummary &match_hole_by_world_axis(
    const std::vector<HoleWorldSummary> &candidates,
    const HoleWorldSummary &ref,
    const std::string &ctx)
{
    const HoleWorldSummary *best = nullptr;
    int matches = 0;
    for (const auto &c : candidates) {
        const double align = std::abs(c.axis.dot(ref.axis));
        const double rdist = radial_axis_distance(c.center, ref.center, ref.axis);
        if (align >= 0.999 && rdist <= 0.03) {
            best = &c;
            ++matches;
        }
    }
    require(matches == 1 && best != nullptr,
        ctx + ": expected unique hole match at (" + std::to_string(ref.center.x()) + ", " +
        std::to_string(ref.center.y()) + "), got " + std::to_string(matches));
    return *best;
}

void verify_closed_and_reanalyzable(
    const indexed_triangle_set &its,
    const Slic3r::Transform3d &pose,
    int64_t expected_euler,
    const std::string &ctx,
    std::shared_ptr<EF::Analysis> *out_ef = nullptr,
    std::shared_ptr<FE::Analysis> *out_fe = nullptr)
{
    require(!its.vertices.empty() && !its.indices.empty(), ctx + ": empty mesh");
    Slic3r::TriangleMesh tm(its);
    const auto stats = tm.stats();
    require(stats.open_edges == 0, ctx + ": open_edges=" + std::to_string(stats.open_edges));
    require(Slic3r::its_num_degenerate_faces(its) == 0, ctx + ": degenerate_facets=" + std::to_string(Slic3r::its_num_degenerate_faces(its)));
    require(EF::valid_edited_mesh(its, expected_euler), ctx + ": failed valid_edited_mesh");

    auto ef = EF::analyze(its, pose.linear(), never_cancel);
    require(ef != nullptr, ctx + ": failed MeshEdgeFinish::analyze");
    auto fe = FE::analyze(its, pose.linear(), never_cancel);
    require(fe != nullptr, ctx + ": failed MeshFaceEdit::analyze");

    if (out_ef) *out_ef = std::move(ef);
    if (out_fe) *out_fe = std::move(fe);
}

// ============================================================================
// 1. All 10 evidence.zip review STL fixtures in BOTH editing orders
// ============================================================================
struct ReviewFixtureSpec {
    const char *filename;
    size_t      expected_holes;
    size_t      expected_rims; // 0 for coarse/quantized N=16 & H4-N24, >0 for the 7 rim-capable fixtures
};

void run_10_fixture_bidirectional_matrix(const fs::path &gate_dir)
{
    const fs::path evidence_dir = gate_dir / "evidence";
    const std::array<ReviewFixtureSpec, 10> specs = {{
        {"H1-N16.stl",      1, 0},
        {"H1-N24.stl",      1, 1},
        {"H1-N32.stl",      1, 1},
        {"H1-N64.stl",      1, 1},
        {"H4-N16.stl",      4, 0},
        {"H4-N24.stl",      4, 0},
        {"H4-N32.stl",      4, 4},
        {"H4-N64.stl",      4, 4},
        {"through.stl",     1, 1},
        {"two-circles.stl", 2, 2},
    }};

    std::ofstream csv(gate_dir / "bidirectional_10_fixtures.csv", std::ios::trunc);
    require(csv.is_open(), "open bidirectional_10_fixtures.csv");
    csv << "file,order,mode,available_outer,available_rims,skipped_coarse,chamfer_err,resize_err,triangles,open_edges,holes_verified,bevel_preserved\n";

    size_t rim_capable_order_a_chamfer_ok = 0;
    size_t rim_capable_order_a_resize_ok  = 0;
    size_t rim_capable_order_b_resize_ok  = 0;
    size_t rim_capable_order_b_chamfer_ok = 0;
    size_t coarse_fixtures_verified       = 0;

    constexpr double kChamferSize = 0.40;
    constexpr double kRefWall     = 0.45;
    constexpr double kDeltaDiam   = 0.15;

    for (const ReviewFixtureSpec &spec : specs) {
        const fs::path stl_path = evidence_dir / spec.filename;
        require(fs::exists(stl_path), "missing fixture: " + stl_path.string());

        Slic3r::Model model;
        require(Slic3r::load_stl(stl_path.string().c_str(), &model), std::string("load_stl ") + spec.filename);
        auto *obj = model.objects.front();
        obj->add_instance();
        obj->center_around_origin();
        obj->ensure_on_bed();
        auto *vol = obj->volumes.front();
        const Slic3r::Transform3d pose = obj->instances.front()->get_matrix() * vol->get_matrix();
        const indexed_triangle_set &base_its = vol->mesh().its;

        auto base_ef = EF::analyze(base_its, pose.linear(), never_cancel);
        require(base_ef != nullptr, std::string(spec.filename) + ": baseline EF::analyze failed");
        const int64_t base_euler = base_ef->euler;

        const EF::BedContactSelection bed = EF::analyze_bed_contact_edges(*base_ef, pose);
        require(bed.status == EF::BedContactStatus::Ok, std::string(spec.filename) + ": bed contact not Ok");
        require(bed.outer_contour_edges.size() == 4, std::string(spec.filename) + ": expected 4 outer bed edges");
        require(bed.inner_cutout_straight_edges.empty(), std::string(spec.filename) + ": unexpected inner straight edges");
        require(bed.inner_hole_rims.size() == spec.expected_rims,
            std::string(spec.filename) + ": expected available_rims=" + std::to_string(spec.expected_rims) +
            ", got " + std::to_string(bed.inner_hole_rims.size()));

        if (spec.expected_rims == 0) {
            require(bed.skipped.count_coarse_circle == spec.expected_holes,
                std::string(spec.filename) + ": expected skipped.count_coarse_circle=" +
                std::to_string(spec.expected_holes) + ", got " + std::to_string(bed.skipped.count_coarse_circle));
        }

        auto base_fe = FE::analyze(base_its, pose.linear(), never_cancel);
        require(base_fe != nullptr, std::string(spec.filename) + ": baseline FE::analyze failed");
        const auto base_holes_raw = FE::find_all_holes(*base_fe, never_cancel);
        require(base_holes_raw.size() == spec.expected_holes,
            std::string(spec.filename) + ": expected " + std::to_string(spec.expected_holes) +
            " holes, got " + std::to_string(base_holes_raw.size()));

        std::vector<HoleWorldSummary> base_holes;
        base_holes.reserve(base_holes_raw.size());
        for (const auto &h : base_holes_raw)
            base_holes.push_back(summarize_hole_world(*base_fe, pose, h));

        // Build chamfer selection sets for Order A.
        const std::vector<size_t> &outer = bed.outer_contour_edges;
        const std::vector<size_t> &inner = bed.inner_hole_rims;
        std::vector<size_t> outer_plus_rims = outer;
        outer_plus_rims.insert(outer_plus_rims.end(), inner.begin(), inner.end());
        std::vector<size_t> rims_plus_outer = inner;
        rims_plus_outer.insert(rims_plus_outer.end(), outer.begin(), outer.end());

        struct ModeEntry {
            const char *name;
            std::vector<size_t> edges;
            bool includes_rims;
        };
        std::vector<ModeEntry> modes;
        modes.push_back({"outer", outer, false});
        if (spec.expected_rims > 0) {
            modes.push_back({"rims", inner, true});
            modes.push_back({"outer+rims", outer_plus_rims, true});
            modes.push_back({"rims+outer", rims_plus_outer, true});
        }

        // --------------------------------------------------------------------
        // ORDER A: Chamfer (0.4 mm) -> Resize (+0.15 mm on EVERY hole, plus
        //          single-hole selective check & sequential hole-by-hole check)
        // --------------------------------------------------------------------
        for (const ModeEntry &mode : modes) {
            const std::string ctx = std::string(spec.filename) + " [OrderA:" + mode.name + "]";
            const EF::Result cut = EF::finish(*base_ef, mode.edges, EF::Operation::Chamfer, kChamferSize, kRefWall, never_cancel);
            require(cut.error == EF::Error::None, ctx + ": chamfer failed with err=" + std::to_string(int(cut.error)));
            require(cut.cut_faces.size() == cut.mesh.indices.size() &&
                    cut.source_facets.size() == cut.mesh.indices.size(),
                ctx + ": cut_faces / source_facets size mismatch");

            std::shared_ptr<EF::Analysis> cut_ef;
            std::shared_ptr<FE::Analysis> cut_fe;
            verify_closed_and_reanalyzable(cut.mesh, pose, base_euler, ctx + ":after_chamfer", &cut_ef, &cut_fe);

            const auto cut_holes_raw = FE::find_all_holes(*cut_fe, never_cancel);
            require(cut_holes_raw.size() == spec.expected_holes,
                ctx + ": after chamfer expected " + std::to_string(spec.expected_holes) +
                " holes, got " + std::to_string(cut_holes_raw.size()));

            std::vector<HoleWorldSummary> cut_holes;
            for (const auto &h : cut_holes_raw)
                cut_holes.push_back(summarize_hole_world(*cut_fe, pose, h));

            for (const auto &bh : base_holes) {
                const auto &ch = match_hole_by_world_axis(cut_holes, bh, ctx + ":pre_resize_check");
                require(std::abs(ch.bore_d - bh.bore_d) <= 5e-3,
                    ctx + ": chamfer altered cylindrical bore diameter from " +
                    std::to_string(bh.bore_d) + " to " + std::to_string(ch.bore_d));
                if (mode.includes_rims) {
                    require(ch.has_bevel, ctx + ": missing ConicalBevel segment after rim chamfer");
                    require(std::abs(ch.bevel_radial_leg - kChamferSize) <= 0.02 &&
                            std::abs(ch.bevel_axial_len - kChamferSize) <= 0.02 &&
                            std::abs(ch.bevel_semi_angle - 0.25 * kPi) <= 0.03,
                        ctx + ": unexpected bevel geometry before resize");
                }
            }

            // Selective 1-hole check on multi-hole fixtures: unselected holes must remain untouched!
            if (cut_holes_raw.size() > 1) {
                FE::Request sel_req;
                sel_req.operation         = FE::Operation::Diameter;
                sel_req.use_batch_targets = true;
                sel_req.target_holes      = {cut_holes_raw.front()};
                sel_req.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
                sel_req.value             = kDeltaDiam;
                const FE::Result sel_res = FE::edit(*cut_fe, sel_req, never_cancel);
                require(sel_res.error == FE::Error::None, ctx + ": selective 1-hole resize failed");

                std::shared_ptr<FE::Analysis> sel_fe;
                verify_closed_and_reanalyzable(sel_res.mesh, pose, base_euler, ctx + ":selective_1hole", nullptr, &sel_fe);
                const auto sel_holes_raw = FE::find_all_holes(*sel_fe, never_cancel);
                require(sel_holes_raw.size() == spec.expected_holes, ctx + ": selective hole count changed");
                std::vector<HoleWorldSummary> sel_holes;
                for (const auto &h : sel_holes_raw)
                    sel_holes.push_back(summarize_hole_world(*sel_fe, pose, h));

                const HoleWorldSummary selected_ref = summarize_hole_world(*cut_fe, pose, cut_holes_raw.front());
                for (const auto &bh : base_holes) {
                    const auto &sh = match_hole_by_world_axis(sel_holes, bh, ctx + ":selective_verify");
                    const bool is_selected = radial_axis_distance(bh.center, selected_ref.center, bh.axis) <= 0.03;
                    const double expected_d = is_selected ? (bh.bore_d + kDeltaDiam) : bh.bore_d;
                    const double tol_d      = is_selected ? 5e-3 : 1e-4;
                    require(std::abs(sh.bore_d - expected_d) <= tol_d,
                        ctx + ": selective resize cross-contaminated hole diameter (got " +
                        std::to_string(sh.bore_d) + ", expected " + std::to_string(expected_d) + ")");
                }
            }

            // Batch resize EVERY recognized hole by +0.15 mm!
            FE::Request batch_req;
            batch_req.operation         = FE::Operation::Diameter;
            batch_req.use_batch_targets = true;
            batch_req.target_holes.assign(cut_holes_raw.begin(), cut_holes_raw.end());
            batch_req.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
            batch_req.value             = kDeltaDiam;

            const FE::Result resized = FE::edit(*cut_fe, batch_req, never_cancel);
            require(resized.error == FE::Error::None,
                ctx + ": batch resize failed with err=" + std::to_string(int(resized.error)));
            require(resized.source_facets.size() == resized.mesh.indices.size(),
                ctx + ": resized.source_facets size mismatch");
            require(resized.edited_holes.size() == spec.expected_holes,
                ctx + ": edited_holes count mismatch");

            std::shared_ptr<FE::Analysis> final_fe;
            verify_closed_and_reanalyzable(resized.mesh, pose, base_euler, ctx + ":after_batch_resize", nullptr, &final_fe);

            const auto final_holes_raw = FE::find_all_holes(*final_fe, never_cancel);
            require(final_holes_raw.size() == spec.expected_holes,
                ctx + ": final hole count mismatch");
            std::vector<HoleWorldSummary> final_holes;
            for (const auto &h : final_holes_raw)
                final_holes.push_back(summarize_hole_world(*final_fe, pose, h));

            bool all_bevels_ok = true;
            for (const auto &bh : base_holes) {
                const auto &fh = match_hole_by_world_axis(final_holes, bh, ctx + ":final_verify");
                require(std::abs(fh.bore_d - (bh.bore_d + kDeltaDiam)) <= 5e-3,
                    ctx + ": bore diameter mismatch after resize (got " + std::to_string(fh.bore_d) +
                    ", expected " + std::to_string(bh.bore_d + kDeltaDiam) + ")");
                if (mode.includes_rims) {
                    const bool bevel_ok = fh.has_bevel &&
                        std::abs(fh.bevel_radial_leg - kChamferSize) <= 0.02 &&
                        std::abs(fh.bevel_axial_len - kChamferSize) <= 0.02 &&
                        std::abs(fh.bevel_semi_angle - 0.25 * kPi) <= 0.03;
                    all_bevels_ok = all_bevels_ok && bevel_ok;
                    require(bevel_ok,
                        ctx + ": chamfer leg not preserved after +0.15 mm resize (radial_leg=" +
                        std::to_string(fh.bevel_radial_leg) + ", axial_len=" + std::to_string(fh.bevel_axial_len) + ")");
                }
            }

            // Also verify sequential single-hole edit chaining across all K holes on multi-hole rim modes!
            if (cut_holes_raw.size() > 1 && std::strcmp(mode.name, "outer+rims") == 0) {
                indexed_triangle_set seq_mesh = cut.mesh;
                for (const auto &bh : base_holes) {
                    auto seq_fe = FE::analyze(seq_mesh, pose.linear(), never_cancel);
                    require(seq_fe != nullptr, ctx + ": seq FE::analyze failed");
                    const auto seq_holes_raw = FE::find_all_holes(*seq_fe, never_cancel);
                    std::vector<HoleWorldSummary> seq_holes;
                    for (const auto &h : seq_holes_raw)
                        seq_holes.push_back(summarize_hole_world(*seq_fe, pose, h));
                    const auto &target_h = match_hole_by_world_axis(seq_holes, bh, ctx + ":seq_match");

                    FE::Request one_req;
                    one_req.operation         = FE::Operation::Diameter;
                    one_req.hole              = target_h.hole;
                    one_req.use_batch_targets = false;
                    one_req.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
                    one_req.value             = kDeltaDiam;
                    const FE::Result one_res = FE::edit(*seq_fe, one_req, never_cancel);
                    require(one_res.error == FE::Error::None, ctx + ": sequential single-hole resize failed");
                    seq_mesh = std::move(one_res.mesh);
                }
                verify_closed_and_reanalyzable(seq_mesh, pose, base_euler, ctx + ":after_sequential_chain");
            }

            csv << spec.filename << ",chamfer->resize," << mode.name << ','
                << outer.size() << ',' << inner.size() << ',' << bed.skipped.count_coarse_circle << ",0,0,"
                << resized.mesh.indices.size() << ",0," << final_holes.size() << ','
                << (mode.includes_rims ? (all_bevels_ok ? "yes" : "no") : "n/a") << '\n';
        }

        if (spec.expected_rims > 0) {
            ++rim_capable_order_a_chamfer_ok;
            ++rim_capable_order_a_resize_ok;
        }

        // --------------------------------------------------------------------
        // ORDER B: Resize (+0.15 mm on ALL holes) -> Chamfer (0.4 mm on outer,
        //          rims, outer+rims, rims+outer)
        // --------------------------------------------------------------------
        {
            const std::string ctx_b = std::string(spec.filename) + " [OrderB]";
            FE::Request resize_first;
            resize_first.operation         = FE::Operation::Diameter;
            resize_first.use_batch_targets = true;
            resize_first.target_holes.assign(base_holes_raw.begin(), base_holes_raw.end());
            resize_first.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
            resize_first.value             = kDeltaDiam;

            const FE::Result pre_resized = FE::edit(*base_fe, resize_first, never_cancel);
            require(pre_resized.error == FE::Error::None,
                ctx_b + ": initial hole resize failed with err=" + std::to_string(int(pre_resized.error)));

            std::shared_ptr<EF::Analysis> res_ef;
            std::shared_ptr<FE::Analysis> res_fe;
            verify_closed_and_reanalyzable(pre_resized.mesh, pose, base_euler, ctx_b + ":after_resize", &res_ef, &res_fe);

            const EF::BedContactSelection res_bed = EF::analyze_bed_contact_edges(*res_ef, pose);
            require(res_bed.status == EF::BedContactStatus::Ok, ctx_b + ": bed contact after resize not Ok");
            require(res_bed.outer_contour_edges.size() == 4, ctx_b + ": expected 4 outer edges after resize");

            // Note: H4-N24 had available_rims == 0 before resize due to 0.0001 mm quantization jitter; check >= expected_rims.
            if (spec.expected_rims > 0) {
                require(res_bed.inner_hole_rims.size() == spec.expected_rims,
                    ctx_b + ": expected " + std::to_string(spec.expected_rims) +
                    " rims after resize, got " + std::to_string(res_bed.inner_hole_rims.size()));
            }

            const auto &b_outer = res_bed.outer_contour_edges;
            const auto &b_inner = res_bed.inner_hole_rims;
            std::vector<size_t> b_outer_rims = b_outer;
            b_outer_rims.insert(b_outer_rims.end(), b_inner.begin(), b_inner.end());
            std::vector<size_t> b_rims_outer = b_inner;
            b_rims_outer.insert(b_rims_outer.end(), b_outer.begin(), b_outer.end());

            std::vector<ModeEntry> b_modes;
            b_modes.push_back({"outer", b_outer, false});
            if (spec.expected_rims > 0) {
                b_modes.push_back({"rims", b_inner, true});
                b_modes.push_back({"outer+rims", b_outer_rims, true});
                b_modes.push_back({"rims+outer", b_rims_outer, true});
            }

            for (const ModeEntry &mode : b_modes) {
                const std::string mctx = ctx_b + ":" + mode.name;
                const EF::Result cut_b = EF::finish(*res_ef, mode.edges, EF::Operation::Chamfer, kChamferSize, kRefWall, never_cancel);
                require(cut_b.error == EF::Error::None,
                    mctx + ": chamfer after resize failed with err=" + std::to_string(int(cut_b.error)));

                std::shared_ptr<FE::Analysis> after_b_fe;
                verify_closed_and_reanalyzable(cut_b.mesh, pose, base_euler, mctx + ":final", nullptr, &after_b_fe);

                const auto after_b_holes_raw = FE::find_all_holes(*after_b_fe, never_cancel);
                require(after_b_holes_raw.size() == spec.expected_holes,
                    mctx + ": hole count mismatch after resize->chamfer");
                std::vector<HoleWorldSummary> after_b_holes;
                for (const auto &h : after_b_holes_raw)
                    after_b_holes.push_back(summarize_hole_world(*after_b_fe, pose, h));

                bool bevels_ok = true;
                for (const auto &bh : base_holes) {
                    const auto &fh = match_hole_by_world_axis(after_b_holes, bh, mctx + ":verify");
                    require(std::abs(fh.bore_d - (bh.bore_d + kDeltaDiam)) <= 5e-3,
                        mctx + ": resized bore diameter lost after chamfer");
                    if (mode.includes_rims) {
                        const bool ok = fh.has_bevel &&
                            std::abs(fh.bevel_radial_leg - kChamferSize) <= 0.02 &&
                            std::abs(fh.bevel_axial_len - kChamferSize) <= 0.02;
                        bevels_ok = bevels_ok && ok;
                        require(ok, mctx + ": bevel dimensions invalid after resize->chamfer");
                    }
                }

                csv << spec.filename << ",resize->chamfer," << mode.name << ','
                    << b_outer.size() << ',' << b_inner.size() << ',' << res_bed.skipped.count_coarse_circle << ",0,0,"
                    << cut_b.mesh.indices.size() << ",0," << after_b_holes.size() << ','
                    << (mode.includes_rims ? (bevels_ok ? "yes" : "no") : "n/a") << '\n';
            }

            if (spec.expected_rims > 0) {
                ++rim_capable_order_b_resize_ok;
                ++rim_capable_order_b_chamfer_ok;
            } else {
                ++coarse_fixtures_verified;
            }
        }
    }

    require(rim_capable_order_a_chamfer_ok == 7 && rim_capable_order_a_resize_ok == 7,
        "expected 7/7 rim-capable fixtures to pass Order A chamfer->resize");
    require(rim_capable_order_b_resize_ok == 7 && rim_capable_order_b_chamfer_ok == 7,
        "expected 7/7 rim-capable fixtures to pass Order B resize->chamfer");
    require(coarse_fixtures_verified == 3,
        "expected 3/3 coarse/quantized fixtures (available_rims==0) verified");
}

// ============================================================================
// 2. Combinatorial Benchmark on generated 4-hole, 32-hole, and 128-hole plates
// ============================================================================
struct FloatBitsKey {
    uint32_t x, y, z;
    bool operator==(const FloatBitsKey &o) const noexcept { return x == o.x && y == o.y && z == o.z; }
};

struct FloatBitsHash {
    size_t operator()(const FloatBitsKey &k) const noexcept
    {
        uint64_t h = 14695981039346656037ull;
        h = (h ^ k.x) * 1099511628211ull;
        h = (h ^ k.y) * 1099511628211ull;
        h = (h ^ k.z) * 1099511628211ull;
        return static_cast<size_t>(h);
    }
};

FloatBitsKey make_float_bits_key(const stl_vertex &v) noexcept
{
    FloatBitsKey k{};
    const float vx = (v.x() == 0.f) ? 0.f : v.x();
    const float vy = (v.y() == 0.f) ? 0.f : v.y();
    const float vz = (v.z() == 0.f) ? 0.f : v.z();
    std::memcpy(&k.x, &vx, sizeof(uint32_t));
    std::memcpy(&k.y, &vy, sizeof(uint32_t));
    std::memcpy(&k.z, &vz, sizeof(uint32_t));
    return k;
}

// Generates a watertight manifold rows x cols mounting plate of 12 x 12 x 6 mm cells,
// each with a centered Ø3.00 mm N=32 cylindrical through-hole, with bit-exact seam welding
// and zero quantization distortion on hole circles.
indexed_triangle_set make_hole_grid_plate(int rows, int cols, int n_sides = 32)
{
    require((n_sides % 8) == 0 && rows >= 1 && cols >= 1, "n_sides must be divisible by 8");
    constexpr float kPitch = 12.0f;
    constexpr float kHalf  = 6.0f;
    constexpr float kThick = 6.0f;
    constexpr double kHoleR = 1.5; // Ø3.00 mm

    const int q = n_sides / 8; // 4 for N=32
    std::vector<float> side_offsets(size_t(2 * q + 1), 0.f);
    for (int k = -q; k <= q; ++k) {
        if (k == -q) side_offsets[size_t(k + q)] = -kHalf;
        else if (k == q) side_offsets[size_t(k + q)] = kHalf;
        else if (k == 0) side_offsets[size_t(k + q)] = 0.f;
        else side_offsets[size_t(k + q)] = float(double(kHalf) * std::tan(2.0 * kPi * double(k) / double(n_sides)));
    }

    indexed_triangle_set mesh;
    std::unordered_map<FloatBitsKey, int, FloatBitsHash> vert_lut;

    auto add_v = [&](float x, float y, float z) -> int {
        const stl_vertex v(x, y, z);
        const auto [it, added] = vert_lut.emplace(make_float_bits_key(v), int(mesh.vertices.size()));
        if (added)
            mesh.vertices.push_back(v);
        return it->second;
    };

    auto add_quad = [&](int a, int b, int c, int d) {
        mesh.indices.emplace_back(a, b, c);
        mesh.indices.emplace_back(a, c, d);
    };

    // Outer perimeter point index i in [0, n_sides):
    // East:  i in [-q, +q] mod N (x = cx + kHalf, y = cy + side_offsets[k + q])
    // North: i in [q, 3q]        (x = cx - side_offsets[(i - 2q) + q], y = cy + kHalf)
    // West:  i in [3q, 5q]       (x = cx - kHalf, y = cy - side_offsets[(i - 4q) + q])
    // South: i in [5q, 7q]       (x = cx + side_offsets[(i - 6q) + q], y = cy - kHalf)
    auto outer_xy = [&](int row, int col, int i) -> std::pair<float, float> {
        const float cx = float(col) * kPitch;
        const float cy = float(row) * kPitch;
        if (i <= q || i >= 7 * q) {
            const int k = (i <= q) ? i : (i - n_sides);
            return {float(col) * kPitch + kHalf, cy + side_offsets[size_t(k + q)]};
        }
        if (i <= 3 * q) {
            const int k = 2 * q - i; // +q down to -q -> x from +kHalf to -kHalf
            return {cx + side_offsets[size_t(k + q)], float(row) * kPitch + kHalf};
        }
        if (i <= 5 * q) {
            const int k = 4 * q - i; // +q down to -q -> y from +kHalf to -kHalf
            return {float(col) * kPitch - kHalf, cy + side_offsets[size_t(k + q)]};
        }
        const int k = i - 6 * q; // -q up to +q -> x from -kHalf to +kHalf
        return {cx + side_offsets[size_t(k + q)], float(row) * kPitch - kHalf};
    };

    auto segment_side = [&](int i) -> int {
        // Segment from i to (i+1)%N: 0=East, 1=North, 2=West, 3=South
        if (i < q || i >= 7 * q) return 0; // East
        if (i < 3 * q) return 1;           // North
        if (i < 5 * q) return 2;           // West
        return 3;                          // South
    };

    for (int r = 0; r < rows; ++r) {
        for (int c = 0; c < cols; ++c) {
            const double cx = double(c) * double(kPitch);
            const double cy = double(r) * double(kPitch);

            std::array<std::vector<int>, 4> ring;
            for (int k = 0; k < 4; ++k)
                ring[k].resize(size_t(n_sides));

            for (int i = 0; i < n_sides; ++i) {
                const auto [ox, oy] = outer_xy(r, c, i);
                const double t  = 2.0 * kPi * double(i) / double(n_sides);
                const float  hx = float(cx + kHoleR * std::cos(t));
                const float  hy = float(cy + kHoleR * std::sin(t));

                ring[0][size_t(i)] = add_v(ox, oy, 0.f);
                ring[1][size_t(i)] = add_v(ox, oy, kThick);
                ring[2][size_t(i)] = add_v(hx, hy, kThick);
                ring[3][size_t(i)] = add_v(hx, hy, 0.f);
            }

            for (int i = 0; i < n_sides; ++i) {
                const int j = (i + 1) % n_sides;
                const int side = segment_side(i);
                const bool on_outer_boundary =
                    (side == 0 && c + 1 == cols) ||
                    (side == 1 && r + 1 == rows) ||
                    (side == 2 && c == 0) ||
                    (side == 3 && r == 0);

                if (on_outer_boundary)
                    add_quad(ring[0][size_t(i)], ring[0][size_t(j)], ring[1][size_t(j)], ring[1][size_t(i)]);

                // Top annular strip, inner bore wall, bottom annular strip
                add_quad(ring[1][size_t(i)], ring[1][size_t(j)], ring[2][size_t(j)], ring[2][size_t(i)]);
                add_quad(ring[2][size_t(i)], ring[2][size_t(j)], ring[3][size_t(j)], ring[3][size_t(i)]);
                add_quad(ring[0][size_t(j)], ring[0][size_t(i)], ring[3][size_t(i)], ring[3][size_t(j)]);
            }
        }
    }

    return mesh;
}

template<typename Fn>
double measure_ms(Fn &&fn)
{
    const auto t0 = std::chrono::steady_clock::now();
    fn();
    const auto t1 = std::chrono::steady_clock::now();
    return std::chrono::duration<double, std::milli>(t1 - t0).count();
}

void run_combinatorial_benchmarks(const fs::path &gate_dir)
{
    struct BenchPlateSpec {
        int holes;
        int rows;
        int cols;
    };
    const std::array<BenchPlateSpec, 3> plates = {{
        {4,   2,  2},
        {32,  4,  8},
        {128, 8, 16},
    }};

    std::ofstream csv(gate_dir / "benchmark.csv", std::ios::trunc);
    require(csv.is_open(), "open benchmark.csv");
    csv << std::fixed << std::setprecision(3);
    csv << "holes,workflow,input_triangles,selected_targets,first_preview_ms,analyze_ms,op_ms,"
           "value_change_preview_ms,cancel_return_ms,output_triangles,working_set_mb,peak_working_set_mb\n";

    for (const BenchPlateSpec &ps : plates) {
        const indexed_triangle_set plate_its = make_hole_grid_plate(ps.rows, ps.cols, 32);
        Slic3r::TriangleMesh tm(plate_its);
        require(tm.stats().open_edges == 0 && Slic3r::its_num_degenerate_faces(plate_its) == 0,
            "benchmark plate open/degenerate edges for holes=" + std::to_string(ps.holes));

        const Slic3r::Transform3d pose = Slic3r::Transform3d::Identity();

        // --------------------------------------------------------------------
        // A. Edge Finish workflow: outer (4) + all bottom hole rims (K)
        // --------------------------------------------------------------------
        std::shared_ptr<EF::Analysis> ef_a;
        std::vector<size_t> ef_edges;
        EF::Result ef_first;
        double ef_analyze_ms = 0.;
        double ef_op_ms      = 0.;

        const double ef_first_total_ms = measure_ms([&]() {
            ef_analyze_ms = measure_ms([&]() {
                ef_a = EF::analyze(plate_its, pose.linear(), never_cancel);
                require(ef_a != nullptr, "benchmark EF::analyze failed");
                const EF::BedContactSelection bed = EF::analyze_bed_contact_edges(*ef_a, pose);
                require(bed.status == EF::BedContactStatus::Ok &&
                        bed.outer_contour_edges.size() == 4 &&
                        int(bed.inner_hole_rims.size()) == ps.holes,
                    "benchmark bed contact count mismatch for holes=" + std::to_string(ps.holes));
                ef_edges = bed.outer_contour_edges;
                ef_edges.insert(ef_edges.end(), bed.inner_hole_rims.begin(), bed.inner_hole_rims.end());
            });
            ef_op_ms = measure_ms([&]() {
                ef_first = EF::finish(*ef_a, ef_edges, EF::Operation::Chamfer, 0.40, 0.45, never_cancel);
            });
        });
        require(ef_first.error == EF::Error::None,
            "benchmark EF first preview failed for holes=" + std::to_string(ps.holes));
        require(Slic3r::TriangleMesh(ef_first.mesh).stats().open_edges == 0,
            "benchmark EF first preview open edges");

        EF::Result ef_repreview;
        const double ef_value_change_ms = measure_ms([&]() {
            ef_repreview = EF::finish(*ef_a, ef_edges, EF::Operation::Chamfer, 0.30, 0.45, never_cancel);
        });
        require(ef_repreview.error == EF::Error::None,
            "benchmark EF value-change preview failed for holes=" + std::to_string(ps.holes));

        EF::Result ef_cancelled;
        std::atomic<int> ef_polls{0};
        const double ef_cancel_ms = measure_ms([&]() {
            ef_cancelled = EF::finish(*ef_a, ef_edges, EF::Operation::Chamfer, 0.35, 0.45, [&]() {
                return (++ef_polls >= 3);
            });
        });
        require(ef_cancelled.error == EF::Error::Cancelled,
            "benchmark EF cancel did not return Error::Cancelled");

        const MemorySnapshotMB ef_mem = sample_process_memory_mb();
        csv << ps.holes << ",edge_finish_outer_plus_all_rims,"
            << plate_its.indices.size() << ',' << ef_edges.size() << ','
            << ef_first_total_ms << ',' << ef_analyze_ms << ',' << ef_op_ms << ','
            << ef_value_change_ms << ',' << ef_cancel_ms << ','
            << ef_first.mesh.indices.size() << ','
            << ef_mem.working_set_mb << ',' << ef_mem.peak_working_set_mb << '\n';

        // --------------------------------------------------------------------
        // B. Face Edit batch hole resize workflow: all K holes (+0.15 -> +0.20)
        // --------------------------------------------------------------------
        std::shared_ptr<FE::Analysis> fe_a;
        std::vector<std::shared_ptr<const FE::Hole>> fe_targets;
        FE::Result fe_first;
        double fe_analyze_ms = 0.;
        double fe_op_ms      = 0.;

        const double fe_first_total_ms = measure_ms([&]() {
            fe_analyze_ms = measure_ms([&]() {
                fe_a = FE::analyze(plate_its, pose.linear(), never_cancel);
                require(fe_a != nullptr, "benchmark FE::analyze failed");
                const auto all_holes = FE::find_all_holes(*fe_a, never_cancel);
                require(int(all_holes.size()) == ps.holes,
                    "benchmark FE::find_all_holes count mismatch for holes=" + std::to_string(ps.holes));
                const auto matched = FE::match_same_spec_holes(*fe_a, all_holes, *all_holes.front(), FE::HoleMatchScope::AllSameSpec);
                require(int(matched.size()) == ps.holes,
                    "benchmark FE::match_same_spec_holes count mismatch");
                fe_targets.assign(matched.begin(), matched.end());
            });
            fe_op_ms = measure_ms([&]() {
                FE::Request req;
                req.operation         = FE::Operation::Diameter;
                req.use_batch_targets = true;
                req.target_holes      = fe_targets;
                req.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
                req.value             = 0.15;
                fe_first = FE::edit(*fe_a, req, never_cancel);
            });
        });
        require(fe_first.error == FE::Error::None,
            "benchmark FE first preview failed for holes=" + std::to_string(ps.holes));
        require(Slic3r::TriangleMesh(fe_first.mesh).stats().open_edges == 0,
            "benchmark FE first preview open edges");

        FE::Result fe_repreview;
        const double fe_value_change_ms = measure_ms([&]() {
            FE::Request req;
            req.operation         = FE::Operation::Diameter;
            req.use_batch_targets = true;
            req.target_holes      = fe_targets;
            req.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
            req.value             = 0.20;
            fe_repreview = FE::edit(*fe_a, req, never_cancel);
        });
        require(fe_repreview.error == FE::Error::None,
            "benchmark FE value-change preview failed for holes=" + std::to_string(ps.holes));

        FE::Result fe_cancelled;
        std::atomic<int> fe_polls{0};
        const double fe_cancel_ms = measure_ms([&]() {
            FE::Request req;
            req.operation         = FE::Operation::Diameter;
            req.use_batch_targets = true;
            req.target_holes      = fe_targets;
            req.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
            req.value             = 0.25;
            fe_cancelled = FE::edit(*fe_a, req, [&]() {
                return (++fe_polls >= 1);
            });
        });
        require(fe_cancelled.error == FE::Error::Cancelled,
            "benchmark FE cancel did not return Error::Cancelled");

        const MemorySnapshotMB fe_mem = sample_process_memory_mb();
        csv << ps.holes << ",face_edit_batch_all_holes,"
            << plate_its.indices.size() << ',' << fe_targets.size() << ','
            << fe_first_total_ms << ',' << fe_analyze_ms << ',' << fe_op_ms << ','
            << fe_value_change_ms << ',' << fe_cancel_ms << ','
            << fe_first.mesh.indices.size() << ','
            << fe_mem.working_set_mb << ',' << fe_mem.peak_working_set_mb << '\n';
    }
}

// ============================================================================
// 3. StepTopology End-to-End Tests (OCCTWrapper + STEP.cpp + StepTopology)
// ============================================================================
void write_multi_feature_cad_step(const fs::path &step_path)
{
    // Base plate: [-20, 20] x [-15, 15] x [0, 6] (40 x 30 x 6 mm)
    TopoDS_Shape shape = BRepPrimAPI_MakeBox(gp_Pnt(-20., -15., 0.), 40., 30., 6.).Shape();

    // External cylindrical boss at (+12, -7), z = 5..10, R = 3.0 (Ø6.00 mm, is_internal == false)
    {
        TopoDS_Shape boss_cyl = BRepPrimAPI_MakeCylinder(
            gp_Ax2(gp_Pnt(12., -7., 5.), gp_Dir(0., 0., 1.)), 3.0, 5.0).Shape();
        BRepAlgoAPI_Fuse fuse(shape, boss_cyl);
        require(fuse.IsDone(), "OCCT fuse external cylindrical boss");
        shape = fuse.Shape();
    }

    // External conical frustum boss at (+12, +7), z = 5..9, R1 = 3.5 -> R2 = 1.5 (h = 4.0, tan(semi) = 0.5, is_internal == false)
    {
        TopoDS_Shape boss_cone = BRepPrimAPI_MakeCone(
            gp_Ax2(gp_Pnt(12., 7., 5.), gp_Dir(0., 0., 1.)), 3.5, 1.5, 4.0).Shape();
        BRepAlgoAPI_Fuse fuse(shape, boss_cone);
        require(fuse.IsDone(), "OCCT fuse external conical boss");
        shape = fuse.Shape();
    }

    // Internal Hole 1: plain Ø3.00 mm (R = 1.50) through-hole at (-10, -7) (is_internal == true)
    {
        TopoDS_Shape hole1 = BRepPrimAPI_MakeCylinder(
            gp_Ax2(gp_Pnt(-10., -7., -1.), gp_Dir(0., 0., 1.)), 1.5, 8.0).Shape();
        BRepAlgoAPI_Cut cut(shape, hole1);
        require(cut.IsDone(), "OCCT cut internal hole 1");
        shape = cut.Shape();
    }

    // Internal Hole 2: Ø3.00 mm (R = 1.50) bore + top 90-deg (semi_angle = pi/4) countersink at (-10, +7) (is_internal == true)
    {
        TopoDS_Shape hole2_cyl = BRepPrimAPI_MakeCylinder(
            gp_Ax2(gp_Pnt(-10., 7., -1.), gp_Dir(0., 0., 1.)), 1.5, 8.0).Shape();
        BRepAlgoAPI_Cut cut_cyl(shape, hole2_cyl);
        require(cut_cyl.IsDone(), "OCCT cut internal hole 2 bore");
        shape = cut_cyl.Shape();

        // Cone from z = 4.8 (r = 1.0) to z = 6.8 (r = 3.0), height = 2.0 -> semi_angle = pi/4 (45 deg)
        TopoDS_Shape hole2_csk = BRepPrimAPI_MakeCone(
            gp_Ax2(gp_Pnt(-10., 7., 4.8), gp_Dir(0., 0., 1.)), 1.0, 3.0, 2.0).Shape();
        BRepAlgoAPI_Cut cut_csk(shape, hole2_csk);
        require(cut_csk.IsDone(), "OCCT cut internal hole 2 countersink");
        shape = cut_csk.Shape();
    }

    STEPControl_Writer writer;
    require(writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone, "STEPControl_Writer::Transfer");
    fs::path native_path = step_path;
    native_path.make_preferred();
    require(writer.Write(native_path.string().c_str()) == IFSelect_RetDone, "STEPControl_Writer::Write");
}

int run_legacy_occt_child_probe(const std::string &step_file)
{
    Slic3r::Model model;
    std::vector<std::shared_ptr<Slic3r::StepTopology>> topos;
    require(Slic3r::load_step_with_topologies(step_file.c_str(), &model, &topos, std::make_pair(0.12, 0.5)),
        "legacy OCCTWrapper.dll load_step_with_topologies failed");
    require(!model.objects.empty() && model.objects.front()->volumes.size() == 1,
        "legacy OCCTWrapper.dll did not produce 1 volume");
    require(topos.size() == 1 && topos[0] == nullptr,
        "legacy OCCTWrapper.dll fallback should yield nullptr StepTopology entry");
    require(model.objects.front()->volumes.front()->mesh().stats().open_edges == 0,
        "legacy OCCTWrapper.dll mesh has open edges");
    return 0;
}

void run_step_topology_end_to_end_tests(const fs::path &val_root, const fs::path &gate_dir, const char *argv0)
{
    fs::path step_path = gate_dir / "cad_multi_feature.step";
    step_path.make_preferred();
    write_multi_feature_cad_step(step_path);

    // 3.1 Coarse STEP import with full analytical topology extraction
    Slic3r::Model step_model;
    std::vector<std::shared_ptr<Slic3r::StepTopology>> topos;
    require(Slic3r::load_step_with_topologies(
                step_path.string().c_str(), &step_model, &topos, std::make_pair(0.12, 0.45)),
        "load_step_with_topologies failed on cad_multi_feature.step");
    require(step_model.objects.size() == 1 && step_model.objects.front()->volumes.size() == 1,
        "expected 1 STEP volume");
    require(topos.size() == 1 && topos[0] != nullptr, "expected non-null StepTopology");

    const indexed_triangle_set &step_its = step_model.objects.front()->volumes.front()->mesh().its;
    const auto step_pose = step_model.objects.front()->volumes.front()->get_matrix();
    const Slic3r::StepTopology &topo = *topos[0];
    require(topo.matches_mesh(step_its), "loaded StepTopology must match loaded STEP mesh");
    require(topo.triangle_face_ids.size() == step_its.indices.size(), "1:1 triangle_face_ids length");

    // Verify Plane outward normals, internal vs external Cylinders, and internal vs external Cones
    bool saw_top_plane = false, saw_bottom_plane = false;
    bool saw_internal_hole1 = false, saw_internal_hole2 = false, saw_external_boss_cyl = false;
    bool saw_internal_csk_cone = false, saw_external_boss_cone = false;
    int32_t hole1_face_id = -1;

    for (size_t tri_idx = 0; tri_idx < step_its.indices.size(); ++tri_idx) {
        const Slic3r::OCCTFaceTopology *ft = topo.face_for_triangle(tri_idx);
        require(ft != nullptr, "every freshly imported STEP triangle must have a valid face_id");

        const auto &tri = step_its.indices[tri_idx];
        const Eigen::Vector3d v0 = step_its.vertices[tri[0]].cast<double>();
        const Eigen::Vector3d v1 = step_its.vertices[tri[1]].cast<double>();
        const Eigen::Vector3d v2 = step_its.vertices[tri[2]].cast<double>();
        const Eigen::Vector3d n_tri = (v1 - v0).cross(v2 - v0).normalized();
        const Eigen::Vector3d f_orig(ft->origin[0], ft->origin[1], ft->origin[2]);
        const Eigen::Vector3d f_axis(ft->axis[0], ft->axis[1], ft->axis[2]);

        if (ft->kind == Slic3r::OCCTSurfaceKind::Plane) {
            require(!ft->is_internal, "Plane must have is_internal == false");
            require(n_tri.dot(f_axis) > 0.999, "Plane analytical outward normal must match mesh outward triangle normal");
            const double world_z = (step_pose * v0).z();
            if (f_axis.z() > 0.999 && std::abs(world_z - 6.0) < 1e-3) saw_top_plane = true;
            if (f_axis.z() < -0.999 && std::abs(world_z) < 1e-3) saw_bottom_plane = true;
        } else if (ft->kind == Slic3r::OCCTSurfaceKind::Cylinder) {
            require(std::abs(std::abs(f_axis.z()) - 1.0) < 1e-6, "Cylinder axis along Z");
            // Verify every vertex of this triangle lies at exact analytical radius from cylinder axis!
            for (const Eigen::Vector3d &pt : {v0, v1, v2}) {
                const Eigen::Vector3d d = pt - f_orig;
                const double r_pt = (d - d.dot(f_axis) * f_axis).norm();
                require(std::abs(r_pt - ft->radius) < 5e-4,
                    "STEP vertex does not lie on analytical cylinder radius");
            }
            if (ft->is_internal) {
                require(std::abs(ft->radius - 1.5) < 1e-6, "Internal hole radius must be exact 1.50 mm despite coarse chords");
                if (std::hypot(f_orig.x() - (-10.0), f_orig.y() - (-7.0)) < 1e-3) {
                    saw_internal_hole1 = true;
                    hole1_face_id = static_cast<int32_t>(topo.face_id_for_triangle(tri_idx));
                }
                if (std::hypot(f_orig.x() - (-10.0), f_orig.y() - 7.0) < 1e-3)
                    saw_internal_hole2 = true;
            } else {
                require(std::abs(ft->radius - 3.0) < 1e-6, "External boss cylinder radius must be exact 3.00 mm");
                saw_external_boss_cyl = true;
            }
        } else if (ft->kind == Slic3r::OCCTSurfaceKind::Cone) {
            require(ft->semi_angle > 0.0, "Cone semi_angle must be canonicalized > 0");
            if (ft->is_internal) {
                require(std::abs(ft->semi_angle - 0.25 * kPi) < 1e-6,
                    "Internal countersink semi_angle must be exact pi/4");
                saw_internal_csk_cone = true;
            } else {
                require(std::abs(ft->semi_angle - std::atan(0.5)) < 1e-6,
                    "External boss cone semi_angle must be exact atan(0.5)");
                saw_external_boss_cone = true;
            }
        }
    }
    require(saw_top_plane && saw_bottom_plane && saw_internal_hole1 && saw_internal_hole2 &&
            saw_external_boss_cyl && saw_internal_csk_cone && saw_external_boss_cone && hole1_face_id >= 0,
        "missing expected analytical Plane/Cylinder/Cone features in extracted StepTopology");

    // 3.2 Legacy DLL fallback check (both force_legacy_loader and genuine 2.9.7.14 OCCTWrapper.dll subprocess!)
    {
        Slic3r::Model legacy_model;
        std::vector<std::shared_ptr<Slic3r::StepTopology>> legacy_topos;
        require(Slic3r::load_step_with_topologies(
                    step_path.string().c_str(), &legacy_model, &legacy_topos, std::make_pair(0.12, 0.45), true),
            "force_legacy_loader load_step_with_topologies failed");
        require(legacy_topos.size() == 1 && legacy_topos[0] == nullptr,
            "force_legacy_loader must populate nullptr StepTopology");
        require(legacy_model.objects.front()->volumes.front()->mesh().its.indices.size() == step_its.indices.size(),
            "force_legacy_loader triangle count must match");

        fs::path old_dll = val_root / "tools" / "OCCTWrapper.dll";
        if (!fs::exists(old_dll))
            old_dll = val_root / "trial-2.9.7.14" / "PrusaSlicer-2.9.7.14-Portable" / "OCCTWrapper.dll";
        if (fs::exists(old_dll) && argv0 != nullptr) {
            const fs::path self_exe = fs::absolute(fs::path(argv0));
            if (fs::exists(self_exe)) {
                const fs::path probe_dir = gate_dir / "legacy-dll-probe";
                fs::create_directories(probe_dir);
                const fs::path probe_exe = probe_dir / self_exe.filename();
                fs::copy_file(self_exe, probe_exe, fs::copy_options::overwrite_existing);
                fs::copy_file(old_dll, probe_dir / "OCCTWrapper.dll", fs::copy_options::overwrite_existing);
                for (const char *dep_dll : {"libgmp-10.dll", "libmpfr-4.dll"}) {
                    const fs::path dep_src = self_exe.parent_path() / dep_dll;
                    if (fs::exists(dep_src))
                        fs::copy_file(dep_src, probe_dir / dep_dll, fs::copy_options::overwrite_existing);
                }
#ifdef _WIN32
                const std::wstring cmd = L"\"\"" + probe_exe.wstring() + L"\" --legacy-occt-child \"" + step_path.wstring() + L"\"\"";
                const int rc = _wsystem(cmd.c_str());
                require(rc == 0, "real 2.9.7.14 OCCTWrapper.dll child fallback probe failed with rc=" + std::to_string(rc));
#endif
            }
        }
    }

    // 3.3 from_occt_repair_safe with injected micro-degenerate facets, shuffled order, & vertex perturbation
    {
        std::vector<stl_facet> raw_facets;
        Slic3r::OCCTVolumeTopology raw_topo;
        raw_topo.faces = topo.faces;
        raw_facets.reserve(step_its.indices.size() + 4);
        raw_topo.facet_face_ids.reserve(step_its.indices.size() + 4);

        // Insert 2 degenerate zero-area slivers at the front & middle with bogus face_id
        {
            stl_facet deg{};
            deg.vertex[0] = step_its.vertices[0];
            deg.vertex[1] = step_its.vertices[0];
            deg.vertex[2] = step_its.vertices[1];
            raw_facets.push_back(deg);
            raw_topo.facet_face_ids.push_back(0u);
        }
        // Push real facets in reverse order to defeat any trivial 1:1 index correspondence!
        for (size_t idx = step_its.indices.size(); idx-- > 0;) {
            const auto &tri = step_its.indices[idx];
            stl_facet f{};
            f.vertex[0] = step_its.vertices[tri[0]];
            f.vertex[1] = step_its.vertices[tri[1]];
            f.vertex[2] = step_its.vertices[tri[2]];
            f.normal    = (f.vertex[1] - f.vertex[0]).cross(f.vertex[2] - f.vertex[0]).normalized();
            raw_facets.push_back(f);
            raw_topo.facet_face_ids.push_back(topo.triangle_face_ids[idx]);
            if (idx == step_its.indices.size() / 2) {
                stl_facet deg{};
                deg.vertex[0] = f.vertex[0];
                deg.vertex[1] = f.vertex[1];
                deg.vertex[2] = f.vertex[1];
                raw_facets.push_back(deg);
                raw_topo.facet_face_ids.push_back(0u);
            }
        }
        std::vector<stl_facet> facets_copy = raw_facets;
        Slic3r::TriangleMesh repaired_tm;
        repaired_tm.from_facets(std::move(facets_copy));
        require(repaired_tm.its.indices.size() == step_its.indices.size(),
            "admesh from_facets should drop the 2 injected degenerate slivers");

        auto repaired_topo = Slic3r::StepTopology::from_occt_repair_safe(raw_facets, raw_topo, repaired_tm.its);
        require(repaired_topo != nullptr && repaired_topo->matches_mesh(repaired_tm.its),
            "from_occt_repair_safe failed to align shuffled + repaired mesh");
        for (size_t i = 0; i < repaired_tm.its.indices.size(); ++i)
            require(repaired_topo->face_for_triangle(i) != nullptr,
                "from_occt_repair_safe left an unmatched triangle");
    }

    // 3.4 Affine transformed: rotation+translation (+ 3MF float32 roundtrip stability), mirror, uniform & non-uniform scale
    {
        // (a) Body rotation + translation + 3MF round-trip (review.md Section 3.5)
        Slic3r::Transform3d rot_tr = Slic3r::Transform3d::Identity();
        rot_tr.linear() = (Eigen::AngleAxisd(0.37, Eigen::Vector3d::UnitX()) *
                           Eigen::AngleAxisd(-0.29, Eigen::Vector3d::UnitY()) *
                           Eigen::AngleAxisd(0.51, Eigen::Vector3d::UnitZ())).toRotationMatrix();
        rot_tr.translation() = Eigen::Vector3d(42.3, -19.7, 11.2);

        Slic3r::TriangleMesh rot_tm(step_its);
        rot_tm.transform(rot_tr, true);
        auto rot_topo = topo.transformed(rot_tr, true, rot_tm.its);
        require(rot_topo != nullptr && rot_topo->matches_mesh(rot_tm.its),
            "transformed(rot_tr) must match rotated mesh");

        const Eigen::Vector3d expected_hole1_axis = rot_tr.linear() * Eigen::Vector3d::UnitZ();
        const auto &rot_h1 = rot_topo->faces[size_t(hole1_face_id)];
        require(rot_h1.kind == Slic3r::OCCTSurfaceKind::Cylinder && rot_h1.is_internal &&
                std::abs(rot_h1.radius - 1.5) < 1e-6 &&
                std::abs(std::abs(Eigen::Vector3d(rot_h1.axis[0], rot_h1.axis[1], rot_h1.axis[2]).dot(expected_hole1_axis)) - 1.0) < 1e-6,
            "rotated StepTopology cylinder axis/radius mismatch");

        // Save rotated body to 3MF and reload (float bits change, topology & bbox stay intact!)
        Slic3r::Model m_save;
        auto *o_save = m_save.add_object();
        o_save->add_volume(Slic3r::TriangleMesh(step_its))->set_transformation(rot_tr);
        o_save->add_instance();
        const fs::path tmp_3mf = gate_dir / "step_topo_roundtrip.3mf";
        Slic3r::DynamicPrintConfig cfg = Slic3r::DynamicPrintConfig::full_print_config();
        require(Slic3r::store_3mf(tmp_3mf.string().c_str(), &m_save, &cfg, false), "store_3mf failed");
        Slic3r::Model m_load;
        Slic3r::ConfigSubstitutionContext subs(Slic3r::ForwardCompatibilitySubstitutionRule::Disable);
        boost::optional<Slic3r::Semver> ver;
        require(Slic3r::load_3mf(tmp_3mf.string().c_str(), cfg, subs, &m_load, false, ver), "load_3mf failed");
        // The 3MF reader may transfer the volume offset to the sole instance.
        // Compare in the original world frame without relaxing the bbox check.
        const auto *reopened = m_load.objects.front()->volumes.front();
        Slic3r::TriangleMesh reopened_body(reopened->mesh().its);
        reopened_body.transform(m_load.objects.front()->instances.front()->get_matrix() * reopened->get_matrix(), true);
        require(rot_topo->matches_mesh(reopened_body.its),
            "StepTopology::matches_mesh must survive 3MF body-transform float32 round-trip!");

        // (b) Mirror transform with fix_left_handed = true
        Slic3r::Transform3d mir = Slic3r::Transform3d::Identity();
        mir.linear() = Eigen::Vector3d(-1.0, 1.0, 1.0).asDiagonal();
        Slic3r::TriangleMesh mir_tm(step_its);
        mir_tm.transform(mir, true);
        auto mir_topo = topo.transformed(mir, true, mir_tm.its);
        require(mir_topo != nullptr && mir_topo->matches_mesh(mir_tm.its), "mirrored StepTopology matches_mesh");
        for (size_t ti = 0; ti < mir_tm.its.indices.size(); ++ti) {
            const auto *ft = mir_topo->face_for_triangle(ti);
            require(ft != nullptr, "mirrored face_for_triangle");
            if (ft->kind == Slic3r::OCCTSurfaceKind::Plane) {
                const auto &tri = mir_tm.its.indices[ti];
                const Eigen::Vector3d p0 = mir_tm.its.vertices[tri[0]].cast<double>();
                const Eigen::Vector3d p1 = mir_tm.its.vertices[tri[1]].cast<double>();
                const Eigen::Vector3d p2 = mir_tm.its.vertices[tri[2]].cast<double>();
                const Eigen::Vector3d nt = (p1 - p0).cross(p2 - p0).normalized();
                const Eigen::Vector3d na(ft->axis[0], ft->axis[1], ft->axis[2]);
                require(nt.dot(na) > 0.999, "mirrored Plane normal must stay outward after fix_left_handed winding swap");
            }
        }
        require(mir_topo->faces[size_t(hole1_face_id)].is_internal,
            "mirrored internal hole must remain is_internal == true with fix_left_handed");

        // (c) Non-uniform scale perpendicular to Z axis -> elliptical cross-section -> demote Cylinder & Cone to Other!
        Slic3r::Transform3d aniso_xy = Slic3r::Transform3d::Identity();
        aniso_xy.linear() = Eigen::Vector3d(1.25, 0.85, 1.0).asDiagonal();
        Slic3r::TriangleMesh aniso_xy_tm(step_its);
        aniso_xy_tm.transform(aniso_xy, true);
        auto aniso_xy_topo = topo.transformed(aniso_xy, true, aniso_xy_tm.its);
        require(aniso_xy_topo != nullptr, "aniso_xy transformed");
        for (const auto &f : aniso_xy_topo->faces) {
            require(f.kind != Slic3r::OCCTSurfaceKind::Cylinder && f.kind != Slic3r::OCCTSurfaceKind::Cone,
                "non-uniform XY scale must demote Z-axis Cylinders and Cones to OCCTSurfaceKind::Other");
        }

        // (d) Non-uniform scale purely ALONG Z axis -> circular cross-section preserved!
        Slic3r::Transform3d stretch_z = Slic3r::Transform3d::Identity();
        stretch_z.linear() = Eigen::Vector3d(1.0, 1.0, 2.0).asDiagonal();
        Slic3r::TriangleMesh stretch_z_tm(step_its);
        stretch_z_tm.transform(stretch_z, true);
        auto stretch_z_topo = topo.transformed(stretch_z, true, stretch_z_tm.its);
        require(stretch_z_topo != nullptr &&
                stretch_z_topo->faces[size_t(hole1_face_id)].kind == Slic3r::OCCTSurfaceKind::Cylinder &&
                std::abs(stretch_z_topo->faces[size_t(hole1_face_id)].radius - 1.5) < 1e-6,
            "axial Z stretch must preserve Z-cylinder kind and radius");
    }

    // 3.5 remapped_after_edit across BOTH MeshEdgeFinish::finish AND MeshFaceEdit::edit!
    std::shared_ptr<Slic3r::StepTopology> post_chamfer_topo;
    indexed_triangle_set post_chamfer_its;
    {
        auto ef_a = EF::analyze(step_its, Eigen::Matrix3d::Identity(), never_cancel);
        require(ef_a != nullptr, "EF::analyze on coarse STEP mesh failed");
        const EF::BedContactSelection bed = EF::analyze_bed_contact_edges(*ef_a, step_pose);
        require(bed.status == EF::BedContactStatus::Ok && bed.outer_contour_edges.size() == 4,
            "bed contact on STEP mesh failed");

        const EF::Result ef_res = EF::finish(*ef_a, bed.outer_contour_edges, EF::Operation::Chamfer, 0.40, 0.45, never_cancel);
        require(ef_res.error == EF::Error::None, "EF::finish on STEP mesh failed");
        post_chamfer_its  = ef_res.mesh;
        post_chamfer_topo = topo.remapped_after_edit(post_chamfer_its, ef_res.source_facets);
        require(post_chamfer_topo != nullptr && post_chamfer_topo->matches_mesh(post_chamfer_its),
            "remapped_after_edit after MeshEdgeFinish::finish failed");

        size_t cut_invalid_count = 0, surviving_hole1_tris = 0, surviving_csk_tris = 0, surviving_boss_tris = 0;
        for (size_t i = 0; i < post_chamfer_its.indices.size(); ++i) {
            const uint32_t fid = post_chamfer_topo->face_id_for_triangle(i);
            if (ef_res.cut_faces[i]) {
                require(fid == Slic3r::kInvalidStepFaceId, "newly cut chamfer bevel triangle must have kInvalidStepFaceId");
                ++cut_invalid_count;
            } else if (const auto *ft = post_chamfer_topo->face_for_triangle(i)) {
                if (int32_t(fid) == hole1_face_id) ++surviving_hole1_tris;
                if (ft->kind == Slic3r::OCCTSurfaceKind::Cone && ft->is_internal) ++surviving_csk_tris;
                if (ft->kind == Slic3r::OCCTSurfaceKind::Cylinder && !ft->is_internal) ++surviving_boss_tris;
            }
        }
        require(cut_invalid_count > 0 && surviving_hole1_tris > 0 && surviving_csk_tris > 0 && surviving_boss_tris > 0,
            "unedited STEP analytical features did not survive MeshEdgeFinish::finish remapping");

        // Now run MeshFaceEdit::edit to resize Hole 1 (-10, -7) by +0.20 mm (Ø3.00 -> Ø3.20, R=1.60) on post_chamfer_its!
        auto fe_a = FE::analyze(post_chamfer_its, Eigen::Matrix3d::Identity(), never_cancel);
        require(fe_a != nullptr, "FE::analyze on chamfered STEP mesh failed");
        const auto holes = FE::find_all_holes(*fe_a, never_cancel);
        std::shared_ptr<FE::Hole> hole1_ptr;
        for (const auto &h : holes) {
            const EF::Vec3 lc = fe_a->geometry->local_origin + fe_a->geometry->from_work * h->center;
            if (std::hypot(lc.x() - (-10.0), lc.y() - (-7.0)) < 0.05)
                hole1_ptr = h;
        }
        require(hole1_ptr != nullptr, "failed to locate Hole 1 on chamfered STEP mesh");

        FE::Request fe_req;
        fe_req.operation         = FE::Operation::Diameter;
        fe_req.use_batch_targets = true;
        fe_req.target_holes      = {hole1_ptr};
        fe_req.diameter_mode     = FE::DiameterEditMode::DeltaOffset;
        fe_req.value             = 0.20;
        const FE::Result fe_res = FE::edit(*fe_a, fe_req, never_cancel);
        require(fe_res.error == FE::Error::None, "FE::edit on chamfered STEP Hole 1 failed");

        Slic3r::OCCTFaceTopology updated_h1 = post_chamfer_topo->faces[size_t(hole1_face_id)];
        updated_h1.radius = 1.60;
        auto post_fe_topo = post_chamfer_topo->remapped_after_edit(
            fe_res.mesh, fe_res.source_facets, {{uint32_t(hole1_face_id), updated_h1}});
        require(post_fe_topo != nullptr && post_fe_topo->matches_mesh(fe_res.mesh),
            "remapped_after_edit after MeshFaceEdit::edit failed");

        size_t updated_h1_tris = 0, untouched_h2_cyl_tris = 0;
        for (size_t i = 0; i < fe_res.mesh.indices.size(); ++i) {
            const uint32_t fid = post_fe_topo->face_id_for_triangle(i);
            const auto *ft = post_fe_topo->face_for_triangle(i);
            if (!ft) continue;
            if (int32_t(fid) == hole1_face_id) {
                require(std::abs(ft->radius - 1.60) < 1e-9, "updated Hole 1 analytical radius mismatch");
                ++updated_h1_tris;
            } else if (ft->kind == Slic3r::OCCTSurfaceKind::Cylinder && ft->is_internal) {
                require(std::abs(ft->radius - 1.50) < 1e-9, "untouched Hole 2 analytical radius altered!");
                ++untouched_h2_cyl_tris;
            }
        }
        require(updated_h1_tris > 0 && untouched_h2_cyl_tris > 0,
            "expected both updated Hole 1 and untouched Hole 2 analytical tags after FaceEdit");
    }

    // 3.6 encode_3mf / decode_3mf round-trip (including -1 kInvalidStepFaceId runs) + hostile security bounds + cereal
    {
        const std::string encoded = post_chamfer_topo->encode_3mf();
        require(!encoded.empty(), "encode_3mf returned empty string");
        auto decoded = Slic3r::StepTopology::decode_3mf(encoded, post_chamfer_its);
        require(decoded != nullptr && decoded->matches_mesh(post_chamfer_its), "decode_3mf valid round-trip failed");
        require(decoded->triangle_face_ids == post_chamfer_topo->triangle_face_ids &&
                decoded->faces.size() == post_chamfer_topo->faces.size(),
            "decode_3mf triangle_face_ids mismatch");

        // Cereal binary archive round-trip
        {
            std::stringstream ss(std::ios::in | std::ios::out | std::ios::binary);
            {
                cereal::BinaryOutputArchive oar(ss);
                oar(*post_chamfer_topo);
            }
            Slic3r::StepTopology cereal_restored;
            {
                cereal::BinaryInputArchive iar(ss);
                iar(cereal_restored);
            }
            require(cereal_restored.matches_mesh(post_chamfer_its) &&
                    cereal_restored.triangle_face_ids == post_chamfer_topo->triangle_face_ids &&
                    cereal_restored.faces == post_chamfer_topo->faces,
                "StepTopology cereal binary round-trip mismatch");
        }

        // Hostile / corrupt decode_3mf inputs must NEVER throw and must return nullptr!
        require(Slic3r::StepTopology::decode_3mf("", post_chamfer_its) == nullptr, "reject empty");
        {
            std::string bad_ver = encoded;
            bad_ver[1] = '2'; // "v2 ..."
            require(Slic3r::StepTopology::decode_3mf(bad_ver, post_chamfer_its) == nullptr, "reject unknown version v2");
        }
        {
            // Oversized > 16 MiB string
            std::string huge(16u * 1024u * 1024u + 64u, ' ');
            std::memcpy(huge.data(), encoded.data(), std::min(encoded.size(), size_t(64)));
            require(Slic3r::StepTopology::decode_3mf(huge, post_chamfer_its) == nullptr, "reject > 16 MiB payload");
        }
        {
            // RLE run-sum overflow / mismatch (append extra run " 5 0")
            require(Slic3r::StepTopology::decode_3mf(encoded + " 5 0", post_chamfer_its) == nullptr,
                "reject trailing tokens / RLE mismatch");
            // Truncated string
            require(Slic3r::StepTopology::decode_3mf(std::string_view(encoded.data(), encoded.size() / 2), post_chamfer_its) == nullptr,
                "reject truncated RLE");
        }
        {
            // Out-of-bounds face_id in RLE run
            std::ostringstream bad_fid;
            bad_fid.imbue(std::locale::classic());
            bad_fid << "v1 " << post_chamfer_topo->mesh_topology_sig << ' ' << post_chamfer_topo->facet_count;
            for (float b : post_chamfer_topo->local_bbox) bad_fid << ' ' << b;
            bad_fid << " 1 1 0 0 0 0 0 0 1 0 0 1 " << post_chamfer_topo->facet_count << " 99";
            require(Slic3r::StepTopology::decode_3mf(bad_fid.str(), post_chamfer_its) == nullptr,
                "reject face_id >= faces.size()");
        }
        {
            // OOM amplification attack: huge num_faces in tiny payload
            std::ostringstream oom_faces;
            oom_faces << "v1 " << post_chamfer_topo->mesh_topology_sig << ' ' << post_chamfer_topo->facet_count
                      << " 0 0 0 10 10 10 999999999";
            require(Slic3r::StepTopology::decode_3mf(oom_faces.str(), post_chamfer_its) == nullptr,
                "reject inflated num_faces OOM payload");
        }
        {
            // Mesh signature mismatch (wrong mesh)
            indexed_triangle_set tiny_box = make_hole_grid_plate(1, 1, 16);
            require(Slic3r::StepTopology::decode_3mf(encoded, tiny_box) == nullptr,
                "reject mismatched mesh");
        }
    }
}

} // namespace

int main(int argc, char **argv)
{
    try {
        if (argc >= 3 && std::strcmp(argv[1], "--bed-preview") == 0) {
            Slic3r::Model model;
            require(Slic3r::load_stl(argv[2], &model), "load preview STL");
            auto *obj = model.objects.front();
            auto *inst = obj->add_instance();
            if (argc >= 4) {
                const double rx_deg = std::atof(argv[3]);
                inst->set_rotation(Slic3r::Vec3d(rx_deg * M_PI / 180.0, 0.0, 0.0));
            }
            const bool include_rims = argc >= 5 ? (std::atoi(argv[4]) != 0) : true;
            obj->center_around_origin();
            obj->ensure_on_bed();
            auto *vol = obj->volumes.front();
            const Slic3r::Transform3d pose = obj->instances.front()->get_matrix() * vol->get_matrix();
            using Clock = std::chrono::steady_clock;
            auto start = Clock::now();
            auto a = EF::analyze(vol->mesh().its, pose.linear(), never_cancel);
            require(bool(a), "preview analysis");
            const double analyze_s = std::chrono::duration<double>(Clock::now()-start).count();
            start = Clock::now();
            auto bed = EF::analyze_bed_contact_edges(*a, pose);
            const double bed_s = std::chrono::duration<double>(Clock::now()-start).count();
            auto ids = bed.outer_contour_edges;
            std::cout << "status " << int(bed.status) << " outer " << ids.size()
                      << " inner_straight " << bed.inner_cutout_straight_edges.size()
                      << " rims " << bed.inner_hole_rims.size()
                      << " skipped(c=" << bed.skipped.count_coarse_circle
                      << ",nc=" << bed.skipped.count_non_circular
                      << ",z=" << bed.skipped.count_limit_zero << ")"
                      << " analyze_s " << analyze_s << " bed_s " << bed_s << std::endl;
            if (include_rims)
                ids.insert(ids.end(), bed.inner_hole_rims.begin(), bed.inner_hole_rims.end());
            std::cout << "selected " << ids.size() << " total_edges " << a->edges.size() << std::endl;
            for (size_t id : ids) {
                const auto &e = a->edges[id];
                if (e.kind == EF::Kind::Straight) {
                    std::cout << id << " S seg=" << e.segments.size() << " p=" << e.patches[0] << "," << e.patches[1]
                              << " end=" << e.end_patches[0] << "," << e.end_patches[1]
                              << " ang=" << (e.angle * 180.0 / M_PI) << " ret=" << e.retreat;
                    for (int c : e.corners)
                        std::cout << " [" << a->mesh.vertices[c].transpose() << "]";
                    std::cout << std::endl;
                } else {
                    std::cout << id << " R seg=" << e.segments.size() << " p=" << e.patches[0] << "," << e.patches[1]
                              << " outer=" << e.outer_rim << " ret=" << e.retreat << " depth=" << e.depth << std::endl;
                }
            }
            if (!ids.empty()) {
                for (double size : {0.4, 0.3}) {
                    start = Clock::now();
                    auto lim = EF::limits(*a, ids, EF::Operation::Chamfer);
                    const double lim_s = std::chrono::duration<double>(Clock::now()-start).count();
                    start = Clock::now();
                    auto result = EF::finish(*a, ids, EF::Operation::Chamfer, size, 0.45, never_cancel);
                    std::cout << size << " lim=" << lim.maximum << " lim_err=" << int(lim.error) << " lim_s=" << lim_s
                              << " finish_s=" << std::chrono::duration<double>(Clock::now()-start).count()
                              << " error=" << int(result.error) << " err_edge=" << int(result.edge)
                              << " other_edge=" << (result.other_edge ? int(*result.other_edge) : -1)
                              << " triangles=" << result.mesh.indices.size() << std::endl;
                }
            }
            return 0;
        }
        if (argc == 3 && std::strcmp(argv[1], "--legacy-occt-child") == 0)
            return run_legacy_occt_child_probe(argv[2]);

        require(argc == 2, "expected validation root directory");
        const fs::path val_root = fs::absolute(argv[1]);
        const fs::path gate_dir = val_root / "step0-gate";
        fs::create_directories(gate_dir);

        std::cout << "[1/3] Running 10-fixture bidirectional chamfer <-> hole-resize matrix...\n";
        run_10_fixture_bidirectional_matrix(gate_dir);
        std::cout << "      PASSED all 10 review fixtures in both editing orders!\n";

        std::cout << "[2/3] Running 4 / 32 / 128-hole combinatorial benchmarks...\n";
        run_combinatorial_benchmarks(gate_dir);
        std::cout << "      PASSED 4 / 32 / 128-hole benchmarks (recorded to step0-gate/benchmark.csv)!\n";

        std::cout << "[3/3] Running StepTopology + OCCTWrapper end-to-end verification...\n";
        run_step_topology_end_to_end_tests(val_root, gate_dir, (argc > 0) ? argv[0] : nullptr);
        std::cout << "      PASSED StepTopology end-to-end verification!\n";

        std::cout << "Step 0 gate & Phase 1 verification checks passed 100%.\n";
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << ex.what() << '\n';
        return 1;
    }
}
