///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef NOMINMAX
#define NOMINMAX
#endif

#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/Format/STEP.hpp"
#include "libslic3r/Measure.hpp"
#include "libslic3r/MeshEdgeFinish.hpp"
#include "libslic3r/FeatureTreeReplay.hpp"
#include "libslic3r/MeshFaceEdit.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/StepTopology.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/miniz_extension.hpp"

#include <cereal/archives/binary.hpp>
#include <cereal/types/map.hpp>
#include <cereal/types/utility.hpp>

#include <BRepAlgoAPI_Cut.hxx>
#include <BRepPrimAPI_MakeBox.hxx>
#include <BRepPrimAPI_MakeCylinder.hxx>
#include <IFSelect_ReturnStatus.hxx>
#include <STEPControl_Writer.hxx>
#include <gp_Ax2.hxx>
#include <gp_Dir.hxx>
#include <gp_Pnt.hxx>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <iostream>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace fs = std::filesystem;
namespace EF = Slic3r::MeshEdgeFinish;
namespace FE = Slic3r::MeshFaceEdit;
namespace MR = Slic3r::MeshEditRecipe;

namespace {

const auto never_cancel = []() { return false; };

void require(bool ok, const std::string &msg)
{
    if (!ok)
        throw std::runtime_error("RECIPE_TEST_FAIL: " + msg);
}

void write_step_shape(const TopoDS_Shape &shape, const fs::path &path)
{
    STEPControl_Writer writer;
    require(writer.Transfer(shape, STEPControl_AsIs) == IFSelect_RetDone, "STEPControl_Writer::Transfer");
    fs::path native = path;
    native.make_preferred();
    require(writer.Write(native.string().c_str()) == IFSelect_RetDone, "STEPControl_Writer::Write " + path.string());
}

TopoDS_Shape cut_through_hole(TopoDS_Shape shape, double x, double y, double radius, double height = 8.0)
{
    TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(
        gp_Ax2(gp_Pnt(x, y, -1.0), gp_Dir(0., 0., 1.)), radius, height).Shape();
    BRepAlgoAPI_Cut cut(shape, cyl);
    require(cut.IsDone(), "OCCT cut hole");
    return cut.Shape();
}

// Symmetric plate centered on (0,0,3) so volume-local coordinates match across v1 and v2.
TopoDS_Shape make_bracket_v1()
{
    TopoDS_Shape s = BRepPrimAPI_MakeBox(gp_Pnt(-30., -20., 0.), 60., 40., 6.).Shape();
    s = cut_through_hole(s, -18., -10., 1.50); // A: Ø3.00
    s = cut_through_hole(s, -18.,  10., 1.50); // B: Ø3.00
    s = cut_through_hole(s,  18., -10., 1.50); // C: Ø3.00
    s = cut_through_hole(s,  18.,  10., 2.00); // E: Ø4.00
    return s;
}

TopoDS_Shape make_bracket_v2_elongated()
{
    // Elongated symmetrically (76 x 40 x 6): Hole A deleted, B kept Ø3.00, C kept Ø3.00, new D Ø3.00 at (28,0), E kept Ø4.00
    TopoDS_Shape s = BRepPrimAPI_MakeBox(gp_Pnt(-38., -20., 0.), 76., 40., 6.).Shape();
    s = cut_through_hole(s, -18.,  10., 1.50); // B: Ø3.00
    s = cut_through_hole(s,  18., -10., 1.50); // C: Ø3.00
    s = cut_through_hole(s,  28.,   0., 1.50); // D: NEW Ø3.00
    s = cut_through_hole(s,  18.,  10., 2.00); // E: Ø4.00
    return s;
}

TopoDS_Shape make_bracket_v2_precompensated()
{
    TopoDS_Shape s = BRepPrimAPI_MakeBox(gp_Pnt(-30., -20., 0.), 60., 40., 6.).Shape();
    s = cut_through_hole(s, -18., -10., 1.515); // A: Ø3.03 (upstream already did +0.03)
    s = cut_through_hole(s, -18.,  10., 1.515); // B: Ø3.03
    s = cut_through_hole(s,  18., -10., 1.515); // C: Ø3.03
    s = cut_through_hole(s,  18.,  10., 2.00);  // E: Ø4.00
    return s;
}

TopoDS_Shape make_bracket_v2_spec_changed()
{
    TopoDS_Shape s = BRepPrimAPI_MakeBox(gp_Pnt(-30., -20., 0.), 60., 40., 6.).Shape();
    s = cut_through_hole(s, -18., -10., 2.25); // A: Ø4.50 (spec changed!)
    s = cut_through_hole(s, -18.,  10., 1.50); // B: Ø3.00
    s = cut_through_hole(s,  18., -10., 1.50); // C: Ø3.00
    s = cut_through_hole(s,  18.,  10., 2.00); // E: Ø4.00
    return s;
}

TopoDS_Shape make_bracket_v2_dest_hole_collision()
{
    // Original Hole A remains at (-18, -10) while an unrelated Ø3.00 hole occupies move destination (-10, -10),
    // causing MoveHoles to fail with SkippedAmbiguous and block downstream resize at (-10, -10); Hole C at (18, -10) is independent.
    TopoDS_Shape s = BRepPrimAPI_MakeBox(gp_Pnt(-30., -20., 0.), 60., 40., 6.).Shape();
    s = cut_through_hole(s, -18., -10., 1.50); // Original Hole A still present
    s = cut_through_hole(s, -10., -10., 1.50); // Unrelated hole colliding at destination (-10, -10)
    s = cut_through_hole(s,  18., -10., 1.50); // C: independent hole
    return s;
}

struct HoleInfo {
    Eigen::Vector3d center;
    double          diameter;
    std::shared_ptr<FE::Hole> hole;
};

std::vector<HoleInfo> list_holes_local(const FE::Analysis &fe_a)
{
    std::vector<HoleInfo> out;
    const auto &a = *fe_a.geometry;
    for (const auto &h : FE::find_all_holes(fe_a, never_cancel)) {
        const Eigen::Vector3d lc = a.local_origin + a.from_work * h->center;
        const double d = h->diameters.empty() ? 0. : h->diameters.front();
        out.push_back({lc, d, h});
    }
    return out;
}

const HoleInfo *find_hole_near(const std::vector<HoleInfo> &holes, double x, double y, double tol = 0.25)
{
    for (const auto &h : holes)
        if (std::hypot(h.center.x() - x, h.center.y() - y) <= tol)
            return &h;
    return nullptr;
}

std::string read_3mf_model_config(const fs::path &path_3mf)
{
    mz_zip_archive zip{};
    require(mz_zip_reader_init_file(&zip, path_3mf.string().c_str(), 0), "open 3mf zip");
    size_t sz = 0;
    void *buf = mz_zip_reader_extract_file_to_heap(&zip, "Metadata/Slic3r_PE_model.config", &sz, 0);
    mz_zip_reader_end(&zip);
    require(buf != nullptr && sz > 0, "extract Slic3r_PE_model.config");
    std::string out(static_cast<const char*>(buf), sz);
    mz_free(buf);
    return out;
}

void run_all_tests(const fs::path &tmp_dir)
{
    fs::create_directories(tmp_dir);
    const fs::path v1_step       = tmp_dir / "v1.step";
    const fs::path v2_elong_step = tmp_dir / "v2_elong.step";
    const fs::path v2_pre_step   = tmp_dir / "v2_precomp.step";
    const fs::path v2_spec_step  = tmp_dir / "v2_spec.step";
    const fs::path v2_coll_step  = tmp_dir / "v2_coll.step";

    write_step_shape(make_bracket_v1(), v1_step);
    write_step_shape(make_bracket_v2_elongated(), v2_elong_step);
    write_step_shape(make_bracket_v2_precompensated(), v2_pre_step);
    write_step_shape(make_bracket_v2_spec_changed(), v2_spec_step);
    write_step_shape(make_bracket_v2_dest_hole_collision(), v2_coll_step);

    auto load_step_model = [](const fs::path &p, double lin = 0.08, double ang = 0.5) -> Slic3r::Model {
        Slic3r::Model m;
        require(Slic3r::load_step(p.string().c_str(), &m, std::make_pair(lin, ang)), "load_step " + p.string());
        auto *o = m.objects.front();
        o->add_instance();
        o->center_around_origin();
        o->ensure_on_bed();
        return m;
    };

    // ------------------------------------------------------------------------
    // T1: Coarse STEP import -> StepTopology attached + exact CAD recognition
    // ------------------------------------------------------------------------
    {
        Slic3r::Model m = load_step_model(v1_step, 0.15, 0.65);
        auto *vol = m.objects.front()->volumes.front();
        require(vol->has_valid_step_topology(), "T1: ModelVolume must attach valid StepTopology on load_step");
        require(vol->source.has_step_deflections &&
                std::abs(vol->source.step_linear_deflection - 0.15) < 1e-9 &&
                std::abs(vol->source.step_angle_deflection - 0.65) < 1e-9,
                "T1: ModelVolume::source must record STEP deflections");

        const auto topo = vol->valid_step_topology();
        const indexed_triangle_set &its = vol->mesh().its;

        // MeshFaceEdit with exact CAD topology
        auto fe_a = FE::analyze(its, Eigen::Matrix3d::Identity(), never_cancel, topo.get());
        require(fe_a != nullptr, "T1: FE::analyze failed");
        const auto holes = FE::find_all_holes(*fe_a, never_cancel);
        require(holes.size() == 4, "T1: expected 4 holes in coarse STEP bracket, got " + std::to_string(holes.size()));
        bool found_exact_3mm = false;
        for (const auto &h : holes) {
            if (std::abs(h->diameters.front() - 3.0) < 1e-4) {
                require(h->profile.has_exact_cad, "T1: STEP hole must set has_exact_cad == true");
                found_exact_3mm = true;
            }
        }
        require(found_exact_3mm, "T1: expected exact Ø3.00 mm CAD hole");

        // MeshEdgeFinish with exact CAD topology (plus anisotropic scale demotion check)
        const Slic3r::Transform3d pose = m.objects.front()->instances.front()->get_matrix() * vol->get_matrix();
        auto ef_a = EF::analyze(its, pose.linear(), never_cancel, true, topo.get());
        require(ef_a != nullptr, "T1: EF::analyze failed");
        const auto bed = EF::analyze_bed_contact_edges(*ef_a, pose);
        require(bed.status == EF::BedContactStatus::Ok && bed.outer_contour_edges.size() == 4 &&
                bed.inner_hole_rims.size() == 4,
                "T1: expected 4 outer edges + 4 STEP rims (even on coarse STEP), got rims=" +
                std::to_string(bed.inner_hole_rims.size()));

        Slic3r::Transform3d aniso = Slic3r::Transform3d::Identity();
        aniso.linear() = Eigen::Vector3d(1.2, 0.85, 1.0).asDiagonal();
        auto ef_aniso = EF::analyze(its, aniso.linear(), never_cancel, true, topo.get());
        require(ef_aniso != nullptr && ef_aniso->step_topology != nullptr, "T1: aniso analyze");
        for (const auto &f : ef_aniso->step_topology->faces)
            require(f.kind != Slic3r::OCCTSurfaceKind::Cylinder, "T1: anisotropic XY scale must demote STEP Cylinder");

        // Measure::Measuring with exact CAD topology
        Slic3r::Measure::Measuring meas(its, false, topo.get());
        bool saw_exact_cyl_measure = false;
        for (size_t ti = 0; ti < its.indices.size(); ++ti) {
            const auto *ft = topo->face_for_triangle(ti);
            if (!ft || ft->kind != Slic3r::OCCTSurfaceKind::Cylinder || std::abs(ft->radius - 1.5) > 1e-4)
                continue;
            const auto &tri = its.indices[ti];
            const Slic3r::Vec3d p = (its.vertices[tri[0]].cast<double>() +
                                     its.vertices[tri[1]].cast<double>() +
                                     its.vertices[tri[2]].cast<double>()) / 3.0;
            const auto feat = meas.get_feature(ti, p);
            require(feat && feat->get_type() == Slic3r::Measure::SurfaceFeatureType::Circle,
                    "T1: Measure::get_feature must return Circle on STEP cylinder wall");
            const double r = std::get<1>(feat->get_circle());
            require(std::abs(r - 1.5) < 1e-4, "T1: Measure::get_feature radius must be exact 1.50 mm");
            saw_exact_cyl_measure = true;
            break;
        }
        require(saw_exact_cyl_measure, "T1: did not test Measure cylinder wall");
        std::cout << "  T1 PASSED\n";
    }

    // Prepare v1 model & base recipe (Bed outer chamfer 0.4 mm + Resize A & C Ø3.00 -> Ø3.15, B excluded!)
    Slic3r::Model m_v1 = load_step_model(v1_step, 0.05, 0.4);
    auto *vol_v1 = m_v1.objects.front()->volumes.front();
    const Slic3r::Transform3d pose_v1 = m_v1.objects.front()->instances.front()->get_matrix() * vol_v1->get_matrix();
    const indexed_triangle_set raw_v1_its = vol_v1->mesh().its;
    const auto raw_v1_topo = vol_v1->valid_step_topology();

    MR::Step step_bed;
    MR::Step step_resize_ac;
    {
        auto ef_a = EF::analyze(raw_v1_its, pose_v1.linear(), never_cancel, true, raw_v1_topo.get());
        const auto bed = EF::analyze_bed_contact_edges(*ef_a, pose_v1);
        require(bed.status == EF::BedContactStatus::Ok && bed.outer_contour_edges.size() == 4, "setup bed");
        step_bed = MR::make_edge_finish_step(1, *ef_a, bed.outer_contour_edges, EF::Operation::Chamfer, 0.40, 0.45, &bed, false);

        auto fe_a = FE::analyze(raw_v1_its, pose_v1.linear(), never_cancel, raw_v1_topo.get());
        const auto holes = list_holes_local(*fe_a);
        const auto *ha = find_hole_near(holes, -18., -10.);
        const auto *hc = find_hole_near(holes,  18., -10.);
        require(ha && hc, "setup holes A & C");
        FE::Request req;
        req.operation = FE::Operation::Diameter;
        req.use_batch_targets = true;
        req.target_holes = {ha->hole, hc->hole};
        req.diameter_mode = FE::DiameterEditMode::DeltaOffset;
        req.value = 0.15;
        const FE::Result res = FE::edit(*fe_a, req, never_cancel);
        require(res.error == FE::Error::None, "setup resize A & C");
        step_resize_ac = MR::make_face_edit_step(2, *fe_a, req, res);
    }

    // ------------------------------------------------------------------------
    {
        auto bed = step_bed;
        auto resize = step_resize_ac;
        require(!MR::edit_parameter(bed, 0, -1.) && bed.finish_size == .4, "reject invalid chamfer");
        require(MR::edit_parameter(bed, 0, .55) && MR::edit_parameter(resize, 0, .25), "edit finish and batch diameter");
        require(!MR::edit_parameter(resize, 0, -5.) && !MR::edit_parameter(resize, 1, .25), "reject collapsed hole and invalid stage");
        for (const auto &h : resize.hole_targets)
            require(std::abs(h.after_diameters.front() - 3.25) < .001 && h.stage_deltas.front() == .25, "synchronize diameter and delta");
        MR::VolumeRecipe recipe, decoded;
        recipe.steps = {bed, resize};
        require(MR::VolumeRecipe::decode_3mf(recipe.encode_3mf(), decoded), "edited steps round trip");
        const auto result = MR::replay(raw_v1_its, raw_v1_topo.get(), pose_v1, decoded.steps);
        require(!result.has_issues && result.applied_count == 2, "replay edited chain");
        auto after = FE::analyze(result.mesh, pose_v1.linear(), never_cancel, result.step_topology.get());
        require(bool(after), "edited geometry");
        const auto holes = list_holes_local(*after);
        for (double x : {-18., 18.}) {
            const auto *h = find_hole_near(holes, x, -10.);
            require(h && std::abs(h->hole->diameters.front() - 3.25) < .001, "edited hole size");
        }
        require(step_bed.finish_size == .4 && step_resize_ac.value == .15, "original steps untouched");
    }

    // T2a: 3MF round-trip (StepTopology + VolumeRecipe + no bare source_file) + hostile decode
    // ------------------------------------------------------------------------
    {
        vol_v1->edit_recipe.source_input_file      = v1_step.string();
        vol_v1->edit_recipe.source_object_idx      = 0;
        vol_v1->edit_recipe.source_volume_idx      = 0;
        vol_v1->edit_recipe.source_volume_name     = vol_v1->name;
        vol_v1->edit_recipe.source_mesh_offset     = vol_v1->source.mesh_offset;
        vol_v1->edit_recipe.has_step_deflections   = true;
        vol_v1->edit_recipe.step_linear_deflection = 0.05;
        vol_v1->edit_recipe.step_angle_deflection  = 0.4;
        vol_v1->edit_recipe.next_step_id           = 3;
        vol_v1->edit_recipe.steps                  = {step_bed, step_resize_ac};

        const fs::path path_3mf = tmp_dir / "recipe_roundtrip.3mf";
        Slic3r::DynamicPrintConfig cfg = Slic3r::DynamicPrintConfig::full_print_config();
        require(Slic3r::store_3mf(path_3mf.string().c_str(), &m_v1, &cfg, false), "T2a: store_3mf");

        // Verify legacy safety: NO bare key="source_file" in model config when edit_recipe is active!
        const std::string xml = read_3mf_model_config(path_3mf);
        require(xml.find("key=\"source_file\"") == std::string::npos,
                "T2a: bare source_file must NOT be leaked when edit_recipe is active");
        require(xml.find("key=\"slic3rpe:edit_recipe\"") != std::string::npos,
                "T2a: missing slic3rpe:edit_recipe in 3MF");
        require(xml.find("key=\"slic3rpe:step_topology\"") != std::string::npos,
                "T2a: missing slic3rpe:step_topology in 3MF");

        Slic3r::Model reloaded;
        Slic3r::ConfigSubstitutionContext subs(Slic3r::ForwardCompatibilitySubstitutionRule::Disable);
        boost::optional<Slic3r::Semver> ver;
        require(Slic3r::load_3mf(path_3mf.string().c_str(), cfg, subs, &reloaded, false, ver), "T2a: load_3mf");
        auto *rvol = reloaded.objects.front()->volumes.front();
        require(rvol->has_valid_step_topology(), "T2a: reloaded 3MF must restore valid StepTopology");
        require(rvol->edit_recipe.steps.size() == 2, "T2a: reloaded 3MF must restore 2 recipe steps");
        require(rvol->source.has_step_deflections && std::abs(rvol->source.step_linear_deflection - 0.05) < 1e-9,
                "T2a: reloaded 3MF must restore STEP deflections from edit_recipe");
        require(rvol->source.input_file == v1_step.filename().string() || rvol->source.input_file == v1_step.string(),
                "T2a: reloaded 3MF must restore source_input_file");

        // Hostile / malformed recipe decode checks (must return false, never throw)
        MR::VolumeRecipe junk;
        require(!MR::VolumeRecipe::decode_3mf("", junk), "T2a: reject empty");
        require(!MR::VolumeRecipe::decode_3mf("v99 - 0 0 - 0 0 0 0 0 0 0 0 1 0", junk), "T2a: reject bad version");
        require(!MR::VolumeRecipe::decode_3mf("v1 hzz 0 0 - 0 0 0 0 0 0 0 0 1 0", junk), "T2a: reject bad hex");
        std::string huge(MR::kMaxEncodedRecipeBytes + 32u, ' ');
        require(!MR::VolumeRecipe::decode_3mf(huge, junk), "T2a: reject >16 MiB");
        const std::string valid_enc = vol_v1->edit_recipe.encode_3mf();
        require(!MR::VolumeRecipe::decode_3mf(valid_enc + " extra", junk), "T2a: reject trailing tokens");
        require(!MR::VolumeRecipe::decode_3mf(std::string_view(valid_enc.data(), valid_enc.size() / 2), junk), "T2a: reject truncated");
        std::cout << "  T2a PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T2b: Multi-step replay idempotency (reload twice -> identical closed mesh)
    // ------------------------------------------------------------------------
    {
        const MR::ReplayResult r1 = MR::replay(raw_v1_its, raw_v1_topo.get(), pose_v1, {step_bed, step_resize_ac});
        const MR::ReplayResult r2 = MR::replay(raw_v1_its, raw_v1_topo.get(), pose_v1, {step_bed, step_resize_ac});
        require(!r1.has_issues && r1.applied_count == 2 && r1.any_mesh_modified, "T2b: first replay clean");
        require(!r2.has_issues && r2.applied_count == 2, "T2b: second replay clean");
        require(r1.mesh.indices.size() == r2.mesh.indices.size(), "T2b: idempotent triangle count");
        require(Slic3r::TriangleMesh(r1.mesh).stats().open_edges == 0, "T2b: closed manifold");
        auto fe_check = FE::analyze(r1.mesh, pose_v1.linear(), never_cancel);
        const auto hs = list_holes_local(*fe_check);
        const auto *ha = find_hole_near(hs, -18., -10.);
        const auto *hb = find_hole_near(hs, -18.,  10.);
        const auto *hc = find_hole_near(hs,  18., -10.);
        require(ha && hb && hc &&
                std::abs(ha->diameter - 3.15) < 0.01 &&
                std::abs(hc->diameter - 3.15) < 0.01 &&
                std::abs(hb->diameter - 3.00) < 0.01,
                "T2b: A & C resized to 3.15, excluded B stayed 3.00");
        std::cout << "  T2b PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T2c: Upstream v2 elongated plate + deleted A + excluded B untouched + new D NOT included
    // ------------------------------------------------------------------------
    {
        Slic3r::Model m_v2 = load_step_model(v2_elong_step, 0.05, 0.4);
        auto *v2_vol = m_v2.objects.front()->volumes.front();
        const Slic3r::Transform3d pose_v2 = m_v2.objects.front()->instances.front()->get_matrix() * v2_vol->get_matrix();
        const MR::ReplayResult rr = MR::replay(v2_vol->mesh().its, v2_vol->valid_step_topology().get(), pose_v2, {step_resize_ac, step_bed});
        require(rr.has_issues && rr.skipped_count >= 1 && rr.applied_count >= 1, "T2c: expected partial apply + missing A report");
        require(rr.reports.front().overall_status == MR::TargetStatus::Applied &&
                rr.reports.front().targets[0].status == MR::TargetStatus::SkippedMissing &&
                rr.reports.front().targets[1].status == MR::TargetStatus::Applied,
                "T2c: Hole A must be SkippedMissing while Hole C is Applied");
        auto fe_v2 = FE::analyze(rr.mesh, pose_v2.linear(), never_cancel);
        const auto hs = list_holes_local(*fe_v2);
        const auto *hb = find_hole_near(hs, -18.,  10.);
        const auto *hc = find_hole_near(hs,  18., -10.);
        const auto *hd = find_hole_near(hs,  28.,   0.);
        require(hb && hc && hd, "T2c: expected B, C, D");
        require(std::abs(hb->diameter - 3.00) < 0.01, "T2c: excluded B must stay 3.00");
        require(std::abs(hc->diameter - 3.15) < 0.01, "T2c: confirmed C must resize to 3.15");
        require(std::abs(hd->diameter - 3.00) < 0.01, "T2c: new hole D must NOT be silently included");
        std::cout << "  T2c PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T2d: Upstream pre-compensated +0.03 mm -> AlreadySatisfied (NO double compensation!)
    // ------------------------------------------------------------------------
    {
        auto fe_v1 = FE::analyze(raw_v1_its, pose_v1.linear(), never_cancel, raw_v1_topo.get());
        const auto hs1 = list_holes_local(*fe_v1);
        const auto *ha1 = find_hole_near(hs1, -18., -10.);
        require(ha1 != nullptr, "T2d: hole A");
        FE::Request req;
        req.operation = FE::Operation::Diameter;
        req.use_batch_targets = true;
        req.target_holes = {ha1->hole};
        req.diameter_mode = FE::DiameterEditMode::DeltaOffset;
        req.value = 0.03;
        const FE::Result res = FE::edit(*fe_v1, req, never_cancel);
        require(res.error == FE::Error::None, "T2d: v1 +0.03");
        const MR::Step step_003 = MR::make_face_edit_step(1, *fe_v1, req, res);

        Slic3r::Model m_pre = load_step_model(v2_pre_step, 0.05, 0.4);
        auto *vp = m_pre.objects.front()->volumes.front();
        const Slic3r::Transform3d pose_pre = m_pre.objects.front()->instances.front()->get_matrix() * vp->get_matrix();
        const MR::ReplayResult rr = MR::replay(vp->mesh().its, vp->valid_step_topology().get(), pose_pre, {step_003});
        require(!rr.has_issues && !rr.any_mesh_modified && rr.satisfied_count == 1 && rr.applied_count == 0,
                "T2d: pre-compensated +0.03 must return AlreadySatisfied with zero mesh edit");
        auto fe_after = FE::analyze(rr.mesh, pose_pre.linear(), never_cancel, rr.step_topology.get());
        const auto *ha_after = find_hole_near(list_holes_local(*fe_after), -18., -10.);
        require(ha_after && std::abs(ha_after->diameter - 3.03) < 0.005,
                "T2d: diameter must remain 3.03 (no double compensation to 3.06!)");
        std::cout << "  T2d PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T2e: Upstream spec changed (Ø3.00 -> Ø4.50) -> SkippedSpecChanged
    // ------------------------------------------------------------------------
    {
        Slic3r::Model m_spec = load_step_model(v2_spec_step, 0.05, 0.4);
        auto *vs = m_spec.objects.front()->volumes.front();
        const Slic3r::Transform3d pose_s = m_spec.objects.front()->instances.front()->get_matrix() * vs->get_matrix();
        const MR::ReplayResult rr = MR::replay(vs->mesh().its, vs->valid_step_topology().get(), pose_s, {step_resize_ac});
        require(rr.has_issues && rr.reports.front().targets[0].status == MR::TargetStatus::SkippedSpecChanged,
                "T2e: Ø4.50 hole must report SkippedSpecChanged");
        auto fe_after = FE::analyze(rr.mesh, pose_s.linear(), never_cancel, rr.step_topology.get());
        const auto *ha_after = find_hole_near(list_holes_local(*fe_after), -18., -10.);
        require(ha_after && std::abs(ha_after->diameter - 4.50) < 0.01, "T2e: Ø4.50 hole must remain untouched");
        std::cout << "  T2e PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T2f: Failed MoveHoles blocks downstream ResizeHoles at destination (BlockedByDependency)
    // ------------------------------------------------------------------------
    {
        MR::Step move_a;
        move_a.step_id = 1;
        move_a.kind = MR::StepKind::MoveHoles;
        move_a.summary = "Move Hole A +8mm X";
        move_a.local_displacement = Slic3r::Vec3d(8.0, 0.0, 0.0);
        MR::HoleTargetSpec ht_a;
        ht_a.local_center = Slic3r::Vec3d(-18., -10., 0.);
        ht_a.local_axis = Slic3r::Vec3d::UnitZ();
        ht_a.opening_count = 2;
        ht_a.total_depth = 6.0;
        ht_a.before_diameters = {3.0};
        ht_a.after_diameters = {3.0};
        ht_a.expected_after_center = Slic3r::Vec3d(-10., -10., 0.);
        move_a.hole_targets.push_back(ht_a);

        MR::Step resize_at_dest;
        resize_at_dest.step_id = 2;
        resize_at_dest.kind = MR::StepKind::ResizeHoles;
        resize_at_dest.summary = "Resize moved A +0.20";
        resize_at_dest.diameter_mode = FE::DiameterEditMode::DeltaOffset;
        MR::HoleTargetSpec ht_d = ht_a;
        ht_d.local_center = Slic3r::Vec3d(-10., -10., 0.);
        ht_d.expected_after_center = ht_d.local_center;
        ht_d.after_diameters = {3.2};
        ht_d.stage_deltas = {0.2};
        resize_at_dest.hole_targets.push_back(ht_d);

        // Independent step on Hole C (18, -10) should still apply!
        MR::Step resize_c;
        resize_c.step_id = 3;
        resize_c.kind = MR::StepKind::ResizeHoles;
        resize_c.summary = "Resize C +0.15";
        resize_c.diameter_mode = FE::DiameterEditMode::DeltaOffset;
        MR::HoleTargetSpec ht_c;
        ht_c.local_center = Slic3r::Vec3d(18., -10., 0.);
        ht_c.local_axis = Slic3r::Vec3d::UnitZ();
        ht_c.opening_count = 2;
        ht_c.total_depth = 6.0;
        ht_c.before_diameters = {3.0};
        ht_c.after_diameters = {3.15};
        ht_c.stage_deltas = {0.15};
        ht_c.expected_after_center = ht_c.local_center;
        resize_c.hole_targets.push_back(ht_c);

        Slic3r::Model m_coll = load_step_model(v2_coll_step, 0.05, 0.4);
        auto *vc = m_coll.objects.front()->volumes.front();
        const Slic3r::Transform3d pose_c = m_coll.objects.front()->instances.front()->get_matrix() * vc->get_matrix();
        const MR::ReplayResult rr = MR::replay(vc->mesh().its, vc->valid_step_topology().get(), pose_c, {move_a, resize_at_dest, resize_c});
        require(rr.has_issues &&
                rr.reports[0].overall_status == MR::TargetStatus::SkippedAmbiguous &&
                rr.reports[1].overall_status == MR::TargetStatus::BlockedByDependency &&
                rr.reports[2].overall_status == MR::TargetStatus::Applied,
                "T2f: failed MoveHoles must block downstream destination resize while independent Hole C applies");
        auto fe_after = FE::analyze(rr.mesh, pose_c.linear(), never_cancel, rr.step_topology.get());
        const auto hs = list_holes_local(*fe_after);
        const auto *h_dest = find_hole_near(hs, -10., -10.);
        const auto *h_c    = find_hole_near(hs,  18., -10.);
        require(h_dest && std::abs(h_dest->diameter - 3.00) < 0.01, "T2f: unrelated hole at destination must stay 3.00");
        require(h_c && std::abs(h_c->diameter - 3.15) < 0.01, "T2f: independent Hole C must resize to 3.15");
        std::cout << "  T2f PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T2g: Flipped part (180 deg) blocks BedBottomFinish (SkippedAmbiguous)
    // ------------------------------------------------------------------------
    {
        Slic3r::Transform3d flipped = pose_v1;
        flipped.linear() = Eigen::AngleAxisd(3.14159265358979323846, Eigen::Vector3d::UnitX()).toRotationMatrix() * pose_v1.linear();
        const MR::ReplayResult rr = MR::replay(raw_v1_its, raw_v1_topo.get(), flipped, {step_bed});
        require(rr.has_issues && !rr.any_mesh_modified &&
                rr.reports.front().overall_status == MR::TargetStatus::SkippedAmbiguous,
                "T2g: flipped part must refuse automatic bed face switch (SkippedAmbiguous)");
        std::cout << "  T2g PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T2h: Cereal Undo/Redo round-trip + transform_this_mesh + same_reload_source_path
    // ------------------------------------------------------------------------
    {
        // StepTopology + VolumeRecipe cereal round-trip (matches ModelVolume::load/save format)
        {
            std::stringstream ss(std::ios::in | std::ios::out | std::ios::binary);
            {
                cereal::BinaryOutputArchive oar(ss);
                oar(*vol_v1->valid_step_topology());
                oar(vol_v1->edit_recipe);
            }
            Slic3r::StepTopology topo_restored;
            MR::VolumeRecipe recipe_restored;
            {
                cereal::BinaryInputArchive iar(ss);
                iar(topo_restored);
                iar(recipe_restored);
            }
            require(topo_restored.matches_mesh(vol_v1->mesh().its), "T2h: StepTopology cereal round-trip");
            require(recipe_restored.steps.size() == 2 && recipe_restored.source_input_file == vol_v1->edit_recipe.source_input_file,
                    "T2h: VolumeRecipe cereal round-trip");
        }

        // transform_this_mesh preserves valid StepTopology
        Slic3r::Model m_copy = load_step_model(v1_step, 0.08, 0.5);
        auto *tv = m_copy.objects.front()->volumes.front();
        Slic3r::Transform3d rot = Slic3r::Transform3d::Identity();
        rot.linear() = Eigen::AngleAxisd(0.4, Eigen::Vector3d::UnitZ()).toRotationMatrix();
        tv->set_offset(Slic3r::Vec3d::Zero());
        Slic3r::ModelObject *obj = m_copy.objects.front();
        obj->instances.front()->set_rotation(Slic3r::Vec3d(0., 0., 0.4));
        obj->bake_xy_rotation_into_meshes(0);
        require(tv->has_valid_step_topology(), "T2h: bake_xy_rotation_into_meshes must preserve valid StepTopology");

        // Reload path matcher must NEVER confuse same filename in different folders
        require(!MR::same_reload_source_path("C:\\dirA\\plate.stl", "C:\\dirB\\plate.stl"),
                "T2h: dirA/plate.stl must NOT match dirB/plate.stl");
        require(MR::same_reload_source_path("C:\\dirA\\sub\\..\\plate.stl", "C:/dirA/plate.stl"),
                "T2h: normalized equivalent paths must match");
        std::cout << "  T2h PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T3a: Lazy rim extraction (find_rims=false -> EF::with_rims) matches eager find_rims=true
    // ------------------------------------------------------------------------
    {
        auto lazy_a = EF::analyze(raw_v1_its, pose_v1.linear(), never_cancel, true, raw_v1_topo.get(), false);
        require(lazy_a && !lazy_a->rims_extracted, "T3a: find_rims=false must leave rims_extracted=false");
        size_t lazy_rims = 0;
        for (const auto &e : lazy_a->edges)
            if (e.kind == EF::Kind::Rim)
                ++lazy_rims;
        require(lazy_rims == 0, "T3a: find_rims=false must skip circular rim extraction");

        auto upgraded = EF::with_rims(*lazy_a, never_cancel);
        auto eager_a  = EF::analyze(raw_v1_its, pose_v1.linear(), never_cancel, true, raw_v1_topo.get(), true);
        require(upgraded && upgraded->rims_extracted && eager_a && eager_a->rims_extracted, "T3a: with_rims upgrade");
        size_t up_rims = 0, up_str = 0, eg_rims = 0, eg_str = 0;
        for (const auto &e : upgraded->edges) (e.kind == EF::Kind::Rim ? up_rims : up_str)++;
        for (const auto &e : eager_a->edges)  (e.kind == EF::Kind::Rim ? eg_rims : eg_str)++;
        require(up_rims == eg_rims && up_str == eg_str && up_rims >= 8,
                "T3a: with_rims must produce identical rim & straight edge counts as eager analyze");
        const auto bed = EF::analyze_bed_contact_edges(*upgraded, pose_v1);
        require(bed.inner_hole_rims.size() == 4, "T3a: lazy bed rims");
        auto fillet = MR::make_edge_finish_step(1, *upgraded, bed.inner_hole_rims, EF::Operation::Fillet, .2, .45);
        require(MR::edit_parameter(fillet, 0, .3), "T3a: edit batch fillet radius");
        const auto replayed = MR::replay(raw_v1_its, raw_v1_topo.get(), pose_v1, {fillet});
        require(!replayed.has_issues && replayed.applied_count == 1, "T3a: replay edited four-hole fillet");
        std::cout << "  T3a PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T3b: Base mesh + StepTopology 3MF snapshot persistence & V1 vs V2 source fingerprint
    // ------------------------------------------------------------------------
    {
        Slic3r::Model m_v2 = load_step_model(v2_elong_step, 0.05, 0.4);
        const std::string fp_v1 = MR::compute_mesh_fingerprint(raw_v1_its);
        const std::string fp_v2 = MR::compute_mesh_fingerprint(m_v2.objects.front()->volumes.front()->mesh().its);
        require(fp_v1.size() == 6 && fp_v2.size() == 6 && fp_v1 != fp_v2,
                "T3b: distinct V1 and V2 meshes must yield distinct 6-char hex fingerprints");
        require(fp_v1 == MR::compute_mesh_fingerprint(raw_v1_its),
                "T3b: fingerprint must be deterministic");

        vol_v1->edit_recipe.base_mesh          = std::make_shared<const indexed_triangle_set>(raw_v1_its);
        vol_v1->edit_recipe.base_step_topology = raw_v1_topo;
        vol_v1->edit_recipe.source_fingerprint = fp_v1;
        vol_v1->edit_recipe.source_format      = "STEP";
        vol_v1->edit_recipe.source_mtime_sec   = 1766750000;
        vol_v1->edit_recipe.steps.front().suppressed = true;
        vol_v1->edit_recipe.steps.front().last_status = MR::TargetStatus::Suppressed;

        const fs::path base_3mf = tmp_dir / "step3_base_snapshot.3mf";
        Slic3r::DynamicPrintConfig cfg = Slic3r::DynamicPrintConfig::full_print_config();
        require(Slic3r::store_3mf(base_3mf.string().c_str(), &m_v1, &cfg, false),
                "T3b: store 3MF with base mesh snapshot");

        Slic3r::Model loaded;
        Slic3r::ConfigSubstitutionContext subst(Slic3r::ForwardCompatibilitySubstitutionRule::Disable);
        boost::optional<Slic3r::Semver> ver;
        require(Slic3r::load_3mf(base_3mf.string().c_str(), cfg, subst, &loaded, false, ver),
                "T3b: load 3MF with base mesh snapshot");
        const auto *lv = loaded.objects.front()->volumes.front();
        require(lv->edit_recipe.has_base_snapshot(), "T3b: base_mesh must survive 3MF round-trip");
        require(lv->edit_recipe.base_mesh->vertices.size() == raw_v1_its.vertices.size() &&
                lv->edit_recipe.base_mesh->indices.size() == raw_v1_its.indices.size(),
                "T3b: restored base_mesh must match original v1 mesh");
        require(lv->edit_recipe.base_step_topology && lv->edit_recipe.base_step_topology->matches_mesh(*lv->edit_recipe.base_mesh),
                "T3b: restored base_step_topology must survive 3MF round-trip");
        require(lv->edit_recipe.source_fingerprint == fp_v1 && lv->edit_recipe.source_mtime_sec == 1766750000 &&
                lv->edit_recipe.source_format == "STEP",
                "T3b: source identity metadata must survive 3MF round-trip");
        require(lv->edit_recipe.steps.front().suppressed &&
                lv->edit_recipe.steps.front().last_status == MR::TargetStatus::Suppressed,
                "T3b: suppressed step state must survive 3MF round-trip");

        // Restore vol_v1 step 0 unsuppressed for sanity.
        vol_v1->edit_recipe.steps.front().suppressed = false;
        vol_v1->edit_recipe.steps.front().last_status = MR::TargetStatus::Applied;
        std::cout << "  T3b PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T3c: SW-style Suppress / Unsuppress + downstream BlockedByDependency + recovery & Bed re-apply
    // ------------------------------------------------------------------------
    {
        MR::Step move_a;
        move_a.step_id = 1;
        move_a.kind = MR::StepKind::MoveHoles;
        move_a.summary = "Move Hole A +6mm X";
        move_a.local_displacement = Slic3r::Vec3d(6.0, 0.0, 0.0);
        MR::HoleTargetSpec ht_a;
        ht_a.local_center = Slic3r::Vec3d(-18., -10., 0.);
        ht_a.local_axis = Slic3r::Vec3d::UnitZ();
        ht_a.opening_count = 2;
        ht_a.total_depth = 6.0;
        ht_a.before_diameters = {3.0};
        ht_a.after_diameters = {3.0};
        ht_a.expected_after_center = Slic3r::Vec3d(-12., -10., 0.);
        move_a.hole_targets.push_back(ht_a);

        MR::Step resize_moved_a;
        resize_moved_a.step_id = 2;
        resize_moved_a.kind = MR::StepKind::ResizeHoles;
        resize_moved_a.summary = "Resize moved A +0.20";
        resize_moved_a.diameter_mode = FE::DiameterEditMode::DeltaOffset;
        MR::HoleTargetSpec ht_dest = ht_a;
        ht_dest.local_center = Slic3r::Vec3d(-12., -10., 0.);
        ht_dest.expected_after_center = ht_dest.local_center;
        ht_dest.after_diameters = {3.2};
        ht_dest.stage_deltas = {0.2};
        resize_moved_a.hole_targets.push_back(ht_dest);

        MR::Step resize_c;
        resize_c.step_id = 3;
        resize_c.kind = MR::StepKind::ResizeHoles;
        resize_c.summary = "Resize C +0.15";
        resize_c.diameter_mode = FE::DiameterEditMode::DeltaOffset;
        MR::HoleTargetSpec ht_c;
        ht_c.local_center = Slic3r::Vec3d(18., -10., 0.);
        ht_c.local_axis = Slic3r::Vec3d::UnitZ();
        ht_c.opening_count = 2;
        ht_c.total_depth = 6.0;
        ht_c.before_diameters = {3.0};
        ht_c.after_diameters = {3.15};
        ht_c.stage_deltas = {0.15};
        ht_c.expected_after_center = ht_c.local_center;
        resize_c.hole_targets.push_back(ht_c);

        // Suppress Step 1 -> Step 2 blocked, Step 3 still applies!
        move_a.suppressed = true;
        const MR::ReplayResult rr_sup = MR::replay(raw_v1_its, raw_v1_topo.get(), pose_v1, {move_a, resize_moved_a, resize_c});
        require(rr_sup.reports[0].overall_status == MR::TargetStatus::Suppressed &&
                rr_sup.reports[1].overall_status == MR::TargetStatus::BlockedByDependency &&
                rr_sup.reports[2].overall_status == MR::TargetStatus::Applied,
                "T3c: suppressing MoveHoles must block dependent ResizeHoles while independent Hole C applies");

        // Unsuppress Step 1 -> all 3 steps recover and apply cleanly!
        move_a.suppressed = false;
        const MR::ReplayResult rr_unsup = MR::replay(raw_v1_its, raw_v1_topo.get(), pose_v1, {move_a, resize_moved_a, resize_c});
        require(!rr_unsup.has_issues &&
                rr_unsup.reports[0].overall_status == MR::TargetStatus::Applied &&
                rr_unsup.reports[1].overall_status == MR::TargetStatus::Applied &&
                rr_unsup.reports[2].overall_status == MR::TargetStatus::Applied,
                "T3c: unsuppressing MoveHoles must automatically recover downstream ResizeHoles");

        // Re-apply bed finish to current flipped bed face (updating local_bed_normal recovers SkippedAmbiguous).
        Slic3r::Transform3d flipped = pose_v1;
        flipped.linear() = Eigen::AngleAxisd(3.14159265358979323846, Eigen::Vector3d::UnitX()).toRotationMatrix() * pose_v1.linear();
        MR::Step rebed = step_bed;
        rebed.local_bed_normal = (flipped.linear().transpose() * (-Slic3r::Vec3d::UnitZ())).normalized();
        const MR::ReplayResult rr_rebed = MR::replay(raw_v1_its, raw_v1_topo.get(), flipped, {rebed});
        require(!rr_rebed.has_issues && rr_rebed.reports.front().overall_status == MR::TargetStatus::Applied,
                "T3c: updating local_bed_normal to current bed face must recover BedBottomFinish");
        std::cout << "  T3c PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T3d: STL 90-degree rotation (162x7x105 -> 162x105x7) + asymmetric shift alignment
    // ------------------------------------------------------------------------
    {
        // Build asymmetric 162x7x105 perforated plate (upright, matching real vertical-vs-flat STL replacement)
        TopoDS_Shape upright = BRepPrimAPI_MakeBox(gp_Pnt(-81., -3.5, -52.5), 162., 7., 105.).Shape();
        // Cut asymmetric holes along Y (7 mm thickness) so all 4 90-deg rotations are uniquely distinguishable.
        auto cut_y = [](TopoDS_Shape s, double x, double z, double r) {
            TopoDS_Shape cyl = BRepPrimAPI_MakeCylinder(
                gp_Ax2(gp_Pnt(x, -5.0, z), gp_Dir(0., 1., 0.)), r, 10.0).Shape();
            BRepAlgoAPI_Cut cut(s, cyl);
            require(cut.IsDone(), "T3d cut_y");
            return cut.Shape();
        };
        upright = cut_y(upright, -50.,  30., 4.0);
        upright = cut_y(upright,  20.,  40., 3.0);
        upright = cut_y(upright,  60., -25., 5.0);
        // Asymmetric corner notch so silhouette is also strongly asymmetric.
        TopoDS_Shape notch = BRepPrimAPI_MakeBox(gp_Pnt(-82., -5., -53.), 30., 10., 25.).Shape();
        BRepAlgoAPI_Cut cut_n(upright, notch);
        require(cut_n.IsDone(), "T3d notch");
        upright = cut_n.Shape();

        const fs::path up_step = tmp_dir / "t3d_upright.step";
        write_step_shape(upright, up_step);
        Slic3r::Model m_up = load_step_model(up_step, 0.1, 0.5);
        const indexed_triangle_set up_its = m_up.objects.front()->volumes.front()->mesh().its;

        // Rotate +90 deg around X -> laid flat 162x105x7!
        const Eigen::Matrix3d rot_x_pos90 = Eigen::AngleAxisd(3.14159265358979323846 * 0.5, Slic3r::Vec3d::UnitX()).toRotationMatrix();
        const indexed_triangle_set flat_its = MR::apply_rigid_alignment(up_its, rot_x_pos90, Slic3r::Vec3d::Zero());

        const MR::AlignmentCandidate align = MR::detect_stl_alignment(up_its, flat_its);
        require(align.needs_alignment && !align.ambiguous && align.confidence > 0.90,
                "T3d: detect_stl_alignment must uniquely recover -90 deg X alignment for 162x7x105 vs 162x105x7");
        const indexed_triangle_set aligned = MR::apply_rigid_alignment(flat_its, align.rotation, align.translation);
        // Verify aligned mesh matches upright bounding box (162x7x105).
        Slic3r::Vec3d amin = Slic3r::Vec3d::Constant(1e9), amax = Slic3r::Vec3d::Constant(-1e9);
        for (const auto &v : aligned.vertices) {
            amin = amin.cwiseMin(v.cast<double>());
            amax = amax.cwiseMax(v.cast<double>());
        }
        const Slic3r::Vec3d asz = amax - amin;
        require(std::abs(asz.x() - 162.) < 0.2 && std::abs(asz.y() - 7.) < 0.2 && std::abs(asz.z() - 105.) < 0.2,
                "T3d: aligned mesh must match 162x7x105 dimensions");

        // Verify already-aligned mesh does NOT trigger spurious alignment prompt.
        const MR::AlignmentCandidate align_id = MR::detect_stl_alignment(up_its, up_its);
        require(!align_id.needs_alignment && align_id.identity_score == 1. && align_id.old_size == align_id.new_size,
                "T3d: identical mesh must retain dimensions and a perfect identity score");
        const auto repeat = MR::detect_stl_alignment(up_its, flat_its);
        require(repeat.rotation == align.rotation && repeat.translation == align.translation &&
                repeat.confidence == align.confidence && repeat.ambiguous == align.ambiguous,
                "T3d: parallel candidate scoring must preserve alignment and ambiguity");

        // Verify asymmetric translation offset detection (shift by +6 mm in X).
        const indexed_triangle_set shifted_its = MR::apply_rigid_alignment(
            up_its, Eigen::Matrix3d::Identity(), Slic3r::Vec3d(6.0, 0.0, 0.0));
        const MR::AlignmentCandidate align_shift = MR::detect_stl_alignment(up_its, shifted_its);
        require(align_shift.needs_alignment && std::abs(align_shift.translation.x() + 6.0) < 0.25,
                "T3d: detect_stl_alignment must recover rigid translation offset");
        std::cout << "  T3d PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T3e: v2 recipe codec round-trip and rejection of legacy/unknown header
    // ------------------------------------------------------------------------
    {
        MR::VolumeRecipe r_v2;
        MR::Step fs_step;
        fs_step.step_id = 1;
        fs_step.kind = MR::StepKind::FaceEdit;
        fs_step.summary = "Offset face 1.000 mm";
        fs_step.face_operation = FE::Operation::Offset;
        fs_step.follow_chamfers = false;
        r_v2.steps.push_back(fs_step);
        const std::string enc = r_v2.encode_3mf();
        require(enc.rfind("v2 ", 0) == 0, "T3e: encode_3mf must emit v2 header");
        MR::VolumeRecipe dec;
        require(MR::VolumeRecipe::decode_3mf(enc, dec) && dec.steps.size() == 1 && !dec.steps.front().follow_chamfers,
                "T3e: v2 decode must preserve follow_chamfers=false");
        MR::VolumeRecipe bad;
        require(!MR::VolumeRecipe::decode_3mf("v1 " + enc.substr(3), bad),
                "T3e: unreleased v1 header must be rejected");
        std::cout << "  T3e PASSED\n";
    }

    // ------------------------------------------------------------------------
    // T3f: FaceEdit::Rotate hinge_edge recording, 3MF codec, and replay
    // ------------------------------------------------------------------------
    {
        indexed_triangle_set box;
        box.vertices = {
            {0.f, 0.f, 0.f}, {20.f, 0.f, 0.f}, {20.f, 20.f, 0.f}, {0.f, 20.f, 0.f},
            {0.f, 0.f, 10.f}, {20.f, 0.f, 10.f}, {20.f, 20.f, 10.f}, {0.f, 20.f, 10.f}
        };
        box.indices = {
            {0, 2, 1}, {0, 3, 2}, // bottom
            {4, 5, 6}, {4, 6, 7}, // top
            {0, 1, 5}, {0, 5, 4}, // front (y=0)
            {1, 2, 6}, {1, 6, 5}, // right (x=20)
            {2, 3, 7}, {2, 7, 6}, // back  (y=20)
            {3, 0, 4}, {3, 4, 7}  // left  (x=0)
        };
        const auto fe_a = FE::analyze(box, Eigen::Matrix3d::Identity(), never_cancel);
        require(fe_a != nullptr, "T3f: analyze box");
        int top_patch = -1;
        for (size_t pi = 0; pi < fe_a->geometry->patch_normals.size(); ++pi)
            if (fe_a->geometry->patch_normals[pi].z() > 0.99)
                top_patch = int(pi);
        require(top_patch >= 0 && !fe_a->patches[size_t(top_patch)].loops.empty(), "T3f: locate top patch");
        const auto &be = fe_a->patches[size_t(top_patch)].loops.front().front();

        FE::Request req;
        req.operation = FE::Operation::Rotate;
        req.patches = {top_patch};
        req.edge = std::array<int, 2>{be.from, be.to};
        req.value = 5.0;
        const FE::Result direct = FE::edit(*fe_a, req, never_cancel);
        require(direct.error == FE::Error::None && !direct.edited_planes.empty(), "T3f: direct Rotate edit");
        const Slic3r::Vec3d expected_n = direct.edited_planes.front().new_normal.normalized();

        MR::VolumeRecipe rec;
        rec.steps.push_back(MR::make_face_edit_step(1, *fe_a, req, direct));
        require(rec.steps.front().hinge_edge.has_value(), "T3f: hinge_edge must be recorded");
        const std::string enc = rec.encode_3mf();
        MR::VolumeRecipe dec;
        require(MR::VolumeRecipe::decode_3mf(enc, dec) && dec.steps.size() == 1 && dec.steps.front().hinge_edge.has_value(),
                "T3f: hinge_edge must round-trip through 3MF codec");

        const MR::ReplayResult rr = MR::replay(box, nullptr, Slic3r::Transform3d::Identity(), dec.steps);
        require(!rr.has_issues && rr.reports.size() == 1 &&
                rr.reports.front().overall_status == MR::TargetStatus::Applied,
                "T3f: Rotate replay must apply cleanly");
        MR::FeatureTreeReplay cache;
        auto base = std::make_shared<const indexed_triangle_set>(box);
        auto chain = dec.steps;
        chain.push_back(chain.front());
        chain.back().step_id = 2;
        chain.back().suppressed = true;
        const auto pose = Slic3r::Transform3d::Identity();
        int work_checks = 0;
        const auto count_work = [&] { ++work_checks; return false; };
        const auto cold = cache.run(base, {}, pose, chain, 1, count_work);
        work_checks = 0;
        const auto warm = cache.run(base, {}, pose, dec.steps, 1, count_work);
        require(work_checks == 0, "deleting the final step must not re-execute the cached prefix");
        auto changed = dec.steps;
        changed.front().value *= -1.;
        const auto different = cache.run(base, {}, pose, changed, 1, count_work);
        require(work_checks > 0 && different.mesh.vertices != warm.mesh.vertices,
                "a changed rotation must invalidate the cached prefix");
        require(cold.reports.size() == 2 && cold.reports.back().overall_status == MR::TargetStatus::Suppressed &&
                warm.mesh.vertices == rr.mesh.vertices && warm.mesh.indices == rr.mesh.indices &&
                warm.reports.size() == 1 && warm.applied_count == 1, "cached prefix after suppression and deletion");
        chain.front().suppressed = true;
        require(cache.run(base, {}, pose, chain, 1, never_cancel).mesh.vertices == box.vertices,
                "suppression invalidates a cached prefix");
        const auto fe_after = FE::analyze(rr.mesh, Eigen::Matrix3d::Identity(), never_cancel);
        require(fe_after != nullptr, "T3f: analyze replayed rotated box");
        bool found_tilted = false;
        for (const auto &pn : fe_after->geometry->patch_normals)
            if (pn.normalized().dot(expected_n) > 0.9999)
                found_tilted = true;
        require(found_tilted, "T3f: replayed rotated face normal must match direct edit (including sign)");

        // Negative case: missing hinge edge on target face must return SkippedMissing
        MR::Step missing_hinge = dec.steps.front();
        missing_hinge.hinge_edge->local_p1.z() += 50.0;
        missing_hinge.hinge_edge->local_p2.z() += 50.0;
        const MR::ReplayResult rr_miss = MR::replay(box, nullptr, Slic3r::Transform3d::Identity(), {missing_hinge});
        require(rr_miss.has_issues && rr_miss.reports.size() == 1 &&
                rr_miss.reports.front().overall_status == MR::TargetStatus::SkippedMissing,
                "T3f: missing hinge edge must report SkippedMissing");
        std::cout << "  T3f PASSED\n";
    }
}

TopoDS_Shape make_20_hole_plate()
{
    TopoDS_Shape s = BRepPrimAPI_MakeBox(gp_Pnt(-50., -40., 0.), 100., 80., 6.).Shape();
    for (int iy = 0; iy < 4; ++iy) {
        const double y = -27.0 + iy * 18.0;
        for (int ix = 0; ix < 5; ++ix) {
            const double x = -36.0 + ix * 18.0;
            s = cut_through_hole(s, x, y, 1.50);
        }
    }
    return s;
}

double run_feature_tree_benchmark(const fs::path &tmp_dir, bool verbose)
{
    fs::create_directories(tmp_dir);
    const fs::path step_path = tmp_dir / "bench_20_holes.step";
    write_step_shape(make_20_hole_plate(), step_path);

    Slic3r::Model m;
    require(Slic3r::load_step(step_path.string().c_str(), &m, std::make_pair(0.08, 0.5)), "T4: load 20-hole STEP");
    auto *obj = m.objects.front();
    obj->add_instance();
    obj->center_around_origin();
    obj->ensure_on_bed();
    auto *vol = obj->volumes.front();
    const Slic3r::Transform3d pose = obj->instances.front()->get_matrix() * vol->get_matrix();
    const auto base_its = std::make_shared<const indexed_triangle_set>(vol->mesh().its);
    const auto base_topo = vol->valid_step_topology();
    require(bool(base_topo), "T4: valid StepTopology");

    auto fe_a = FE::analyze(*base_its, pose.linear(), never_cancel, base_topo.get());
    require(bool(fe_a), "T4: FE::analyze 20-hole plate");
    const auto holes = list_holes_local(*fe_a);
    require(holes.size() == 20, "T4: expected 20 holes, got " + std::to_string(holes.size()));

    auto ef_a = EF::analyze(*base_its, pose.linear(), never_cancel, true, base_topo.get());
    require(bool(ef_a), "T4: EF::analyze 20-hole plate");
    const auto bed = EF::analyze_bed_contact_edges(*ef_a, pose);
    require(bed.status == EF::BedContactStatus::Ok && bed.outer_contour_edges.size() == 4, "T4: outer bed edges");

    // Build 20-step recipe covering ResizeHoles, MoveHoles, FaceEdit, and ExplicitEdges.
    // Put a single-hole ResizeHoles as step 19 (last) so last-step toggle executes only 1 lightweight step,
    // while ExplicitEdges / MoveHoles / FaceEdit sit in upstream positions.
    std::vector<MR::Step> all_steps;
    all_steps.reserve(20);
    for (int i = 0; i < 20; ++i) {
        if (i == 2) {
            MR::Step s = MR::make_edge_finish_step(uint32_t(i + 1), *ef_a, bed.outer_contour_edges,
                EF::Operation::Chamfer, 0.25, 0.45, &bed, false);
            all_steps.push_back(std::move(s));
        } else if (i == 3) {
            FE::Request req;
            req.operation = FE::Operation::Diameter;
            req.use_batch_targets = true;
            req.target_holes = {holes[size_t(i)].hole};
            req.diameter_mode = FE::DiameterEditMode::DeltaOffset;
            req.value = 0.08;
            MR::Step s;
            s.step_id = uint32_t(i + 1);
            s.kind = MR::StepKind::FaceEdit;
            s.face_operation = FE::Operation::Diameter;
            s.diameter_mode = FE::DiameterEditMode::DeltaOffset;
            s.value = 0.08;
            s.summary = "FaceEdit hole 3";
            MR::HoleTargetSpec ht;
            ht.local_center = holes[size_t(i)].center;
            ht.local_axis = Slic3r::Vec3d::UnitZ();
            ht.opening_count = 2;
            ht.total_depth = 6.0;
            ht.before_diameters = {3.0};
            ht.after_diameters = {3.08};
            ht.stage_deltas = {0.08};
            ht.expected_after_center = ht.local_center;
            s.hole_targets.push_back(ht);
            all_steps.push_back(std::move(s));
        } else if (i == 4 || i == 10) {
            MR::Step s;
            s.step_id = uint32_t(i + 1);
            s.kind = MR::StepKind::MoveHoles;
            s.summary = "Move hole " + std::to_string(i);
            s.local_displacement = Slic3r::Vec3d(1.5, 0.0, 0.0);
            MR::HoleTargetSpec ht;
            ht.local_center = holes[size_t(i)].center;
            ht.local_axis = Slic3r::Vec3d::UnitZ();
            ht.opening_count = 2;
            ht.total_depth = 6.0;
            ht.before_diameters = {3.0};
            ht.after_diameters = {3.0};
            ht.expected_after_center = ht.local_center + s.local_displacement;
            s.hole_targets.push_back(ht);
            all_steps.push_back(std::move(s));
        } else {
            MR::Step s;
            s.step_id = uint32_t(i + 1);
            s.kind = MR::StepKind::ResizeHoles;
            s.diameter_mode = FE::DiameterEditMode::DeltaOffset;
            s.value = 0.10;
            s.summary = "Resize hole " + std::to_string(i);
            MR::HoleTargetSpec ht;
            ht.local_center = holes[size_t(i)].center;
            ht.local_axis = Slic3r::Vec3d::UnitZ();
            ht.opening_count = 2;
            ht.total_depth = 6.0;
            ht.before_diameters = {3.0};
            ht.after_diameters = {3.10};
            ht.stage_deltas = {0.10};
            ht.expected_after_center = ht.local_center;
            s.hole_targets.push_back(ht);
            all_steps.push_back(std::move(s));
        }
    }

    auto ms_since = [](const std::chrono::steady_clock::time_point &t0) {
        return std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
    };
    auto percentile_95 = [](std::vector<double> vals) {
        require(!vals.empty(), "T4: empty latency sample");
        std::sort(vals.begin(), vals.end());
        const size_t idx = std::min(vals.size() - 1, size_t(std::ceil(0.95 * double(vals.size()))) - 1);
        return vals[idx];
    };

    double overall_p95_max = 0.0;

    for (size_t n_steps : {size_t(1), size_t(5), size_t(10), size_t(20)}) {
        std::vector<MR::Step> steps(all_steps.begin(), all_steps.begin() + n_steps);
        MR::FeatureTreeReplay cache;

        // 1. Cold full build
        const auto t_cold0 = std::chrono::steady_clock::now();
        const auto cold = cache.run(base_its, base_topo, pose, steps, 0, never_cancel);
        const double cold_ms = ms_since(t_cold0);
        require(!cold.cancelled && cold.reports.size() == n_steps, "T4: cold build failed for N=" + std::to_string(n_steps));

        // 2. Toggle & edit LAST step (N - 1): assert 0 upstream steps executed & collect >= 20 trials
        std::vector<double> cached_latencies_ms;
        cached_latencies_ms.reserve(60);

        for (int trial = 0; trial < 20; ++trial) {
            steps[n_steps - 1].suppressed = (trial % 2 == 0);
            const auto t0 = std::chrono::steady_clock::now();
            const auto res = cache.run(base_its, base_topo, pose, steps, n_steps - 1, never_cancel);
            const double dt = ms_since(t0);
            cached_latencies_ms.push_back(dt);
            require(!res.cancelled && res.reports.size() == n_steps, "T4: last-step toggle report count");
            if (n_steps >= 2) {
                require(cache.last_upstream_steps_executed == 0 && cache.last_cache_hit,
                        "T4: warm last-step toggle must execute 0 upstream steps (N=" + std::to_string(n_steps) + ")");
            }
        }
        // Parameter edit on last step (restore unsuppressed, tweak value)
        steps[n_steps - 1].suppressed = false;
        require(MR::edit_parameter(steps[n_steps - 1], 0, 0.14), "T4: edit last step parameter");
        {
            const auto t0 = std::chrono::steady_clock::now();
            const auto res_edit = cache.run(base_its, base_topo, pose, steps, n_steps - 1, never_cancel);
            const double dt = ms_since(t0);
            cached_latencies_ms.push_back(dt);
            require(!res_edit.cancelled && res_edit.reports.size() == n_steps, "T4: last-step edit");
            if (n_steps >= 2)
                require(cache.last_upstream_steps_executed == 0, "T4: last-step edit executes 0 upstream steps");
        }

        // 3. Cached repeat lookups after toggling first (0) & middle (N/2) steps (20 trials)
        // Warm both states of first & middle step in the 8-entry LRU cache, then measure cached repeat lookup.
        const size_t mid_idx = n_steps / 2;
        if (n_steps >= 2) {
            steps[mid_idx].suppressed = true;
            const auto r_mid = cache.run(base_its, base_topo, pose, steps, mid_idx, never_cancel);
            require(!r_mid.cancelled && r_mid.reports.size() == n_steps, "T4: mid toggle");
            // With upstream step suppressed, toggling last step must STILL execute 0 upstream steps!
            steps[n_steps - 1].suppressed = true;
            const auto r_last_with_sup = cache.run(base_its, base_topo, pose, steps, n_steps - 1, never_cancel);
            require(cache.last_upstream_steps_executed == 0 && cache.last_cache_hit,
                    "T4: warm last-step toggle with upstream suppressed step must execute 0 upstream steps");
            require(r_last_with_sup.reports.size() == n_steps &&
                    r_last_with_sup.reports[mid_idx].overall_status == MR::TargetStatus::Suppressed,
                    "T4: suppressed status preserved in cached prefix");
            steps[n_steps - 1].suppressed = false;
            steps[mid_idx].suppressed = false;
            cache.run(base_its, base_topo, pose, steps, mid_idx, never_cancel);
        }
        // Toggle first step (0) and re-warm
        steps[0].suppressed = true;
        cache.run(base_its, base_topo, pose, steps, 0, never_cancel);
        steps[0].suppressed = false;
        cache.run(base_its, base_topo, pose, steps, 0, never_cancel);

        // 20 cached repeat lookups across cached states
        for (int trial = 0; trial < 20; ++trial) {
            const auto t0 = std::chrono::steady_clock::now();
            const auto r_cached = cache.run(base_its, base_topo, pose, steps, n_steps, never_cancel);
            const double dt = ms_since(t0);
            cached_latencies_ms.push_back(dt);
            require(!r_cached.cancelled && cache.last_cache_hit && cache.last_total_steps_executed == 0,
                    "T4: cached repeat lookup hits full checkpoint with 0 steps executed");
        }

        const double p95_ms = percentile_95(cached_latencies_ms);
        overall_p95_max = std::max(overall_p95_max, p95_ms);
        if (verbose) {
            std::cout << "  T4_BENCH N=" << n_steps
                      << " cold_ms=" << cold_ms
                      << " cached_p95_ms=" << p95_ms
                      << " trials=" << cached_latencies_ms.size() << '\n';
        }
        require(p95_ms <= 100.0,
                "T4: P95 cached/click feedback latency exceeded 100 ms for N=" + std::to_string(n_steps) +
                " (got " + std::to_string(p95_ms) + " ms)");
    }

    // 4. Verify dependency preservation when toggling last step with a suppressed MoveHoles upstream
    {
        std::vector<MR::Step> dep_steps;
        MR::Step mv = all_steps[4];
        mv.step_id = 1;
        mv.suppressed = true;
        MR::Step dep_resize;
        dep_resize.step_id = 2;
        dep_resize.kind = MR::StepKind::ResizeHoles;
        dep_resize.diameter_mode = FE::DiameterEditMode::DeltaOffset;
        dep_resize.value = 0.2;
        dep_resize.summary = "Dependent resize on moved hole";
        MR::HoleTargetSpec ht;
        ht.local_center = mv.hole_targets.front().expected_after_center;
        ht.local_axis = Slic3r::Vec3d::UnitZ();
        ht.opening_count = 2;
        ht.total_depth = 6.0;
        ht.before_diameters = {3.0};
        ht.after_diameters = {3.2};
        ht.stage_deltas = {0.2};
        ht.expected_after_center = ht.local_center;
        dep_resize.hole_targets.push_back(ht);
        MR::Step tail = all_steps[19];
        tail.step_id = 3;
        dep_steps = {mv, dep_resize, tail};

        MR::FeatureTreeReplay dep_cache;
        const auto r_warm = dep_cache.run(base_its, base_topo, pose, dep_steps, 0, never_cancel);
        require(r_warm.reports[0].overall_status == MR::TargetStatus::Suppressed &&
                r_warm.reports[1].overall_status == MR::TargetStatus::BlockedByDependency,
                "T4: warm dependency tree blocks dependent step");
        dep_steps[2].suppressed = true;
        const auto r_inc = dep_cache.run(base_its, base_topo, pose, dep_steps, 2, never_cancel);
        const auto r_ref = MR::replay(*base_its, base_topo.get(), pose, dep_steps);
        require(dep_cache.last_upstream_steps_executed == 0 &&
                r_inc.reports[0].overall_status == r_ref.reports[0].overall_status &&
                r_inc.reports[1].overall_status == r_ref.reports[1].overall_status &&
                r_inc.reports[2].overall_status == r_ref.reports[2].overall_status,
                "T4: incremental replay with suppressed upstream matches full replay bit-for-bit");

        // Regression: calling sync_step_statuses between toggles (with step 0 suppressed -> step 1 BlockedByDependency)
        // must not invalidate the cached prefix when toggling the last step.
        MR::sync_step_statuses(dep_steps, r_inc);
        require(dep_steps[0].last_status == MR::TargetStatus::Suppressed &&
                dep_steps[1].last_status == MR::TargetStatus::BlockedByDependency,
                "T4: sync_step_statuses records Suppressed and BlockedByDependency");
        dep_steps[2].suppressed = false;
        const auto r_after_sync = dep_cache.run(base_its, base_topo, pose, dep_steps, 2, never_cancel);
        require(dep_cache.last_cache_hit && dep_cache.last_upstream_steps_executed == 0 &&
                r_after_sync.reports[0].overall_status == MR::TargetStatus::Suppressed &&
                r_after_sync.reports[1].overall_status == MR::TargetStatus::BlockedByDependency &&
                r_after_sync.reports[2].overall_status == MR::TargetStatus::Applied,
                "T4: toggling last step after sync_step_statuses must hit prefix cache with 0 upstream steps executed");
    }

    // 5. Verify cancelability mid-replay on 20-step chain
    {
        MR::FeatureTreeReplay cancel_cache;
        auto cancel_after_2 = [&]() {
            return cancel_cache.progress.load() >= 2;
        };
        const auto r_can = cancel_cache.run(base_its, base_topo, pose, all_steps, 0, cancel_after_2);
        require(r_can.cancelled && cancel_cache.last_total_steps_executed < 20,
                "T4: mid-replay cancel must abort cleanly with < 20 steps executed");
        if (verbose)
            std::cout << "  T4_CANCEL cancelled=" << r_can.cancelled
                      << " steps_executed=" << cancel_cache.last_total_steps_executed << "/20\n";
    }

    if (verbose)
        std::cout << "FEATURE_TREE_BENCH_PASS=1 P95_MAX_MS=" << overall_p95_max << '\n';
    std::cout << "  T4 PASSED (P95_MAX_MS=" << overall_p95_max << ")\n";
    return overall_p95_max;
}

} // namespace

int main(int argc, char **argv)
{
    try {
        if (argc == 4 && std::strcmp(argv[1], "--check-stl-align") == 0) {
            Slic3r::TriangleMesh m_old, m_new;
            require(m_old.ReadSTLFile(argv[2]), "read old STL");
            require(m_new.ReadSTLFile(argv[3]), "read new STL");
            auto center_its = [](indexed_triangle_set &its) {
                Slic3r::Vec3f mn(1e30f, 1e30f, 1e30f), mx(-1e30f, -1e30f, -1e30f);
                for (const auto &v : its.vertices) { mn = mn.cwiseMin(v); mx = mx.cwiseMax(v); }
                const Slic3r::Vec3f c = 0.5f * (mn + mx);
                for (auto &v : its.vertices) v -= c;
            };
            indexed_triangle_set old_its = m_old.its, new_its = m_new.its;
            center_its(old_its);
            center_its(new_its);
            const MR::AlignmentCandidate a = MR::detect_stl_alignment(old_its, new_its);
            std::cout << "needs_alignment=" << a.needs_alignment
                      << " ambiguous=" << a.ambiguous
                      << " rot=" << a.rotation_label
                      << " t=(" << a.translation.x() << "," << a.translation.y() << "," << a.translation.z() << ")"
                      << " conf=" << a.confidence
                      << " id_score=" << a.identity_score
                      << " old_size=(" << a.old_size.x() << "," << a.old_size.y() << "," << a.old_size.z() << ")"
                      << " new_size=(" << a.new_size.x() << "," << a.new_size.y() << "," << a.new_size.z() << ")\n";
            return 0;
        }
        if (argc == 3 && std::strcmp(argv[1], "--export-step3-samples") == 0) {
            const fs::path out_dir = fs::absolute(argv[2]);
            fs::create_directories(out_dir);
            write_step_shape(make_bracket_v1(), out_dir / "step3-bracket-v1.step");
            write_step_shape(make_bracket_v2_elongated(), out_dir / "step3-bracket-v2.step");
            std::cout << "Exported step3-bracket-v1.step and step3-bracket-v2.step to " << out_dir.string() << '\n';
            return 0;
        }
        if (argc == 2 && std::strcmp(argv[1], "--benchmark") == 0) {
            const fs::path tmp_dir = fs::temp_directory_path() / "prusaslicer_feature_tree_bench";
            if (fs::exists(tmp_dir))
                fs::remove_all(tmp_dir);
            run_feature_tree_benchmark(tmp_dir, true);
            fs::remove_all(tmp_dir);
            return 0;
        }
        const fs::path tmp_dir = fs::temp_directory_path() / "prusaslicer_mesh_edit_recipe_tests";
        if (fs::exists(tmp_dir))
            fs::remove_all(tmp_dir);
        run_all_tests(tmp_dir);
        run_feature_tree_benchmark(tmp_dir / "t4_bench", false);
        fs::remove_all(tmp_dir);
        std::cout << "All mesh_edit_recipe_tests passed!\n";
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << ex.what() << '\n';
        return 1;
    }
}
