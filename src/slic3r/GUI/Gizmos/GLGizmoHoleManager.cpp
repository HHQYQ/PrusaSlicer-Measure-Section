///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "GLGizmoHoleManager.hpp"
#include "GLGizmoFaceEdit.hpp"
#include "GLGizmosManager.hpp"

#include "slic3r/GUI/3DScene.hpp"
#include "slic3r/GUI/Camera.hpp"
#include "slic3r/GUI/GLCanvas3D.hpp"
#include "slic3r/GUI/GUI_App.hpp"
#include "slic3r/GUI/GUI_ObjectManipulation.hpp"
#include "slic3r/GUI/I18N.hpp"
#include "slic3r/GUI/ImGuiWrapper.hpp"
#include "slic3r/GUI/Plater.hpp"

#include "libslic3r/AppConfig.hpp"
#include "libslic3r/GeometryRecognition.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/StepTopology.hpp"
#include "libslic3r/ViewTransparency.hpp"
#include "libslic3r/libslic3r.h"

#include <GL/glew.h>
#include <wx/filedlg.h>
#include <wx/glcanvas.h>
#include <wx/settings.h>

#include <Eigen/Eigenvalues>
#include <boost/nowide/fstream.hpp>

#ifndef IMGUI_DEFINE_MATH_OPERATORS
#define IMGUI_DEFINE_MATH_OPERATORS
#endif
#include <imgui/imgui.h>
#include <imgui/imgui_internal.h>

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <limits>

namespace Slic3r::GUI {

namespace FE = Slic3r::MeshFaceEdit;
namespace ED = Slic3r::EngineeringDatum;
namespace HT = Slic3r::HoleTable;
namespace GR = Slic3r::GeometryRecognition;

namespace {

GR::SharedAnalysisCache<FE::Analysis> &shared_fe_analysis_cache()
{
    static GR::SharedAnalysisCache<FE::Analysis> cache;
    return cache;
}

std::optional<ImVec2> project_world_to_screen(const Vec3d &world_pt, const Matrix4d &pv, const std::array<int, 4> &viewport)
{
    const Eigen::Vector4d clip = pv * Eigen::Vector4d(world_pt.x(), world_pt.y(), world_pt.z(), 1.0);
    if (!clip.allFinite() || clip.w() <= 1e-12)
        return std::nullopt;
    const Vec3d ndc = clip.head<3>() / clip.w();
    if (ndc.z() < -1.0 || ndc.z() > 1.0)
        return std::nullopt;
    const float sx = float(viewport[0] + (ndc.x() * 0.5 + 0.5) * viewport[2]);
    const float sy = float(viewport[1] + (1.0 - (ndc.y() * 0.5 + 0.5)) * viewport[3]);
    return ImVec2(sx, sy);
}

std::string format_fixed(double val, int decimals)
{
    char buf[64];
    std::snprintf(buf, sizeof(buf), "%.*f", decimals, val);
    return std::string(buf);
}

std::string ui_hole_type(HT::HoleTypeKind type)
{
    switch (type) {
    case HT::HoleTypeKind::Through:     return _u8L("Through");
    case HT::HoleTypeKind::Blind:       return _u8L("Blind");
    case HT::HoleTypeKind::Counterbore: return _u8L("Counterbore");
    case HT::HoleTypeKind::Countersink: return _u8L("Countersink");
    case HT::HoleTypeKind::Stepped:     return _u8L("Stepped");
    }
    return _u8L("Unknown");
}

std::string ui_hole_status(HT::HoleChangeStatus status)
{
    switch (status) {
    case HT::HoleChangeStatus::Normal:      return _u8L("Normal");
    case HT::HoleChangeStatus::Modified:    return _u8L("Modified");
    case HT::HoleChangeStatus::Missing:     return _u8L("Missing");
    case HT::HoleChangeStatus::Added:       return _u8L("Added");
    case HT::HoleChangeStatus::NeedsReview: return _u8L("Needs Review");
    }
    return _u8L("Unknown");
}

ImVec4 status_color(HT::HoleChangeStatus status)
{
    switch (status) {
    case HT::HoleChangeStatus::Normal:      return ImVec4(0.75f, 0.90f, 0.95f, 1.0f);
    case HT::HoleChangeStatus::Modified:    return ImVec4(1.00f, 0.82f, 0.28f, 1.0f);
    case HT::HoleChangeStatus::Missing:     return ImVec4(0.95f, 0.42f, 0.36f, 1.0f);
    case HT::HoleChangeStatus::Added:       return ImVec4(0.42f, 0.88f, 0.48f, 1.0f);
    case HT::HoleChangeStatus::NeedsReview: return ImVec4(1.00f, 0.56f, 0.22f, 1.0f);
    }
    return ImVec4(0.85f, 0.85f, 0.85f, 1.0f);
}

std::string ui_stage_kind(HT::SectionKind kind)
{
    switch (kind) {
    case HT::SectionKind::Cylinder:    return _u8L("Cylinder");
    case HT::SectionKind::Shoulder:    return _u8L("Planar shoulder");
    case HT::SectionKind::Bottom:        return _u8L("Flat bottom");
    case HT::SectionKind::ConicalBottom: return _u8L("Conical bottom");
    case HT::SectionKind::Chamfer:       return _u8L("Chamfer");
    case HT::SectionKind::Fillet:      return _u8L("Fillet");
    case HT::SectionKind::Countersink: return _u8L("Countersink");
    case HT::SectionKind::Taper:       return _u8L("Conical bevel");
    }
    return _u8L("Unknown");
}

void render_profile_summary(const HT::Dimensions &d, double scale, int precision)
{
    if (d.counterbore_diameter > 0.)
        ImGui::Text("%s Ø%.*f x %.*f", _u8L("Counterbore").c_str(), precision, d.counterbore_diameter * scale,
                    precision, d.counterbore_depth * scale);
    for (const auto &s : d.sections) {
        if (s.kind == HT::SectionKind::Cylinder && d.type == HT::HoleTypeKind::Stepped)
            ImGui::Text("Ø%.*f x %.*f", precision, s.d_start * scale, precision, s.length * scale);
        if (s.kind == HT::SectionKind::ConicalBottom) {
            ImGui::Text("%s %.*f / %.2f°", _u8L("Conical bottom").c_str(), precision, s.length * scale, 2. * s.half_angle_deg);
            continue;
        }
        if (s.kind != HT::SectionKind::Chamfer && s.kind != HT::SectionKind::Fillet && s.kind != HT::SectionKind::Countersink)
            continue;
        const std::string side = s.side == HT::SectionSide::Entrance ? _u8L("Entrance") :
                                 s.side == HT::SectionSide::Exit ? _u8L("Exit rim") : _u8L("Internal");
        const std::string label = side + " " + ui_stage_kind(s.kind);
        if (s.kind == HT::SectionKind::Fillet)
            ImGui::Text("%s R%.*f", label.c_str(), precision, s.radius * scale);
        else if (s.kind == HT::SectionKind::Chamfer)
            ImGui::Text("%s %.*f / %.2f°", label.c_str(), precision, 0.5 * std::abs(s.d_end - s.d_start) * scale, s.half_angle_deg);
        else
            ImGui::Text("%s Ø%.*f x %.*f / %.2f°", label.c_str(), precision, std::max(s.d_start, s.d_end) * scale,
                        precision, s.length * scale, 2. * s.half_angle_deg);
    }
}

std::string ui_face_label(const HT::FaceGroupInfo &face)
{
    if (face.key == "Datum_Z") return _u8L("Datum (±Z)");
    if (face.key == "Side_+X") return _u8L("Side (+X)");
    if (face.key == "Side_-X") return _u8L("Side (-X)");
    if (face.key == "Side_±X") return _u8L("Side (±X)");
    if (face.key == "Side_+Y") return _u8L("Side (+Y)");
    if (face.key == "Side_-Y") return _u8L("Side (-Y)");
    if (face.key == "Side_±Y") return _u8L("Side (±Y)");
    if (face.key.rfind("Angled_", 0) == 0) {
        const size_t sp = face.label_en.find(' ');
        return _u8L("Angled") + (sp != std::string::npos ? face.label_en.substr(sp) : std::string{});
    }
    return face.label_en;
}

ImVec4 face_badge_color(const HT::FaceGroupInfo &face)
{
    if (face.is_datum_face) return ImVec4(0.22f, 0.90f, 0.96f, 1.0f);
    if (face.key.find('X') != std::string::npos) return ImVec4(0.98f, 0.62f, 0.42f, 1.0f);
    if (face.key.find('Y') != std::string::npos) return ImVec4(0.54f, 0.92f, 0.56f, 1.0f);
    return ImVec4(0.96f, 0.80f, 0.36f, 1.0f);
}

std::tuple<int, std::string, uint32_t, std::string> parse_natural_hole_id(const std::string &id)
{
    size_t n = 0;
    while (n < id.size() && ((id[n] >= 'A' && id[n] <= 'Z') || (id[n] >= 'a' && id[n] <= 'z')))
        ++n;
    const std::string pfx = id.substr(0, n);
    uint32_t num = 0;
    size_t d = n;
    while (d < id.size() && id[d] >= '0' && id[d] <= '9') {
        num = num * 10u + uint32_t(id[d] - '0');
        ++d;
    }
    const int rank = (pfx == "H") ? 0 : 1;
    return {rank, pfx, num, id};
}

std::string ui_provenance(const GR::GeometryProvenance &prov, bool use_inches)
{
    const double scale = use_inches ? ObjectManipulation::mm_to_in : 1.0;
    const char *unit = use_inches ? "in" : "mm";
    switch (prov.kind) {
    case GR::ProvenanceKind::StepAnalytical:
        return _u8L("STEP analytical");
    case GR::ProvenanceKind::MeshFit:
        if (prov.max_residual >= 0.) {
            char buf[96];
            std::snprintf(buf, sizeof(buf), "%s (±%.4f %s)", _u8L("Mesh fit").c_str(), prov.max_residual * scale, unit);
            return std::string(buf);
        }
        return _u8L("Mesh fit");
    case GR::ProvenanceKind::ThreePoint:
        return _u8L("Three-point");
    case GR::ProvenanceKind::SectionCut:
        return _u8L("Section cut");
    case GR::ProvenanceKind::Unknown:
        return "-";
    }
    return "-";
}

std::array<double, 7> metric_signature(const Eigen::Matrix3d &linear)
{
    const Eigen::Matrix3d gram = linear.transpose() * linear;
    auto q = [](double v) {
        if (!std::isfinite(v))
            return 0.;
        const double r = std::round(v * 1e9) * 1e-9;
        return r == 0. ? 0. : r;
    };
    return {
        q(gram(0, 0)), q(gram(0, 1)), q(gram(0, 2)),
        q(gram(1, 1)), q(gram(1, 2)), q(gram(2, 2)),
        linear.determinant() < 0. ? -1. : 1.
    };
}

} // namespace

bool GLGizmoHoleManager::Target::same_geometry(const Target &other) const
{
    return object_idx == other.object_idx
        && volume_idx == other.volume_idx
        && volume_uid == other.volume_uid
        && mesh == other.mesh
        && step_topology == other.step_topology
        && mesh_sig == other.mesh_sig
        && step_sig == other.step_sig
        && metric_signature(effective_linear) == metric_signature(other.effective_linear);
}

GLGizmoHoleManager::GLGizmoHoleManager(GLCanvas3D &canvas)
    : GLGizmoBase(canvas, "hole_manager.svg", 20)
{}

GLGizmoHoleManager::~GLGizmoHoleManager()
{
    if (m_stop)
        m_stop->store(true);
    if (m_worker.valid())
        m_worker.wait();
}

bool GLGizmoHoleManager::on_is_selectable() const
{
#ifdef _WIN64
    return m_parent.current_printer_technology() == ptFFF;
#else
    return false;
#endif
}

bool GLGizmoHoleManager::on_is_activable() const
{
    const Selection &selection = m_parent.get_selection();
    return on_is_selectable() && !selection.is_empty() && !selection.is_wipe_tower() && !m_parent.is_layers_editing_enabled();
}

std::string GLGizmoHoleManager::on_get_name() const
{
    return _u8L("Hole Manager");
}

std::optional<GLGizmoHoleManager::Target> GLGizmoHoleManager::selected_target() const
{
    const Selection &selection = m_parent.get_selection();
    if (!on_is_activable() || selection.get_volume_idxs().size() != 1)
        return std::nullopt;
    const GLVolume *scene = selection.get_first_volume();
    if (!scene || scene->object_idx() < 0 || scene->volume_idx() < 0 || scene->instance_idx() < 0)
        return std::nullopt;
    const Model *model = selection.get_model();
    if (!model || size_t(scene->object_idx()) >= model->objects.size())
        return std::nullopt;
    const ModelObject *object = model->objects[size_t(scene->object_idx())];
    if (!object || size_t(scene->volume_idx()) >= object->volumes.size() || size_t(scene->instance_idx()) >= object->instances.size())
        return std::nullopt;
    const ModelVolume   *volume   = object->volumes[size_t(scene->volume_idx())];
    const ModelInstance *instance = object->instances[size_t(scene->instance_idx())];
    if (!volume || !instance || !volume->is_model_part() || volume->is_text() || volume->is_svg())
        return std::nullopt;

    Target t;
    t.id               = scene->geometry_id;
    t.object_idx       = scene->object_idx();
    t.volume_idx       = scene->volume_idx();
    t.instance_idx     = scene->instance_idx();
    t.volume_uid       = volume->id().id;
    t.can_hole_edit    = (object->instances.size() == 1 && object->volumes.size() == 1 && !object->is_cut());
    t.volume_name      = volume->name.empty() ? object->name : volume->name;
    t.mesh             = volume->mesh_ptr();
    t.step_topology    = volume->valid_step_topology();
    t.world_pose       = scene->world_matrix();
    t.effective_linear = (instance->get_matrix_no_offset() * volume->get_matrix_no_offset()).linear();
    t.mesh_sig         = t.mesh ? ViewTransparency::mesh_signature(t.mesh->its) : 0;
    t.step_sig         = (t.step_topology && t.mesh && t.step_topology->matches_mesh(t.mesh->its)) ? t.step_topology->mesh_topology_sig : 0;
    t.reconcile_sig    = t.mesh_sig ^ t.step_sig;
    return t;
}

ModelVolume *GLGizmoHoleManager::current_volume() const
{
    if (!m_target)
        return nullptr;
    const Plater *plater = wxGetApp().plater();
    if (!plater)
        return nullptr;
    const Model &model = plater->model();
    if (m_target->object_idx < 0 || size_t(m_target->object_idx) >= model.objects.size())
        return nullptr;
    ModelObject *obj = model.objects[size_t(m_target->object_idx)];
    if (!obj || m_target->volume_idx < 0 || size_t(m_target->volume_idx) >= obj->volumes.size())
        return nullptr;
    ModelVolume *vol = obj->volumes[size_t(m_target->volume_idx)];
    if (!vol || vol->id().id != m_target->volume_uid)
        return nullptr;
    return vol;
}

void GLGizmoHoleManager::clear_runtime_state()
{
    if (m_stop)
        m_stop->store(true);
    ++m_extract_generation;
    m_analysis.reset();
    m_entries.clear();
    m_dimensions.clear();
    m_faces.clear();
    m_face_to_entry.clear();
    m_anisotropic_scale    = false;
    m_analysis_failed      = false;
    m_force_reconcile      = false;
    m_pick_mode            = DatumPickMode::None;
    m_two_hole_first_idx   = -1;
    m_down.reset();
    m_hover_3d_hole_idx    = -1;
    m_hover_table_hole_idx = -1;
    m_selected_hole_idx    = -1;
    m_scroll_to_selected   = false;
    m_hover_patch.reset();
    m_hover_edge.reset();
    m_hover_point_local.reset();
    m_status_msg.clear();
    m_face_options.clear();
    m_diam_options.clear();
    m_filter_face_idx   = 0;
    m_filter_diam_idx   = 0;
    m_filter_type_idx   = 0;
    m_filter_status_idx = 0;
    m_expanded_ids.clear();
    m_highlight_dirty  = true;
    m_cached_hover_idx = -2;
    m_cached_sel_idx   = -2;
    m_hover_fill.reset();
    m_selected_fill.reset();
    m_pick_hover_fill.reset();
    m_pick_hover_lines.reset();
}

void GLGizmoHoleManager::sync_target()
{
    auto next = selected_target();
    if (!next) {
        if (m_target) {
            m_target.reset();
            clear_runtime_state();
        }
        return;
    }

    if (m_target && m_target->same_geometry(*next)) {
        const bool pose_changed = !m_target->world_pose.matrix().isApprox(next->world_pose.matrix());
        m_target = std::move(next);
        reproject_entries_to_datum();
        if (pose_changed)
            set_dirty();
        return;
    }

    clear_runtime_state();
    m_target = std::move(next);
    start_extraction(false);
}

void GLGizmoHoleManager::start_extraction(bool force_reconcile)
{
    if (!m_target || !m_target->mesh)
        return;
    if (m_stop)
        m_stop->store(true);
    m_stop = std::make_shared<std::atomic_bool>(false);
    m_force_reconcile = force_reconcile;
    const uint64_t gen = ++m_extract_generation;
    const Target target = *m_target;
    const ModelVolume *vol = current_volume();
    const ED::VolumeDatum eff_datum = ED::effective_datum(
        vol ? vol->engineering_datum : ED::VolumeDatum{}, target.mesh->its);
    const GR::AnalysisCacheKey cache_key = GR::make_analysis_cache_key(
        target.mesh_sig, target.mesh->its, target.effective_linear, target.step_topology.get());

    m_analysis.reset();
    m_analysis_failed = false;

    m_worker = std::async(std::launch::async, [gen, target, eff_datum, cache_key, stop = m_stop] {
        Work w;
        w.generation = gen;
        const auto cancelled = [&]() { return stop->load(); };
        try {
            w.analysis = shared_fe_analysis_cache().lookup(cache_key);
            if (!w.analysis) {
                w.analysis = FE::analyze(target.mesh->its, target.effective_linear, cancelled, target.step_topology.get());
                if (w.analysis && !cancelled())
                    shared_fe_analysis_cache().store(cache_key, w.analysis);
            }
            if (!w.analysis) {
                w.analysis_failed = !cancelled();
                return w;
            }
            w.detected = HT::extract_hole_entries(
                target.mesh->its,
                target.effective_linear,
                eff_datum,
                target.step_topology.get(),
                cancelled,
                &w.anisotropic_scale);
        } catch (const std::exception &) {
            w.analysis_failed = true;
        }
        return w;
    });
    m_parent.schedule_extra_frame(33);
}

void GLGizmoHoleManager::poll()
{
    using namespace std::chrono_literals;
    sync_target();
    if (m_worker.valid() && m_worker.wait_for(0ms) == std::future_status::ready) {
        Work w = m_worker.get();
        if (w.generation == m_extract_generation && m_target) {
            m_analysis          = std::move(w.analysis);
            m_anisotropic_scale = w.anisotropic_scale;
            m_analysis_failed   = w.analysis_failed;
            if (!m_analysis_failed) {
                if (ModelVolume *vol = current_volume()) {
                    m_entries = HT::reconcile_hole_map(
                        vol->hole_map, w.detected, m_target->reconcile_sig, {}, m_force_reconcile);
                } else {
                    m_entries = std::move(w.detected);
                }
                m_dimensions.clear();
                m_dimensions.reserve(m_entries.size());
                for (const auto &e : m_entries)
                    m_dimensions.push_back(HT::dimensions(e));
                m_force_reconcile = false;
                reproject_entries_to_datum();
                rebuild_face_lookup();
                rebuild_filter_options();
                m_highlight_dirty = true;
            }
            m_parent.request_extra_frame();
        }
    }
    if (m_worker.valid())
        m_parent.schedule_extra_frame(33);
}

void GLGizmoHoleManager::reproject_entries_to_datum()
{
    if (!m_target || !m_target->mesh)
        return;
    const ModelVolume *vol = current_volume();
    ED::VolumeDatum datum = ED::effective_datum(
        vol ? vol->engineering_datum : ED::VolumeDatum{}, m_target->mesh->its);
    datum.orthonormalize();

    const Eigen::Matrix3d &lin = m_target->effective_linear;
    const double scale_dx = (lin * datum.x_axis).norm();
    const double scale_dy = (lin * datum.y_axis()).norm();
    const double scale_dz = (lin * datum.z_axis).norm();
    Vec3d eff_dz = lin * datum.z_axis;
    if (eff_dz.squaredNorm() > 1e-24)
        eff_dz.normalize();
    else
        eff_dz = Vec3d::UnitZ();

    for (HT::HoleEntry &e : m_entries) {
        const Vec3d raw = datum.to_datum(e.local_center);
        e.datum_pos = Vec3d(raw.x() * scale_dx, raw.y() * scale_dy, raw.z() * scale_dz);
        Vec3d eff_ax = lin * e.local_axis;
        if (eff_ax.squaredNorm() > 1e-24)
            eff_ax.normalize();
        else
            eff_ax = Vec3d::UnitZ();
        const double dot_z = std::clamp(std::abs(eff_ax.dot(eff_dz)), 0., 1.);
        e.tilt_deg  = std::acos(dot_z) * 180.0 / PI;
        e.is_tilted = (e.tilt_deg > 2.0);
    }
    m_faces = HT::classify_hole_faces(m_entries, lin, datum);
    rebuild_filter_options();
}

void GLGizmoHoleManager::renumber_holes_for_datum()
{
    Plater *plater = wxGetApp().plater();
    ModelVolume *vol = current_volume();
    if (!plater || !vol || !m_target || !m_target->mesh || m_entries.empty())
        return;

    Plater::TakeSnapshot snapshot(plater, _u8L("Renumber by datum"));
    vol = current_volume();
    if (!vol)
        return;

    reproject_entries_to_datum();
    std::vector<HT::HoleEntry> live;
    live.reserve(m_entries.size());
    for (const HT::HoleEntry &e : m_entries) {
        if (e.status != HT::HoleChangeStatus::Missing)
            live.push_back(e);
    }
    auto quant = [](double v, double step) {
        const double q = std::round(v / step) * step;
        return q == 0. ? 0. : q;
    };
    std::sort(live.begin(), live.end(), [&](const HT::HoleEntry &x, const HT::HoleEntry &y) {
        if (x.is_tilted != y.is_tilted)
            return !x.is_tilted;
        if (!x.is_tilted) {
            return std::make_tuple(quant(x.datum_pos.x(), 0.01), quant(x.datum_pos.y(), 0.01),
                                   quant(x.datum_pos.z(), 0.01), quant(x.primary_diameter, 0.01)) <
                   std::make_tuple(quant(y.datum_pos.x(), 0.01), quant(y.datum_pos.y(), 0.01),
                                   quant(y.datum_pos.z(), 0.01), quant(y.primary_diameter, 0.01));
        }
        return std::make_tuple(quant(x.tilt_deg, 0.1), quant(x.datum_pos.x(), 0.01),
                               quant(x.datum_pos.y(), 0.01), quant(x.datum_pos.z(), 0.01)) <
               std::make_tuple(quant(y.tilt_deg, 0.1), quant(y.datum_pos.x(), 0.01),
                               quant(y.datum_pos.y(), 0.01), quant(y.datum_pos.z(), 0.01));
    });

    vol->hole_map.clear();
    m_entries = HT::reconcile_hole_map(vol->hole_map, live, m_target->reconcile_sig, {}, true);
    m_dimensions.clear();
    m_dimensions.reserve(m_entries.size());
    for (const auto &e : m_entries)
        m_dimensions.push_back(HT::dimensions(e));
    m_expanded_ids.clear();
    m_selected_hole_idx = -1;
    reproject_entries_to_datum();
    rebuild_face_lookup();
    m_highlight_dirty = true;
    m_status_msg = _u8L("Hole IDs renumbered for current datum.");
    set_dirty();
    m_parent.request_extra_frame();
}

bool GLGizmoHoleManager::entry_passes_filters(size_t idx) const
{
    if (idx >= m_entries.size())
        return false;
    const HT::HoleEntry &e = m_entries[idx];
    if (m_filter_face_idx > 0 && size_t(m_filter_face_idx - 1) < m_face_options.size() && idx < m_faces.size()) {
        if (m_faces[idx].key != m_face_options[size_t(m_filter_face_idx - 1)].first)
            return false;
    }
    if (m_filter_diam_idx > 0 && size_t(m_filter_diam_idx - 1) < m_diam_options.size()) {
        if (std::abs(e.primary_diameter - m_diam_options[size_t(m_filter_diam_idx - 1)]) > 0.02)
            return false;
    }
    if (m_filter_type_idx > 0 && int(e.type) != (m_filter_type_idx - 1))
        return false;
    if (m_filter_status_idx > 0 && int(e.status) != (m_filter_status_idx - 1))
        return false;
    return true;
}

void GLGizmoHoleManager::rebuild_face_lookup()
{
    m_face_to_entry.clear();
    if (!m_target || !m_target->mesh)
        return;
    m_face_to_entry.assign(m_target->mesh->its.indices.size(), -1);
    for (size_t ei = 0; ei < m_entries.size(); ++ei) {
        for (int fi : m_entries[ei].mesh_faces) {
            if (fi >= 0 && size_t(fi) < m_face_to_entry.size())
                m_face_to_entry[size_t(fi)] = int(ei);
        }
    }
}

void GLGizmoHoleManager::rebuild_filter_options()
{
    const std::string prev_face_key = (m_filter_face_idx > 0 && size_t(m_filter_face_idx - 1) < m_face_options.size())
        ? m_face_options[size_t(m_filter_face_idx - 1)].first : std::string{};
    m_face_options.clear();
    struct FaceAgg {
        std::string key;
        std::string label;
        bool is_datum = false;
        size_t count = 0;
    };
    std::vector<FaceAgg> face_aggs;
    for (size_t i = 0; i < m_faces.size(); ++i) {
        const auto &f = m_faces[i];
        auto it = std::find_if(face_aggs.begin(), face_aggs.end(), [&](const FaceAgg &a) { return a.key == f.key; });
        if (it == face_aggs.end())
            face_aggs.push_back(FaceAgg{f.key, ui_face_label(f), f.is_datum_face, 1});
        else
            ++it->count;
    }
    std::sort(face_aggs.begin(), face_aggs.end(), [](const FaceAgg &a, const FaceAgg &b) {
        if (a.is_datum != b.is_datum) return a.is_datum;
        if (a.count != b.count) return a.count > b.count;
        return a.key < b.key;
    });
    m_filter_face_idx = 0;
    for (size_t k = 0; k < face_aggs.size(); ++k) {
        m_face_options.emplace_back(face_aggs[k].key, face_aggs[k].label + " (" + std::to_string(face_aggs[k].count) + ")");
        if (!prev_face_key.empty() && face_aggs[k].key == prev_face_key)
            m_filter_face_idx = int(k + 1);
    }

    m_diam_options.clear();
    for (const HT::HoleEntry &e : m_entries) {
        const double d = std::round(e.primary_diameter * 100.0) / 100.0;
        if (d <= 0.)
            continue;
        if (std::none_of(m_diam_options.begin(), m_diam_options.end(),
                         [d](double v) { return std::abs(v - d) < 0.005; }))
            m_diam_options.push_back(d);
    }
    std::sort(m_diam_options.begin(), m_diam_options.end());
    if (m_filter_diam_idx > int(m_diam_options.size()))
        m_filter_diam_idx = 0;
}

void GLGizmoHoleManager::on_set_state()
{
    if (m_state == On) {
        sync_target();
    } else {
        m_target.reset();
        clear_runtime_state();
    }
}

void GLGizmoHoleManager::data_changed(bool)
{
    if (m_state == On)
        sync_target();
}

void GLGizmoHoleManager::apply_datum_edit(const std::function<void(ED::VolumeDatum &)> &mutator)
{
    Plater *plater = wxGetApp().plater();
    ModelVolume *vol = current_volume();
    if (!plater || !vol || !m_target || !m_target->mesh)
        return;
    Plater::TakeSnapshot snapshot(plater, _u8L("Edit engineering datum"));
    vol = current_volume();
    if (!vol)
        return;
    if (!vol->engineering_datum.is_custom)
        vol->engineering_datum = ED::effective_datum(vol->engineering_datum, vol->mesh().its);
    mutator(vol->engineering_datum);
    if (vol->engineering_datum.is_custom)
        vol->engineering_datum.orthonormalize();
    reproject_entries_to_datum();
    set_dirty();
    m_parent.request_extra_frame();
}

void GLGizmoHoleManager::apply_principal_x_axis()
{
    if (!m_target || !m_target->mesh)
        return;
    ModelVolume *vol = current_volume();
    if (!vol)
        return;
    const ED::VolumeDatum cur = ED::effective_datum(vol->engineering_datum, m_target->mesh->its);
    const Vec3d zn = cur.z_axis.normalized();
    const Vec3d u0 = zn.unitOrthogonal();
    const Vec3d v0 = zn.cross(u0).normalized();

    const auto &verts = m_target->mesh->its.vertices;
    if (verts.empty())
        return;

    Vec2d mean = Vec2d::Zero();
    for (const stl_vertex &vt : verts) {
        const Vec3d d = vt.cast<double>() - cur.origin;
        mean += Vec2d(d.dot(u0), d.dot(v0));
    }
    mean /= double(verts.size());

    Eigen::Matrix2d cov = Eigen::Matrix2d::Zero();
    for (const stl_vertex &vt : verts) {
        const Vec3d d = vt.cast<double>() - cur.origin;
        const Vec2d q(d.dot(u0) - mean.x(), d.dot(v0) - mean.y());
        cov += q * q.transpose();
    }

    Vec3d major = u0;
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> eig(cov);
    if (eig.info() == Eigen::Success) {
        const Vec2d m2 = eig.eigenvectors().col(1);
        const Vec3d cand = m2.x() * u0 + m2.y() * v0;
        if (cand.allFinite() && cand.squaredNorm() > 1e-12)
            major = cand.normalized();
    }

    apply_datum_edit([major](ED::VolumeDatum &d) {
        d.is_custom = true;
        d.x_axis    = major;
        d.x_source  = ED::DatumXAxisSource::PrincipalAxis;
    });
    m_pick_mode = DatumPickMode::None;
    m_two_hole_first_idx = -1;
    m_status_msg = _u8L("Principal axis (+X) applied.");
}

std::optional<int> GLGizmoHoleManager::hit_local_face(const Vec2d &mouse, bool near_edge) const
{
    if (!m_target || !m_target->mesh)
        return std::nullopt;
    const Selection &selection = m_parent.get_selection();
    const GLVolume *scene = selection.get_first_volume();
    if (!scene || !scene->mesh_raycaster)
        return std::nullopt;
    const Camera &camera = wxGetApp().plater()->get_camera();
    Vec3f pos, norm;
    size_t face = 0;
    const size_t n_faces = m_target->mesh->its.indices.size();
    const auto hit = [&](const Vec2d &at) {
        return scene->mesh_raycaster->closest_hit(at, m_target->world_pose, camera, pos, norm, nullptr, &face)
            && face < n_faces;
    };
    if (hit(mouse))
        return int(face);
    if (near_edge) {
        const double r = 7.0 * m_imgui->get_style_scaling();
        for (const Vec2d &step : {Vec2d(r, 0.), Vec2d(-r, 0.), Vec2d(0., r), Vec2d(0., -r)}) {
            if (hit(mouse + step))
                return int(face);
        }
    }
    return std::nullopt;
}

std::optional<Vec3d> GLGizmoHoleManager::pick_mesh_vertex_local(const Vec2d &mouse) const
{
    if (!m_target || !m_target->mesh)
        return std::nullopt;
    const GLVolume *scene = m_parent.get_selection().get_first_volume();
    if (!scene || !scene->mesh_raycaster)
        return std::nullopt;
    const Camera &camera = wxGetApp().plater()->get_camera();
    const Matrix4d pv = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const auto &vp = camera.get_viewport();
    const indexed_triangle_set &its = m_target->mesh->its;

    const double radius = 12.0 * m_imgui->get_style_scaling();
    std::vector<int> candidates;
    for (int y = -2; y <= 2; ++y) {
        for (int x = -2; x <= 2; ++x) {
            Vec3f pos, norm;
            size_t facet = 0;
            const Vec2d probe = mouse + Vec2d(x, y) * (radius * 0.5);
            if (scene->mesh_raycaster->closest_hit(probe, m_target->world_pose, camera, pos, norm, nullptr, &facet)
                && facet < its.indices.size()) {
                const auto &tri = its.indices[facet];
                for (int k = 0; k < 3; ++k)
                    candidates.push_back(tri[k]);
            }
        }
    }
    std::sort(candidates.begin(), candidates.end());
    candidates.erase(std::unique(candidates.begin(), candidates.end()), candidates.end());

    std::optional<Vec3d> best;
    double best_dist_sq = radius * radius;
    for (int vi : candidates) {
        const Vec3d local_v = its.vertices[size_t(vi)].cast<double>();
        const Vec3d world_v = m_target->world_pose * local_v;
        const auto sp = project_world_to_screen(world_v, pv, vp);
        if (!sp)
            continue;
        const Vec2d s_pos(sp->x, sp->y);
        const double d_sq = (s_pos - mouse).squaredNorm();
        if (d_sq >= best_dist_sq)
            continue;
        Vec3f pos, norm;
        size_t facet = 0;
        if (!scene->mesh_raycaster->closest_hit(s_pos, m_target->world_pose, camera, pos, norm, nullptr, &facet))
            continue;
        const Vec3d hit_world = m_target->world_pose * pos.cast<double>();
        if ((hit_world - world_v).norm() > 0.25 * camera.get_inv_zoom())
            continue;
        best_dist_sq = d_sq;
        best = local_v;
    }
    return best;
}

std::optional<Vec3d> GLGizmoHoleManager::pick_plane_corner_local(const Vec2d &mouse) const
{
    if (!m_target || !m_analysis)
        return std::nullopt;
    const auto face = hit_local_face(mouse, true);
    if (!face)
        return std::nullopt;
    const auto &a = *m_analysis->geometry;
    if (size_t(*face) >= a.face_patch.size())
        return std::nullopt;
    const int patch = a.face_patch[size_t(*face)];
    if (patch < 0 || size_t(patch) >= m_analysis->patches.size())
        return std::nullopt;

    const Camera &camera = wxGetApp().plater()->get_camera();
    const Matrix4d pv = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const auto &vp = camera.get_viewport();

    std::vector<int> corner_indices;
    for (const auto &loop : m_analysis->patches[size_t(patch)].loops) {
        if (loop.size() < 3)
            continue;
        std::vector<int> loop_verts;
        loop_verts.reserve(loop.size());
        for (const auto &edge : loop)
            loop_verts.push_back(edge.from);
        const std::vector<int> corners = GR::extract_loop_corner_indices(loop_verts, a.mesh.vertices);
        corner_indices.insert(corner_indices.end(), corners.begin(), corners.end());
    }
    if (corner_indices.empty())
        return std::nullopt;

    std::optional<Vec3d> best;
    double best_dist_sq = std::numeric_limits<double>::infinity();
    for (int vi : corner_indices) {
        const Vec3d local_v = a.local_origin + a.from_work * a.mesh.vertices[size_t(vi)];
        const Vec3d world_v = m_target->world_pose * local_v;
        const auto sp = project_world_to_screen(world_v, pv, vp);
        if (!sp)
            continue;
        const double d_sq = (Vec2d(sp->x, sp->y) - mouse).squaredNorm();
        if (d_sq < best_dist_sq) {
            best_dist_sq = d_sq;
            best = local_v;
        }
    }
    return best;
}

std::optional<std::array<int, 2>> GLGizmoHoleManager::pick_work_edge(const Vec2d &mouse) const
{
    if (!m_target || !m_analysis)
        return std::nullopt;
    const auto face = hit_local_face(mouse, true);
    if (!face)
        return std::nullopt;
    const auto &a = *m_analysis->geometry;
    if (size_t(*face) >= a.face_patch.size())
        return std::nullopt;
    const int patch = a.face_patch[size_t(*face)];
    if (patch < 0 || size_t(patch) >= m_analysis->patches.size())
        return std::nullopt;

    const ModelVolume *vol = current_volume();
    const ED::VolumeDatum cur_datum = ED::effective_datum(
        vol ? vol->engineering_datum : ED::VolumeDatum{}, m_target->mesh->its);
    const Vec3d zn = cur_datum.z_axis.normalized();

    const Camera &camera = wxGetApp().plater()->get_camera();
    const auto &vp = camera.get_viewport();
    const Matrix4d pv = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const auto screen = [&](int id) -> std::optional<Vec2d> {
        const Vec3d world = m_target->world_pose * (a.local_origin + a.from_work * a.mesh.vertices[size_t(id)]);
        const auto sp = project_world_to_screen(world, pv, vp);
        if (!sp)
            return std::nullopt;
        return Vec2d(sp->x, sp->y);
    };

    double best_gap = 18.0 * m_imgui->get_style_scaling();
    std::optional<std::array<int, 2>> best;
    for (const auto &loop : m_analysis->patches[size_t(patch)].loops) {
        for (const auto &edge : loop) {
            const Vec3d dir_local = a.from_work * (a.mesh.vertices[size_t(edge.to)] - a.mesh.vertices[size_t(edge.from)]);
            if (dir_local.norm() <= a.tolerance)
                continue;
            const Vec3d in_plane = dir_local - dir_local.dot(zn) * zn;
            if (in_plane.norm() <= 1e-4 * dir_local.norm())
                continue;
            const auto a2 = screen(edge.from);
            const auto b2 = screen(edge.to);
            if (!a2 || !b2)
                continue;
            const Vec2d d = *b2 - *a2;
            if (d.squaredNorm() < 1e-8)
                continue;
            const double t = std::clamp((mouse - *a2).dot(d) / d.squaredNorm(), 0., 1.);
            const double gap = (*a2 + t * d - mouse).norm();
            if (gap < best_gap) {
                best_gap = gap;
                best = std::array<int, 2>{edge.from, edge.to};
            }
        }
    }
    return best;
}

int GLGizmoHoleManager::pick_hole_index(const Vec2d &mouse) const
{
    if (!m_target || m_entries.empty())
        return -1;
    if (const auto face = hit_local_face(mouse, false)) {
        if (*face >= 0 && size_t(*face) < m_face_to_entry.size()) {
            const int idx = m_face_to_entry[size_t(*face)];
            if (idx >= 0 && size_t(idx) < m_entries.size() && m_entries[size_t(idx)].status != HT::HoleChangeStatus::Missing)
                return idx;
        }
    }
    // Fallback for small holes / rim clicks: check projected center within small screen radius.
    const Camera &camera = wxGetApp().plater()->get_camera();
    const Matrix4d pv = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const auto &vp = camera.get_viewport();
    const double max_r = 12.0 * m_imgui->get_style_scaling();
    int best_idx = -1;
    double best_d = max_r;
    for (size_t i = 0; i < m_entries.size(); ++i) {
        const HT::HoleEntry &e = m_entries[i];
        if (e.status == HT::HoleChangeStatus::Missing)
            continue;
        const Vec3d wc = m_target->world_pose * e.local_center;
        if (const auto sp = project_world_to_screen(wc, pv, vp)) {
            const double d = (Vec2d(sp->x, sp->y) - mouse).norm();
            if (d < best_d) {
                best_d = d;
                best_idx = int(i);
            }
        }
    }
    return best_idx;
}

void GLGizmoHoleManager::update_hover_from_mouse(const Vec2d &mouse)
{
    int next_hole = -1;
    std::optional<int> next_patch;
    std::optional<std::array<int, 2>> next_edge;
    std::optional<Vec3d> next_pt;

    if (!ImGui::GetIO().WantCaptureMouse && m_target && m_target->mesh) {
        switch (m_pick_mode) {
        case DatumPickMode::None:
        case DatumPickMode::OriginHoleCenter:
        case DatumPickMode::XAxisTwoHoles:
            next_hole = pick_hole_index(mouse);
            break;
        case DatumPickMode::PlaneZ:
            if (m_analysis) {
                if (const auto face = hit_local_face(mouse, false)) {
                    if (size_t(*face) < m_analysis->geometry->face_patch.size())
                        next_patch = m_analysis->geometry->face_patch[size_t(*face)];
                }
            }
            break;
        case DatumPickMode::OriginMeshVertex:
            next_pt = pick_mesh_vertex_local(mouse);
            break;
        case DatumPickMode::OriginPlaneCorner:
            next_pt = pick_plane_corner_local(mouse);
            break;
        case DatumPickMode::XAxisStraightEdge:
            next_edge = pick_work_edge(mouse);
            break;
        }
    }

    if (m_hover_3d_hole_idx != next_hole || m_hover_patch != next_patch ||
        m_hover_edge != next_edge || m_hover_point_local != next_pt) {
        m_hover_3d_hole_idx = next_hole;
        m_hover_patch       = next_patch;
        m_hover_edge        = next_edge;
        m_hover_point_local = next_pt;
        m_highlight_dirty   = true;
        set_dirty();
    }
}

bool GLGizmoHoleManager::handle_pick_click(const Vec2d &mouse)
{
    if (!m_target || !m_target->mesh)
        return false;

    if (m_pick_mode == DatumPickMode::None) {
        const int idx = pick_hole_index(mouse);
        if (idx >= 0) {
            m_selected_hole_idx  = idx;
            m_scroll_to_selected = true;
            m_highlight_dirty    = true;
            set_dirty();
            return true;
        }
        return false;
    }

    if (m_pick_mode == DatumPickMode::PlaneZ) {
        if (!m_analysis)
            return false;
        const auto face = hit_local_face(mouse, false);
        if (!face || size_t(*face) >= m_analysis->geometry->face_patch.size())
            return false;
        const auto &a = *m_analysis->geometry;
        const int patch = a.face_patch[size_t(*face)];
        if (patch < 0 || size_t(patch) >= a.patch_normals.size())
            return false;
        const Vec3d local_n = (a.from_work * a.patch_normals[size_t(patch)]).normalized();
        Vec3d patch_centroid = Vec3d::Zero();
        size_t cnt = 0;
        if (size_t(patch) < m_analysis->patches.size() && !m_analysis->patches[size_t(patch)].loops.empty()) {
            for (const auto &e : m_analysis->patches[size_t(patch)].loops.front()) {
                patch_centroid += a.local_origin + a.from_work * a.mesh.vertices[size_t(e.from)];
                ++cnt;
            }
            if (cnt > 0)
                patch_centroid /= double(cnt);
        }
        apply_datum_edit([local_n, patch_centroid, cnt](ED::VolumeDatum &d) {
            if (d.origin_source == ED::DatumOriginSource::DefaultPartOrigin && cnt > 0)
                d.origin = patch_centroid;
            d.z_axis       = local_n;
            d.plane_source = ED::DatumPlaneSource::PlanarPatch;
            d.is_custom    = true;
        });
        m_pick_mode = DatumPickMode::None;
        m_hover_patch.reset();
        m_highlight_dirty = true;
        m_status_msg = _u8L("Datum plane (+Z) updated. Click 'Renumber by datum' to assign H# to this face.");
        return true;
    }

    if (m_pick_mode == DatumPickMode::OriginHoleCenter) {
        const int idx = pick_hole_index(mouse);
        if (idx < 0 || size_t(idx) >= m_entries.size())
            return false;
        const Vec3d center_local = m_entries[size_t(idx)].local_center;
        apply_datum_edit([center_local](ED::VolumeDatum &d) {
            if (d.plane_source == ED::DatumPlaneSource::PlanarPatch) {
                const Vec3d zn = d.z_axis.normalized();
                d.origin = center_local - (center_local - d.origin).dot(zn) * zn;
            } else {
                d.origin = center_local;
            }
            d.origin_source = ED::DatumOriginSource::HoleCenter;
            d.is_custom     = true;
        });
        m_pick_mode = DatumPickMode::None;
        m_status_msg = _u8L("Datum origin set to hole center.");
        return true;
    }

    if (m_pick_mode == DatumPickMode::OriginMeshVertex || m_pick_mode == DatumPickMode::OriginPlaneCorner) {
        const auto pt = (m_pick_mode == DatumPickMode::OriginMeshVertex)
            ? pick_mesh_vertex_local(mouse)
            : pick_plane_corner_local(mouse);
        if (!pt)
            return false;
        const auto src = (m_pick_mode == DatumPickMode::OriginMeshVertex)
            ? ED::DatumOriginSource::MeshVertex
            : ED::DatumOriginSource::PlaneCorner;
        apply_datum_edit([pt = *pt, src](ED::VolumeDatum &d) {
            d.origin        = pt;
            d.origin_source = src;
            d.is_custom     = true;
        });
        m_pick_mode = DatumPickMode::None;
        m_hover_point_local.reset();
        m_status_msg = _u8L("Datum origin updated.");
        return true;
    }

    if (m_pick_mode == DatumPickMode::XAxisStraightEdge) {
        if (!m_analysis)
            return false;
        const auto edge = pick_work_edge(mouse);
        if (!edge)
            return false;
        const auto &a = *m_analysis->geometry;
        const Vec3d edge_local = a.from_work * (a.mesh.vertices[size_t((*edge)[1])] - a.mesh.vertices[size_t((*edge)[0])]);
        if (edge_local.norm() <= 1e-8)
            return false;
        apply_datum_edit([edge_local](ED::VolumeDatum &d) {
            const Vec3d zn = d.z_axis.normalized();
            Vec3d xp = edge_local - edge_local.dot(zn) * zn;
            if (xp.norm() > 1e-8) {
                d.x_axis   = xp.normalized();
                d.x_source = ED::DatumXAxisSource::StraightEdge;
                d.is_custom = true;
            }
        });
        m_pick_mode = DatumPickMode::None;
        m_hover_edge.reset();
        m_highlight_dirty = true;
        m_status_msg = _u8L("Datum +X axis aligned to edge.");
        return true;
    }

    if (m_pick_mode == DatumPickMode::XAxisTwoHoles) {
        const int idx = pick_hole_index(mouse);
        if (idx < 0 || size_t(idx) >= m_entries.size())
            return false;
        if (m_two_hole_first_idx < 0) {
            m_two_hole_first_idx = idx;
            m_highlight_dirty    = true;
            m_status_msg         = _u8L("Click second hole center for +X direction.");
            return true;
        }
        if (idx == m_two_hole_first_idx)
            return true;
        const Vec3d c1 = m_entries[size_t(m_two_hole_first_idx)].local_center;
        const Vec3d c2 = m_entries[size_t(idx)].local_center;
        const Vec3d delta = c2 - c1;
        bool applied = false;
        apply_datum_edit([delta, &applied](ED::VolumeDatum &d) {
            const Vec3d zn = d.z_axis.normalized();
            Vec3d xp = delta - delta.dot(zn) * zn;
            if (xp.norm() > 1e-6) {
                d.x_axis    = xp.normalized();
                d.x_source  = ED::DatumXAxisSource::TwoHoleCenters;
                d.is_custom = true;
                applied     = true;
            }
        });
        m_two_hole_first_idx = -1;
        m_pick_mode          = DatumPickMode::None;
        m_highlight_dirty    = true;
        m_status_msg = applied ? _u8L("Datum +X axis set from two holes.") : _u8L("Selected holes coincide in the datum plane.");
        return true;
    }

    return false;
}

bool GLGizmoHoleManager::on_mouse(const wxMouseEvent &mouse_event)
{
    if (m_state != On)
        return false;

    const Vec2d pos(mouse_event.GetX(), mouse_event.GetY());

    if (mouse_event.Leaving()) {
        m_down.reset();
        if (m_hover_3d_hole_idx >= 0 || m_hover_patch || m_hover_edge || m_hover_point_local) {
            m_hover_3d_hole_idx = -1;
            m_hover_patch.reset();
            m_hover_edge.reset();
            m_hover_point_local.reset();
            m_highlight_dirty = true;
            set_dirty();
        }
        return false;
    }

    if (mouse_event.Moving()) {
        update_hover_from_mouse(pos);
        return false;
    }

    if (mouse_event.LeftDown()) {
        if (!ImGui::GetIO().WantCaptureMouse && !mouse_event.CmdDown())
            m_down = pos;
        return false;
    }

    if (m_down && (mouse_event.Dragging() || mouse_event.LeftUp())) {
        const int dx = std::max(3, wxSystemSettings::GetMetric(wxSYS_DRAG_X, m_parent.get_wxglcanvas()));
        const int dy = std::max(3, wxSystemSettings::GetMetric(wxSYS_DRAG_Y, m_parent.get_wxglcanvas()));
        if (std::abs(pos.x() - m_down->x()) >= dx || std::abs(pos.y() - m_down->y()) >= dy)
            m_down.reset();
        if (mouse_event.LeftUp() && m_down) {
            m_down.reset();
            return handle_pick_click(pos);
        }
    }

    return false;
}

void GLGizmoHoleManager::update_highlight_models()
{
    const int active_hover = (m_hover_table_hole_idx >= 0) ? m_hover_table_hole_idx : m_hover_3d_hole_idx;
    const bool selection_changed = (m_cached_sel_idx != m_selected_hole_idx) || (m_cached_hover_idx != active_hover);
    if (!m_highlight_dirty && !selection_changed)
        return;

    m_cached_sel_idx   = m_selected_hole_idx;
    m_cached_hover_idx = active_hover;
    m_highlight_dirty  = false;

    using Geometry = GLModel::Geometry;
    const auto tri_fmt  = Geometry::Format{Geometry::EPrimitiveType::Triangles, Geometry::EVertexLayout::P3};
    const auto line_fmt = Geometry::Format{Geometry::EPrimitiveType::Lines, Geometry::EVertexLayout::P3};

    const auto build_hole_fill = [&](GLModel &model, int idx) {
        model.reset();
        if (!m_target || !m_target->mesh || idx < 0 || size_t(idx) >= m_entries.size())
            return;
        const HT::HoleEntry &e = m_entries[size_t(idx)];
        if (e.mesh_faces.empty())
            return;
        const indexed_triangle_set &its = m_target->mesh->its;
        Geometry data;
        data.format = tri_fmt;
        data.reserve_vertices(e.mesh_faces.size() * 3);
        data.reserve_indices(e.mesh_faces.size() * 3);
        for (int fi : e.mesh_faces) {
            if (fi < 0 || size_t(fi) >= its.indices.size())
                continue;
            const auto &tri = its.indices[size_t(fi)];
            const unsigned int base = static_cast<unsigned int>(data.vertices_count());
            for (int k = 0; k < 3; ++k)
                data.add_vertex(its.vertices[size_t(tri[k])]);
            data.add_triangle(base, base + 1, base + 2);
        }
        if (data.vertices_count() > 0)
            model.init_from(std::move(data));
    };

    const int sel_idx = (m_pick_mode == DatumPickMode::XAxisTwoHoles && m_two_hole_first_idx >= 0)
        ? m_two_hole_first_idx : m_selected_hole_idx;
    build_hole_fill(m_selected_fill, sel_idx);
    build_hole_fill(m_hover_fill, (active_hover >= 0 && active_hover != sel_idx) ? active_hover : -1);

    m_pick_hover_fill.reset();
    m_pick_hover_lines.reset();
    if (m_analysis) {
        const auto &a = *m_analysis->geometry;
        if (m_hover_patch && *m_hover_patch >= 0 && size_t(*m_hover_patch) < m_analysis->patches.size()) {
            Geometry fill_data;
            fill_data.format = tri_fmt;
            for (int fi : m_analysis->patches[size_t(*m_hover_patch)].faces) {
                const auto &tri = a.mesh.indices[size_t(fi)];
                const unsigned int base = static_cast<unsigned int>(fill_data.vertices_count());
                for (int k = 0; k < 3; ++k)
                    fill_data.add_vertex(Vec3f(a.mesh.vertices[size_t(tri[k])].cast<float>()));
                fill_data.add_triangle(base, base + 1, base + 2);
            }
            if (fill_data.vertices_count() > 0)
                m_pick_hover_fill.init_from(std::move(fill_data));
        }
        if (m_hover_edge) {
            Geometry line_data;
            line_data.format = line_fmt;
            const Vec3f p = a.mesh.vertices[size_t((*m_hover_edge)[0])].cast<float>();
            const Vec3f q = a.mesh.vertices[size_t((*m_hover_edge)[1])].cast<float>();
            if (p.allFinite() && q.allFinite()) {
                line_data.add_vertex(p);
                line_data.add_vertex(q);
                line_data.add_line(0, 1);
                m_pick_hover_lines.init_from(std::move(line_data));
            }
        }
    }
}

void GLGizmoHoleManager::render_datum_triad() const
{
    if (!m_target || !m_target->mesh)
        return;
    const ModelVolume *vol = current_volume();
    const ED::VolumeDatum eff = ED::effective_datum(
        vol ? vol->engineering_datum : ED::VolumeDatum{}, m_target->mesh->its);

    const Camera &camera = wxGetApp().plater()->get_camera();
    const Matrix4d pv = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const auto &vp = camera.get_viewport();
    const float scaling = m_imgui->get_style_scaling();
    ImDrawList *draw = ImGui::GetBackgroundDrawList();
    if (!draw)
        return;

    const Vec3d world_origin = m_target->world_pose * eff.origin;
    const Eigen::Matrix3d &L = m_target->world_pose.linear();
    const double axis_len = std::max(1.0, 28.0 * camera.get_inv_zoom());
    const auto norm_dir = [](const Vec3d &v, const Vec3d &fallback) {
        const double n = v.norm();
        return n > 1e-12 ? Vec3d(v / n) : fallback;
    };
    const std::array<Vec3d, 3> world_axes = {
        norm_dir(L * eff.x_axis, Vec3d::UnitX()),
        norm_dir(L * eff.y_axis(), Vec3d::UnitY()),
        norm_dir(L * eff.z_axis, Vec3d::UnitZ())
    };
    const std::array<ImU32, 3> colors = {
        IM_COL32(238, 72, 64, 255),
        IM_COL32(72, 205, 86, 255),
        IM_COL32(76, 146, 248, 255)
    };
    const std::array<const char *, 3> names = { "X", "Y", "Z" };

    const auto sp_o = project_world_to_screen(world_origin, pv, vp);
    if (!sp_o)
        return;

    const ImVec2 vp_min{float(vp[0]), float(vp[1])};
    const ImVec2 vp_max{vp_min.x + float(vp[2]), vp_min.y + float(vp[3])};
    draw->PushClipRect(vp_min, vp_max, true);

    for (size_t ax = 0; ax < 3; ++ax) {
        const auto sp_end = project_world_to_screen(world_origin + axis_len * world_axes[ax], pv, vp);
        if (!sp_end)
            continue;
        const ImVec2 d = *sp_end - *sp_o;
        const float len = std::sqrt(d.x * d.x + d.y * d.y);
        if (len < 2.0f)
            continue;
        const ImVec2 dir(d.x / len, d.y / len);
        const ImVec2 perp(-dir.y, dir.x);
        const ImVec2 tip = *sp_end;
        const float head_len = std::min(len * 0.4f, 10.0f * scaling);
        const float head_w   = 4.5f * scaling;
        const ImVec2 base = tip - dir * head_len;

        draw->AddLine(*sp_o, base, IM_COL32(14, 18, 24, 220), 4.6f * scaling);
        draw->AddLine(*sp_o, base, colors[ax], 2.6f * scaling);
        draw->AddTriangleFilled(tip, base + perp * head_w, base - perp * head_w, IM_COL32(14, 18, 24, 220));
        draw->AddTriangleFilled(tip, base + perp * (head_w * 0.78f), base - perp * (head_w * 0.78f), colors[ax]);

        const ImVec2 lbl_pos = tip + dir * (6.0f * scaling) - ImVec2(4.0f * scaling, 6.0f * scaling);
        draw->AddText(lbl_pos + ImVec2(1.f, 1.f), IM_COL32(12, 16, 22, 230), names[ax]);
        draw->AddText(lbl_pos, colors[ax], names[ax]);
    }

    draw->AddCircleFilled(*sp_o, 4.5f * scaling, IM_COL32(14, 18, 24, 230));
    draw->AddCircleFilled(*sp_o, 3.0f * scaling, IM_COL32(255, 255, 255, 255));

    const std::string badge = eff.is_custom ? _u8L("Custom datum") : _u8L("Default datum");
    const ImVec2 b_sz = ImGui::CalcTextSize(badge.c_str());
    const float pad_x = 5.0f * scaling, pad_y = 2.0f * scaling;
    const ImVec2 b_min(
        std::clamp(sp_o->x + 8.0f * scaling, vp_min.x, std::max(vp_min.x, vp_max.x - b_sz.x - 2.f * pad_x)),
        std::clamp(sp_o->y + 8.0f * scaling, vp_min.y, std::max(vp_min.y, vp_max.y - b_sz.y - 2.f * pad_y)));
    const ImVec2 b_max(b_min.x + b_sz.x + 2.f * pad_x, b_min.y + b_sz.y + 2.f * pad_y);
    const ImU32 b_border = eff.is_custom ? IM_COL32(24, 215, 225, 230) : IM_COL32(255, 198, 40, 230);
    draw->AddRectFilled(b_min, b_max, IM_COL32(18, 26, 36, 215), 3.0f * scaling);
    draw->AddRect(b_min, b_max, b_border, 3.0f * scaling, 0, 1.0f * scaling);
    draw->AddText(ImVec2(b_min.x + pad_x, b_min.y + pad_y), IM_COL32(240, 246, 252, 255), badge.c_str());

    draw->PopClipRect();
}

void GLGizmoHoleManager::render_hole_pills(int active_hover) const
{
    if (!m_show_3d_pills || !m_target || m_entries.empty())
        return;

    const Camera &camera = wxGetApp().plater()->get_camera();
    const Matrix4d pv = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const auto &vp = camera.get_viewport();
    const float scaling = m_imgui->get_style_scaling();
    ImDrawList *draw = ImGui::GetBackgroundDrawList();
    if (!draw)
        return;

    const bool use_inches = wxGetApp().app_config->get_bool("use_inches");
    const double scale = use_inches ? ObjectManipulation::mm_to_in : 1.0;

    const ImVec2 corner{float(vp[0]), float(vp[1])};
    const ImVec2 limit{corner.x + float(vp[2]), corner.y + float(vp[3])};
    const float pad_x = 5.0f * scaling;
    const float pad_y = 2.5f * scaling;
    std::vector<ImRect> placed;
    draw->PushClipRect(corner, limit, true);

    for (size_t i = 0; i < m_entries.size(); ++i) {
        const HT::HoleEntry &e = m_entries[i];
        if (e.status == HT::HoleChangeStatus::Missing || !entry_passes_filters(i))
            continue;

        const Vec3d wc = m_target->world_pose * e.local_center;
        const auto sp = project_world_to_screen(wc, pv, vp);
        if (!sp)
            continue;

        char label[64];
        std::snprintf(label, sizeof(label), "%s  Ø%.*f", e.id.c_str(), use_inches ? 3 : 2, e.primary_diameter * scale);
        const ImVec2 ts = ImGui::CalcTextSize(label);
        const float box_w = ts.x + 2.0f * pad_x;
        const float box_h = ts.y + 2.0f * pad_y;
        const float base_x = std::clamp(sp->x - 0.5f * box_w, corner.x, std::max(corner.x, limit.x - box_w));
        const float base_y = std::clamp(sp->y - box_h - 6.0f * scaling, corner.y, std::max(corner.y, limit.y - box_h));
        ImRect chosen(ImVec2(base_x, base_y), ImVec2(base_x + box_w, base_y + box_h));
        const float step_y = box_h + 3.0f * scaling;
        for (int attempt = 0; attempt < 16; ++attempt) {
            const int ring = (attempt + 1) / 2;
            const float dy = (attempt == 0) ? 0.f : ((attempt & 1) ? -float(ring) * step_y : float(ring) * step_y);
            const float cy = std::clamp(base_y + dy, corner.y, std::max(corner.y, limit.y - box_h));
            const ImRect cand(ImVec2(base_x, cy), ImVec2(base_x + box_w, cy + box_h));
            if (std::none_of(placed.begin(), placed.end(), [&](const ImRect &used) { return used.Overlaps(cand); })) {
                chosen = cand;
                break;
            }
        }
        placed.push_back(chosen);

        const bool is_sel = (int(i) == m_selected_hole_idx) ||
            (m_pick_mode == DatumPickMode::XAxisTwoHoles && int(i) == m_two_hole_first_idx);
        const bool is_hov = (int(i) == active_hover);

        ImU32 border = IM_COL32(130, 195, 225, 230);
        ImU32 bg     = IM_COL32(20, 28, 38, 215);
        ImU32 txt    = IM_COL32(235, 245, 255, 255);
        if (is_sel) {
            border = IM_COL32(24, 215, 225, 255);
            bg     = IM_COL32(16, 48, 58, 240);
        } else if (is_hov) {
            border = IM_COL32(255, 198, 40, 255);
            bg     = IM_COL32(58, 44, 12, 235);
            txt    = IM_COL32(255, 240, 180, 255);
        } else if (e.status == HT::HoleChangeStatus::NeedsReview) {
            border = IM_COL32(255, 120, 56, 240);
        } else if (e.status == HT::HoleChangeStatus::Modified) {
            border = IM_COL32(255, 210, 60, 235);
        } else if (e.status == HT::HoleChangeStatus::Added) {
            border = IM_COL32(85, 220, 120, 235);
        }

        draw->AddCircleFilled(*sp, 2.8f * scaling, border);
        draw->AddRectFilled(chosen.Min, chosen.Max, bg, 3.5f * scaling);
        draw->AddRect(chosen.Min, chosen.Max, border, 3.5f * scaling, 0, (is_sel || is_hov) ? 1.8f * scaling : 1.1f * scaling);
        draw->AddText(ImVec2(chosen.Min.x + pad_x, chosen.Min.y + pad_y), txt, label);
    }

    draw->PopClipRect();
}

void GLGizmoHoleManager::on_render()
{
    poll();
    if (!m_target || !m_target->mesh)
        return;

    const int active_hover = (m_hover_table_hole_idx >= 0) ? m_hover_table_hole_idx : m_hover_3d_hole_idx;
    update_highlight_models();

    const Camera &camera = wxGetApp().plater()->get_camera();
    if (GLShaderProgram *flat = wxGetApp().get_shader("flat")) {
        const bool depth  = ::glIsEnabled(GL_DEPTH_TEST);
        const bool blend  = ::glIsEnabled(GL_BLEND);
        const bool cull   = ::glIsEnabled(GL_CULL_FACE);
        const bool offset = ::glIsEnabled(GL_POLYGON_OFFSET_FILL);
        GLfloat factor = 0.f, units = 0.f;
        GLboolean depth_write = GL_TRUE;
        glsafe(::glGetFloatv(GL_POLYGON_OFFSET_FACTOR, &factor));
        glsafe(::glGetFloatv(GL_POLYGON_OFFSET_UNITS, &units));
        glsafe(::glGetBooleanv(GL_DEPTH_WRITEMASK, &depth_write));

        glsafe(::glEnable(GL_DEPTH_TEST));
        glsafe(::glEnable(GL_BLEND));
        glsafe(::glDisable(GL_CULL_FACE));
        glsafe(::glEnable(GL_POLYGON_OFFSET_FILL));
        glsafe(::glPolygonOffset(-1.5f, -1.5f));
        glsafe(::glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA));
        glsafe(::glDepthMask(GL_FALSE));

        flat->start_using();
        flat->set_uniform("projection_matrix", camera.get_projection_matrix());

        const Transform3d world_view = camera.get_view_matrix() * m_target->world_pose;
        flat->set_uniform("view_model_matrix", world_view);
        if (m_hover_fill.is_initialized()) {
            m_hover_fill.set_color(ColorRGBA(1.f, .78f, .15f, .46f));
            m_hover_fill.render();
        }
        if (m_selected_fill.is_initialized()) {
            m_selected_fill.set_color(ColorRGBA(.05f, .93f, 1.f, .52f));
            m_selected_fill.render();
        }

        if (m_analysis && m_pick_hover_fill.is_initialized()) {
            const auto &a = *m_analysis->geometry;
            Transform3d work_pose = Transform3d::Identity();
            work_pose.linear() = m_target->world_pose.linear() * a.from_work;
            work_pose.translation() = m_target->world_pose * a.local_origin;
            flat->set_uniform("view_model_matrix", camera.get_view_matrix() * work_pose);
            m_pick_hover_fill.set_color(ColorRGBA(1.f, .82f, .20f, .35f));
            m_pick_hover_fill.render();
        }
        flat->stop_using();

        if (m_analysis && m_pick_hover_lines.is_initialized()) {
            GLShaderProgram *thick = wxGetApp().get_shader("dashed_thick_lines");
            GLShaderProgram *lshader = thick ? thick : flat;
            const auto &a = *m_analysis->geometry;
            Transform3d work_pose = Transform3d::Identity();
            work_pose.linear() = m_target->world_pose.linear() * a.from_work;
            work_pose.translation() = m_target->world_pose * a.local_origin - .04 * camera.get_inv_zoom() * camera.get_dir_forward();
            lshader->start_using();
            lshader->set_uniform("projection_matrix", camera.get_projection_matrix());
            lshader->set_uniform("view_model_matrix", camera.get_view_matrix() * work_pose);
            if (thick) {
                const auto &vp = camera.get_viewport();
                lshader->set_uniform("viewport_size", Vec2d(vp[2], vp[3]));
                lshader->set_uniform("dash_size", 1.f);
                lshader->set_uniform("gap_size", 0.f);
                lshader->set_uniform("width", 5.f * m_imgui->get_style_scaling());
            }
            m_pick_hover_lines.set_color(ColorRGBA(.05f, .93f, 1.f, 1.f));
            m_pick_hover_lines.render();
            lshader->stop_using();
        }

        glsafe(::glDepthMask(depth_write));
        glsafe(::glPolygonOffset(factor, units));
        if (!offset) glsafe(::glDisable(GL_POLYGON_OFFSET_FILL));
        if (cull)    glsafe(::glEnable(GL_CULL_FACE));
        if (!blend)  glsafe(::glDisable(GL_BLEND));
        if (!depth)  glsafe(::glDisable(GL_DEPTH_TEST));
    }

    if (m_hover_point_local) {
        const Matrix4d pv = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
        if (const auto sp = project_world_to_screen(m_target->world_pose * *m_hover_point_local, pv, camera.get_viewport())) {
            ImDrawList *draw = ImGui::GetBackgroundDrawList();
            const float r = 7.0f * m_imgui->get_style_scaling();
            draw->AddQuad(*sp + ImVec2(0, -r), *sp + ImVec2(r, 0), *sp + ImVec2(0, r), *sp + ImVec2(-r, 0), IM_COL32(16, 20, 26, 240), 4.f);
            draw->AddQuad(*sp + ImVec2(0, -r), *sp + ImVec2(r, 0), *sp + ImVec2(0, r), *sp + ImVec2(-r, 0), IM_COL32(255, 215, 48, 255), 2.f);
        }
    }

    render_datum_triad();
    render_hole_pills(active_hover);
}

void GLGizmoHoleManager::render_hole_table(const char *table_id, int &hovered_row_out)
{
    const bool use_inches = wxGetApp().app_config->get_bool("use_inches");
    const double scale = use_inches ? ObjectManipulation::mm_to_in : 1.0;
    const char *unit = use_inches ? "in" : "mm";
    const float sc = m_imgui->get_style_scaling();

    const int precision = use_inches ? 4 : 3;
    constexpr int ncols = 11;
    const ImGuiTableFlags tflags = ImGuiTableFlags_Borders | ImGuiTableFlags_RowBg | ImGuiTableFlags_Resizable |
                                   ImGuiTableFlags_ScrollX | ImGuiTableFlags_ScrollY | ImGuiTableFlags_Sortable;
    const float avail_h = ImGui::GetContentRegionAvail().y;
    const float table_h = std::max(180.f * sc, avail_h);
    if (!ImGui::BeginTable(table_id, ncols, tflags, ImVec2(0.0f, table_h)))
        return;

    ImGui::TableSetupScrollFreeze(1, 1);
    auto column = [sc](const std::string &label, float width, ImGuiTableColumnFlags extra = 0, ImGuiID uid = 0) {
        ImGui::TableSetupColumn(label.c_str(), ImGuiTableColumnFlags_WidthFixed | extra, width * sc, uid);
    };
    column(_u8L("ID"), 68, ImGuiTableColumnFlags_DefaultSort, 0);
    column(_u8L("Face"), 116, 0, 1);
    column(_u8L("Type"), 86, 0, 2);
    column(_u8L("Bore diameter") + " (" + unit + ")", 96, 0, 3);
    column(_u8L("Total depth") + " (" + unit + ")", 92, 0, 4);
    column(_u8L("Recesses and edge finishes") + " (" + unit + ")", 280, ImGuiTableColumnFlags_NoSort, 5);
    column(_u8L("X / Y / Z") + " (" + unit + ")", 196, 0, 6);
    column(_u8L("Tilt (°)"), 66, 0, 7);
    column(_u8L("Source"), 154, ImGuiTableColumnFlags_NoSort, 8);
    column(_u8L("Status"), 80, 0, 9);
    column(_u8L("Action"), 120, ImGuiTableColumnFlags_NoSort, 10);
    ImGui::TableHeadersRow();

    std::vector<size_t> visible;
    visible.reserve(m_entries.size());
    for (size_t i = 0; i < m_entries.size(); ++i)
        if (entry_passes_filters(i))
            visible.push_back(i);

    if (ImGuiTableSortSpecs *sorts = ImGui::TableGetSortSpecs()) {
        if (sorts->SpecsCount > 0) {
            const ImGuiTableColumnSortSpecs &spec = sorts->Specs[0];
            const bool desc = (spec.SortDirection == ImGuiSortDirection_Descending);
            std::stable_sort(visible.begin(), visible.end(), [&](size_t ia, size_t ib) {
                const HT::HoleEntry &a = m_entries[ia];
                const HT::HoleEntry &b = m_entries[ib];
                int cmp = 0;
                switch (spec.ColumnUserID) {
                case 0: {
                    const auto ka = parse_natural_hole_id(a.id);
                    const auto kb = parse_natural_hole_id(b.id);
                    cmp = (ka < kb) ? -1 : ((kb < ka) ? 1 : 0);
                    break;
                }
                case 1: {
                    const bool da = ia < m_faces.size() && m_faces[ia].is_datum_face;
                    const bool db = ib < m_faces.size() && m_faces[ib].is_datum_face;
                    const std::string fa = ia < m_faces.size() ? m_faces[ia].key : std::string{};
                    const std::string fb = ib < m_faces.size() ? m_faces[ib].key : std::string{};
                    const auto ka = std::make_tuple(!da, fa, parse_natural_hole_id(a.id));
                    const auto kb = std::make_tuple(!db, fb, parse_natural_hole_id(b.id));
                    cmp = (ka < kb) ? -1 : ((kb < ka) ? 1 : 0);
                    break;
                }
                case 2:
                    cmp = (int(a.type) < int(b.type)) ? -1 : ((int(b.type) < int(a.type)) ? 1 : 0);
                    break;
                case 3:
                    cmp = (a.primary_diameter < b.primary_diameter) ? -1 : ((b.primary_diameter < a.primary_diameter) ? 1 : 0);
                    break;
                case 4:
                    cmp = (a.total_depth < b.total_depth) ? -1 : ((b.total_depth < a.total_depth) ? 1 : 0);
                    break;
                case 6: {
                    const auto ka = std::make_tuple(a.datum_pos.x(), a.datum_pos.y(), a.datum_pos.z());
                    const auto kb = std::make_tuple(b.datum_pos.x(), b.datum_pos.y(), b.datum_pos.z());
                    cmp = (ka < kb) ? -1 : ((kb < ka) ? 1 : 0);
                    break;
                }
                case 7:
                    cmp = (a.tilt_deg < b.tilt_deg) ? -1 : ((b.tilt_deg < a.tilt_deg) ? 1 : 0);
                    break;
                case 9:
                    cmp = (int(a.status) < int(b.status)) ? -1 : ((int(b.status) < int(a.status)) ? 1 : 0);
                    break;
                default:
                    break;
                }
                if (cmp == 0) {
                    const auto ka = parse_natural_hole_id(a.id);
                    const auto kb = parse_natural_hole_id(b.id);
                    cmp = (ka < kb) ? -1 : ((kb < ka) ? 1 : 0);
                }
                return desc ? (cmp > 0) : (cmp < 0);
            });
        }
        sorts->SpecsDirty = false;
    }

    for (size_t i : visible) {
        const HT::HoleEntry &e = m_entries[i];

        ImGui::PushID(int(i));
        ImGui::TableNextRow();

        const bool is_sel = (int(i) == m_selected_hole_idx);
        const bool is_3d_hover = (int(i) == m_hover_3d_hole_idx);
        if (is_sel)
            ImGui::TableSetBgColor(ImGuiTableBgTarget_RowBg0, IM_COL32(22, 86, 104, 150));
        else if (is_3d_hover)
            ImGui::TableSetBgColor(ImGuiTableBgTarget_RowBg0, IM_COL32(102, 78, 22, 140));

        if (m_scroll_to_selected && is_sel) {
            ImGui::SetScrollHereY();
            m_scroll_to_selected = false;
        }

        const auto &dims = m_dimensions[i];
        const bool has_stages = !dims.sections.empty();
        const bool is_expanded = has_stages && (m_expanded_ids.count(e.id) > 0);

        int c = 0;
        ImGui::TableSetColumnIndex(c++);
        if (has_stages) {
            if (ImGui::SmallButton(is_expanded ? "-" : "+")) {
                if (is_expanded)
                    m_expanded_ids.erase(e.id);
                else
                    m_expanded_ids.insert(e.id);
            }
            ImGui::SameLine();
        }
        if (ImGui::Selectable(e.id.c_str(), is_sel, ImGuiSelectableFlags_SpanAllColumns | ImGuiSelectableFlags_AllowItemOverlap)) {
            m_selected_hole_idx = int(i);
            m_highlight_dirty   = true;
            set_dirty();
        }
        if (ImGui::IsItemHovered())
            hovered_row_out = int(i);
        if (e.status == HT::HoleChangeStatus::NeedsReview && !e.review_note.empty() && ImGui::IsItemHovered())
            ImGui::SetTooltip("%s", e.review_note.c_str());

        ImGui::TableSetColumnIndex(c++);
        if (i < m_faces.size())
            ImGuiPureWrap::text_colored(face_badge_color(m_faces[i]), ui_face_label(m_faces[i]));
        else
            ImGuiPureWrap::text(e.is_tilted ? _u8L("Angled") : _u8L("Datum (±Z)"));

        ImGui::TableSetColumnIndex(c++);
        ImGuiPureWrap::text(ui_hole_type(e.type));
        if (has_stages && e.type != HT::HoleTypeKind::Blind && e.type != HT::HoleTypeKind::Through)
            ImGuiPureWrap::text(dims.blind ? _u8L("Blind") : _u8L("Through"));
        ImGui::TableSetColumnIndex(c++);
        ImGui::Text("Ø%.*f", precision, e.primary_diameter * scale);
        ImGui::TableSetColumnIndex(c++);
        ImGui::Text("%.*f", precision, e.total_depth * scale);
        ImGui::TableSetColumnIndex(c++);
        render_profile_summary(dims, scale, precision);
        ImGui::TableSetColumnIndex(c++);
        const int xyz_dec = use_inches ? 3 : 2;
        ImGui::Text("%.*f / %.*f / %.*f",
            xyz_dec, e.datum_pos.x() * scale,
            xyz_dec, e.datum_pos.y() * scale,
            xyz_dec, e.datum_pos.z() * scale);

        ImGui::TableSetColumnIndex(c++);
        ImGui::Text("%.2f", e.tilt_deg);

        ImGui::TableSetColumnIndex(c++);
        ImGuiPureWrap::text(ui_provenance(e.provenance, use_inches));

        ImGui::TableSetColumnIndex(c++);
        ImGuiPureWrap::text_colored(status_color(e.status), ui_hole_status(e.status));

        ImGui::TableSetColumnIndex(c++);
        const bool can_jump = m_target && m_target->can_hole_edit &&
            e.status != HT::HoleChangeStatus::Missing && e.pick_wall_face >= 0;
        m_imgui->disabled_begin(!can_jump);
        if (ImGui::SmallButton(_u8L("Go to Hole Edit").c_str()) && can_jump) {
            const uint64_t uid   = m_target->volume_uid;
            const Vec3d wc       = m_target->world_pose * e.local_center;
            const Vec3d wa       = (m_target->world_pose.linear() * e.local_axis).normalized();
            const double radius  = 0.5 * e.primary_diameter;
            const int wall       = e.pick_wall_face;
            wxGetApp().CallAfter([canvas = &m_parent, uid, wc, wa, radius, wall] {
                if (!wxGetApp().plater() || wxGetApp().plater()->canvas3D() != canvas)
                    return;
                auto &mgr = canvas->get_gizmos_manager();
                if (mgr.get_current_type() == GLGizmosManager::HoleManager && mgr.open_gizmo(GLGizmosManager::HoleEdit)) {
                    if (auto *fe = dynamic_cast<GLGizmoFaceEdit*>(mgr.get_current()))
                        fe->select_measured_rim(uid, wc, wa, radius, wall);
                }
            });
        }
        if (ImGui::IsItemHovered())
            hovered_row_out = int(i);
        m_imgui->disabled_end();

        if (is_expanded) {
            unsigned index = 0;
            for (const auto &s : dims.sections) {
                ImGui::TableNextRow();
                ImGui::TableSetBgColor(ImGuiTableBgTarget_RowBg0, IM_COL32(34, 40, 48, 130));
                ImGui::TableSetColumnIndex(0);
                ImGui::Text("  S%u", ++index);
                ImGui::TableSetColumnIndex(1);
                ImGuiPureWrap::text(s.side == HT::SectionSide::Entrance ? _u8L("Entrance") :
                                    s.side == HT::SectionSide::Exit ? _u8L("Exit rim") : _u8L("Internal"));
                ImGui::TableSetColumnIndex(2);
                ImGuiPureWrap::text(ui_stage_kind(s.kind));
                ImGui::TableSetColumnIndex(3);
                ImGui::Text("Ø%.*f", precision, s.d_start * scale);
                if (s.kind != HT::SectionKind::Bottom && std::abs(s.d_start - s.d_end) > 1e-5)
                    ImGui::Text("-> Ø%.*f", precision, s.d_end * scale);
                ImGui::TableSetColumnIndex(4);
                ImGui::Text("%.*f", precision, s.start * scale);
                if (s.length > 0.)
                    ImGui::Text("-> %.*f", precision, (s.start + s.length) * scale);
                ImGui::TableSetColumnIndex(5);
                if (s.length > 0.)
                    ImGui::Text("%s %.*f", _u8L("Axial length").c_str(), precision, s.length * scale);
                if (s.radius > 0.)
                    ImGui::Text("R%.*f", precision, s.radius * scale);
                if (s.half_angle_deg > 0.) {
                    ImGui::Text("%s %.*f", _u8L("Radial width").c_str(), precision, 0.5 * std::abs(s.d_end - s.d_start) * scale);
                    ImGui::Text("%s %.2f° / %s %.2f°", _u8L("Half angle").c_str(), s.half_angle_deg,
                                _u8L("Included angle").c_str(), 2. * s.half_angle_deg);
                }
            }
        }
        ImGui::PopID();
    }

    ImGui::EndTable();
}

void GLGizmoHoleManager::trigger_export_csv()
{
    if (!m_target)
        return;
    std::vector<HT::HoleEntry> snapshot = m_entries;
    std::vector<HT::FaceGroupInfo> face_snapshot = m_faces;
    std::string default_name = m_target->volume_name;
    if (default_name.empty())
        default_name = "holes";
    wxGetApp().CallAfter([canvas = &m_parent, snapshot = std::move(snapshot), face_snapshot = std::move(face_snapshot), default_name]() {
        Plater *plater = wxGetApp().plater();
        if (!plater)
            return;
        wxFileDialog dlg(plater,
            _L("Export Hole Table as CSV"),
            wxEmptyString,
            wxString::FromUTF8((default_name + "_holes.csv").c_str()),
            _L("CSV files (*.csv)|*.csv"),
            wxFD_SAVE | wxFD_OVERWRITE_PROMPT);
        if (dlg.ShowModal() != wxID_OK)
            return;
        const std::string path_utf8 = dlg.GetPath().ToUTF8().data();
        const std::string csv = HT::format_csv_bilingual_utf8(snapshot, face_snapshot);
        boost::nowide::ofstream ofs(path_utf8, std::ios::binary | std::ios::trunc);
        const bool ok = ofs.is_open() && ofs.write(csv.data(), static_cast<std::streamsize>(csv.size())).good();
        if (canvas && canvas->get_gizmos_manager().get_current_type() == GLGizmosManager::HoleManager) {
            if (auto *hm = dynamic_cast<GLGizmoHoleManager*>(canvas->get_gizmos_manager().get_current()))
                hm->m_status_msg = ok ? _u8L("Hole table exported to CSV.") : _u8L("Failed to export CSV file.");
        }
    });
}

void GLGizmoHoleManager::on_render_input_window(float x, float y, float bottom_limit)
{
    poll();

    const float sc = m_imgui->get_style_scaling();
    ImGui::SetNextWindowPos(ImVec2(x + 12.0f * sc, std::max(12.0f * sc, std::min(y, bottom_limit - 360.0f * sc))), ImGuiCond_FirstUseEver);
    ImGui::SetNextWindowSize(ImVec2(std::min(1120.f * sc, ImGui::GetIO().DisplaySize.x - x - 24.f * sc),
                                   560.f * sc), ImGuiCond_FirstUseEver);

    bool open = true;
    ImGuiPureWrap::begin(get_name(false), &open, ImGuiWindowFlags_NoCollapse);
    if (!open) {
        ImGuiPureWrap::end();
        wxGetApp().CallAfter([canvas = &m_parent] {
            if (!wxGetApp().plater() || wxGetApp().plater()->canvas3D() != canvas)
                return;
            auto &mgr = canvas->get_gizmos_manager();
            if (mgr.get_current_type() == GLGizmosManager::HoleManager)
                mgr.open_gizmo(GLGizmosManager::HoleManager);
        });
        return;
    }

    if (!m_target || !m_target->mesh) {
        ImGuiPureWrap::text_wrapped(_u8L("Select a model part to inspect its engineering datum and hole table."), 500.0f * sc);
        ImGuiPureWrap::end();
        return;
    }

    const bool use_inches = wxGetApp().app_config->get_bool("use_inches");
    const double scale = use_inches ? ObjectManipulation::mm_to_in : 1.0;
    const char *unit = use_inches ? "in" : "mm";

    ModelVolume *vol = current_volume();
    const ED::VolumeDatum datum = ED::effective_datum(
        vol ? vol->engineering_datum : ED::VolumeDatum{}, m_target->mesh->its);

    // 1. Engineering Datum Section
    ImGuiPureWrap::text_colored(datum.is_custom ? ImVec4(0.15f, 0.90f, 0.95f, 1.0f) : ImVec4(1.0f, 0.80f, 0.28f, 1.0f),
        datum.is_custom ? _u8L("Custom datum") : _u8L("Default datum (customizable)"));
    ImGui::SameLine();
    ImGui::Text("  |  %s: (%.2f, %.2f, %.2f) %s",
        _u8L("Origin").c_str(), datum.origin.x() * scale, datum.origin.y() * scale, datum.origin.z() * scale, unit);

    if (m_anisotropic_scale) {
        ImGuiPureWrap::text_colored(ImVec4(1.0f, 0.45f, 0.28f, 1.0f),
            _u8L("Non-uniform scaling active; orthogonal datum & circularity distorted."));
    }

    auto mode_btn = [&](const std::string &lbl, DatumPickMode mode, const std::string &hint) {
        const bool active = (m_pick_mode == mode);
        if (active)
            ImGui::PushStyleColor(ImGuiCol_Button, ImVec4(0.16f, 0.56f, 0.68f, 1.0f));
        if (ImGui::Button(lbl.c_str())) {
            m_pick_mode          = active ? DatumPickMode::None : mode;
            m_two_hole_first_idx = -1;
            m_hover_patch.reset();
            m_hover_edge.reset();
            m_hover_point_local.reset();
            m_highlight_dirty    = true;
            m_status_msg         = active ? std::string{} : hint;
        }
        if (active)
            ImGui::PopStyleColor();
    };

    const bool ready_analysis = (m_analysis != nullptr);
    m_imgui->disabled_begin(!ready_analysis);
    mode_btn(_u8L("Pick datum plane (+Z)"), DatumPickMode::PlaneZ, _u8L("Click a planar face to set datum +Z."));
    m_imgui->disabled_end();
    ImGui::SameLine();
    mode_btn(_u8L("Origin: Hole center"), DatumPickMode::OriginHoleCenter, _u8L("Click a hole to set datum origin."));
    ImGui::SameLine();
    mode_btn(_u8L("Origin: Mesh vertex"), DatumPickMode::OriginMeshVertex, _u8L("Click a mesh vertex to set datum origin."));
    ImGui::SameLine();
    m_imgui->disabled_begin(!ready_analysis);
    mode_btn(_u8L("Origin: Plane corner"), DatumPickMode::OriginPlaneCorner, _u8L("Click a face corner to set datum origin."));
    m_imgui->disabled_end();

    m_imgui->disabled_begin(!ready_analysis);
    mode_btn(_u8L("+X: Straight edge"), DatumPickMode::XAxisStraightEdge, _u8L("Click a straight edge to align +X."));
    m_imgui->disabled_end();
    ImGui::SameLine();
    mode_btn(_u8L("+X: Two holes"), DatumPickMode::XAxisTwoHoles, _u8L("Click first hole center for +X direction."));
    ImGui::SameLine();
    if (ImGui::Button(_u8L("+X: Principal axis").c_str()))
        apply_principal_x_axis();

    if (ImGui::Button(_u8L("Flip +Z").c_str())) {
        apply_datum_edit([](ED::VolumeDatum &d) {
            d.is_custom = true;
            d.flip_z();
        });
        m_status_msg = _u8L("Datum +Z flipped.");
    }
    ImGui::SameLine();
    if (ImGui::Button(_u8L("Flip +X").c_str())) {
        apply_datum_edit([](ED::VolumeDatum &d) {
            d.is_custom = true;
            d.flip_x();
        });
        m_status_msg = _u8L("Datum +X flipped.");
    }
    ImGui::SameLine();
    if (ImGui::Button(_u8L("Reverse +Y").c_str())) {
        apply_datum_edit([](ED::VolumeDatum &d) {
            d.is_custom = true;
            d.reverse_y();
        });
        m_status_msg = _u8L("Datum +Y reversed (right-hand rule preserved).");
    }
    ImGui::SameLine();
    m_imgui->disabled_begin(!datum.is_custom);
    if (ImGui::Button(_u8L("Reset to default datum").c_str())) {
        apply_datum_edit([](ED::VolumeDatum &d) {
            d = ED::VolumeDatum{};
        });
        m_pick_mode          = DatumPickMode::None;
        m_two_hole_first_idx = -1;
        m_status_msg         = _u8L("Restored default datum.");
    }
    m_imgui->disabled_end();
    ImGui::SameLine();
    m_imgui->disabled_begin(m_entries.empty() || m_worker.valid());
    if (ImGui::Button(_u8L("Renumber by datum").c_str()))
        renumber_holes_for_datum();
    m_imgui->disabled_end();
    if (m_pick_mode != DatumPickMode::None) {
        ImGui::SameLine();
        if (ImGui::Button(_u8L("Cancel pick").c_str())) {
            m_pick_mode          = DatumPickMode::None;
            m_two_hole_first_idx = -1;
            m_status_msg.clear();
        }
    }

    if (!m_status_msg.empty())
        ImGuiPureWrap::text_colored(ImVec4(0.40f, 0.92f, 0.96f, 1.0f), m_status_msg);

    ImGui::Separator();

    // 2. Filter & Toolbar Row
    {
        auto render_combo = [](const char *id, const std::vector<std::string> &items, int &sel, float width) {
            if (sel < 0 || sel >= int(items.size()))
                sel = 0;
            ImGui::SetNextItemWidth(width);
            if (ImGui::BeginCombo(id, items[size_t(sel)].c_str())) {
                for (int i = 0; i < int(items.size()); ++i) {
                    if (ImGui::Selectable(items[size_t(i)].c_str(), i == sel))
                        sel = i;
                }
                ImGui::EndCombo();
            }
        };

        std::vector<std::string> face_items = { _u8L("All faces") };
        for (const auto &[fkey, flbl] : m_face_options)
            face_items.push_back(flbl);
        const int prev_face = m_filter_face_idx;
        render_combo("##hm_filter_face", face_items, m_filter_face_idx, 145.0f * sc);
        if (m_filter_face_idx != prev_face)
            set_dirty();
        ImGui::SameLine();

        std::vector<std::string> diam_items = { _u8L("All diameters") };
        for (double d : m_diam_options)
            diam_items.push_back("Ø" + format_fixed(d * scale, use_inches ? 3 : 2) + " " + unit);
        const int prev_diam = m_filter_diam_idx;
        render_combo("##hm_filter_diam", diam_items, m_filter_diam_idx, 125.0f * sc);
        if (m_filter_diam_idx != prev_diam)
            set_dirty();
        ImGui::SameLine();

        const std::vector<std::string> type_items = {
            _u8L("All types"), _u8L("Through"), _u8L("Blind"),
            _u8L("Counterbore"), _u8L("Countersink"), _u8L("Stepped")
        };
        const int prev_type = m_filter_type_idx;
        render_combo("##hm_filter_type", type_items, m_filter_type_idx, 110.0f * sc);
        if (m_filter_type_idx != prev_type)
            set_dirty();
        ImGui::SameLine();

        const std::vector<std::string> status_items = {
            _u8L("All statuses"), _u8L("Normal"), _u8L("Modified"),
            _u8L("Missing"), _u8L("Added"), _u8L("Needs Review")
        };
        const int prev_status = m_filter_status_idx;
        render_combo("##hm_filter_status", status_items, m_filter_status_idx, 110.0f * sc);
        if (m_filter_status_idx != prev_status)
            set_dirty();
        if (m_filter_face_idx > 0 || m_filter_diam_idx > 0 || m_filter_type_idx > 0 || m_filter_status_idx > 0) {
            ImGui::SameLine();
            if (ImGui::Button(_u8L("Reset filters").c_str())) {
                m_filter_face_idx = m_filter_diam_idx = m_filter_type_idx = m_filter_status_idx = 0;
                set_dirty();
            }
        }
        ImGui::SameLine();

        if (ImGui::Checkbox(_u8L("Show 3D hole ID pills").c_str(), &m_show_3d_pills))
            set_dirty();
        ImGui::SameLine();

        m_imgui->disabled_begin(m_worker.valid());
        if (ImGui::Button(_u8L("Refresh").c_str()))
            start_extraction(false);
        m_imgui->disabled_end();
        ImGui::SameLine();

        m_imgui->disabled_begin(m_entries.empty());
        if (ImGui::Button(_u8L("Export CSV").c_str()))
            trigger_export_csv();
        m_imgui->disabled_end();
    }

    if (m_worker.valid()) {
        ImGuiPureWrap::text(_u8L("Analyzing holes..."));
        ImGuiPureWrap::end();
        return;
    }
    if (m_analysis_failed) {
        ImGuiPureWrap::text_colored(ImVec4(1.0f, 0.45f, 0.35f, 1.0f),
            _u8L("Hole recognition requires a valid closed solid mesh."));
        ImGuiPureWrap::end();
        return;
    }
    if (!m_target->can_hole_edit) {
        ImGuiPureWrap::text_colored(ImVec4(0.85f, 0.78f, 0.50f, 1.0f),
            _u8L("Multi-volume/multi-instance part: Hole Edit quick-jump requires a single independent part."));
    }

    size_t visible_count = 0;
    for (size_t i = 0; i < m_entries.size(); ++i)
        if (entry_passes_filters(i))
            ++visible_count;

    int hovered_table_row = -1;
    if (!m_entries.empty())
        ImGui::TextDisabled("%s", _u8L("Recess: diameter x depth. Chamfer: radial width / half angle. Expand + for depths from the entrance.").c_str());

    ImGui::Text("%s (%zu / %zu)", _u8L("All Holes").c_str(), visible_count, m_entries.size());
    if (m_entries.empty())
        ImGuiPureWrap::text(_u8L("No cylindrical holes detected on this part."));
    else
        render_hole_table("##hm_all_table", hovered_table_row);

    m_scroll_to_selected = false;

    if (m_hover_table_hole_idx != hovered_table_row) {
        m_hover_table_hole_idx = hovered_table_row;
        m_highlight_dirty = true;
        set_dirty();
    }

    ImGuiPureWrap::end();
}

} // namespace Slic3r::GUI
