///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "GLGizmoFaceEdit.hpp"
#include "slic3r/GUI/PinnedMeasurementsOverlay.hpp"
#include "slic3r/GUI/3DScene.hpp"
#include "slic3r/GUI/Camera.hpp"
#include "slic3r/GUI/GLCanvas3D.hpp"
#include "slic3r/GUI/GUI_App.hpp"
#include "slic3r/GUI/GUI_ObjectList.hpp"
#include "slic3r/GUI/I18N.hpp"
#include "slic3r/GUI/ImGuiWrapper.hpp"
#include "slic3r/GUI/MsgDialog.hpp"
#include "slic3r/GUI/Plater.hpp"
#include "slic3r/GUI/Sidebar.hpp"
#include "libslic3r/EngineeringDatum.hpp"
#include "libslic3r/GeometryRecognition.hpp"
#include "libslic3r/HoleTable.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/StepTopology.hpp"
#include "libslic3r/ViewTransparency.hpp"
#include "libslic3r/ChamferOffsetLimits.hpp"
#include "libslic3r/FaceEditLimits.hpp"
#include "libslic3r/AppConfig.hpp"
#include "libslic3r/libslic3r.h"

#include <GL/glew.h>
#include <wx/glcanvas.h>
#include <wx/settings.h>
#include <algorithm>
#include <chrono>
#include <cstdio>
#include <limits>
#include <mutex>
#include <set>

namespace Slic3r::GUI {
namespace FE = Slic3r::MeshFaceEdit;
namespace {

GeometryRecognition::SharedAnalysisCache<FE::Analysis> &shared_fe_cache()
{
    static GeometryRecognition::SharedAnalysisCache<FE::Analysis> cache;
    return cache;
}

struct PreviewEditedHolesEntry {
    uint64_t volume_uid = 0;
    uint64_t topo_sig   = 0;
    uint64_t generation = 0;
    std::vector<FE::EditedHoleMap> edited_holes;
};

std::mutex &preview_edited_holes_mutex()
{
    static std::mutex m;
    return m;
}

std::vector<PreviewEditedHolesEntry> &preview_edited_holes_store()
{
    static std::vector<PreviewEditedHolesEntry> store;
    return store;
}

void store_preview_edited_holes(uint64_t uid, uint64_t sig, uint64_t gen, std::vector<FE::EditedHoleMap> holes)
{
    std::lock_guard<std::mutex> lock(preview_edited_holes_mutex());
    auto &store = preview_edited_holes_store();
    store.erase(std::remove_if(store.begin(), store.end(), [&](const PreviewEditedHolesEntry &e) {
        return e.volume_uid == uid && e.topo_sig == sig && e.generation == gen;
    }), store.end());
    if (store.size() >= 8)
        store.erase(store.begin());
    store.push_back(PreviewEditedHolesEntry{uid, sig, gen, std::move(holes)});
}

std::vector<FE::EditedHoleMap> take_preview_edited_holes(uint64_t uid, uint64_t sig, uint64_t gen)
{
    std::lock_guard<std::mutex> lock(preview_edited_holes_mutex());
    auto &store = preview_edited_holes_store();
    for (auto it = store.begin(); it != store.end(); ++it) {
        if (it->volume_uid == uid && it->topo_sig == sig && it->generation == gen) {
            auto out = std::move(it->edited_holes);
            store.erase(it);
            return out;
        }
    }
    return {};
}

FE::Vec3 in_hole_plane(const FE::Vec3 &direction, const FE::Vec3 &normal)
{
    return direction - direction.dot(normal) * normal;
}

FE::Vec3 hole_angle_zero(const FE::Analysis &analysis, const FE::Vec3 &normal)
{
    const auto to_work = analysis.geometry->from_work.inverse();
    FE::Vec3 direction = in_hole_plane(to_work * FE::Vec3::UnitX(), normal);
    if (direction.squaredNorm() < 1e-8)
        direction = in_hole_plane(to_work * FE::Vec3::UnitY(), normal);
    return direction.normalized();
}

std::string error_text(FE::Error error)
{
    switch (error) {
    case FE::Error::Selection: return _u8L("Select a supported connected face group or round hole.");
    case FE::Error::Reference: return _u8L("Select a compatible reference edge, axis or parallel face.");
    case FE::Error::InvalidSize: return _u8L("Enter a valid dimension. Every hole stage must keep a positive diameter.");
    case FE::Error::RoundOpening: return _u8L("This rotation would make a hole opening non-circular.");
    case FE::Error::OffsetDirection: return _u8L("The chosen axis is parallel to the selected face.");
    case FE::Error::OffsetSupport: return _u8L("The offset cannot meet the adjoining faces at a shared corner. Reduce the distance.");
    case FE::Error::OffsetBoundary: return _u8L("The offset collapses or crosses a face boundary or a hole rim. Reduce the distance.");
    case FE::Error::OffsetIntersection: return _u8L("The offset would intersect the surrounding mesh or leave an invalid solid. Reduce the distance.");
    case FE::Error::Boundary: return _u8L("The edit crosses a boundary or cannot be joined into a closed mesh. Adjust the selection or dimension.");
    case FE::Error::InvalidMesh: return _u8L("Face editing requires one closed, connected solid mesh.");
    case FE::Error::Precision: return _u8L("The requested change is smaller than single-precision STL accuracy at this distance from the origin.");
    default: return {};
    }
}

bool hole_operation(FE::Operation operation)
{
    return operation == FE::Operation::Diameter || operation == FE::Operation::MoveHole;
}

} // namespace

GLGizmoFaceEdit::GLGizmoFaceEdit(GLCanvas3D &canvas, bool holes)
    : GLGizmoBase(canvas, holes ? "hole_edit.svg" : "face_edit.svg", holes ? 19 : 18), m_holes(holes)
{
    if (holes)
        m_request.operation = FE::Operation::Diameter;
}

GLGizmoFaceEdit::~GLGizmoFaceEdit()
{
    if (m_stop)
        m_stop->store(true);
    if (m_worker.valid())
        m_worker.wait();
}

bool GLGizmoFaceEdit::on_is_selectable() const
{
#ifdef _WIN64
    return m_parent.current_printer_technology() == ptFFF;
#else
    return false;
#endif
}

bool GLGizmoFaceEdit::on_is_activable() const
{
    const auto &selection = m_parent.get_selection();
    return on_is_selectable() && !selection.is_empty() && !selection.is_wipe_tower() && !m_parent.is_layers_editing_enabled();
}

std::string GLGizmoFaceEdit::on_get_name() const { return m_holes ? _u8L("Hole Edit") : _u8L("Face Edit"); }

std::optional<GLGizmoFaceEdit::Target> GLGizmoFaceEdit::selected_target() const
{
    const auto &selection = m_parent.get_selection();
    if (!on_is_activable() || !selection.is_single_full_instance() || selection.get_mode() != Selection::Instance ||
        selection.get_volume_idxs().size() != 1)
        return std::nullopt;
    const auto &scene = *selection.get_first_volume();
    if (scene.object_idx() < 0 || scene.volume_idx() != 0)
        return std::nullopt;
    const auto *object = selection.get_model()->objects[scene.object_idx()];
    if (object->instances.size() != 1 || object->volumes.size() != 1 || object->is_cut())
        return std::nullopt;
    const auto &volume = *object->volumes.front();
    if (!volume.is_model_part() || volume.is_text() || volume.is_svg())
        return std::nullopt;
    return Target{scene.geometry_id, volume.mesh_ptr(), volume.valid_step_topology(), scene.world_matrix(), volume.id().id};
}

void GLGizmoFaceEdit::invalidate_preview()
{
    if (m_stop && m_job != Job::Analyze)
        m_stop->store(true);
    ++m_preview_generation;
    m_preview = {};
    m_preview_model.reset();
    m_error = FE::Error::None;
    m_guide_dirty = true;
    set_dirty();
}

void GLGizmoFaceEdit::select_measured_rim(uint64_t uid, const Vec3d &center, const Vec3d &axis, double radius, int wall)
{
    sync_target();
    if (!m_holes || !m_target || m_target->volume_uid != uid)
        return;
    reset_selection();
    m_request.operation = FE::Operation::Diameter;
    m_request.diameter_mode = FE::DiameterEditMode::TargetDiameter;
    m_measured_rim = MeasuredRim{center, axis, radius, wall};
    set_dirty();
}

void GLGizmoFaceEdit::reset_selection()
{
    m_measured_rim.reset();
    m_request.patches.clear();
    m_chamfer_limits.reset();
    m_request.offset_axis = FE::OffsetAxis::Normal;
    m_request.follow_chamfers = false;
    m_feature_frame.reset();
    m_request.reference_patch = -1;
    m_request.edge.reset();
    m_request.hole.reset();
    m_opening_limits.reset();
    m_request.diameter_index = 0;
    m_request.diameter_targets.clear();
    m_request.diameter_deltas.clear();
    m_request.diameter_mode = FE::DiameterEditMode::TargetDiameter;
    m_scope = FE::HoleMatchScope::Single;
    m_matches.clear();
    m_request.target_holes.clear();
    m_request.use_batch_targets = false;
    m_request.feature_angle = 0.;
    m_pick_reference = false;
    m_down.reset();
    m_hover_face.reset();
    m_hover_edge.reset();
    m_lines_dirty = true;
    invalidate_preview();
}

void GLGizmoFaceEdit::sync_target()
{
    auto target = selected_target();
    if (target == m_target)
        return;
    if (m_stop)
        m_stop->store(true);
    reset_selection();
    m_target = std::move(target);
    m_target_topo_sig = m_target && m_target->mesh ? ViewTransparency::topology_signature(m_target->mesh->its) : 0;
    m_analysis.reset();
    m_analysis_failed = false;
    if (m_target && m_target->mesh) {
        const uint64_t mesh_sig = ViewTransparency::mesh_signature(m_target->mesh->its);
        const auto key = GeometryRecognition::make_analysis_cache_key(
            mesh_sig, m_target->mesh->its, m_target->pose.linear(), m_target->step_topology.get());
        m_analysis = shared_fe_cache().lookup(key);
    }
}

void GLGizmoFaceEdit::data_changed(bool)
{
    if (m_state == On)
        sync_target();
}

void GLGizmoFaceEdit::on_set_state()
{
    if (m_state == On) {
        sync_target();
    } else {
        if (m_stop)
            m_stop->store(true);
        reset_selection();
        m_target.reset();
        m_analysis.reset();
        m_analysis_failed = false;
        m_selection_lines.reset();
        m_reference_lines.reset();
        m_hover_lines.reset();
        m_guide_lines.reset();
        m_selection_fill.reset();
        m_reference_fill.reset();
        m_hover_fill.reset();
    }
}

void GLGizmoFaceEdit::start(Job job, int face)
{
    m_job = job;
    m_stop = std::make_shared<std::atomic_bool>(false);
    const uint64_t generation = m_preview_generation;
    const uint64_t topo_sig = m_target_topo_sig;
    m_worker = std::async(std::launch::async,
        [job, face, scope = m_scope, target = *m_target, generation, topo_sig, analysis = m_analysis, request = m_request, preview = m_preview.shape, stop = m_stop] {
            Work work;
            const auto cancelled = [&] { return stop->load(); };
            try {
                if (job == Job::Analyze) {
                    work.analysis = FE::analyze(target.mesh->its, target.pose.linear(), cancelled, target.step_topology.get());
                    if (!work.analysis)
                        work.error = FE::Error::InvalidMesh;
                } else if (job == Job::FindHole) {
                    work.hole = FE::find_hole(*analysis, face, cancelled);
                    if (!work.hole)
                        work.error = FE::Error::Selection;
                } else if (job == Job::MatchHoles) {
                    auto holes = FE::find_all_holes(*analysis, cancelled, &work.skipped);
                    work.matches = FE::match_same_spec_holes(*analysis, holes, *request.hole, scope);
                } else if (job == Job::Hull) {
                    auto mesh = std::make_shared<const TriangleMesh>(*preview);
                    auto hull = std::make_shared<const TriangleMesh>(mesh->convex_hull_3d());
                    if (hull->empty())
                        work.error = FE::Error::InvalidMesh;
                    else {
                        work.mesh = std::move(mesh);
                        work.hull = std::move(hull);
                    }
                } else {
                    auto result = FE::edit(*analysis, request, cancelled);
                    work.error = result.error;
                    if (result.error == FE::Error::None && !cancelled()) {
                        work.correspondence = std::make_shared<PinnedMeasure::EditCorrespondence>(
                            PinnedMeasure::EditCorrespondence::from_face_edit(result, analysis.get()));
                        work.source_facets = result.source_facets;
                        work.pending_step = MeshEditRecipe::make_face_edit_step(0, *analysis, request, result);
                        work.sync_token = {target.volume_uid, topo_sig, generation, target.pose, 0.};
                        store_preview_edited_holes(target.volume_uid, topo_sig, generation, std::move(result.edited_holes));
                        work.shape = std::make_shared<const indexed_triangle_set>(std::move(result.mesh));
                    }
                }
            } catch (const std::exception &) {
                work.error = FE::Error::InvalidMesh;
            }
            return work;
        });
    m_parent.schedule_extra_frame(33);
}

void GLGizmoFaceEdit::poll()
{
    using namespace std::chrono_literals;
    sync_target();
    if (m_worker.valid() && m_worker.wait_for(0ms) == std::future_status::ready) {
        Work work = m_worker.get();
        const bool cancelled = m_stop->load();
        m_stop.reset();
        if (!cancelled) {
            m_error = work.error;
            if (m_job == Job::Analyze) {
                m_analysis = std::move(work.analysis);
                m_analysis_failed = !m_analysis;
                if (m_analysis && m_target && m_target->mesh) {
                    const uint64_t mesh_sig = ViewTransparency::mesh_signature(m_target->mesh->its);
                    const auto key = GeometryRecognition::make_analysis_cache_key(
                        mesh_sig, m_target->mesh->its, m_target->pose.linear(), m_target->step_topology.get());
                    shared_fe_cache().store(key, m_analysis);
                }
            } else if (m_job == Job::FindHole) {
                m_opening_limits.reset();
                m_request.hole = std::move(work.hole);
                m_request.diameter_index = 0;
                if (m_request.hole && m_request.operation == FE::Operation::Diameter) {
                    m_request.diameter_targets = m_request.hole->diameters;
                    m_request.diameter_deltas.assign(m_request.diameter_targets.size(), 0.);
                }
                m_lines_dirty = true;
            } else if (m_job == Job::MatchHoles) {
                m_matches = std::move(work.matches);
                m_skipped = work.skipped;
                m_request.target_holes.assign(m_matches.begin(), m_matches.end());
                m_lines_dirty = true;
            } else if (m_job == Job::Hull) {
                if (work.hull) {
                    m_preview.mesh = std::move(work.mesh);
                    m_preview.hull = std::move(work.hull);
                    apply();
                }
            } else {
                if (!work.shape || (m_target && work.sync_token.matches_active(
                        m_target->volume_uid, m_target_topo_sig, m_preview_generation, m_target->pose, 0.)))
                    m_preview = std::move(work);
                else
                    m_error = FE::Error::None;
            }
            m_parent.request_extra_frame();
        }
    }
    if (m_target && !m_analysis && !m_analysis_failed && !m_worker.valid()) {
        if (m_target->mesh) {
            const uint64_t mesh_sig = ViewTransparency::mesh_signature(m_target->mesh->its);
            const auto key = GeometryRecognition::make_analysis_cache_key(
                mesh_sig, m_target->mesh->its, m_target->pose.linear(), m_target->step_topology.get());
            m_analysis = shared_fe_cache().lookup(key);
        }
        if (!m_analysis)
            start(Job::Analyze);
    }
    if (m_target && m_analysis && m_measured_rim && !m_worker.valid()) {
        const auto &a = *m_analysis->geometry;
        const Matrix3d rot = m_target->pose.linear() * a.from_work;
        const Vec3d origin = m_target->pose * a.local_origin;
        const double tol = std::max(4. * a.tolerance, .001);
        int face = m_measured_rim->wall;
        for (const auto &rim : m_analysis->hole_rims) {
            if (m_measured_rim->wall >= 0) break;
            if ((origin + rot * rim.center - m_measured_rim->center).norm() > tol ||
                std::abs(rim.radius - m_measured_rim->radius) > tol ||
                std::abs((rot * a.patch_normals[rim.patch]).dot(m_measured_rim->axis)) < .9999)
                continue;
            if (face >= 0) { face = -1; break; }
            face = rim.wall_face;
        }
        m_measured_rim.reset();
        if (face >= 0)
            start(Job::FindHole, face);
        else
            m_error = FE::Error::Selection;
    }
    if (m_worker.valid())
        m_parent.schedule_extra_frame(33);
}

bool GLGizmoFaceEdit::on_mouse(const wxMouseEvent &event)
{
    if (m_state != On)
        return false;
    const Vec2d pos(event.GetX(), event.GetY());
    if (event.Leaving())
        m_down.reset();
    if ((event.Dragging() || event.Leaving()) && (m_hover_face || m_hover_edge)) {
        m_hover_face.reset();
        m_hover_edge.reset();
        m_lines_dirty = true;
        set_dirty();
    }
    if (event.Moving() && m_analysis && !m_preview.shape && !m_worker.valid())
        hover(pos);
    if (event.LeftDown())
        m_down = pos;
    if (m_down && (event.Dragging() || event.LeftUp())) {
        const int dx = std::max(3, wxSystemSettings::GetMetric(wxSYS_DRAG_X, m_parent.get_wxglcanvas()));
        const int dy = std::max(3, wxSystemSettings::GetMetric(wxSYS_DRAG_Y, m_parent.get_wxglcanvas()));
        if (std::abs(pos.x() - m_down->x()) >= dx || std::abs(pos.y() - m_down->y()) >= dy)
            m_down.reset();
        if (event.LeftUp() && m_down) {
            m_down.reset();
            if (m_analysis && !m_worker.valid() && !m_preview.shape)
                pick(pos);
            return true;
        }
    }
    return false;
}

std::optional<std::array<int, 2>> GLGizmoFaceEdit::pick_edge(const Vec2d &mouse, int patch) const
{
    const auto &a = *m_analysis->geometry;
    const auto &camera = wxGetApp().plater()->get_camera();
    const auto &viewport = camera.get_viewport();
    const Matrix4d projection = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const auto screen = [&](int id) -> std::optional<Vec2d> {
        const Vec3d world = m_target->pose * (a.local_origin + a.from_work * a.mesh.vertices[id]);
        const Vec4d p = projection * Vec4d(world.x(), world.y(), world.z(), 1.);
        if (p.w() <= 0.)
            return std::nullopt;
        return Vec2d(viewport[0] + .5 * viewport[2] * (1. + p.x() / p.w()), .5 * viewport[3] * (1. - p.y() / p.w()));
    };
    double distance = 18. * m_imgui->get_style_scaling();
    std::optional<std::array<int, 2>> best;
    const bool filter_hole_plane = m_request.operation == FE::Operation::MoveHole && m_request.hole;
    for (const auto &loop : m_analysis->patches[patch].loops)
        for (const auto &edge : loop) {
            if (filter_hole_plane) {
                const FE::Vec3 join = a.mesh.vertices[edge.to] - a.mesh.vertices[edge.from];
                const FE::Vec3 &axis = m_request.hole->axis;
                const FE::Vec3 along = join - join.dot(axis) * axis;
                if (along.norm() <= a.tolerance || std::abs(join.normalized().dot(axis)) > 1e-5)
                    continue;
            }
            const auto a2 = screen(edge.from), b2 = screen(edge.to);
            if (!a2 || !b2)
                continue;
            const Vec2d d = *b2 - *a2;
            if (d.squaredNorm() < 1e-8)
                continue;
            const double t = std::clamp((mouse - *a2).dot(d) / d.squaredNorm(), 0., 1.);
            const double gap = (*a2 + t * d - mouse).norm();
            if (gap < distance) {
                distance = gap;
                best = std::array<int, 2>{edge.from, edge.to};
            }
        }
    return best;
}

std::optional<int> GLGizmoFaceEdit::hit_face(const Vec2d &mouse, bool near_edge) const
{
    if (!m_target || !(selected_target() == m_target))
        return std::nullopt;
    const auto &scene = *m_parent.get_selection().get_first_volume();
    if (!scene.mesh_raycaster)
        return std::nullopt;
    const auto &camera = wxGetApp().plater()->get_camera();
    Vec3f position, normal;
    size_t face = 0;
    const auto hit = [&](const Vec2d &at) {
        return scene.mesh_raycaster->closest_hit(at, m_target->pose, camera, position, normal, nullptr, &face) &&
            face < m_analysis->geometry->face_patch.size();
    };
    if (hit(mouse))
        return int(face);
    if (near_edge) {
        const double radius = 7. * m_imgui->get_style_scaling();
        for (const auto &step : {Vec2d(radius, 0.), Vec2d(-radius, 0.), Vec2d(0., radius), Vec2d(0., -radius)})
            if (hit(mouse + step))
                return int(face);
    }
    return std::nullopt;
}

void GLGizmoFaceEdit::hover(const Vec2d &mouse)
{
    std::optional<int> patch;
    std::optional<std::array<int, 2>> edge;
    const auto op = m_request.operation;
    const bool edge_pick = m_pick_reference && op != FE::Operation::Align;
    if (const auto face = hit_face(mouse, edge_pick)) {
        const auto &a = *m_analysis->geometry;
        const int hit_patch = a.face_patch[*face];
        if (edge_pick) {
            if (op != FE::Operation::Rotate || !m_request.patches.empty())
                edge = pick_edge(mouse, op == FE::Operation::Rotate ? m_request.patches.front() : hit_patch);
        } else if (!m_pick_reference || (!m_request.patches.empty() && hit_patch != m_request.patches.front() &&
            std::abs(a.patch_normals[hit_patch].dot(a.patch_normals[m_request.patches.front()])) > 1. - 1e-6))
            patch = hit_patch;
    }
    if (m_hover_face != patch || m_hover_edge != edge) {
        m_hover_face = patch;
        m_hover_edge = edge;
        m_lines_dirty = true;
        set_dirty();
    }
}

void GLGizmoFaceEdit::pick(const Vec2d &mouse)
{
    const auto operation = m_request.operation;
    const auto face = hit_face(mouse, m_pick_reference && operation != FE::Operation::Align);
    if (!face)
        return;
    const auto &a = *m_analysis->geometry;
    const int patch = a.face_patch[*face];
    invalidate_preview();
    m_lines_dirty = true;
    if (m_pick_reference) {
        if (operation == FE::Operation::Align) {
            if (m_request.patches.empty() || patch == m_request.patches.front() ||
                std::abs(a.patch_normals[patch].dot(a.patch_normals[m_request.patches.front()])) <= 1. - 1e-6) {
                m_error = FE::Error::Reference;
                return;
            }
            m_request.reference_patch = patch;
        } else {
            if (operation == FE::Operation::Rotate && m_request.patches.empty()) {
                m_error = FE::Error::Reference;
                return;
            }
            const int edge_patch = operation == FE::Operation::Rotate ? m_request.patches.front() : patch;
            m_request.edge = pick_edge(mouse, edge_patch);
            if (!m_request.edge) {
                m_error = FE::Error::Reference;
                return;
            }
        }
        if (operation == FE::Operation::Rotate)
            m_rotation_limits = FE::rotation_limits(*m_analysis, m_request.patches.front(), *m_request.edge);
        m_pick_reference = false;
    } else if (hole_operation(operation)) {
        reset_selection();
        start(Job::FindHole, *face);
    } else if (operation == FE::Operation::Translate) {
        auto &selected = m_request.patches;
        const auto it = std::find(selected.begin(), selected.end(), patch);
        if (it == selected.end())
            selected.push_back(patch);
        else
            selected.erase(it);
        m_feature_frame = FE::feature_frame(*m_analysis, selected);
    } else {
        m_request.patches.assign(1, patch);
        if (operation == FE::Operation::Offset && !FE::offset_direction(*m_analysis, patch, m_request.offset_axis))
            m_request.offset_axis = FE::OffsetAxis::Normal;
        if (operation == FE::Operation::Offset)
            m_chamfer_limits = FE::chamfer_offset_limits(*m_analysis, patch, m_request.offset_axis);
        m_request.reference_patch = -1;
        m_request.edge.reset();
    }
}

void GLGizmoFaceEdit::apply()
{
    const auto target = selected_target();
    if (!m_preview.shape || !m_target || !(target == m_target))
        return;
    if (!m_preview.hull) {
        if (!m_worker.valid())
            start(Job::Hull);
        return;
    }
    Plater *plater = wxGetApp().plater();
    const int index = m_parent.get_selection().get_object_idx();
    auto *volume = plater->model().objects[index]->volumes.front();
    if (volume->is_fdm_support_painted() || volume->is_seam_painted() || volume->is_mm_painted() || volume->is_fuzzy_skin_painted()) {
        MessageDialog confirm(plater,
            _L("Applying this edit clears painted supports, seams, materials and fuzzy skin on this part. Continue?"),
            m_holes ? _L("Hole Edit") : _L("Face Edit"), wxYES_NO | wxNO_DEFAULT | wxICON_WARNING);
        if (confirm.ShowModal() != wxID_YES || !(selected_target() == target) || !m_preview.shape)
            return;
    }
    bool delete_suppressed = false;
    if (m_preview.pending_step && volume->edit_recipe.has_suppressed_steps()) {
        int suppressed_cnt = 0;
        for (const auto &s : volume->edit_recipe.steps)
            if (s.suppressed)
                ++suppressed_cnt;
        const wxString qmsg = wxString::Format(
            _L("This part has %d suppressed step(s) in the Feature Tree. Permanently delete them before applying this new edit?"),
            suppressed_cnt) + "\n\n" +
            _L("Yes: delete suppressed steps and apply") + "\n" +
            _L("No: keep suppressed steps and append at end");
        MessageDialog ask(plater, qmsg, _L("Feature Tree"), wxYES_NO | wxCANCEL | wxICON_QUESTION);
        const int ans = ask.ShowModal();
        if (ans == wxID_CANCEL || !(selected_target() == target) || !m_preview.shape)
            return;
        delete_suppressed = (ans == wxID_YES);
    }
    const std::vector<FE::EditedHoleMap> edited_holes =
        take_preview_edited_holes(target->volume_uid, m_target_topo_sig, m_preview_generation);
    Work result = std::move(m_preview);
    Plater::TakeSnapshot snapshot(plater, on_get_name());
    auto *object = plater->model().objects[index];
    volume = object->volumes.front();
    const uint64_t old_uid = volume->id().id;
    const auto old_topo = volume->valid_step_topology();
    const indexed_triangle_set old_mesh = !object->pinned_measurements.empty() ? volume->mesh().its : indexed_triangle_set{};
    plater->clear_before_change_mesh(index, _u8L("Surface painting was removed after face editing."));
    if (result.pending_step) {
        if (volume->edit_recipe.empty() || !volume->edit_recipe.has_base_snapshot()) {
            volume->edit_recipe.source_input_file      = volume->source.input_file;
            volume->edit_recipe.source_object_idx      = volume->source.object_idx;
            volume->edit_recipe.source_volume_idx      = volume->source.volume_idx;
            volume->edit_recipe.source_volume_name     = volume->name;
            volume->edit_recipe.source_mesh_offset     = volume->source.mesh_offset;
            volume->edit_recipe.source_in_inches       = volume->source.is_converted_from_inches;
            volume->edit_recipe.source_in_meters       = volume->source.is_converted_from_meters;
            volume->edit_recipe.has_step_deflections   = volume->source.has_step_deflections;
            volume->edit_recipe.step_linear_deflection = volume->source.step_linear_deflection;
            volume->edit_recipe.step_angle_deflection  = volume->source.step_angle_deflection;
            if (volume->edit_recipe.empty()) {
                volume->edit_recipe.base_mesh          = std::make_shared<const indexed_triangle_set>(volume->mesh().its);
                volume->edit_recipe.base_step_topology = old_topo;
                volume->edit_recipe.source_mtime_sec   = MeshEditRecipe::query_file_mtime_sec(volume->source.input_file);
                volume->edit_recipe.source_fingerprint = MeshEditRecipe::compute_mesh_fingerprint(volume->mesh().its);
                volume->edit_recipe.source_format      = MeshEditRecipe::detect_source_format(volume->source.input_file, old_topo != nullptr);
            }
        }
        if (delete_suppressed) {
            auto &steps = volume->edit_recipe.steps;
            steps.erase(std::remove_if(steps.begin(), steps.end(), [](const MeshEditRecipe::Step &s) { return s.suppressed; }), steps.end());
        }
        result.pending_step->step_id     = volume->edit_recipe.next_step_id++;
        result.pending_step->suppressed  = false;
        result.pending_step->last_status = MeshEditRecipe::TargetStatus::Applied;
        result.pending_step->last_reason.clear();
        volume->edit_recipe.steps.push_back(std::move(*result.pending_step));
    }
    volume->set_mesh_and_convex_hull(std::move(result.mesh), std::move(result.hull));
    if (old_topo && result.source_facets.size() == volume->mesh().its.indices.size()) {
        std::set<uint32_t> demoted;
        const auto &new_its = volume->mesh().its;
        for (size_t ni = 0; ni < result.source_facets.size(); ++ni) {
            const uint32_t oi = result.source_facets[ni];
            if (oi == UINT32_MAX || oi >= old_topo->triangle_face_ids.size())
                continue;
            const uint32_t fid = old_topo->triangle_face_ids[oi];
            if (fid >= old_topo->faces.size())
                continue;
            const OCCTFaceTopology &ft = old_topo->faces[fid];
            const auto &tri = new_its.indices[ni];
            if (ft.kind == OCCTSurfaceKind::Plane) {
                const Vec3d orig(ft.origin[0], ft.origin[1], ft.origin[2]);
                const Vec3d ax(ft.axis[0], ft.axis[1], ft.axis[2]);
                for (int k = 0; k < 3; ++k) {
                    if (std::abs((new_its.vertices[size_t(tri[k])].cast<double>() - orig).dot(ax)) > 0.005) {
                        demoted.insert(fid);
                        break;
                    }
                }
            } else if (ft.kind == OCCTSurfaceKind::Cylinder || ft.kind == OCCTSurfaceKind::Cone) {
                const Vec3d orig(ft.origin[0], ft.origin[1], ft.origin[2]);
                const Vec3d ax(ft.axis[0], ft.axis[1], ft.axis[2]);
                for (int k = 0; k < 3; ++k) {
                    const Vec3d d = new_its.vertices[size_t(tri[k])].cast<double>() - orig;
                    const double h = d.dot(ax);
                    const double r_pt = (d - h * ax).norm();
                    const double r_exp = ft.kind == OCCTSurfaceKind::Cylinder ? ft.radius : (ft.radius + h * std::tan(ft.semi_angle));
                    if (std::abs(r_pt - r_exp) > std::max(0.01, 0.002 * std::max(1.0, r_exp))) {
                        demoted.insert(fid);
                        break;
                    }
                }
            }
        }
        std::vector<std::pair<uint32_t, OCCTFaceTopology>> updates;
        for (uint32_t fid : demoted)
            updates.emplace_back(fid, OCCTFaceTopology{});
        volume->set_step_topology(old_topo->remapped_after_edit(new_its, result.source_facets, updates));
    }
    volume->discard_splittable();
    volume->set_new_unique_id();
    if (!volume->hole_map.empty()) {
        const auto new_topo = volume->valid_step_topology();
        const uint64_t new_topo_sig = ViewTransparency::mesh_signature(volume->mesh().its) ^
            (new_topo ? new_topo->mesh_topology_sig : 0ull);
        const EngineeringDatum::VolumeDatum eff_datum = EngineeringDatum::effective_datum(volume->engineering_datum, volume->mesh().its);
        auto detected = HoleTable::extract_hole_entries(volume->mesh().its, target->pose.linear(), eff_datum, new_topo.get());
        HoleTable::reconcile_hole_map(volume->hole_map, detected, new_topo_sig, edited_holes, /*force=*/true);
    }
    if (!object->pinned_measurements.empty()) {
        if (result.correspondence)
            PinnedMeasure::commit_edit_rebind(object->pinned_measurements, old_uid, volume->mesh().its, *result.correspondence, &old_mesh);
        else
            PinnedMeasure::rebind_items_after_mesh_change(object->pinned_measurements, old_uid, volume->mesh().its, volume->get_matrix().linear());
        const uint64_t new_uid = volume->id().id;
        for (PinnedMeasure::Item &item : object->pinned_measurements) {
            if (item.first.volume_uid == old_uid)
                item.first.volume_uid = new_uid;
            if (item.uses_second_anchor() && item.second.volume_uid == old_uid)
                item.second.volume_uid = new_uid;
        }
    }
    object->invalidate_bounding_box();
    plater->changed_mesh(index);
    wxGetApp().obj_list()->update_info_items(index);
    wxGetApp().obj_list()->update_item_error_icon(index, -1);
    plater->sidebar().update_feature_tree();
    sync_target();
}

bool GLGizmoFaceEdit::replaces_volume(const GLVolume &volume) const
{
    return m_preview.shape && m_preview_view != PreviewView::Before && m_target && m_target->id == volume.geometry_id &&
        m_target->pose.matrix() == volume.world_matrix().matrix();
}

std::optional<PinnedMeasure::VolumeEvalInput> GLGizmoFaceEdit::preview_eval_input(const ModelVolume &volume, const Transform3d &world_pose) const
{
    if (!m_preview.shape || m_preview_view == PreviewView::Before || !m_target)
        return std::nullopt;
    if (!m_preview.sync_token.matches_active(volume.id().id, m_target_topo_sig, m_preview_generation, world_pose, 0.))
        return std::nullopt;
    PinnedMeasure::VolumeEvalInput in;
    in.volume_uid = volume.id().id;
    in.committed_mesh = &volume.mesh().its;
    in.world_trafo = world_pose;
    in.preview_mesh = m_preview.shape.get();
    in.preview_world_dz = 0.;
    in.preview_correspondence = m_preview.correspondence.get();
    return in;
}

void GLGizmoFaceEdit::update_lines()
{
    const auto &a = *m_analysis->geometry;
    using Geometry = GLModel::Geometry;
    const auto lines = Geometry::Format{Geometry::EPrimitiveType::Lines, Geometry::EVertexLayout::P3};
    const auto triangles = Geometry::Format{Geometry::EPrimitiveType::Triangles, Geometry::EVertexLayout::P3};
    const auto append = [](Geometry &model, const FE::Vec3 &from, const FE::Vec3 &to) {
        const Vec3f p = from.cast<float>(), q = to.cast<float>();
        if (!p.allFinite() || !q.allFinite())
            return;
        const auto i = unsigned(model.vertices_count());
        model.add_vertex(p);
        model.add_vertex(q);
        model.add_line(i, i + 1);
    };
    const auto put = [](GLModel &model, Geometry &data) {
        model.reset();
        if (data.vertices_count())
            model.init_from(std::move(data));
    };
    const auto patch_lines = [&](Geometry &model, int patch) {
        for (const auto &loop : m_analysis->patches[patch].loops)
            for (const auto &edge : loop)
                append(model, a.mesh.vertices[edge.from], a.mesh.vertices[edge.to]);
    };
    const auto op = m_request.operation;
    if (m_lines_dirty) {
        Geometry selected, reference, hover, selected_fill, reference_fill, hover_fill;
        selected.format = reference.format = hover.format = lines;
        selected_fill.format = reference_fill.format = hover_fill.format = triangles;
        const auto fill = [&](Geometry &model, const std::vector<int> &faces) {
            for (int face : faces) {
                const auto i = unsigned(model.vertices_count());
                for (int id : a.mesh.indices[face])
                    model.add_vertex(Vec3f(a.mesh.vertices[id].cast<float>()));
                model.add_triangle(i, i + 1, i + 2);
            }
        };
        const auto fill_patch = [&](Geometry &line, Geometry &surface, int patch) {
            patch_lines(line, patch);
            fill(surface, m_analysis->patches[patch].faces);
        };
        for (int patch : m_request.patches) {
            fill_patch(selected, selected_fill, patch);
            if (m_request.follow_chamfers && (op == FE::Operation::Offset || op == FE::Operation::Align))
                for (const auto &[bevel, backing] : FE::attached_chamfers(*m_analysis, patch))
                    fill_patch(selected, selected_fill, bevel);
        }
        auto highlight_hole = [&](const FE::Hole &hole) {
            const std::set<int> selected_hole(hole.faces.begin(), hole.faces.end());
            fill(selected_fill, hole.faces);
            for (int patch : hole.openings)
                for (const auto &loop : m_analysis->patches[patch].loops)
                    for (const auto &edge : loop)
                        if (selected_hole.count(edge.outside))
                            append(selected, a.mesh.vertices[edge.from], a.mesh.vertices[edge.to]);
        };
        if (m_request.use_batch_targets) {
            for (const auto &h : m_request.target_holes)
                highlight_hole(*h);
        } else if (m_request.hole)
            highlight_hole(*m_request.hole);
        const auto full_edge = [&](Geometry &model, const std::array<int, 2> &edge) {
            const auto &p = a.mesh.vertices[edge[0]];
            const auto &q = a.mesh.vertices[edge[1]];
            const FE::Vec3 direction = (q - p).normalized();
            std::set<int> adjacent;
            for (int f : a.incident[edge[0]])
                adjacent.insert(a.face_patch[f]);
            for (int patch : adjacent)
                for (const auto &loop : m_analysis->patches[patch].loops) {
                    if (std::none_of(loop.begin(), loop.end(), [&](const FE::BoundaryEdge &e) {
                        return (e.from == edge[0] && e.to == edge[1]) || (e.from == edge[1] && e.to == edge[0]);
                    }))
                        continue;
                    for (const auto &e : loop) {
                        const auto &from = a.mesh.vertices[e.from];
                        const auto &to = a.mesh.vertices[e.to];
                        if ((from - p).cross(direction).norm() <= a.tolerance &&
                            (to - p).cross(direction).norm() <= a.tolerance)
                            append(model, from, to);
                    }
                    return;
                }
            append(model, p, q);
        };
        if (m_request.edge)
            full_edge(reference, *m_request.edge);
        if (m_request.reference_patch >= 0)
            fill_patch(reference, reference_fill, m_request.reference_patch);
        if (m_hover_edge)
            full_edge(hover, *m_hover_edge);
        else if (m_hover_face && std::find(m_request.patches.begin(), m_request.patches.end(), *m_hover_face) == m_request.patches.end() &&
            *m_hover_face != m_request.reference_patch)
            fill_patch(hover, hover_fill, *m_hover_face);
        put(m_selection_lines, selected);
        put(m_reference_lines, reference);
        put(m_hover_lines, hover);
        put(m_selection_fill, selected_fill);
        put(m_reference_fill, reference_fill);
        put(m_hover_fill, hover_fill);
        m_lines_dirty = false;
    }
    if (m_guide_dirty) {
        Geometry guide;
        guide.format = lines;
        FE::Vec3 shift = FE::Vec3::Zero(), center = FE::Vec3::Zero();
        Eigen::AngleAxisd rotation(0., FE::Vec3::UnitZ());
        if (op == FE::Operation::Offset && !m_request.patches.empty()) {
            if (const auto direction = FE::offset_direction(*m_analysis, m_request.patches.front(), m_request.offset_axis))
                shift = m_request.value * *direction;
        } else if (op == FE::Operation::Translate) {
            if (const auto &frame = m_feature_frame) {
                const auto &n = frame->normal;
                const FE::Vec3 in_plane = m_request.direction - m_request.direction.dot(n) * n;
                if (in_plane.norm() > a.tolerance)
                    shift = m_request.value * in_plane.normalized();
                center = frame->center;
                rotation = Eigen::AngleAxisd(m_request.feature_angle * PI / 180., n);
            }
        } else if (op == FE::Operation::MoveHole && (!m_by_edge || m_request.edge)) {
            if (const auto displacement = FE::hole_displacement(*m_analysis, m_request))
                shift = *displacement;
        }
        const auto moved = [&](const FE::Vec3 &p) -> FE::Vec3 { return center + rotation * (p - center) + shift; };
        if (shift.norm() > a.tolerance || std::abs(rotation.angle()) > 1e-8) {
            for (int patch : m_request.patches)
                for (const auto &loop : m_analysis->patches[patch].loops)
                    for (const auto &e : loop)
                        append(guide, moved(a.mesh.vertices[e.from]), moved(a.mesh.vertices[e.to]));
            auto guide_hole = [&](const FE::Hole &hole) {
                const std::set<int> wall(hole.faces.begin(), hole.faces.end());
                for (int patch : hole.openings)
                    for (const auto &loop : m_analysis->patches[patch].loops)
                        for (const auto &e : loop)
                            if (wall.count(e.outside))
                                append(guide, moved(a.mesh.vertices[e.from]), moved(a.mesh.vertices[e.to]));
            };
            if (op == FE::Operation::MoveHole && m_request.hole) {
                if (m_request.use_batch_targets) {
                    for (const auto &h : m_request.target_holes)
                        guide_hole(*h);
                } else
                    guide_hole(*m_request.hole);
            }
        }
        put(m_guide_lines, guide);
        m_guide_dirty = false;
    }
}

void GLGizmoFaceEdit::on_render()
{
    if (!m_analysis || !(selected_target() == m_target))
        return;
    const auto &camera = wxGetApp().plater()->get_camera();
    if (m_preview.shape && m_preview_view != PreviewView::Before) {
        auto *shader = wxGetApp().get_shader("gouraud_light");
        if (!shader)
            return;
        if (!m_preview_model.is_initialized()) {
            m_preview_model.init_from(*m_preview.shape);
            m_preview_model.set_color(ColorRGBA(.35f, .67f, .86f, 1.f));
        }
        const Transform3d view = camera.get_view_matrix() * m_target->pose;
        const Matrix3d normal = view.linear().inverse().transpose();
        const bool depth = ::glIsEnabled(GL_DEPTH_TEST);
        GLint front = GL_CCW;
        glsafe(::glGetIntegerv(GL_FRONT_FACE, &front));
        glsafe(::glEnable(GL_DEPTH_TEST));
        if (m_analysis->geometry->mirrored)
            glsafe(::glFrontFace(GL_CW));
        shader->start_using();
        shader->set_uniform("projection_matrix", camera.get_projection_matrix());
        shader->set_uniform("view_model_matrix", view);
        shader->set_uniform("view_normal_matrix", normal);
        m_preview_model.render();
        shader->stop_using();
        glsafe(::glFrontFace(front));
        if (!depth)
            glsafe(::glDisable(GL_DEPTH_TEST));
    }
    if (m_lines_dirty || m_guide_dirty)
        update_lines();
    auto *flat = wxGetApp().get_shader("flat");
    if (!flat)
        return;
    const auto &a = *m_analysis->geometry;
    Transform3d pose = Transform3d::Identity();
    pose.linear() = m_target->pose.linear() * a.from_work;
    pose.translation() = m_target->pose * a.local_origin - .04 * camera.get_inv_zoom() * camera.get_dir_forward();
    const Transform3d view = camera.get_view_matrix() * pose;
    const bool depth = ::glIsEnabled(GL_DEPTH_TEST);
    GLint depth_func = GL_LESS;
    glsafe(::glGetIntegerv(GL_DEPTH_FUNC, &depth_func));
    glsafe(::glEnable(GL_DEPTH_TEST));
    glsafe(::glDepthFunc(GL_LEQUAL));
    const auto uniforms = [&](GLShaderProgram *shader) {
        shader->set_uniform("view_model_matrix", view);
        shader->set_uniform("projection_matrix", camera.get_projection_matrix());
    };
    const ColorRGBA orange(1.f, .48f, .06f, 1.f), cyan(.05f, .93f, 1.f, 1.f), yellow(1.f, .87f, .24f, 1.f);
    const ColorRGBA ink(.07f, .12f, .19f, 1.f);
    if (!m_preview.shape) {
        const bool blend = ::glIsEnabled(GL_BLEND), cull = ::glIsEnabled(GL_CULL_FACE);
        GLint src_rgb, dst_rgb, src_alpha, dst_alpha;
        GLboolean depth_write;
        glsafe(::glGetIntegerv(GL_BLEND_SRC_RGB, &src_rgb));
        glsafe(::glGetIntegerv(GL_BLEND_DST_RGB, &dst_rgb));
        glsafe(::glGetIntegerv(GL_BLEND_SRC_ALPHA, &src_alpha));
        glsafe(::glGetIntegerv(GL_BLEND_DST_ALPHA, &dst_alpha));
        glsafe(::glGetBooleanv(GL_DEPTH_WRITEMASK, &depth_write));
        glsafe(::glEnable(GL_BLEND));
        glsafe(::glDisable(GL_CULL_FACE));
        glsafe(::glBlendFunc(GL_SRC_ALPHA, GL_ONE_MINUS_SRC_ALPHA));
        glsafe(::glDepthMask(GL_FALSE));
        flat->start_using();
        uniforms(flat);
        const auto fill = [](GLModel &model, const ColorRGBA &color) {
            if (model.is_initialized()) {
                model.set_color(color);
                model.render();
            }
        };
        fill(m_hover_fill, m_pick_reference ? ColorRGBA(.05f, .93f, 1.f, .25f) : ColorRGBA(1.f, .87f, .24f, .26f));
        fill(m_selection_fill, ColorRGBA(1.f, .48f, .06f, .54f));
        fill(m_reference_fill, ColorRGBA(.05f, .93f, 1.f, .48f));
        flat->stop_using();
        glsafe(::glDepthMask(depth_write));
        glsafe(::glBlendFuncSeparate(src_rgb, dst_rgb, src_alpha, dst_alpha));
        if (!blend)
            glsafe(::glDisable(GL_BLEND));
        if (cull)
            glsafe(::glEnable(GL_CULL_FACE));
    }
    auto *thick = wxGetApp().get_shader("dashed_thick_lines");
    auto *shader = thick ? thick : flat;
    shader->start_using();
    uniforms(shader);
    if (thick) {
        const auto &viewport = camera.get_viewport();
        shader->set_uniform("viewport_size", Vec2d(viewport[2], viewport[3]));
        shader->set_uniform("dash_size", 1.f);
        shader->set_uniform("gap_size", 0.f);
    }
    const auto draw = [&](GLModel &model, float width, const ColorRGBA &color) {
        if (!model.is_initialized())
            return;
        if (thick)
            shader->set_uniform("width", width * m_imgui->get_style_scaling());
        model.set_color(color);
        model.render();
    };
    if (!m_preview.shape) {
        draw(m_selection_lines, 6.f, ink);
        draw(m_selection_lines, 3.f, orange);
        draw(m_hover_lines, 7.f, ink);
        draw(m_hover_lines, 4.f, m_pick_reference ? cyan : yellow);
        if (thick) {
            shader->set_uniform("dash_size", 5.f);
            shader->set_uniform("gap_size", 3.f);
        }
        draw(m_guide_lines, 2.5f, ColorRGBA(.41f, 1.f, .62f, 1.f));
        if (thick)
            shader->set_uniform("gap_size", 0.f);
    }
    if (m_preview.shape && m_preview_view == PreviewView::Overlay) {
        glsafe(::glDisable(GL_DEPTH_TEST));
        if (thick) {
            shader->set_uniform("dash_size", 5.f);
            shader->set_uniform("gap_size", 3.f);
        }
        draw(m_selection_lines, 5.f, ink);
        draw(m_selection_lines, 2.5f, orange);
        if (thick)
            shader->set_uniform("gap_size", 0.f);
    }
    if (m_request.edge)
        glsafe(::glDisable(GL_DEPTH_TEST));
    draw(m_reference_lines, 9.f, ink);
    draw(m_reference_lines, 5.f, cyan);
    shader->stop_using();
    glsafe(::glDepthFunc(depth_func));
    if (depth)
        glsafe(::glEnable(GL_DEPTH_TEST));
    else
        glsafe(::glDisable(GL_DEPTH_TEST));
}

void GLGizmoFaceEdit::on_render_input_window(float x, float y, float bottom_limit)
{
    poll();
    ImGuiPureWrap::begin(get_name(false), ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse);
    ImGui::SetWindowPos(ImVec2(x, std::max(0.f, std::min(y, bottom_limit - ImGui::GetWindowHeight()))), ImGuiCond_Always);
    if (!m_target) {
        ImGuiPureWrap::text(_u8L("Select one independent model part. Use Set as a Separated Object for shared copies."));
    } else if (m_analysis_failed) {
        ImGuiPureWrap::text(error_text(FE::Error::InvalidMesh));
    } else if (!m_analysis) {
        ImGuiPureWrap::text(_u8L("Analyzing faces..."));
    } else {
        const bool inches = wxGetApp().app_config->get_bool("use_inches");
        const bool angle = m_request.operation == FE::Operation::Rotate;
        const double scale = !angle && inches ? 1. / 25.4 : 1.;
        const char *unit = angle ? u8"°" : (inches ? "in" : "mm");
        const std::array<std::string, 6> labels{
            _u8L("Offset Face"), _u8L("Align to Face"), _u8L("Rotate Face"),
            _u8L("Translate Feature"), _u8L("Resize Hole"), _u8L("Move Hole")
        };
        if (ImGui::BeginCombo(_u8L("Operation").c_str(), labels[size_t(m_request.operation)].c_str())) {
            for (size_t i = m_holes ? 4 : 0; i < (m_holes ? labels.size() : 4); ++i) {
                if (ImGui::Selectable(labels[i].c_str(), i == size_t(m_request.operation)) && i != size_t(m_request.operation)) {
                    reset_selection();
                    m_request.operation = FE::Operation(i);
                    m_request.value = 0.;
                    m_request.opposite = false;
                }
            }
            ImGui::EndCombo();
        }
        const auto op = m_request.operation;
        const bool hole = hole_operation(op);
        const bool selected = hole ? bool(m_request.hole) : !m_request.patches.empty();
        if (!selected)
            ImGuiPureWrap::text(hole ? _u8L("Click the inner wall of a hole.") :
                (op == FE::Operation::Translate ? _u8L("Click each face of the feature. Click again to remove it.") : _u8L("Click a planar face.")));
        else if (!hole)
            ImGui::Text(_u8L("Selected faces: %d").c_str(), int(m_request.patches.size()));
        else
            ImGui::Text(_u8L("Selected hole: %d diameter stages").c_str(), int(m_request.hole->diameters.size()));

        const auto help = [&](const std::string &message) {
            ImGui::PushTextWrapPos(ImGui::GetCursorPosX() + 310.f * m_imgui->get_style_scaling());
            ImGuiPureWrap::text(message);
            ImGui::PopTextWrapPos();
        };
        ImGui::TextColored(ImVec4(1.f, .58f, .18f, 1.f), "%s", _u8L("Orange: editing selection").c_str());
        if ((op == FE::Operation::Offset || op == FE::Operation::Align) &&
            ImGui::Checkbox(_u8L("Follow perimeter chamfers").c_str(), &m_request.follow_chamfers)) {
            m_lines_dirty = true;
            invalidate_preview();
        }
        if (op == FE::Operation::MoveHole && !m_request.use_batch_targets && ImGui::Checkbox(_u8L("Set distance to reference edge").c_str(), &m_by_edge)) {
            m_request.edge.reset();
            m_pick_reference = false;
            m_hover_edge.reset();
            m_lines_dirty = true;
            invalidate_preview();
        }
        const bool needs_ref = op == FE::Operation::Align || op == FE::Operation::Rotate ||
            (op == FE::Operation::MoveHole && m_by_edge);
        const bool has_ref = op == FE::Operation::Align ? m_request.reference_patch >= 0 : bool(m_request.edge);
        if (op == FE::Operation::Align)
            help(_u8L("Reference face: pick a parallel face to set the perpendicular gap. Flush makes the faces coplanar."));
        if (op == FE::Operation::Rotate)
            help(_u8L("Axis edge: pick a straight edge of the selected face. The face rotates around this line."));
        if (op == FE::Operation::MoveHole && m_by_edge)
            help(_u8L("Reference edge: pick a straight edge in the hole plane. The entered distance is measured from the hole center perpendicular to the edge. The position along the edge stays fixed."));
        if (selected && needs_ref) {
            if (ImGuiPureWrap::button(op == FE::Operation::Align ? _u8L("Pick parallel face") :
                (op == FE::Operation::Rotate ? _u8L("Pick axis edge") : _u8L("Pick reference edge")))) {
                invalidate_preview();
                m_pick_reference = true;
                m_hover_face.reset();
                m_hover_edge.reset();
                m_lines_dirty = true;
            }
            ImGui::TextColored(ImVec4(.08f, .93f, 1.f, 1.f), "%s", (m_pick_reference ? _u8L("Click the cyan reference in the viewport.") :
                (has_ref ? _u8L("Cyan: reference selected") : _u8L("Reference required"))).c_str());
        }
        if (op == FE::Operation::Align || (op == FE::Operation::MoveHole && m_by_edge))
            if (ImGui::Checkbox(_u8L("Opposite side").c_str(), &m_request.opposite))
                invalidate_preview();
        if (op == FE::Operation::Offset) {
            const std::array<std::string, 4> directions{_u8L("Selected face normal"), "X", "Y", "Z"};
            const int patch = selected ? m_request.patches.front() : -1;
            if (ImGui::BeginCombo(_u8L("Offset direction").c_str(), directions[size_t(m_request.offset_axis)].c_str())) {
                for (size_t i = 0; i < directions.size(); ++i) {
                    const auto axis = FE::OffsetAxis(i);
                    const bool disabled = i != 0 && !FE::offset_direction(*m_analysis, patch, axis);
                    m_imgui->disabled_begin(disabled);
                    if (ImGui::Selectable(directions[i].c_str(), axis == m_request.offset_axis)) {
                        m_request.offset_axis = axis;
                        m_chamfer_limits = FE::chamfer_offset_limits(*m_analysis, patch, axis);
                        invalidate_preview();
                    }
                    m_imgui->disabled_end();
                }
                ImGui::EndCombo();
            }
            help(_u8L("Positive distance follows the arrow. An axis parallel to the selected face cannot offset it."));
        }
        if (op == FE::Operation::Translate) {
            const auto to_work = m_analysis->geometry->from_work.inverse();
            const auto axis_valid = [&](int axis) {
                if (!m_feature_frame)
                    return true;
                const FE::Vec3 dir = to_work * FE::Vec3::Unit(axis);
                return (dir - dir.dot(m_feature_frame->normal) * m_feature_frame->normal).norm() > m_analysis->geometry->tolerance;
            };
            if (m_direction < 3 && !axis_valid(m_direction)) {
                for (int axis = 0; axis < 3; ++axis)
                    if (axis_valid(axis)) {
                        m_direction = axis;
                        break;
                    }
            }
            if (ImGui::BeginCombo(_u8L("Direction in part coordinates").c_str(),
                (m_direction == 3 ? _u8L("Custom direction") : std::string(1, "XYZ"[m_direction])).c_str())) {
                for (int axis = 0; axis < 3; ++axis) {
                    const char name[] = {"XYZ"[axis], '\0'};
                    const bool valid = axis_valid(axis);
                    m_imgui->disabled_begin(!valid);
                    if (ImGui::Selectable(name, m_direction == axis) && valid) {
                        m_direction = axis;
                        invalidate_preview();
                    }
                    m_imgui->disabled_end();
                }
                ImGui::EndCombo();
            }
            if (m_direction < 3)
                m_request.direction = to_work * FE::Vec3::Unit(m_direction);
        }
        if (op == FE::Operation::MoveHole && !m_by_edge && m_request.hole) {
            const auto &normal = m_request.hole->axis;
            const FE::Vec3 zero = hole_angle_zero(*m_analysis, normal);
            FE::Vec3 heading = in_hole_plane(m_request.direction, normal);
            if (heading.squaredNorm() < 1e-8) {
                heading = zero;
                m_request.direction = heading;
            }
            double degrees = std::atan2(normal.dot(zero.cross(heading)), zero.dot(heading)) * 180. / PI;
            help(_u8L("Drag X, Y or Z to move in the hole plane. The angle ring turns the direction around the hole axis."));
            ImGui::SetNextItemWidth(100.f * m_imgui->get_style_scaling());
            if (ImGui::InputDouble(_u8L("Direction angle (degrees)").c_str(), &degrees, 0., 0., "%.2f") && std::isfinite(degrees)) {
                m_request.direction = Eigen::AngleAxisd(std::remainder(degrees, 360.) * PI / 180., normal) * zero;
                m_direction = 3;
                invalidate_preview();
            }
        }
        if (hole && m_request.hole && (op == FE::Operation::Diameter || !m_by_edge)) {
            const auto &diameters = m_request.hole->diameters;
            const int sides = m_request.hole->profile.min_gon_sides;
            if (sides >= 3 && sides <= 32 && !diameters.empty()) {
                const double bore = *std::min_element(diameters.begin(), diameters.end());
                ImGui::Text(_u8L("Reference hole: %d sides, estimated inscribed Ø %.4f %s").c_str(),
                    sides, bore * std::cos(PI / sides) * scale, unit);
            }
            using Scope = FE::HoleMatchScope;
            m_imgui->disabled_begin(m_worker.valid());
            auto scope_button = [&](const std::string &title, Scope scope) {
                if (!ImGui::RadioButton(title.c_str(), m_scope == scope) || scope == m_scope)
                    return;
                invalidate_preview();
                m_scope = scope;
                m_request.use_batch_targets = scope != Scope::Single;
                m_request.target_holes.clear();
                m_matches.clear();
                m_skipped = {};
                m_lines_dirty = true;
                if (m_request.use_batch_targets)
                    start(Job::MatchHoles);
            };
            scope_button(_u8L("Single hole"), Scope::Single);
            ImGui::SameLine();
            scope_button(_u8L("Parallel matches"), Scope::ParallelSameSpec);
            if (op == FE::Operation::Diameter) {
                ImGui::SameLine();
                scope_button(_u8L("All directions"), Scope::AllSameSpec);
            } else if (m_request.use_batch_targets)
                help(_u8L("Move selected parallel holes together, keeping their spacing."));
            if (m_request.use_batch_targets) {
                auto &targets = m_request.target_holes;
                ImGui::Text(_u8L("Selected holes: %d / %d").c_str(), int(targets.size()), int(m_matches.size()));
                ImGui::Text(_u8L("Skipped openings: %d coarse, %d irregular").c_str(),
                    int(m_skipped.coarse_polygon_openings), int(m_skipped.non_closed_or_irregular));
                if (ImGui::TreeNode(_u8L("Review matching holes").c_str())) {
                    ImGui::BeginChild("##matched", ImVec2(0, 105.f * m_imgui->get_style_scaling()));
                    for (size_t i = 0; i < m_matches.size(); ++i) {
                        const auto &h = m_matches[i];
                        const auto it = std::find(targets.begin(), targets.end(), h);
                        bool checked = it != targets.end();
                        const auto &a = *m_analysis->geometry;
                        const Vec3d p = m_target->pose * (a.local_origin + a.from_work * h->center);
                        char label[128];
                        std::snprintf(label, sizeof(label), "#%d  X %.3f  Y %.3f  Z %.3f %s", int(i + 1),
                            p.x() * scale, p.y() * scale, p.z() * scale, unit);
                        if (ImGui::Checkbox(label, &checked)) {
                            if (checked) targets.push_back(h);
                            else targets.erase(it);
                            m_lines_dirty = true;
                            invalidate_preview();
                        }
                    }
                    ImGui::EndChild();
                    ImGui::TreePop();
                }
            }
            m_imgui->disabled_end();
        }
        if (op == FE::Operation::Diameter && m_request.hole) {
            const auto &diameters = m_request.hole->diameters;
            m_imgui->disabled_begin(m_worker.valid());
            bool delta = m_request.diameter_mode == FE::DiameterEditMode::DeltaOffset;
            if (ImGui::Checkbox(_u8L("Diameter offset (ΔØ)").c_str(), &delta)) {
                m_request.diameter_mode = delta ? FE::DiameterEditMode::DeltaOffset : FE::DiameterEditMode::TargetDiameter;
                invalidate_preview();
            }
            auto &values = delta ? m_request.diameter_deltas : m_request.diameter_targets;
            help(_u8L("Set each diameter independently. A countersink keeps its depth and adjusts its slope to join the new rims."));
            for (size_t i = 0; i < diameters.size(); ++i) {
                char label[120];
                const auto format = _u8L("Stage %d: current Ø %.4f %s");
                std::snprintf(label, sizeof(label), format.c_str(), int(i + 1), diameters[i] * scale, unit);
                double target = values[i] * scale;
                ImGui::PushID(int(i));
                ImGui::SetNextItemWidth(92.f * m_imgui->get_style_scaling());
                if (ImGui::InputDouble(label, &target, 0., 0., "%.4f")) {
                    values[i] = target / scale;
                    invalidate_preview();
                }
                ImGui::PopID();
            }
            m_imgui->disabled_end();
        }

        if (op != FE::Operation::Diameter) {
            double number = m_request.value * scale;
            const std::string label = (angle ? _u8L("Angle") : (op == FE::Operation::Align || (op == FE::Operation::MoveHole && m_by_edge)
                ? _u8L("Target distance") : _u8L("Displacement"))) + " (" + unit + ")";
            ImGui::SetNextItemWidth(100.f * m_imgui->get_style_scaling());
            if (ImGui::InputDouble(label.c_str(), &number, 0., 0., "%.4f")) {
                m_request.value = number / scale;
                invalidate_preview();
            }
        }
        if (selected && op == FE::Operation::Translate && ImGui::InputDouble(_u8L("Feature rotation (degrees)").c_str(),
            &m_request.feature_angle, 0., 0., "%.2f"))
            invalidate_preview();
        if (op == FE::Operation::Align && ImGuiPureWrap::button(_u8L("Make flush"))) {
            m_request.value = 0.;
            invalidate_preview();
        }

        bool outside_limits = false;
        if (selected && op == FE::Operation::Rotate && m_request.edge) {
            const auto [lo, hi] = m_rotation_limits;
            outside_limits = !std::isfinite(m_request.value) || m_request.value < lo || m_request.value > hi;
            ImGui::Text(_u8L("Rotation limits: %.3f to %.3f degrees").c_str(),
                std::ceil(lo * 1000.) / 1000., std::floor(hi * 1000.) / 1000.);
        }
        if (hole && m_request.hole && !m_request.use_batch_targets && m_request.hole->diameters.size() == 1 &&
            (op == FE::Operation::Diameter || !m_by_edge)) {
            const bool move = op == FE::Operation::MoveHole;
            if (!m_opening_limits || (move && !m_limit_direction.isApprox(m_request.direction))) {
                m_limit_direction = m_request.direction;
                m_opening_limits = FE::opening_limits(*m_analysis, *m_request.hole, move, m_limit_direction);
            }
            auto [lo, hi] = *m_opening_limits;
            const bool delta = m_request.diameter_mode == FE::DiameterEditMode::DeltaOffset;
            if (!move && delta) {
                lo -= m_request.hole->diameters.front();
                hi -= m_request.hole->diameters.front();
            }
            const double value = move ? m_request.value :
                (delta ? m_request.diameter_deltas.front() : m_request.diameter_targets.front());
            if (std::isfinite(lo) && std::isfinite(hi)) {
                outside_limits = !std::isfinite(value) || value < lo || value > hi;
                if (outside_limits) ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.f, .35f, .2f, 1.f));
                ImGui::Text(_u8L("Opening limits: %.4f to %.4f %s").c_str(),
                    std::ceil(lo * scale * 10000.) / 10000., std::floor(hi * scale * 10000.) / 10000., unit);
                if (outside_limits) ImGui::PopStyleColor();
            }
        }
        if (op == FE::Operation::Offset && selected && m_chamfer_limits) {
            const auto [lo, hi] = *m_chamfer_limits;
            outside_limits = !std::isfinite(m_request.value) || m_request.value < lo || m_request.value > hi;
            if (outside_limits)
                ImGui::PushStyleColor(ImGuiCol_Text, ImVec4(1.f, .35f, .2f, 1.f));
            ImGui::Text(_u8L("Chamfer offset: min %.4f, max %.4f %s").c_str(),
                std::ceil(lo * scale * 10000.) / 10000., std::floor(hi * scale * 10000.) / 10000., unit);
            if (outside_limits)
                ImGui::PopStyleColor();
        }
        m_imgui->disabled_begin(outside_limits || !selected || (m_request.use_batch_targets && m_request.target_holes.empty()) ||
            (needs_ref && (!has_ref || m_pick_reference)) || m_worker.valid());
        const bool preview = ImGuiPureWrap::button(_u8L("Preview"));
        m_imgui->disabled_end();
        ImGui::SameLine();
        m_imgui->disabled_begin(outside_limits || !m_preview.shape || m_worker.valid());
        const bool apply_now = ImGuiPureWrap::button(_u8L("Apply"));
        m_imgui->disabled_end();
        ImGui::SameLine();
        const bool clear = ImGuiPureWrap::button(_u8L("Clear"));
        if (preview) {
            invalidate_preview();
            start(Job::Preview);
        }
        if (clear)
            reset_selection();
        else if (apply_now)
            apply();
        if (m_worker.valid())
            ImGuiPureWrap::text((m_job == Job::FindHole || m_job == Job::MatchHoles) ? _u8L("Identifying the hole...") :
                m_job == Job::Hull ? _u8L("Preparing to apply...") : _u8L("Computing preview..."));
        else if (m_preview.shape) {
            const std::array<std::string, 3> views{_u8L("Overlay"), _u8L("Before edit"), _u8L("After edit")};
            if (ImGui::BeginCombo(_u8L("Compare shapes").c_str(), views[size_t(m_preview_view)].c_str())) {
                for (size_t i = 0; i < views.size(); ++i)
                    if (ImGui::Selectable(views[i].c_str(), size_t(m_preview_view) == i)) {
                        m_preview_view = PreviewView(i);
                        set_dirty();
                    }
                ImGui::EndCombo();
            }
            if (m_preview_view == PreviewView::Overlay)
                help(_u8L("Orange dashes: original outline. Blue solid: edited shape."));
            ImGuiPureWrap::text(_u8L("Preview ready. Apply to update the model."));
            if (const int obj_idx = m_parent.get_selection().get_object_idx(); obj_idx >= 0) {
                const bool use_inches = wxGetApp().app_config->get_bool("use_inches");
                const auto *model_obj = wxGetApp().plater()->model().objects[obj_idx];
                PinnedMeasurementsOverlay::render_preview_summary(
                    *model_obj, size_t(std::max(0, m_parent.get_selection().get_instance_idx())),
                    m_parent.section_planes(), this, use_inches, 360.f * m_imgui->get_style_scaling());
            }
        }
        if (!m_worker.valid() && m_error != FE::Error::None)
            help(error_text(m_error));
    }
    if (const int obj_idx = m_parent.get_selection().get_object_idx(); obj_idx >= 0) {
        const auto *model_obj = wxGetApp().plater()->model().objects[obj_idx];
        if (model_obj && !model_obj->volumes.empty()) {
            const ModelVolume *vol = model_obj->volumes.front();
            if (vol->has_valid_step_topology())
                ImGuiPureWrap::text(_u8L("STEP exact topology active"));
            if (!vol->edit_recipe.empty())
                ImGui::Text(_u8L("Edit recipe: %d step(s) (see Feature Tree)").c_str(), int(vol->edit_recipe.steps.size()));
        }
    }
    const bool close = ImGuiPureWrap::button(_u8L("Cancel"));
    ImGuiPureWrap::end();
    if (close) {
        m_parent.get_gizmos_manager().open_gizmo(m_holes ? GLGizmosManager::HoleEdit : GLGizmosManager::FaceEdit);
        return;
    }
    render_handles();
}

void GLGizmoFaceEdit::render_handles()
{
    if (!m_analysis || m_pick_reference || !std::isfinite(m_request.value))
        return;
    const auto op = m_request.operation;
    const bool offset = op == FE::Operation::Offset;
    std::optional<FE::Vec3> offset_vector;
    const bool feature = op == FE::Operation::Translate;
    const bool hole = op == FE::Operation::MoveHole;
    if ((!offset && !feature && !hole) || (hole ? !m_request.hole : m_request.patches.empty()))
        return;

    const auto &a = *m_analysis->geometry;
    int patch = m_request.patches.empty() ? -1 : m_request.patches.front();
    FE::Vec3 center = FE::Vec3::Zero(), normal = FE::Vec3::UnitZ(), shift = FE::Vec3::Zero();
    if (hole) {
        center = m_request.hole->center;
        normal = m_request.hole->axis;
        if (const auto displacement = FE::hole_displacement(*m_analysis, m_request))
            shift = *displacement;
    } else if (feature && m_feature_frame) {
        const auto &frame = m_feature_frame;
        center = frame->center;
        normal = frame->normal;
        const FE::Vec3 in_plane = m_request.direction - normal.dot(m_request.direction) * normal;
        if (in_plane.norm() > a.tolerance)
            shift = m_request.value * in_plane.normalized();
    } else {
        const auto &loops = m_analysis->patches[patch].loops;
        if (loops.empty())
            return;
        for (const auto &edge : loops.front())
            center += a.mesh.vertices[edge.from];
        center /= double(loops.front().size());
        if (offset) {
            normal = a.patch_normals[patch];
            offset_vector = FE::offset_direction(*m_analysis, patch, m_request.offset_axis);
            if (!offset_vector)
                return;
            shift = m_request.value * *offset_vector;
        }
    }
    const auto &camera = wxGetApp().plater()->get_camera();
    const auto &viewport = camera.get_viewport();
    const Matrix4d projection = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const auto screen = [&](const FE::Vec3 &p) -> std::optional<Vec2d> {
        const Vec3d world = m_target->pose * (a.local_origin + a.from_work * p);
        const Vec4d projected = projection * Vec4d(world.x(), world.y(), world.z(), 1.);
        if (!projected.allFinite() || projected.w() <= 0.)
            return std::nullopt;
        return Vec2d(viewport[0] + .5 * viewport[2] * (1. + projected.x() / projected.w()),
            .5 * viewport[3] * (1. - projected.y() / projected.w()));
    };
    if (hole) {
        const FE::Vec3 toward_camera = m_target->pose.linear() * a.from_work * normal;
        const bool front_is_positive = toward_camera.dot(camera.get_dir_forward()) < 0.;
        std::optional<double> front_opening;
        for (int opening : m_request.hole->openings) {
            const auto &loops = m_analysis->patches[opening].loops;
            if (loops.empty() || loops.front().empty())
                continue;
            const double height = normal.dot(a.mesh.vertices[loops.front().front().from] - center);
            if (!front_opening || (front_is_positive ? height > *front_opening : height < *front_opening))
                front_opening = height;
        }
        if (front_opening)
            center += *front_opening * normal;
    }
    const FE::Vec3 point = hole && !m_by_edge ? center : FE::Vec3(center + shift);
    const auto origin = screen(point);
    if (!origin)
        return;
    const double scale = m_imgui->get_style_scaling();
    const double radius = (hole ? 53. : 34.) * scale;
    const double margin = (hole ? 87. : 48.) * scale;
    const Vec2d anchor(std::clamp(origin->x(), margin, std::max(margin, viewport[2] - margin)),
        std::clamp(origin->y(), margin, std::max(margin, viewport[3] - margin)));
    const auto to_imgui = [](const Vec2d &v) { return ImVec2(float(v.x()), float(v.y())); };
    const auto projection_of = [&](const FE::Vec3 &direction) -> Vec2d {
        const auto step = screen(point + direction);
        if (step)
            return *step - *origin;
        return Vec2d::Zero();
    };

    const bool by_edge = hole && m_by_edge;
    const FE::Vec3 u = normal.unitOrthogonal(), v = normal.cross(u);
    const Vec2d du = projection_of(u), dv = projection_of(v);
    const double orientation = du.x() * dv.y() - du.y() * dv.x();
    Vec2d linear(0., -std::max(1., camera.get_zoom()));
    bool move_enabled = !by_edge || bool(m_request.edge);
    if (offset_vector) {
        const Vec2d projected = projection_of(*offset_vector);
        if (projected.squaredNorm() > .5)
            linear = projected;
        else
            move_enabled = false;
    }
    if (by_edge && move_enabled) {
        FE::Request next = m_request;
        next.value += 1.;
        const auto target = FE::hole_displacement(*m_analysis, next);
        move_enabled = bool(target);
        if (target && projection_of(*target - shift).squaredNorm() > .5)
            linear = projection_of(*target - shift);
    }

    const auto grip = [&](const char *window, const char *label, const Vec2d &at, const std::string &tooltip, bool enabled, ImVec4 color = ImVec4(.14f, .22f, .31f, .96f)) -> Vec2d {
        ImGui::SetNextWindowPos(to_imgui(at), ImGuiCond_Always, ImVec2(.5f, .5f));
        ImGui::Begin(window, nullptr, ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoDecoration |
            ImGuiWindowFlags_NoBackground | ImGuiWindowFlags_NoSavedSettings | ImGuiWindowFlags_NoMove |
            ImGuiWindowFlags_NoFocusOnAppearing);
        m_imgui->disabled_begin(!enabled);
        ImGui::PushStyleColor(ImGuiCol_Button, color);
        ImGui::PushStyleColor(ImGuiCol_ButtonHovered, ImVec4(.16f, .47f, .62f, 1.f));
        ImGui::Button(label, ImVec2(float(38. * scale), float(29. * scale)));
        const bool dragging = enabled && ImGui::IsItemActive() && ImGui::IsMouseDragging(ImGuiMouseButton_Left, 0.f);
        if (ImGui::IsItemHovered(ImGuiHoveredFlags_AllowWhenDisabled))
            ImGui::SetTooltip("%s", tooltip.c_str());
        ImGui::PopStyleColor(2);
        m_imgui->disabled_end();
        ImGui::End();
        const auto delta = ImGui::GetIO().MouseDelta;
        return dragging ? Vec2d(delta.x, delta.y) : Vec2d::Zero();
    };
    if (!offset)
        ImGui::GetForegroundDrawList()->AddCircle(to_imgui(anchor), float(radius), IM_COL32(53, 212, 236, 160), 40, float(1.8 * scale));
    if (hole && !by_edge) {
        const auto to_work = a.from_work.inverse();
        const std::array<ImVec4, 3> colors{ImVec4(.85f, .21f, .21f, 1.f),
            ImVec4(.19f, .59f, .27f, 1.f), ImVec4(.24f, .42f, .86f, 1.f)};
        auto *draw = ImGui::GetForegroundDrawList();
        const Vec2d move = projection_of(shift);
        if (move.squaredNorm() > 1.)
            draw->AddLine(to_imgui(anchor), to_imgui(anchor + move), IM_COL32(241, 187, 64, 235), float(2. * scale));
        for (int axis = 0; axis < 3; ++axis) {
            const FE::Vec3 part_axis = to_work * FE::Vec3::Unit(axis);
            const FE::Vec3 in_plane = in_hole_plane(part_axis, normal);
            const Vec2d projected = projection_of(in_plane);
            const bool enabled = in_plane.squaredNorm() > 1e-8 && projected.squaredNorm() > 1e-6;
            Vec2d screen_axis = enabled ? projected : projection_of(part_axis);
            if (screen_axis.squaredNorm() < 1e-6) {
                const double angle = (-90. + 120. * (axis + 1)) * PI / 180.;
                screen_axis = Vec2d(std::cos(angle), std::sin(angle));
            }
            const Vec2d end = (radius + 17. * scale) * screen_axis.normalized();
            const Vec2d tip = anchor + end - 18. * scale * end.normalized();
            const Vec2d back = tip - 10. * scale * end.normalized();
            const Vec2d wing = (5. * scale / end.norm()) * Vec2d(-end.y(), end.x());
            const ImU32 color = enabled ? ImGui::ColorConvertFloat4ToU32(colors[axis]) : IM_COL32(135, 142, 151, 255);
            draw->AddLine(to_imgui(anchor), to_imgui(tip), color, float(3. * scale));
            draw->AddTriangleFilled(to_imgui(tip), to_imgui(back + wing), to_imgui(back - wing), color);
            const char *id = std::array{"##hole_X", "##hole_Y", "##hole_Z"}[axis];
            const char label[] = {"XYZ"[axis], '\0'};
            const Vec2d drag = grip(id, label, anchor + end,
                enabled ? _u8L("Drag along this axis projected onto the hole plane.") :
                _u8L("This axis is unavailable in the current hole plane or view."), enabled, colors[axis]);
            if (drag.squaredNorm() > 0.) {
                const FE::Vec3 next = shift + (drag.dot(projected) / projected.squaredNorm()) * in_plane;
                if (next.squaredNorm() > 1e-16)
                    m_request.direction = next.normalized();
                m_request.value = next.norm();
                m_direction = 3;
                invalidate_preview();
            }
        }
    }
    Vec2d move_grip = anchor + Vec2d(by_edge ? radius : 0., 0.);
    if (offset && move_enabled) {
        const Vec2d arrow = radius * linear.normalized();
        const Vec2d tip = anchor + arrow;
        const Vec2d back = tip - 10. * scale * linear.normalized();
        const Vec2d wing = 5. * scale * Vec2d(-linear.y(), linear.x()).normalized();
        auto *draw = ImGui::GetForegroundDrawList();
        const ImU32 color = IM_COL32(77, 226, 181, 255);
        draw->AddLine(to_imgui(anchor), to_imgui(tip), color, float(3. * scale));
        draw->AddTriangleFilled(to_imgui(tip), to_imgui(back + wing), to_imgui(back - wing), color);
        move_grip += arrow + 20. * scale * linear.normalized();
    }
    const char *move_label = "Move";
    if (offset) {
        static constexpr const char *labels[] = {"N", "X", "Y", "Z"};
        move_label = labels[size_t(m_request.offset_axis)];
    }
    const Vec2d drag = hole && !by_edge ? Vec2d::Zero() : grip("##face_edit_translation", move_label, move_grip,
        offset ? _u8L("Drag to offset the face. Preview checks the resulting mesh.") :
        _u8L("Drag to move. A reference edge constrains movement to its perpendicular."), move_enabled);
    if (drag.squaredNorm() > 0.) {
        if (offset || by_edge) {
            m_request.value += drag.dot(linear) / linear.squaredNorm();
            if (offset && m_chamfer_limits)
                m_request.value = std::clamp(m_request.value, m_chamfer_limits->first, m_chamfer_limits->second);
            if (by_edge)
                m_request.value = std::max(0., m_request.value);
        } else {
            FE::Vec3 delta = FE::Vec3::Zero();
            if (std::abs(orientation) > .5) {
                delta = ((drag.x() * dv.y() - drag.y() * dv.x()) * u +
                    (du.x() * drag.y() - du.y() * drag.x()) * v) / orientation;
            } else if (std::max(du.squaredNorm(), dv.squaredNorm()) > .5) {
                const bool use_u = du.squaredNorm() > dv.squaredNorm();
                const Vec2d &d = use_u ? du : dv;
                delta = (use_u ? u : v) * (drag.dot(d) / d.squaredNorm());
            }
            const FE::Vec3 next = shift + delta;
            if (next.norm() > a.tolerance)
                m_request.direction = next.normalized();
            m_request.value = next.norm();
            m_direction = 3;
        }
        invalidate_preview();
    }
    if (offset)
        return;

    const Vec2d ring_grip = hole ? Vec2d(.707, -.707) * radius : Vec2d(0., -radius);
    const Vec2d turn = grip("##face_edit_rotation", hole ? "Deg" : "Rot", anchor + ring_grip,
        feature ? _u8L("Drag the ring to rotate the feature on its base.") :
        by_edge ? _u8L("The reference edge fixes the movement direction.") :
        _u8L("Drag the ring to turn the hole movement direction in its plane."), !by_edge);
    if (turn.squaredNorm() > 0.) {
        const ImVec2 mouse = ImGui::GetIO().MousePos;
        const Vec2d now = Vec2d(mouse.x, mouse.y) - anchor, before = now - turn;
        if (now.norm() > 3. && before.norm() > 3.) {
            const double angle = std::atan2(before.x() * now.y() - before.y() * now.x(), before.dot(now)) *
                (orientation >= 0. ? 1. : -1.);
            if (feature) {
                m_request.feature_angle = std::remainder(m_request.feature_angle + angle * 180. / PI, 360.);
            } else {
                const FE::Vec3 heading = m_request.direction - normal.dot(m_request.direction) * normal;
                const FE::Vec3 direction = heading.norm() > a.tolerance ? FE::Vec3(heading.normalized()) : u;
                m_request.direction = Eigen::AngleAxisd(angle, normal) * direction;
                m_direction = 3;
            }
            invalidate_preview();
        }
    }
}

} // namespace Slic3r::GUI
