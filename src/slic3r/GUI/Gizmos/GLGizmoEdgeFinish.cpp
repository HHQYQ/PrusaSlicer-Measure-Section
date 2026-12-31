///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include <chrono>
#include "GLGizmoEdgeFinish.hpp"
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
#include "libslic3r/Flow.hpp"
#include "libslic3r/HoleTable.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/PresetBundle.hpp"
#include "libslic3r/StepTopology.hpp"
#include "libslic3r/ViewTransparency.hpp"

#include <GL/glew.h>
#include <wx/glcanvas.h>
#include <wx/settings.h>
#include <algorithm>
#include <limits>
#include <set>
#include <unordered_map>

namespace Slic3r::GUI {
namespace EF = Slic3r::MeshEdgeFinish;
namespace GR = Slic3r::GeometryRecognition;
namespace {

GR::SharedAnalysisCache<EF::Analysis> &shared_ef_analysis_cache()
{
    static GR::SharedAnalysisCache<EF::Analysis> cache;
    return cache;
}

bool edge_is_step_analytical(const EF::Analysis &analysis, const EF::Edge &edge)
{
    if (!analysis.step_topology || edge.segments.empty())
        return false;
    if (edge.kind == EF::Kind::Rim) {
        for (const EF::Segment &s : edge.segments) {
            const OCCTFaceTopology *ft_a = s.face >= 0 ? analysis.step_topology->face_for_triangle(size_t(s.face)) : nullptr;
            const OCCTFaceTopology *ft_b = s.other_face >= 0 ? analysis.step_topology->face_for_triangle(size_t(s.other_face)) : nullptr;
            const bool cyl_a = ft_a && ft_a->kind == OCCTSurfaceKind::Cylinder && ft_a->radius > 0.;
            const bool cyl_b = ft_b && ft_b->kind == OCCTSurfaceKind::Cylinder && ft_b->radius > 0.;
            if (!cyl_a && !cyl_b)
                return false;
        }
        return true;
    }
    for (const EF::Segment &s : edge.segments) {
        const OCCTFaceTopology *ft_a = s.face >= 0 ? analysis.step_topology->face_for_triangle(size_t(s.face)) : nullptr;
        const OCCTFaceTopology *ft_b = s.other_face >= 0 ? analysis.step_topology->face_for_triangle(size_t(s.other_face)) : nullptr;
        if (!ft_a || !ft_b || ft_a->kind != OCCTSurfaceKind::Plane || ft_b->kind != OCCTSurfaceKind::Plane)
            return false;
    }
    return true;
}

uint16_t find_coarse_circular_loop(const EF::Analysis &analysis, const std::set<size_t> &hit_facets)
{
    if (analysis.step_topology || hit_facets.empty())
        return 0;

    std::unordered_map<int, size_t> patch_seed;
    for (size_t f : hit_facets) {
        if (f < analysis.face_patch.size() && analysis.face_patch[f] >= 0)
            patch_seed.emplace(analysis.face_patch[f], f);
        if (f < analysis.face_neighbors.size()) {
            for (int nb : analysis.face_neighbors[f])
                if (nb >= 0 && size_t(nb) < analysis.face_patch.size() && analysis.face_patch[size_t(nb)] >= 0)
                    patch_seed.emplace(analysis.face_patch[size_t(nb)], size_t(nb));
        }
    }
    if (patch_seed.empty())
        return 0;

    uint16_t min_corners = 0;
    const size_t num_faces = analysis.mesh.indices.size();
    std::vector<size_t> bfs_queue;
    std::set<size_t> visited_faces;

    for (const auto &[patch, seed_face] : patch_seed) {
        if (patch < 0 || size_t(patch) >= analysis.patch_normals.size())
            continue;
        const EF::Vec3 &normal = analysis.patch_normals[size_t(patch)];
        bfs_queue.assign(1, seed_face);
        visited_faces.clear();
        visited_faces.insert(seed_face);

        struct HE { int from, to; };
        std::vector<HE> hes;
        for (size_t qi = 0; qi < bfs_queue.size() && bfs_queue.size() <= 8192; ++qi) {
            const size_t f = bfs_queue[qi];
            const auto &tri = analysis.mesh.indices[f];
            for (int slot = 0; slot < 3; ++slot) {
                const int nb = (f < analysis.face_neighbors.size()) ? analysis.face_neighbors[f][slot] : -1;
                if (nb >= 0 && size_t(nb) < num_faces && analysis.face_patch[size_t(nb)] == patch) {
                    if (visited_faces.insert(size_t(nb)).second)
                        bfs_queue.push_back(size_t(nb));
                } else {
                    hes.push_back({tri[slot], tri[(slot + 1) % 3]});
                }
            }
        }
        if (hes.size() < 3)
            continue;

        std::unordered_map<int, std::vector<size_t>> adj;
        adj.reserve(hes.size());
        for (size_t i = 0; i < hes.size(); ++i)
            adj[hes[i].from].push_back(i);

        std::vector<char> used(hes.size(), 0);
        for (size_t start = 0; start < hes.size(); ++start) {
            if (used[start])
                continue;
            std::vector<int> loop_verts;
            size_t cur = start;
            bool closed = false;
            while (!used[cur]) {
                used[cur] = 1;
                loop_verts.push_back(hes[cur].from);
                const int next_v = hes[cur].to;
                if (next_v == hes[start].from) {
                    closed = true;
                    break;
                }
                auto it = adj.find(next_v);
                if (it == adj.end())
                    break;
                size_t next_idx = hes.size();
                for (size_t cand : it->second)
                    if (!used[cand]) {
                        next_idx = cand;
                        break;
                    }
                if (next_idx >= hes.size())
                    break;
                cur = next_idx;
            }
            if (!closed || loop_verts.size() < 3)
                continue;

            const std::vector<int> corners = GR::extract_loop_corner_indices(
                loop_verts, analysis.mesh.vertices, 1e-4);
            if (corners.size() < 3 || corners.size() >= 24)
                continue;

            EF::Vec3 area = EF::Vec3::Zero();
            const EF::Vec3 &orig = analysis.mesh.vertices[size_t(corners.front())];
            std::vector<Vec3d> corner_pts;
            corner_pts.reserve(corners.size());
            for (size_t i = 0; i < corners.size(); ++i) {
                const EF::Vec3 &p = analysis.mesh.vertices[size_t(corners[i])];
                const EF::Vec3 &q = analysis.mesh.vertices[size_t(corners[(i + 1) % corners.size()])];
                area += (p - orig).cross(q - orig);
                corner_pts.push_back(p);
            }
            const bool is_inner = area.dot(normal) < -analysis.tolerance * analysis.tolerance;
            bool regular_small = false;
            if (is_inner && (corners.size() == 3 || corners.size() == 4)) {
                const double len0 = (corner_pts.front() - corner_pts.back()).norm();
                regular_small = len0 > analysis.tolerance;
                for (size_t i = 1; i < corner_pts.size() && regular_small; ++i) {
                    const double leni = (corner_pts[i] - corner_pts[i - 1]).norm();
                    const double m = std::max(len0, leni);
                    if (m <= 1e-9 || std::abs(leni - len0) > std::max(1e-4, 0.05 * m))
                        regular_small = false;
                }
            }
            if ((is_inner && (corners.size() >= 5 || regular_small)) || (!is_inner && corners.size() >= 5)) {
                if (auto fit = GR::fit_circle_pca_2d(corner_pts, &normal)) {
                    if (fit->radius >= 0.02 && fit->max_residual <= std::max(0.05, 0.05 * fit->radius)) {
                        const uint16_t c_cnt = static_cast<uint16_t>(corners.size());
                        min_corners = (min_corners == 0) ? c_cnt : std::min(min_corners, c_cnt);
                    }
                }
            }
        }
    }
    return min_corners;
}

std::string error_text(EF::Error error)
{
    switch (error) {
    case EF::Error::InvalidMesh: return _u8L("Edge finishing requires one closed, connected mesh without self-intersections.");
    case EF::Error::InvalidSize: return _u8L("Enter a positive size that can be represented by this mesh.");
    case EF::Error::Adjacent: return _u8L("Selected edges meet. Remove one of the highlighted edges.");
    case EF::Error::TooLarge: return _u8L("The size exceeds the available space at the highlighted edge.");
    case EF::Error::Overlap: return _u8L("The cuts touch or overlap. Reduce the size or remove an edge.");
    case EF::Error::ProtectedFace: return _u8L("The cut reaches a neighboring surface. Reduce the size.");
    case EF::Error::BooleanFailed: return _u8L("The result could not be verified as a solid mesh. Try a smaller size or fewer edges.");
    default: return {};
    }
}

double min_z(const indexed_triangle_set &mesh, const Transform3d &world)
{
    double z = std::numeric_limits<double>::infinity();
    for (const auto &v : mesh.vertices)
        z = std::min(z, world.linear().row(2).dot(v.cast<double>()) + world.translation().z());
    return z;
}

} // namespace

GLGizmoEdgeFinish::GLGizmoEdgeFinish(GLCanvas3D &canvas)
    : GLGizmoBase(canvas, "edge_finish.svg", 16)
{}

GLGizmoEdgeFinish::~GLGizmoEdgeFinish()
{
    if (m_cancel)
        m_cancel->store(true);
    if (m_worker.valid())
        m_worker.wait();
}

bool GLGizmoEdgeFinish::on_is_selectable() const
{
#ifdef _WIN64
    return m_parent.current_printer_technology() == ptFFF;
#else
    return false;
#endif
}

bool GLGizmoEdgeFinish::on_is_activable() const
{
    const Selection &selection = m_parent.get_selection();
    return on_is_selectable() && !selection.is_empty() && !selection.is_wipe_tower() && !m_parent.is_layers_editing_enabled();
}

std::string GLGizmoEdgeFinish::on_get_name() const { return _u8L("Chamfer / Fillet"); }

std::optional<GLGizmoEdgeFinish::Target> GLGizmoEdgeFinish::selected_target() const
{
    const Selection &selection = m_parent.get_selection();
    if (!on_is_activable() || !selection.is_single_full_instance() || selection.get_mode() != Selection::Instance ||
        selection.get_volume_idxs().size() != 1)
        return std::nullopt;
    const GLVolume &scene = *selection.get_first_volume();
    if (scene.object_idx() < 0 || scene.volume_idx() != 0)
        return std::nullopt;
    const ModelObject *object = selection.get_model()->objects[scene.object_idx()];
    if (object->instances.size() != 1 || object->volumes.size() != 1 || object->is_cut())
        return std::nullopt;
    const ModelVolume &volume = *object->volumes.front();
    if (!volume.is_model_part() || volume.is_text() || volume.is_svg())
        return std::nullopt;
    return Target{scene.geometry_id, volume.mesh_ptr(), volume.valid_step_topology(), scene.world_matrix(), volume.id().id};
}

GR::AnalysisCacheKey GLGizmoEdgeFinish::make_cache_key(const Target &target, uint64_t topo_sig) const
{
    static const indexed_triangle_set empty_its;
    const indexed_triangle_set &its = target.mesh ? target.mesh->its : empty_its;
    return GR::make_analysis_cache_key(topo_sig, its, target.pose.linear(), target.step_topology.get());
}

std::shared_ptr<const EF::Analysis> GLGizmoEdgeFinish::lookup_cached_analysis(const GR::AnalysisCacheKey &key)
{
    return shared_ef_analysis_cache().lookup(key);
}

void GLGizmoEdgeFinish::store_cached_analysis(const GR::AnalysisCacheKey &key, std::shared_ptr<const EF::Analysis> analysis)
{
    shared_ef_analysis_cache().store(key, std::move(analysis));
}

void GLGizmoEdgeFinish::invalidate_preview()
{
    // Edge recognition belongs to the mesh, not to a particular preview or tool session.
    if (m_cancel && !m_pending_analysis)
        m_cancel->store(true);
    ++m_preview_generation;
    m_preview = {};
    m_preview_model.reset();
    m_preview_cut.reset();
    m_show_preview = false;
    m_error_edge.reset();
    m_related_edge.reset();
    m_status.clear();
    m_lines_dirty = true;
    m_limits_dirty = true;
    set_dirty();
}

void GLGizmoEdgeFinish::sync_target()
{
    auto next = selected_target();
    if (next == m_target)
        return;
    invalidate_preview();
    m_target = std::move(next);
    // A diameter edit can move vertices without changing any triangle indices.
    m_target_topo_sig = m_target && m_target->mesh ? ViewTransparency::mesh_signature(m_target->mesh->its) : 0;
    m_bed.reset();
    m_analysis.reset();
    m_analysis_failed = false;
    m_recognizing_rims = false;
    m_pending_bed_reselect = false;
    m_down.reset();
    m_anchors.clear();
    m_selected.clear();
    m_hover_edge.reset();
    if (m_target) {
        const auto key = make_cache_key(*m_target, m_target_topo_sig);
        if (m_pending_analysis) {
            if (*m_pending_analysis == key)
                m_recognizing_rims = true;
            else
                m_cancel->store(true);
        }
        if (auto cached = lookup_cached_analysis(key)) {
            m_analysis = std::move(cached);
            m_limits_dirty = true;
            m_lines_dirty = true;
        }
    }
}

void GLGizmoEdgeFinish::on_set_state()
{
    if (m_state == On) {
        sync_target();
    } else {
        invalidate_preview();
        // Keep m_analysis_cache persistent across tool close/reopen so large meshes are not re-analyzed.
        m_target.reset();
        m_bed.reset();
        m_analysis.reset();
        m_analysis_failed = false;
        m_recognizing_rims = false;
        m_pending_bed_reselect = false;
        m_mode = PickMode::Direct;
        m_down.reset();
        m_anchors.clear();
        m_selected.clear();
        m_hover_edge.reset();
        m_selection_lines.reset();
        m_hover_lines.reset();
    }
}

void GLGizmoEdgeFinish::data_changed(bool)
{
    if (m_state == On)
        sync_target();
}

bool GLGizmoEdgeFinish::escape()
{
    if (!m_anchors.empty()) {
        m_anchors.clear();
        m_status.clear();
        set_dirty();
        return true;
    }
    return false;
}

void GLGizmoEdgeFinish::start_analysis(const Target &target, uint64_t signature, bool want_rims)
{
    m_pending_analysis = make_cache_key(target, signature);
    m_recognizing_rims = want_rims;
    m_cancel = std::make_shared<std::atomic_bool>(false);
    m_worker = std::async(std::launch::async, [target, want_rims, stop = m_cancel] {
        Work work;
        try {
            work.analysis = EF::analyze(target.mesh->its, target.pose.linear(), [&] { return stop->load(); },
                true, target.step_topology.get(), want_rims);
        } catch (const std::exception &) {
            work.error = EF::Error::InvalidMesh;
        }
        return work;
    });
}

void GLGizmoEdgeFinish::poll()
{
    using namespace std::chrono_literals;
    sync_target();
    if (m_worker.valid() && m_worker.wait_for(0ms) == std::future_status::ready) {
        Work work = m_worker.get();
        const bool cancelled = m_cancel->load() || (m_pending_analysis &&
            (!m_target || !(*m_pending_analysis == make_cache_key(*m_target, m_target_topo_sig))));
        m_pending_analysis.reset();
        m_cancel.reset();
        m_preparing_apply = false;
        if (!cancelled) {
            if (work.analysis) {
                const auto old_analysis = m_analysis;
                const auto new_analysis = std::move(work.analysis);
                if (old_analysis && !m_selected.empty()) {
                    std::vector<size_t> remapped;
                    for (size_t old_id : m_selected) {
                        if (old_id >= old_analysis->edges.size())
                            continue;
                        const EF::Edge &oe = old_analysis->edges[old_id];
                        for (size_t ni = 0; ni < new_analysis->edges.size(); ++ni) {
                            const EF::Edge &ne = new_analysis->edges[ni];
                            if (ne.kind == oe.kind && ne.corners == oe.corners) {
                                remapped.push_back(ni);
                                break;
                            }
                        }
                    }
                    m_selected = std::move(remapped);
                }
                m_analysis = new_analysis;
                m_recognizing_rims = false;
                if (m_target)
                    store_cached_analysis(make_cache_key(*m_target, m_target_topo_sig), m_analysis);
                if (m_pending_bed_reselect && m_target) {
                    m_pending_bed_reselect = false;
                    m_bed = EF::analyze_bed_contact_edges(*m_analysis, m_target->pose);
                    m_selected.clear();
                    if (m_bed->status == EF::BedContactStatus::Ok) {
                        m_selected = m_bed->outer_contour_edges;
                        if (m_include_bed_rims)
                            m_selected.insert(m_selected.end(), m_bed->inner_hole_rims.begin(), m_bed->inner_hole_rims.end());
                    }
                }
                m_limits_dirty = true;
            }
            else if (work.hull) {
                m_preview.mesh = std::move(work.mesh);
                m_preview.hull = std::move(work.hull);
                apply();
            } else if (work.shape) {
                if (m_target && work.sync_token.matches_active(
                        m_target->volume_uid, m_target_topo_sig, m_preview_generation, m_target->pose, work.dz)) {
                    m_preview = std::move(work);
                    m_show_preview = true;
                }
            } else if (!m_analysis) {
                m_analysis_failed = true;
            } else {
                m_recognizing_rims = false;
                m_pending_bed_reselect = false;
                m_status = error_text(work.error);
                if (work.error == EF::Error::TooLarge || work.error == EF::Error::Adjacent ||
                    work.error == EF::Error::Overlap || work.error == EF::Error::ProtectedFace) {
                    m_error_edge = work.edge;
                    m_related_edge = work.other_edge;
                }
            }
            m_lines_dirty = true;
            m_parent.request_extra_frame();
        } else {
            m_recognizing_rims = false;
            m_pending_bed_reselect = false;
        }
    }
    if (m_target && !m_analysis && !m_analysis_failed && !m_worker.valid()) {
        if (auto cached = lookup_cached_analysis(make_cache_key(*m_target, m_target_topo_sig))) {
            m_analysis = std::move(cached);
            m_limits_dirty = true;
            m_lines_dirty = true;
        } else {
            const bool want_rims = (m_mode != PickMode::Straight || m_pending_bed_reselect);
            start_analysis(*m_target, m_target_topo_sig, want_rims);
        }
    }
    if (m_target && m_analysis && !m_analysis->rims_extracted && !m_worker.valid() &&
        (m_mode != PickMode::Straight || m_pending_bed_reselect)) {
        m_recognizing_rims = true;
        m_pending_analysis = make_cache_key(*m_target, m_target_topo_sig);
        m_cancel = std::make_shared<std::atomic_bool>(false);
        m_worker = std::async(std::launch::async, [base = m_analysis, stop = m_cancel] {
            Work work;
            try {
                work.analysis = EF::with_rims(*base, [&] { return stop->load(); });
            } catch (const std::exception &) {
                work.error = EF::Error::InvalidMesh;
            }
            return work;
        });
    }
    if (m_worker.valid())
        m_parent.schedule_extra_frame(33);
}

void GLGizmoEdgeFinish::start_preview()
{
    invalidate_preview();
    const auto &selection = m_parent.get_selection();
    const ModelVolume *volume = selection.get_model()->objects[selection.get_object_idx()]->volumes.front();
    double width = 0.;
    if (const auto *presets = wxGetApp().preset_bundle)
        try {
            width = Flow::extrusion_width("external_perimeter_extrusion_width", presets->full_config(), std::max(1, volume->extruder_id()) - 1);
        } catch (const std::exception &) {
            // Geometry preview works without the optional reference extrusion width.
        }
    m_cancel = std::make_shared<std::atomic_bool>(false);
    const uint64_t generation = m_preview_generation;
    const uint64_t topo_sig = m_target_topo_sig;
    m_worker = std::async(std::launch::async,
        [analysis = m_analysis, edges = m_selected, operation = m_operation, size = m_size, width, target = *m_target,
         bed_copy = m_bed, include_rims = m_include_bed_rims, generation, topo_sig, stop = m_cancel] {
        Work work;
        try {
            EF::Result result = EF::finish(*analysis, edges, operation, size, width, [&] { return stop->load(); });
            work.error = result.error;
            work.edge = result.edge;
            work.other_edge = result.other_edge;
            work.thin_wall = result.thin_wall;
            if (result.error == EF::Error::None && !stop->load()) {
                work.correspondence = std::make_shared<PinnedMeasure::EditCorrespondence>(
                    PinnedMeasure::EditCorrespondence::from_edge_finish(*analysis, edges, result, size));
                work.source_facets = result.source_facets;
                work.pending_step = MeshEditRecipe::make_edge_finish_step(
                    0, *analysis, edges, operation, size, width,
                    bed_copy ? &*bed_copy : nullptr, include_rims);
                for (auto &surface : work.preview_surfaces)
                    surface.format = {GLModel::Geometry::EPrimitiveType::Triangles, GLModel::Geometry::EVertexLayout::P3N3};
                for (size_t i = 0; i < result.mesh.indices.size(); ++i) {
                    const auto &triangle = result.mesh.indices[i];
                    const Vec3f &a = result.mesh.vertices[triangle[0]], &b = result.mesh.vertices[triangle[1]], &c = result.mesh.vertices[triangle[2]];
                    const Vec3f normal = (b - a).cross(c - a).normalized();
                    auto &surface = work.preview_surfaces[result.cut_faces[i]];
                    const auto first = static_cast<unsigned int>(surface.vertices_count());
                    surface.add_vertex(a, normal);
                    surface.add_vertex(b, normal);
                    surface.add_vertex(c, normal);
                    surface.add_triangle(first, first + 1, first + 2);
                }
                const double before = min_z(target.mesh->its, target.pose), after = min_z(result.mesh, target.pose);
                if (std::abs(before) <= analysis->tolerance && after > analysis->tolerance)
                    work.dz = -after;
                work.sync_token = {target.volume_uid, topo_sig, generation, target.pose, work.dz};
                work.shape = std::make_shared<const indexed_triangle_set>(std::move(result.mesh));
            }
        } catch (const std::exception &) {
            work.error = EF::Error::BooleanFailed;
        }
        return work;
    });
    m_parent.schedule_extra_frame(33);
}

void GLGizmoEdgeFinish::close()
{
    m_parent.get_gizmos_manager().open_gizmo(GLGizmosManager::EdgeFinish);
    m_parent.request_extra_frame();
}

void GLGizmoEdgeFinish::apply()
{
    const auto target = selected_target();
    if (!m_preview.shape || !m_target || !(target == m_target))
        return;
    if (!m_preview.hull) {
        if (m_worker.valid())
            return;
        m_preparing_apply = true;
        m_status.clear();
        m_cancel = std::make_shared<std::atomic_bool>(false);
        m_worker = std::async(std::launch::async, [shape = m_preview.shape, stop = m_cancel] {
            Work work;
            try {
                work.mesh = std::make_shared<const TriangleMesh>(*shape);
                if (!stop->load()) {
                    auto hull = std::make_shared<const TriangleMesh>(work.mesh->convex_hull_3d());
                    if (!hull->empty())
                        work.hull = std::move(hull);
                }
            } catch (const std::exception &) {
                // Leave the validated preview available if apply preparation fails.
            }
            if (!work.hull)
                work.error = EF::Error::BooleanFailed;
            return work;
        });
        m_parent.schedule_extra_frame(33);
        return;
    }
    Plater *plater = wxGetApp().plater();
    const int idx = m_parent.get_selection().get_object_idx();
    ModelObject *object = plater->model().objects[idx];
    ModelVolume *volume = object->volumes.front();
    if (volume->is_fdm_support_painted() || volume->is_seam_painted() || volume->is_mm_painted() || volume->is_fuzzy_skin_painted()) {
        MessageDialog dialog(plater,
            _L("Applying this cut clears painted supports, seams, materials and fuzzy skin on this part. Continue?"),
            _L("Chamfer / Fillet"), wxYES_NO | wxNO_DEFAULT | wxICON_WARNING);
        if (dialog.ShowModal() != wxID_YES || !(selected_target() == target) || !m_preview.shape)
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
    Work result = std::move(m_preview);
    const std::string action = m_operation == EF::Operation::Chamfer ? _u8L("Chamfer") : _u8L("Fillet");
    close();
    Plater::TakeSnapshot snapshot(plater, action);
    object = plater->model().objects[idx];
    volume = object->volumes.front();
    const uint64_t old_uid = volume->id().id;
    const auto old_topo = volume->valid_step_topology();
    const indexed_triangle_set old_mesh = !object->pinned_measurements.empty() ? volume->mesh().its : indexed_triangle_set{};
    plater->clear_before_change_mesh(idx, _u8L("Surface painting was removed after edge finishing."));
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
    if (old_topo && result.source_facets.size() == volume->mesh().its.indices.size())
        volume->set_step_topology(old_topo->remapped_after_edit(volume->mesh().its, result.source_facets));
    volume->discard_splittable();
    volume->set_new_unique_id();
    if (!volume->hole_map.empty()) {
        const auto new_topo = volume->valid_step_topology();
        const uint64_t new_topo_sig = ViewTransparency::mesh_signature(volume->mesh().its) ^
            (new_topo ? new_topo->mesh_topology_sig : 0ull);
        const EngineeringDatum::VolumeDatum eff_datum = EngineeringDatum::effective_datum(volume->engineering_datum, volume->mesh().its);
        auto detected = HoleTable::extract_hole_entries(volume->mesh().its, target->pose.linear(), eff_datum, new_topo.get());
        HoleTable::reconcile_hole_map(volume->hole_map, detected, new_topo_sig, {}, /*force=*/true);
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
    if (result.dz != 0.)
        object->translate_instance(0, Vec3d(0., 0., result.dz));
    object->invalidate_bounding_box();
    // Start on the committed mesh while the tool is closed. Bed translation
    // does not affect the metric used to recognize edges.
    Target next = *target;
    next.mesh = volume->mesh_ptr();
    next.step_topology = volume->valid_step_topology();
    next.volume_uid = volume->id().id;
    const uint64_t signature = ViewTransparency::mesh_signature(next.mesh->its);
    if (!m_worker.valid() && !lookup_cached_analysis(make_cache_key(next, signature)))
        start_analysis(next, signature, true);
    plater->changed_mesh(idx);
    wxGetApp().obj_list()->update_info_items(idx);
    wxGetApp().obj_list()->update_item_error_icon(idx, -1);
    plater->sidebar().update_feature_tree();
}

GLGizmoEdgeFinish::PickResult GLGizmoEdgeFinish::pick(const Vec2d &mouse) const
{
    PickResult result;
    if (m_worker.valid() && (m_recognizing_rims || !m_analysis)) {
        result.diag.reason = GR::PickMissReason::Recognizing;
        return result;
    }
    if (!m_analysis || !m_target || m_show_preview || !(selected_target() == m_target))
        return result;
    const Selection &selection = m_parent.get_selection();
    const GLVolume &volume = *selection.get_first_volume();
    if (!volume.mesh_raycaster)
        return result;
    const Camera &camera = wxGetApp().plater()->get_camera();
    const auto &viewport = camera.get_viewport();
    const Matrix4d projection = camera.get_projection_matrix().matrix() * camera.get_view_matrix().matrix();
    const Vec3d origin = m_target->pose * m_analysis->local_origin;
    const Matrix3d to_world = m_target->pose.linear() * m_analysis->from_work;
    const double radius = 8. * m_imgui->get_style_scaling();
    const auto sec_planes = m_parent.section_planes();
    const bool sec_active = sec_planes[0].is_active();
    const auto is_clipped = [&](const Vec3d &world_pt) {
        return sec_active && sec_planes[0].distance(world_pt) < -EPSILON &&
            (!sec_planes[1].is_active() || sec_planes[1].distance(world_pt) < -EPSILON);
    };

    std::set<std::pair<size_t, size_t>> candidates;
    std::set<size_t> hit_facets;
    bool any_mesh_hit = false;
    bool any_section_clipped = false;
    bool any_depth_occluded = false;

    for (int y = -1; y <= 1; ++y)
        for (int x = -1; x <= 1; ++x) {
            Vec3f hit, normal;
            size_t facet = 0;
            const Vec2d probe = mouse + Vec2d(x, y) * (radius * 0.75);
            if (volume.mesh_raycaster->closest_hit(probe, m_target->pose, camera, hit, normal, nullptr, &facet) &&
                facet < m_analysis->facet_segments.size()) {
                const Vec3d world_hit = m_target->pose * hit.cast<double>();
                if (is_clipped(world_hit)) {
                    any_section_clipped = true;
                    continue;
                }
                any_mesh_hit = true;
                hit_facets.insert(facet);
                const auto &found = m_analysis->facet_segments[facet];
                candidates.insert(found.begin(), found.end());
                // A split strip may put the rim one triangle beyond every probe.
                // Keep the same screen-distance and occlusion tests below.
                if (facet < m_analysis->face_neighbors.size())
                    for (int neighbor : m_analysis->face_neighbors[facet])
                        if (neighbor >= 0 && size_t(neighbor) < m_analysis->facet_segments.size()) {
                            const auto &nearby = m_analysis->facet_segments[neighbor];
                            candidates.insert(nearby.begin(), nearby.end());
                        }
            }
        }
    auto screen = [&](const Vec4d &p) -> Vec2d {
        return {viewport[0] + 0.5 * viewport[2] * (1. + p.x() / p.w()),
            0.5 * viewport[3] * (1. - p.y() / p.w())};
    };
    for (const auto &[edge_id, segment_id] : candidates) {
        const EF::Edge &edge = m_analysis->edges[edge_id];
        if ((m_mode == PickMode::Straight && edge.kind != EF::Kind::Straight) ||
            ((m_mode == PickMode::Rim || m_mode == PickMode::AutoCircle) && edge.kind != EF::Kind::Rim))
            continue;
        const auto &segment = edge.segments[segment_id];
        const Vec3d u = m_analysis->mesh.vertices[segment.from], v = m_analysis->mesh.vertices[segment.to];
        const Vec3d ua = origin + to_world * u, vb = origin + to_world * v;
        const Vec4d a = projection * Vec4d(ua.x(), ua.y(), ua.z(), 1.);
        const Vec4d b = projection * Vec4d(vb.x(), vb.y(), vb.z(), 1.);
        if (a.w() <= 0. || b.w() <= 0.)
            continue;
        const Vec2d p = screen(a), q = screen(b), d = q - p;
        if (d.squaredNorm() < 1e-8)
            continue;
        const double t = std::clamp((mouse - p).dot(d) / d.squaredNorm(), 0., 1.);
        const Vec2d nearest = p + t * d;
        const double distance = (nearest - mouse).norm();
        if (distance > radius)
            continue;
        const double w = (t / b.w()) / ((1. - t) / a.w() + t / b.w());
        const Vec4d clip = (1. - w) * a + w * b;
        if (std::abs(clip.z()) > clip.w())
            continue;
        const Vec3d at = u + w * (v - u);
        const Vec3d world_at = origin + to_world * at;
        if (is_clipped(world_at)) {
            any_section_clipped = true;
            continue;
        }
        const auto hit = m_parent.get_scene_raycaster().hit(nearest, camera);
        const double epsilon = std::max(m_analysis->tolerance, 0.20 * camera.get_inv_zoom());
        if (hit.is_valid() && camera.get_dir_forward().dot(hit.position.cast<double>() - world_at) < -epsilon) {
            any_depth_occluded = true;
            continue;
        }
        auto existing = std::find_if(result.picks.begin(), result.picks.end(), [edge_id](const Pick &pk) { return pk.edge == edge_id; });
        if (existing == result.picks.end())
            result.picks.push_back({edge_id, at, distance});
        else if (distance < existing->pixels)
            *existing = {edge_id, at, distance};
    }
    std::sort(result.picks.begin(), result.picks.end(), [](const Pick &a, const Pick &b) { return a.pixels < b.pixels; });

    const double ambiguity = 2. * m_imgui->get_style_scaling();
    if (result.picks.size() > 1 && result.picks[1].pixels - result.picks[0].pixels < ambiguity) {
        result.diag.reason = GR::PickMissReason::AmbiguousCandidates;
        result.diag.candidate_count = result.picks.size();
    } else if (result.picks.empty()) {
        if (any_section_clipped || any_depth_occluded) {
            result.diag.reason = GR::PickMissReason::Occluded;
        } else if (any_mesh_hit) {
            const uint16_t min_segs = find_coarse_circular_loop(*m_analysis, hit_facets);
            if (min_segs >= 3 && min_segs < 24) {
                result.diag.reason = GR::PickMissReason::InsufficientTessellation;
                result.diag.min_segment_count = min_segs;
            } else {
                result.diag.reason = GR::PickMissReason::UnsupportedGeometry;
            }
        } else {
            result.diag.reason = GR::PickMissReason::UnsupportedGeometry;
        }
    }
    return result;
}

void GLGizmoEdgeFinish::accept_pick(PickResult result)
{
    if (result.diag.reason == GR::PickMissReason::Recognizing) {
        m_status = _u8L("Recognizing circular rims... wait or retry in a moment.");
        return;
    }
    std::vector<Pick> &picks = result.picks;
    if (picks.empty()) {
        switch (result.diag.reason) {
        case GR::PickMissReason::Occluded:
            m_status = _u8L("Target is occluded or clipped. Rotate view or adjust section plane.");
            break;
        case GR::PickMissReason::InsufficientTessellation:
            m_status = _u8L("Mesh edge has too few segments (<24) for direct circle pick. Switch to Three-point selection or import STEP.");
            break;
        case GR::PickMissReason::AmbiguousCandidates:
            m_status = _u8L("Multiple edges nearby. Rotate/zoom view or switch to Two-point / Three-point selection.");
            break;
        case GR::PickMissReason::Recognizing:
            m_status = _u8L("Recognizing circular rims... wait or retry in a moment.");
            break;
        case GR::PickMissReason::UnsupportedGeometry:
        case GR::PickMissReason::None:
        default:
            m_status = _u8L("No machinable straight or circular edge here. Click a sharp edge or switch to Three-point.");
            break;
        }
        return;
    }
    const double ambiguity = 2. * m_imgui->get_style_scaling();
    const bool single_click = m_mode == PickMode::Direct || m_mode == PickMode::AutoCircle;
    if (single_click && (result.diag.reason == GR::PickMissReason::AmbiguousCandidates ||
        (picks.size() > 1 && picks[1].pixels - picks[0].pixels < ambiguity))) {
        m_status = _u8L("Multiple edges nearby. Rotate/zoom view or switch to Two-point / Three-point selection.");
        return;
    }
    size_t edge = picks.front().edge;
    invalidate_preview();
    if (!single_click) {
        std::vector<Pick> matches;
        for (const Pick &candidate : picks)
            if (std::all_of(m_anchors.begin(), m_anchors.end(), [&](const auto &anchor) {
                return std::any_of(anchor.begin(), anchor.end(), [&](const Pick &p) { return p.edge == candidate.edge; });
            }))
                matches.push_back(candidate);
        if (matches.empty()) {
            m_status = _u8L("Pick points on the same straight or circular edge.");
            return;
        }
        const size_t needed = m_mode == PickMode::Straight ? 2 : 3;
        if (m_anchors.size() + 1 < needed) {
            m_anchors.push_back(std::move(matches));
            return;
        }
        if (matches.size() != 1) {
            m_status = _u8L("Multiple edges nearby. Rotate/zoom view or switch to Two-point / Three-point selection.");
            return;
        }
        edge = matches.front().edge;
        std::vector<EF::Vec3> points;
        for (const auto &anchor : m_anchors)
            points.push_back(std::find_if(anchor.begin(), anchor.end(), [&](const Pick &p) { return p.edge == edge; })->point);
        points.push_back(matches.front().point);
        if (!EF::points_span_edge(*m_analysis, edge, points)) {
            m_status = _u8L("Spread the points further apart along the edge.");
            return;
        }
        m_anchors.clear();
    }
    const auto it = std::find(m_selected.begin(), m_selected.end(), edge);
    if (it == m_selected.end())
        m_selected.push_back(edge);
    else
        m_selected.erase(it);
    m_lines_dirty = true;
    m_limits_dirty = true;
}

bool GLGizmoEdgeFinish::on_mouse(const wxMouseEvent &event)
{
    const Vec2d pos(event.GetX(), event.GetY());
    if (event.Leaving() || event.Dragging()) {
        if (m_hover_edge) {
            m_hover_edge.reset();
            m_lines_dirty = true;
            set_dirty();
        }
    }
    if (event.Leaving())
        m_down.reset();
    if (event.LeftDown())
        m_down = pos;
    if (m_down && (event.Dragging() || event.LeftUp())) {
        const int dx = std::max(3, wxSystemSettings::GetMetric(wxSYS_DRAG_X, m_parent.get_wxglcanvas()));
        const int dy = std::max(3, wxSystemSettings::GetMetric(wxSYS_DRAG_Y, m_parent.get_wxglcanvas()));
        if (std::abs(pos.x() - m_down->x()) >= dx || std::abs(pos.y() - m_down->y()) >= dy)
            m_down.reset();
        if (event.LeftUp() && m_down) {
            m_down.reset();
            if (!m_show_preview)
                accept_pick(pick(pos));
            set_dirty();
            return true;
        }
    }
    if (event.Moving()) {
        const auto found = pick(pos).picks;
        std::optional<size_t> hover;
        if (!found.empty() && (found.size() == 1 || found[1].pixels - found.front().pixels >= 2. * m_imgui->get_style_scaling()))
            hover = found.front().edge;
        if (m_hover_edge != hover) {
            m_hover_edge = hover;
            m_lines_dirty = true;
            set_dirty();
        }
    }
    return false;
}

bool GLGizmoEdgeFinish::replaces_volume(const GLVolume &volume) const
{
    return m_show_preview && m_preview.shape && m_target && m_target->id == volume.geometry_id &&
        m_target->pose.matrix() == volume.world_matrix().matrix();
}

std::optional<PinnedMeasure::VolumeEvalInput> GLGizmoEdgeFinish::preview_eval_input(const ModelVolume &volume, const Transform3d &world_pose) const
{
    if (!m_show_preview || !m_preview.shape || !m_target)
        return std::nullopt;
    if (!m_preview.sync_token.matches_active(volume.id().id, m_target_topo_sig, m_preview_generation, world_pose, m_preview.dz))
        return std::nullopt;
    PinnedMeasure::VolumeEvalInput in;
    in.volume_uid = volume.id().id;
    in.committed_mesh = &volume.mesh().its;
    in.world_trafo = world_pose;
    in.preview_mesh = m_preview.shape.get();
    in.preview_world_dz = m_preview.dz;
    in.preview_correspondence = m_preview.correspondence.get();
    return in;
}

void GLGizmoEdgeFinish::update_lines(GLModel &model, const std::vector<size_t> &ids)
{
    model.reset();
    GLModel::Geometry data;
    data.format = {GLModel::Geometry::EPrimitiveType::Lines, GLModel::Geometry::EVertexLayout::P3};
    unsigned int index = 0;
    for (size_t id : ids)
        for (const auto &segment : m_analysis->edges[id].segments) {
            data.add_vertex(Vec3f(m_analysis->mesh.vertices[segment.from].cast<float>()));
            data.add_vertex(Vec3f(m_analysis->mesh.vertices[segment.to].cast<float>()));
            data.add_line(index, index + 1);
            index += 2;
        }
    if (index > 0)
        model.init_from(std::move(data));
}

void GLGizmoEdgeFinish::on_render()
{
    if (!m_analysis || !(selected_target() == m_target))
        return;
    const Camera &camera = wxGetApp().plater()->get_camera();
    if (m_show_preview && m_preview.shape) {
        GLShaderProgram *shader = wxGetApp().get_shader("gouraud_light");
        if (!shader)
            return;
        if (!m_preview_model.is_initialized()) {
            m_preview_model.init_from(std::move(m_preview.preview_surfaces[0]));
            m_preview_model.set_color(ColorRGBA(0.56f, 0.61f, 0.67f, 1.f));
            m_preview_cut.init_from(std::move(m_preview.preview_surfaces[1]));
            m_preview_cut.set_color(ColorRGBA(1.f, 0.44f, 0.04f, 1.f));
        }
        Transform3d pose = m_target->pose;
        pose.translation().z() += m_preview.dz;
        const Transform3d view = camera.get_view_matrix() * pose;
        const Matrix3d normal = view.linear().inverse().transpose();
        const bool depth = ::glIsEnabled(GL_DEPTH_TEST);
        GLint front = GL_CCW;
        glsafe(::glGetIntegerv(GL_FRONT_FACE, &front));
        glsafe(::glEnable(GL_DEPTH_TEST));
        if (m_analysis->mirrored)
            glsafe(::glFrontFace(GL_CW));
        shader->start_using();
        shader->set_uniform("projection_matrix", camera.get_projection_matrix());
        shader->set_uniform("view_model_matrix", view);
        shader->set_uniform("view_normal_matrix", normal);
        m_preview_model.render();
        m_preview_cut.render();
        shader->stop_using();
        glsafe(::glFrontFace(front));
        if (!depth)
            glsafe(::glDisable(GL_DEPTH_TEST));
        return;
    }
    const auto highlight = m_error_edge ? m_error_edge : m_hover_edge;
    if (m_lines_dirty) {
        update_lines(m_selection_lines, m_selected);
        std::vector<size_t> highlights;
        if (highlight && (m_error_edge || std::find(m_selected.begin(), m_selected.end(), *highlight) == m_selected.end()))
            highlights.push_back(*highlight);
        if (m_related_edge && m_related_edge != highlight)
            highlights.push_back(*m_related_edge);
        update_lines(m_hover_lines, highlights);
        m_lines_dirty = false;
    }
    GLShaderProgram *shader = wxGetApp().get_shader("dashed_thick_lines");
    const bool thick_lines = shader != nullptr;
    if (!shader)
        shader = wxGetApp().get_shader("flat");
    if (!shader || (!m_selection_lines.is_initialized() && !m_hover_lines.is_initialized()))
        return;
    Transform3d pose = Transform3d::Identity();
    pose.linear() = m_target->pose.linear() * m_analysis->from_work;
    pose.translation() = m_target->pose * m_analysis->local_origin - 0.05 * camera.get_inv_zoom() * camera.get_dir_forward();
    const Transform3d view = camera.get_view_matrix() * pose;
    const bool depth = ::glIsEnabled(GL_DEPTH_TEST);
    GLint depth_func;
    GLfloat line_width, range[2];
    glsafe(::glGetIntegerv(GL_DEPTH_FUNC, &depth_func));
    glsafe(::glGetFloatv(GL_LINE_WIDTH, &line_width));
    glsafe(::glGetFloatv(GL_ALIASED_LINE_WIDTH_RANGE, range));
    glsafe(::glEnable(GL_DEPTH_TEST));
    glsafe(::glDepthFunc(GL_LEQUAL));
    shader->start_using();
    shader->set_uniform("projection_matrix", camera.get_projection_matrix());
    shader->set_uniform("view_model_matrix", view);
    if (thick_lines) {
        const auto &viewport = camera.get_viewport();
        shader->set_uniform("viewport_size", Vec2d(viewport[2], viewport[3]));
        shader->set_uniform("dash_size", 1.f);
        shader->set_uniform("gap_size", 0.f);
    }
    auto draw = [&](GLModel &model, float width, const ColorRGBA &color) {
        width *= m_imgui->get_style_scaling();
        if (thick_lines)
            shader->set_uniform("width", width);
        else
            glsafe(::glLineWidth(std::clamp(width, range[0], range[1])));
        model.set_color(color);
        model.render();
    };
    const ColorRGBA outline(0.06f, 0.09f, 0.14f, 1.f);
    draw(m_selection_lines, 7.f, outline);
    draw(m_selection_lines, 4.f, ColorRGBA(0.08f, 0.95f, 1.f, 1.f));
    draw(m_hover_lines, 8.f, outline);
    draw(m_hover_lines, 4.f, m_error_edge ? ColorRGBA(1.f, 0.31f, 0.15f, 1.f) : ColorRGBA(1.f, 0.81f, 0.12f, 1.f));
    shader->stop_using();
    glsafe(::glLineWidth(line_width));
    glsafe(::glDepthFunc(depth_func));
    if (!depth)
        glsafe(::glDisable(GL_DEPTH_TEST));
}

void GLGizmoEdgeFinish::on_render_input_window(float x, float y, float bottom_limit)
{
    poll();
    ImGuiPureWrap::begin(get_name(false), ImGuiWindowFlags_AlwaysAutoResize | ImGuiWindowFlags_NoMove |
        ImGuiWindowFlags_NoResize | ImGuiWindowFlags_NoCollapse);
    ImGui::SetWindowPos(ImVec2(x, std::max(0.f, std::min(y, bottom_limit - ImGui::GetWindowHeight()))), ImGuiCond_Always);
    if (!m_target) {
        ImGuiPureWrap::text(_u8L("Select one independent model part. Use Set as a Separated Object for shared copies."));
    } else if (m_analysis_failed) {
        ImGuiPureWrap::text(error_text(EF::Error::InvalidMesh));
    } else if (!m_analysis) {
        ImGuiPureWrap::text(_u8L("Finding eligible edges..."));
    } else if (m_analysis->edges.empty() && m_analysis->rims_extracted) {
        ImGuiPureWrap::text(_u8L("No supported straight or circular edges were found."));
    } else {
        auto mode = [&](const std::string &label, PickMode value) {
            if (ImGui::RadioButton(label.c_str(), m_mode == value)) {
                m_mode = value;
                m_anchors.clear();
                m_hover_edge.reset();
                m_status.clear();
                m_lines_dirty = true;
            }
        };
        mode(_u8L("Direct"), PickMode::Direct); ImGui::SameLine();
        mode(_u8L("Auto circle"), PickMode::AutoCircle); ImGui::SameLine();
        mode(_u8L("Two points"), PickMode::Straight); ImGui::SameLine();
        mode(_u8L("Three points"), PickMode::Rim);
        if (m_recognizing_rims && m_worker.valid()) {
            ImGuiPureWrap::text(_u8L("Recognizing circular rims..."));
        } else if (m_analysis->edges.empty() && !m_analysis->rims_extracted) {
            ImGuiPureWrap::text(_u8L("No straight edges found. Switch to Auto circle or Three points to recognize circular rims."));
        } else if (m_mode == PickMode::AutoCircle) {
            if (m_hover_edge) {
                const auto &rim = m_analysis->edges[*m_hover_edge];
                const double diameter = 2. * (m_analysis->mesh.vertices[rim.corners.front()] - rim.center).norm();
                const std::string prov_tag = edge_is_step_analytical(*m_analysis, rim) ? _u8L("STEP analytical") : _u8L("Mesh fit");
                ImGui::Text(rim.outer_rim ? _u8L("Outer rim Ø %.3f mm [%s, %d segs]").c_str() : _u8L("Hole rim Ø %.3f mm [%s, %d segs]").c_str(),
                    diameter, prov_tag.c_str(), int(rim.corners.size()));
            } else
                ImGuiPureWrap::text(_u8L("Click a circular edge to select the entire rim."));
        } else if (m_mode != PickMode::Direct)
            ImGui::Text(_u8L("Points: %d / %d").c_str(), int(m_anchors.size()), m_mode == PickMode::Straight ? 2 : 3);
        const bool select_bed = ImGuiPureWrap::button(_u8L("Select bed edges"));
        ImGui::SameLine();
        const bool toggle_rims = ImGui::Checkbox(_u8L("Include hole rims").c_str(), &m_include_bed_rims);
        if (select_bed || (toggle_rims && m_bed)) {
            invalidate_preview();
            m_anchors.clear();
            m_selected.clear();
            m_mode = PickMode::Direct;
            m_operation = EF::Operation::Chamfer;
            if (!m_bed)
                m_size = 0.4;
            if (m_include_bed_rims && !m_analysis->rims_extracted) {
                m_pending_bed_reselect = true;
            } else {
                m_bed = EF::analyze_bed_contact_edges(*m_analysis, m_target->pose);
                if (m_bed->status == EF::BedContactStatus::Ok) {
                    m_selected = m_bed->outer_contour_edges;
                    if (m_include_bed_rims)
                        m_selected.insert(m_selected.end(), m_bed->inner_hole_rims.begin(), m_bed->inner_hole_rims.end());
                }
            }
        }
        if (m_bed) {
            if (m_bed->status != EF::BedContactStatus::Ok)
                ImGuiPureWrap::text(_u8L("Place a flat face on the bed at Z = 0."));
            else {
                const auto &skip = m_bed->skipped;
                ImGui::Text(_u8L("Skipped: %d coarse, %d non-circular, %d too small").c_str(),
                    int(skip.count_coarse_circle), int(skip.count_non_circular), int(skip.count_limit_zero));
                if (const auto *presets = wxGetApp().preset_bundle) {
                    const auto &cfg = presets->prints.get_edited_preset().config;
                    const double foot = cfg.has("elefant_foot_compensation") ? cfg.opt_float("elefant_foot_compensation") : 0.;
                    const double xy = cfg.has("xy_size_compensation") ? cfg.opt_float("xy_size_compensation") : 0.;
                    if (foot != 0. || xy != 0.) {
                        ImGui::Text(_u8L("Print preset: elephant foot %.3f mm, XY %+.3f mm").c_str(), foot, xy);
                        if (m_operation == EF::Operation::Chamfer && m_size > 0.)
                            ImGui::Text(_u8L("Nominal inset at Z=0 with chamfer: %+.3f mm per side").c_str(), m_size + foot - xy);
                    }
                }
            }
        }
        ImGui::Text(_u8L("Selected edges: %d").c_str(), int(m_selected.size()));
        if (!m_selected.empty()) {
            bool all_step = m_analysis->step_topology != nullptr;
            size_t min_rim_segs = 0;
            for (size_t id : m_selected) {
                if (id >= m_analysis->edges.size())
                    continue;
                const auto &ed = m_analysis->edges[id];
                if (!edge_is_step_analytical(*m_analysis, ed))
                    all_step = false;
                if (ed.kind == EF::Kind::Rim && !ed.corners.empty())
                    min_rim_segs = (min_rim_segs == 0) ? ed.corners.size() : std::min(min_rim_segs, ed.corners.size());
            }
            const std::string prov_tag = all_step ? _u8L("STEP analytical") : _u8L("Mesh fit");
            if (min_rim_segs > 0)
                ImGui::Text(_u8L("Geometry source: [%s] (%d segs)").c_str(), prov_tag.c_str(), int(min_rim_segs));
            else
                ImGui::Text(_u8L("Geometry source: [%s]").c_str(), prov_tag.c_str());
        }
        if (!m_selected.empty() || !m_anchors.empty()) {
            ImGui::SameLine();
            if (ImGuiPureWrap::button(_u8L("Clear"))) {
                m_selected.clear();
                m_bed.reset();
                m_anchors.clear();
                invalidate_preview();
            }
        }
        if (ImGui::RadioButton(_u8L("Chamfer").c_str(), m_operation == EF::Operation::Chamfer)) {
            m_operation = EF::Operation::Chamfer;
            invalidate_preview();
        }
        ImGui::SameLine();
        if (ImGui::RadioButton(_u8L("Fillet").c_str(), m_operation == EF::Operation::Fillet)) {
            m_operation = EF::Operation::Fillet;
            invalidate_preview();
        }
        ImGui::TextUnformatted((m_operation == EF::Operation::Chamfer ? _u8L("Setback (mm)") : _u8L("Radius (mm)")).c_str());
        ImGui::SameLine();
        ImGui::SetNextItemWidth(90.f * m_imgui->get_style_scaling());
        if (ImGui::InputDouble("##edge_finish_size", &m_size, 0., 0., "%.4f"))
            invalidate_preview();

        if (m_limits_dirty) {
            m_cached_limits = EF::limits(*m_analysis, m_selected, m_operation);
            m_limits_dirty = false;
        }
        const EF::Limits &limit = m_cached_limits;
        const bool valid_size = std::isfinite(m_size) && m_size > m_analysis->tolerance;
        const EF::Error check = limit.error != EF::Error::None ? limit.error :
            !valid_size ? EF::Error::InvalidSize : m_size > limit.maximum ? EF::Error::TooLarge : EF::Error::None;
        if (limit.error == EF::Error::None && std::isfinite(limit.maximum)) {
            const auto text = _u8L("Preliminary limit: %.4f mm");
            ImGui::Text(text.c_str(), std::floor(std::max(0., limit.maximum) * 10000.) / 10000.);
            const auto &edge = m_analysis->edges[limit.limiting_edge];
            const auto ordinal = [&](size_t id) {
                return int(std::find(m_selected.begin(), m_selected.end(), id) - m_selected.begin()) + 1;
            };
            if (edge.kind == EF::Kind::Rim) {
                ImGui::Text(_u8L("Planar clearance: %.4f mm").c_str(), edge.retreat);
                ImGui::Text(_u8L("Axial wall depth: %.4f mm").c_str(), edge.depth);
                if (limit.other_edge)
                    ImGui::Text(_u8L("Shared wall: edges %d and %d").c_str(),
                                ordinal(limit.limiting_edge), ordinal(*limit.other_edge));
                else
                    ImGuiPureWrap::text(edge.depth - 5. * m_analysis->tolerance < edge.retreat - m_analysis->tolerance ?
                        _u8L("Limited by wall depth") : _u8L("Limited by planar clearance"));
            } else
                ImGui::Text(_u8L("Limiting face setback: %.4f mm").c_str(), edge.retreat);
            if (m_selected.size() > 1) {
                ImGui::Text(_u8L("Limiting edge: %d").c_str(), ordinal(limit.limiting_edge));
                ImGui::SameLine();
                if (ImGuiPureWrap::button(_u8L("Highlight limit"))) {
                    m_show_preview = false;
                    m_error_edge = limit.limiting_edge;
                    m_related_edge = limit.other_edge;
                    m_lines_dirty = true;
                    set_dirty();
                }
            }
        }
        if (check == EF::Error::TooLarge || check == EF::Error::Adjacent) {
            if (m_error_edge != limit.limiting_edge || m_related_edge != limit.other_edge) {
                m_error_edge = limit.limiting_edge;
                m_related_edge = limit.other_edge;
                m_lines_dirty = true;
            }
        }
        if (check != EF::Error::None && check != EF::Error::NoEdges)
            ImGuiPureWrap::text(error_text(check == EF::Error::TooLarge && limit.other_edge ? EF::Error::Overlap : check));
        if (!m_status.empty())
            ImGuiPureWrap::text(m_status);
        if (m_worker.valid() && !m_recognizing_rims)
            ImGuiPureWrap::text(m_cancel->load() ? _u8L("Discarding previous preview...") :
                m_preparing_apply ? _u8L("Preparing to apply...") : _u8L("Calculating preview..."));
        if (m_preview.shape) {
            ImGui::Checkbox(_u8L("Show result").c_str(), &m_show_preview);
            if (m_preview.thin_wall)
                ImGuiPureWrap::text(_u8L("A wall near the cut is thinner than the reference extrusion width. Check the sliced toolpaths."));
            if (m_preview.dz != 0.)
                ImGui::Text(_u8L("Z change to keep the part on the bed: %.4f mm").c_str(), m_preview.dz);
            if (const int obj_idx = m_parent.get_selection().get_object_idx(); obj_idx >= 0) {
                const bool use_inches = wxGetApp().app_config->get_bool("use_inches");
                const auto *model_obj = wxGetApp().plater()->model().objects[obj_idx];
                PinnedMeasurementsOverlay::render_preview_summary(
                    *model_obj, size_t(std::max(0, m_parent.get_selection().get_instance_idx())),
                    m_parent.section_planes(), this, use_inches, 360.f * m_imgui->get_style_scaling());
            }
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
        m_imgui->disabled_begin(m_worker.valid() || check != EF::Error::None || !m_anchors.empty());
        const bool preview = ImGuiPureWrap::button(_u8L("Preview"));
        m_imgui->disabled_end();
        ImGui::SameLine();
        m_imgui->disabled_begin(!m_preview.shape || m_worker.valid());
        const bool apply_now = ImGuiPureWrap::button(_u8L("Apply"));
        m_imgui->disabled_end();
        ImGui::SameLine();
        const bool cancel = ImGuiPureWrap::button(_u8L("Cancel"));
        ImGuiPureWrap::end();
        if (cancel)
            close();
        else if (apply_now)
            apply();
        else if (preview) {
            auto *app = &wxGetApp();
            app->CallAfter([gizmo = this, app] {
                const auto *plater = app->plater();
                const auto *canvas = plater ? plater->canvas3D() : nullptr;
                if (canvas && canvas->get_gizmos_manager().get_current() == gizmo && gizmo->m_analysis &&
                    !gizmo->m_worker.valid() && gizmo->m_target && gizmo->selected_target() == gizmo->m_target)
                    gizmo->start_preview();
            });
        }
        return;
    }
    const bool cancel = ImGuiPureWrap::button(_u8L("Cancel"));
    ImGuiPureWrap::end();
    if (cancel)
        close();
}

} // namespace Slic3r::GUI
