///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_GLGizmoFaceEdit_hpp_
#define slic3r_GLGizmoFaceEdit_hpp_

#include "GLGizmoBase.hpp"
#include "libslic3r/MeshFaceEdit.hpp"
#include "libslic3r/MeshEditRecipe.hpp"
#include "libslic3r/PinnedMeasurement.hpp"
#include "slic3r/GUI/GLModel.hpp"
#include <atomic>
#include <future>

namespace Slic3r {
class TriangleMesh;
class GLVolume;
class ModelVolume;

namespace GUI {

class GLGizmoFaceEdit : public GLGizmoBase
{
public:
    explicit GLGizmoFaceEdit(GLCanvas3D &canvas, bool holes = false);
    ~GLGizmoFaceEdit() override;
    bool on_mouse(const wxMouseEvent &event) override;
    void data_changed(bool serializing) override;
    void select_measured_rim(uint64_t uid, const Vec3d &center, const Vec3d &axis, double radius, int wall);
    bool replaces_volume(const GLVolume &volume) const;
    std::optional<PinnedMeasure::VolumeEvalInput> preview_eval_input(const ModelVolume &volume, const Transform3d &world_pose) const;

private:
    enum class PreviewView { Overlay, Before, After };
    enum class Job { Analyze, FindHole, MatchHoles, Preview, Hull };
    struct Target {
        std::pair<size_t, size_t> id;
        std::shared_ptr<const TriangleMesh> mesh;
        std::shared_ptr<const StepTopology> step_topology;
        Transform3d pose = Transform3d::Identity();
        uint64_t volume_uid = 0;
        bool operator==(const Target &other) const
        { return id == other.id && mesh == other.mesh && pose.matrix() == other.pose.matrix() && volume_uid == other.volume_uid; }
    };
    struct Work {
        std::shared_ptr<const MeshFaceEdit::Analysis> analysis;
        std::shared_ptr<const MeshFaceEdit::Hole> hole;
        std::vector<std::shared_ptr<MeshFaceEdit::Hole>> matches;
        MeshFaceEdit::SkippedHoleInfo skipped;
        std::shared_ptr<const indexed_triangle_set> shape;
        std::shared_ptr<const TriangleMesh> mesh, hull;
        std::shared_ptr<const PinnedMeasure::EditCorrespondence> correspondence;
        std::vector<uint32_t> source_facets;
        std::optional<MeshEditRecipe::Step> pending_step;
        PinnedMeasure::PreviewSyncToken sync_token;
        MeshFaceEdit::Error error = MeshFaceEdit::Error::None;
    };

    bool on_init() override { return true; }
    bool on_is_selectable() const override;
    bool on_is_activable() const override;
    std::string on_get_name() const override;
    void on_set_state() override;
    void on_render() override;
    void on_render_input_window(float x, float y, float bottom_limit) override;

    std::optional<Target> selected_target() const;
    void sync_target();
    void reset_selection();
    void invalidate_preview();
    void poll();
    void start(Job job, int face = -1);
    std::optional<int> hit_face(const Vec2d &mouse, bool near_edge) const;
    void hover(const Vec2d &mouse);
    void pick(const Vec2d &mouse);
    std::optional<std::array<int, 2>> pick_edge(const Vec2d &mouse, int patch) const;
    void apply();
    void update_lines();
    void render_handles();

    const bool m_holes;
    std::optional<Target> m_target;
    std::shared_ptr<const MeshFaceEdit::Analysis> m_analysis;
    struct MeasuredRim { Vec3d center, axis; double radius; int wall; };
    std::pair<double, double> m_rotation_limits{0., 0.};
    std::optional<MeasuredRim> m_measured_rim;
    std::optional<std::pair<double, double>> m_opening_limits;
    MeshFaceEdit::Vec3 m_limit_direction = MeshFaceEdit::Vec3::Zero();
    MeshFaceEdit::Request m_request;
    std::optional<std::pair<double, double>> m_chamfer_limits;
    MeshFaceEdit::HoleMatchScope m_scope = MeshFaceEdit::HoleMatchScope::Single;
    std::vector<std::shared_ptr<MeshFaceEdit::Hole>> m_matches;
    MeshFaceEdit::SkippedHoleInfo m_skipped;
    std::optional<MeshFaceEdit::FeatureFrame> m_feature_frame;
    std::optional<Vec2d> m_down;
    std::optional<int> m_hover_face;
    std::optional<std::array<int, 2>> m_hover_edge;
    std::future<Work> m_worker;
    std::shared_ptr<std::atomic_bool> m_stop;
    Job m_job = Job::Analyze;
    Work m_preview;
    PreviewView m_preview_view = PreviewView::Overlay;
    MeshFaceEdit::Error m_error = MeshFaceEdit::Error::None;
    bool m_analysis_failed = false;
    bool m_pick_reference = false;
    bool m_by_edge = false;
    bool m_lines_dirty = true, m_guide_dirty = true;
    int m_direction = 0;
    uint64_t m_preview_generation = 0;
    uint64_t m_target_topo_sig = 0;
    GLModel m_selection_lines, m_reference_lines, m_hover_lines, m_guide_lines;
    GLModel m_selection_fill, m_reference_fill, m_hover_fill, m_preview_model;
};

} // namespace GUI
} // namespace Slic3r
#endif
