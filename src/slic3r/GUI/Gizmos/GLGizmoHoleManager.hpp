///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_GLGizmoHoleManager_hpp_
#define slic3r_GLGizmoHoleManager_hpp_

#include "GLGizmoBase.hpp"
#include "libslic3r/EngineeringDatum.hpp"
#include "libslic3r/HoleDimensions.hpp"
#include "libslic3r/MeshFaceEdit.hpp"
#include "slic3r/GUI/GLModel.hpp"

#include <array>
#include <atomic>
#include <future>
#include <optional>
#include <set>
#include <string>
#include <vector>

namespace Slic3r {
class ModelVolume;
class TriangleMesh;
struct StepTopology;

namespace GUI {

class GLGizmoHoleManager : public GLGizmoBase
{
public:
    explicit GLGizmoHoleManager(GLCanvas3D &canvas);
    ~GLGizmoHoleManager() override;

    bool on_mouse(const wxMouseEvent &mouse_event) override;
    void data_changed(bool is_serializing) override;

private:
    enum class DatumPickMode : uint8_t {
        None = 0,
        PlaneZ,
        OriginHoleCenter,
        OriginMeshVertex,
        OriginPlaneCorner,
        XAxisStraightEdge,
        XAxisTwoHoles
    };

    struct Target {
        std::pair<size_t, size_t>           id{};
        int                                 object_idx   = -1;
        int                                 volume_idx   = -1;
        int                                 instance_idx = -1;
        uint64_t                            volume_uid   = 0;
        bool                                can_hole_edit = false;
        std::string                         volume_name;
        std::shared_ptr<const TriangleMesh> mesh;
        std::shared_ptr<const StepTopology> step_topology;
        Transform3d                         world_pose       = Transform3d::Identity();
        Eigen::Matrix3d                     effective_linear = Eigen::Matrix3d::Identity();
        uint64_t                            mesh_sig         = 0;
        uint64_t                            step_sig         = 0;
        uint64_t                            reconcile_sig    = 0;

        bool same_geometry(const Target &other) const;
    };

    struct Work {
        uint64_t                                      generation = 0;
        std::shared_ptr<const MeshFaceEdit::Analysis> analysis;
        std::vector<HoleTable::HoleEntry>             detected;
        bool                                          anisotropic_scale = false;
        bool                                          analysis_failed   = false;
    };

    bool               on_init() override { return true; }
    bool               on_is_selectable() const override;
    bool               on_is_activable() const override;
    std::string        on_get_name() const override;
    void               on_set_state() override;
    void               on_render() override;
    void               on_render_input_window(float x, float y, float bottom_limit) override;

    std::optional<Target> selected_target() const;
    ModelVolume*          current_volume() const;
    void                  sync_target();
    void                  start_extraction(bool force_reconcile);
    void                  poll();
    void                  reproject_entries_to_datum();
    void                  rebuild_face_lookup();
    void                  rebuild_filter_options();
    void                  update_highlight_models();
    void                  clear_runtime_state();

    void                  apply_datum_edit(const std::function<void(EngineeringDatum::VolumeDatum &)> &mutator);
    void                  apply_principal_x_axis();
    void                  renumber_holes_for_datum();
    bool                  entry_passes_filters(size_t idx) const;

    std::optional<int>                  hit_local_face(const Vec2d &mouse, bool near_edge = false) const;
    std::optional<Vec3d>                pick_mesh_vertex_local(const Vec2d &mouse) const;
    std::optional<Vec3d>                pick_plane_corner_local(const Vec2d &mouse) const;
    std::optional<std::array<int, 2>>   pick_work_edge(const Vec2d &mouse) const;
    int                                 pick_hole_index(const Vec2d &mouse) const;
    void                                update_hover_from_mouse(const Vec2d &mouse);
    bool                                handle_pick_click(const Vec2d &mouse);

    void render_datum_triad() const;
    void render_hole_pills(int active_hover) const;
    void render_hole_table(const char *table_id, int &hovered_row_out);
    void trigger_export_csv();

    std::optional<Target>                         m_target;
    std::shared_ptr<const MeshFaceEdit::Analysis> m_analysis;
    std::vector<HoleTable::HoleEntry>             m_entries;
    std::vector<HoleTable::Dimensions>            m_dimensions;
    std::vector<HoleTable::FaceGroupInfo>         m_faces;
    std::vector<int>                              m_face_to_entry;
    bool                                          m_anisotropic_scale = false;
    bool                                          m_analysis_failed   = false;
    bool                                          m_force_reconcile   = false;

    std::future<Work>                 m_worker;
    std::shared_ptr<std::atomic_bool> m_stop;
    uint64_t                          m_extract_generation = 0;

    DatumPickMode                      m_pick_mode          = DatumPickMode::None;
    int                                m_two_hole_first_idx = -1;
    std::optional<Vec2d>               m_down;
    int                                m_hover_3d_hole_idx    = -1;
    int                                m_hover_table_hole_idx = -1;
    int                                m_selected_hole_idx    = -1;
    bool                               m_scroll_to_selected   = false;
    std::optional<int>                 m_hover_patch;
    std::optional<std::array<int, 2>>  m_hover_edge;
    std::optional<Vec3d>               m_hover_point_local;
    std::string                        m_status_msg;

    bool                               m_show_3d_pills = true;
    int                                m_filter_face_idx = 0;
    int                                m_filter_diam_idx = 0;
    int                                m_filter_type_idx = 0;
    int                                m_filter_status_idx = 0;
    std::vector<std::pair<std::string, std::string>> m_face_options; // (key, display label)
    std::vector<double>                m_diam_options;
    std::set<std::string>              m_expanded_ids;

    bool    m_highlight_dirty    = true;
    int     m_cached_hover_idx   = -2;
    int     m_cached_sel_idx     = -2;
    GLModel m_hover_fill;
    GLModel m_selected_fill;
    GLModel m_pick_hover_fill;
    GLModel m_pick_hover_lines;
};

} // namespace GUI
} // namespace Slic3r

#endif // slic3r_GLGizmoHoleManager_hpp_
