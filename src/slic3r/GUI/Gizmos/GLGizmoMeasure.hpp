///|/ Copyright (c) Prusa Research 2019 - 2023 Oleksandra Iushchenko @YuSanka, Lukáš Matěna @lukasmatena, Enrico Turri @enricoturri1966, Vojtěch Bubník @bubnikv, Filip Sykala @Jony01
///|/
///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
///|/
#ifndef slic3r_GLGizmoMeasure_hpp_
#define slic3r_GLGizmoMeasure_hpp_

#include "GLGizmoBase.hpp"
#include "slic3r/GUI/GLModel.hpp"
#include "slic3r/GUI/GUI_Utils.hpp"
#include "slic3r/GUI/MeshUtils.hpp"
#include "slic3r/GUI/I18N.hpp"
#include "libslic3r/Measure.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/PinnedMeasurement.hpp"

namespace Slic3r {

enum class ModelVolumeType : int;

namespace Measure { class Measuring; }


namespace GUI {

enum class SLAGizmoEventType : unsigned char;

class GLGizmoMeasure : public GLGizmoBase
{
    enum class EMode : unsigned char
    {
        FeatureSelection,
        PointSelection
    };

    struct SelectedFeatures
    {
        struct Item
        {
            bool is_center{ false };
            std::optional<Measure::SurfaceFeature> source;
            std::optional<Measure::SurfaceFeature> feature;
            GeometryRecognition::GeometryProvenance provenance;

            bool operator == (const Item& other) const {
                return this->is_center == other.is_center && this->source == other.source && this->feature == other.feature;
            }

            bool operator != (const Item& other) const {
                return !operator == (other);
            }

            void reset() {
                is_center = false;
                source.reset();
                feature.reset();
                provenance = {};
            }
        };

        Item first;
        Item second;

        void reset() {
            first.reset();
            second.reset();
        }

        bool operator == (const SelectedFeatures & other) const {
            if (this->first != other.first) return false;
            return this->second == other.second;
        }

        bool operator != (const SelectedFeatures & other) const {
            return !operator == (other);
        }
    };

    struct VolumeCacheItem
    {
        const ModelObject* object{ nullptr };
        const ModelInstance* instance{ nullptr };
        const ModelVolume* volume{ nullptr };
        std::shared_ptr<const TriangleMesh> mesh;
        Transform3d world_trafo;
        unsigned int canvas_volume_idx;

        bool operator == (const VolumeCacheItem& other) const {
            return this->object == other.object && this->instance == other.instance && this->volume == other.volume &&
                this->mesh == other.mesh && this->canvas_volume_idx == other.canvas_volume_idx &&
                this->world_trafo.isApprox(other.world_trafo);
        }
    };

    std::vector<VolumeCacheItem> m_volumes_cache;
    std::array<ClippingPlane, 2> m_section_planes;
    bool m_section_caps_visible{ false };
    bool m_refresh_mesh{ false };

    static constexpr size_t SECTION_CAP = size_t(-1);
    struct FacetSource {
        size_t volume;
        size_t original_facet;
        unsigned char transparency;
        bool is_cap() const { return original_facet == SECTION_CAP; }
    };
    std::vector<FacetSource> m_facet_sources;
    bool m_has_transparent_facets{ false };

    EMode m_mode{ EMode::FeatureSelection };
    Measure::MeasurementResult m_measurement_result;

    std::unique_ptr<Measure::Measuring> m_measuring; // PIMPL

    PickingModel m_sphere;
    PickingModel m_cylinder;
    PickingModel m_circle;
    PickingModel m_plane;
    struct Dimensioning
    {
        GLModel line;
        GLModel triangle;
        GLModel arc;
    };
    Dimensioning m_dimensioning;

    // Uses a standalone raycaster and not the shared one because of the
    // difference in how the mesh is updated
    std::unique_ptr<MeshRaycaster> m_raycaster;

    std::map<int, GLModel> m_plane_models_cache;
    GLModel& plane_model(int index);
    std::map<int, std::shared_ptr<SceneRaycasterItem>> m_raycasters;
    // used to keep the raycasters for point/center spheres
    std::vector<std::shared_ptr<SceneRaycasterItem>> m_selected_sphere_raycasters;
    std::optional<Measure::SurfaceFeature> m_curr_feature;
    GeometryRecognition::GeometryProvenance m_curr_feature_provenance;
    std::optional<Vec3d> m_curr_point_on_feature_position;
    struct SceneRaycasterState
    {
        std::shared_ptr<SceneRaycasterItem> raycaster{ nullptr };
        bool state{true};

    };
    std::vector<SceneRaycasterState> m_scene_raycasters;

    // These hold information to decide whether recalculation is necessary:
    float m_last_inv_zoom{ 0.0f };
    std::optional<Measure::SurfaceFeature> m_last_circle;
    int m_last_plane_idx{ -1 };

    bool m_mouse_left_down{ false }; // for detection left_up of this gizmo

    Vec2d m_mouse_pos{ Vec2d::Zero() };
    bool m_mouse_in_viewport{ false };

    KeyAutoRepeatFilter m_shift_kar_filter;

    SelectedFeatures m_selected_features;
    bool m_pending_scale{ false };
    bool m_editing_distance{ false };
    bool m_is_editing_distance_first_frame{ true };

    void update_if_needed();
    bool unproject_measurement(const Vec2d& mouse_pos, const Camera& camera, Vec3f& hit, Vec3f& normal,
        size_t* facet, bool require_even_hits = true) const;
    bool advanced_measurement_available() const;
    bool can_hover() const;
    bool section_hides(const Vec3d& position, bool from_cap) const;

    void disable_scene_raycasters();
    void restore_scene_raycasters_state();

    void render_dimensioning();

    enum class InputMode { Standard, Circles, CircleDistance, Perpendicular, Chamfer };
    InputMode m_input_mode{ InputMode::Standard };
    std::optional<Vec2d> m_pick_press;
    bool m_pick_through{ false };
    bool m_show_overhang{ false };
    std::optional<double> m_hover_slope;

    bool m_snap_circle_vertices{ true };
    bool m_pick_detected_circle{ false };
    bool m_invalid_circle_pick{ false };
    // Bits for CircleDistance pinning: 0=3D, 1=ΔX, 2=ΔY, 3=ΔZ, 4=α
    uint8_t m_pin_circle_dist_mask{ 0x0Eu };

    struct PointPick {
        Vec3d position;
        bool snapped_to_vertex;
        bool from_cap;
        bool section_dependent;
        std::optional<Vec3d> normal;
        size_t volume_cache_idx{ 0 };
    };

    struct CircleSelection {
        std::vector<PointPick> points;
        int cylinder_face = -1;
        bool step_cylinder = false;
        bool is_fillet_arc = false;
        double local_radial_error = -1.;
        GeometryRecognition::GeometryProvenance provenance;
        std::optional<Measure::SurfaceFeature> circle;
    };
    CircleSelection m_current_circle;
    CircleSelection m_first_circle;
    std::optional<Measure::SurfaceFeature> m_hover_circle;
    GeometryRecognition::GeometryProvenance m_hover_circle_provenance;
    bool m_hover_circle_is_fillet{ false };
    GeometryRecognition::PickMissReason m_circle_miss_reason{ GeometryRecognition::PickMissReason::None };
    GLModel m_circle_outline;

    struct PlaneReference {
        Measure::SurfaceFeature plane;
        Vec3d anchor;
        FacetSource source;
    };
    std::optional<PlaneReference> m_reference_plane;
    std::optional<Measure::SurfaceFeature> m_hover_plane;
    std::optional<PointPick> m_hover_target;
    std::optional<PointPick> m_target;
    int m_reference_plane_index{ -1 };

    std::optional<Measure::ChamferMeasurement> m_hover_chamfer;
    std::optional<GeometryRecognition::GeometryProvenance> m_hover_chamfer_provenance;
    std::optional<Measure::ChamferMeasurement> m_selected_chamfer;
    std::optional<GeometryRecognition::GeometryProvenance> m_selected_chamfer_provenance;
    bool m_invalid_chamfer_pick{ false };
    GeometryRecognition::PickMissReason m_chamfer_miss_reason{ GeometryRecognition::PickMissReason::None };
    uint16_t m_miss_segments{ 0 };
    int m_chamfer_model_plane{ -1 };
    bool m_chamfer_model_conical{ false };
    size_t m_chamfer_volume_cache_idx{ 0 };
    GLModel m_chamfer_model;
    int m_hover_chamfer_model_plane{ -1 };
    bool m_hover_chamfer_model_conical{ false };
    GLModel m_hover_chamfer_model;

    std::optional<PointPick> pick_point(const Vec2d& mouse_pos, bool snap_to_vertex) const;
    std::optional<Measure::SurfaceFeature> detected_circle(size_t face, const Vec3d& position, bool* is_fillet = nullptr,
        GeometryRecognition::GeometryProvenance* out_prov = nullptr) const;
    bool check_pick_occluded(const Vec2d& mouse_pos, const Camera& camera, bool hit, size_t face, const Vec3d& pos) const;
    bool circle_hidden(const CircleSelection& selection) const;
    bool measures_circles() const;
    CircleSelection& circle_to_pick();
    void commit_circle_pick();
    void commit_perpendicular_pick(bool snap_to_vertex);
    void commit_chamfer_pick();
    void render_constructed_circle();
    void render_perpendicular();
    void render_chamfer();
    void render_circle_options();
    void render_perpendicular_options();
    void render_chamfer_options();
    void render_pinned_list();
    int pinned_object_idx() const;
    PinnedMeasure::FeatureAnchor build_circle_anchor(const CircleSelection& selection) const;
    PinnedMeasure::FeatureAnchor build_feature_anchor(const SelectedFeatures::Item& item) const;
    void add_pinned_item(PinnedMeasure::Kind kind, PinnedMeasure::ValueUnit unit,
                         const PinnedMeasure::FeatureAnchor& first,
                         const PinnedMeasure::FeatureAnchor& second,
                         double committed_value, const std::string& label_prefix,
                         bool prefer_strict = false);
    void clear_reference_plane();
    void clear_circle_points();
    void clear_chamfer();
    void undo_circle_point();
    void set_input_mode(InputMode mode);

#if ENABLE_MEASURE_GIZMO_DEBUG
    void render_debug_dialog();
#endif // ENABLE_MEASURE_GIZMO_DEBUG

public:
    GLGizmoMeasure(GLCanvas3D& parent, const std::string& icon_filename, unsigned int sprite_id);

    /// <summary>
    /// Apply rotation on select plane
    /// </summary>
    /// <param name="mouse_event">Keep information about mouse click</param>
    /// <returns>Return True when use the information otherwise False.</returns>
    bool on_mouse(const wxMouseEvent &mouse_event) override;
    bool uses_click_to_pick() const { return m_input_mode != InputMode::Standard; }
    bool has_pending_pick() const { return m_pick_press.has_value(); }
    void cancel_pending_pick() { m_pick_press.reset(); }

    void data_changed(bool is_serializing) override;

    bool gizmo_event(SLAGizmoEventType action, const Vec2d& mouse_position, bool shift_down, bool alt_down, bool control_down);

    bool wants_enter_leave_snapshots() const override { return true; }
    std::string get_gizmo_entering_text() const override { return _u8L("Entering Measure gizmo"); }
    std::string get_gizmo_leaving_text() const override { return _u8L("Leaving Measure gizmo"); }
    std::string get_action_snapshot_name() const override { return _u8L("Measure gizmo editing"); }

protected:
    bool on_init() override;
    std::string on_get_name() const override;
    bool on_is_activable() const override;
    void on_render() override;
    void on_set_state() override;

    virtual void on_render_input_window(float x, float y, float bottom_limit) override;
    virtual void on_register_raycasters_for_picking() override;
    virtual void on_unregister_raycasters_for_picking() override;

    void remove_selected_sphere_raycaster(int id);
    void update_measurement_result();
};

} // namespace GUI
} // namespace Slic3r

#endif // slic3r_GLGizmoMeasure_hpp_
