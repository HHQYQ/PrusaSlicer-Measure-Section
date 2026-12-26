///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_PinnedMeasurement_hpp_
#define slic3r_PinnedMeasurement_hpp_

#include "Measure.hpp"
#include "MeshEdgeFinish.hpp"
#include "MeshFaceEdit.hpp"
#include "Point.hpp"
#include "ViewTransparency.hpp"

#include <cereal/cereal.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <string_view>
#include <type_traits>
#include <vector>

struct indexed_triangle_set;

namespace Slic3r::PinnedMeasure {

inline constexpr size_t kMaxEncoded3mfBytes = 16u * 1024u * 1024u;

enum class ValueUnit : uint8_t {
    Millimeters = 0,
    Radians     = 1
};

enum class Kind : uint8_t {
    FeaturePair    = 0,
    CircleDiameter = 1,
    CircleDistance = 2,
    Perpendicular  = 3,
    Chamfer        = 4
};

enum class CircleDistanceComponent : uint8_t {
    Center3D = 0,
    DeltaX   = 1,
    DeltaY   = 2,
    DeltaZ   = 3
};

enum class AnchorSourceKind : uint8_t {
    RealVertex       = 0,
    RealStraightEdge = 1,
    RealPlanarPatch  = 2,
    RecognizedHole   = 3,
    ThreePointCircle = 4,
    SectionDependent = 5
};

enum class HoleAnchorRole : uint8_t {
    BoreStage  = 0,
    OpeningRim = 1,
    StepRim    = 2
};

enum class EvalStatus : uint8_t {
    Valid                = 0,
    HiddenBySection      = 1,
    InvalidatedBySection = 2,
    InvalidatedGeometry  = 3
};

// Plane equation convention matches GUI::ClippingPlane::get_data() = {nx, ny, nz, offset},
// where signed_distance(world_pt) = -normal.dot(world_pt) + offset, and negative values are clipped.
// When two planes are active, only the intersection of both clipped half-spaces is removed.
struct SectionSnapshot {
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    bool                           active = false;
    std::array<Eigen::Vector4d, 2> planes{Eigen::Vector4d::Zero(), Eigen::Vector4d::Zero()};

    bool operator==(const SectionSnapshot &other) const noexcept;
    bool operator!=(const SectionSnapshot &other) const noexcept { return !(*this == other); }

    static bool is_plane_active(const Eigen::Vector4d &plane) noexcept;
    static double plane_distance(const Eigen::Vector4d &plane, const Vec3d &world_pt) noexcept;
    static SectionSnapshot from_plane_data(
        bool                         active,
        const std::array<double, 4> &first_plane,
        const std::array<double, 4> &second_plane = {0., 0., 1., std::numeric_limits<double>::max()}) noexcept;

    bool is_point_clipped(const Vec3d &world_pt, double eps = EPSILON) const noexcept;

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(active,
           planes[0][0], planes[0][1], planes[0][2], planes[0][3],
           planes[1][0], planes[1][1], planes[1][2], planes[1][3]);
    }
};

struct FeatureAnchor {
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    AnchorSourceKind            source_kind          = AnchorSourceKind::RealVertex;
    HoleAnchorRole              hole_role            = HoleAnchorRole::BoreStage;
    uint64_t                    volume_uid           = 0;
    uint64_t                    source_mesh_topo_sig = 0;
    // p1: point / edge start / circle or hole center / plane origin (volume-local space)
    Vec3d                       p1                   = Vec3d::Zero();
    // p2: edge end / circle or hole outward axis / plane outward normal (volume-local space)
    Vec3d                       p2                   = Vec3d::Zero();
    double                      radius               = 0.;
    // Axial projection interval along unit p2 relative to p1 (distinguishes coaxial chamfer mouth vs bore wall vs step rim)
    double                      axial_span_min       = 0.;
    double                      axial_span_max       = 0.;
    std::array<Vec3d, 3>        sample_pts{Vec3d::Zero(), Vec3d::Zero(), Vec3d::Zero()};
    SectionSnapshot             section_state{};
    // Optional explicit surface feature type (used for SectionDependent features or center-point picks; inferred when Undef)
    Measure::SurfaceFeatureType feature_type         = Measure::SurfaceFeatureType::Undef;

    Measure::SurfaceFeatureType effective_feature_type(Kind item_kind = Kind::FeaturePair, bool is_first = true) const noexcept;

    void transform_in_place(const Transform3d &t);

    template<int Mode, int Options,
             typename = std::enable_if_t<Mode != Eigen::Affine || Options != Eigen::DontAlign>>
    void transform_in_place(const Eigen::Transform<double, 3, Mode, Options> &t)
    {
        Transform3d aligned = Transform3d::Identity();
        aligned.matrix() = t.matrix();
        this->transform_in_place(aligned);
    }

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(source_kind, hole_role, volume_uid, source_mesh_topo_sig,
           p1, p2, radius, axial_span_min, axial_span_max,
           sample_pts[0], sample_pts[1], sample_pts[2],
           section_state, feature_type);
    }
};

struct Item {
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    uint32_t      id                      = 0;
    Kind          kind                    = Kind::FeaturePair;
    ValueUnit     unit                    = ValueUnit::Millimeters;
    bool          visible                 = true;
    bool          invalidated_permanently = false;
    std::string   invalid_reason;
    std::string   label;
    FeatureAnchor first{};
    FeatureAnchor second{};
    double                  committed_value           = 0.; // mm or radians according to unit
    bool                    prefer_strict_distance    = false;
    CircleDistanceComponent circle_distance_component = CircleDistanceComponent::Center3D;

    bool uses_second_anchor() const noexcept { return kind != Kind::CircleDiameter; }
    bool references_volume(uint64_t vol_uid) const noexcept
    {
        return first.volume_uid == vol_uid || (uses_second_anchor() && second.volume_uid == vol_uid);
    }

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(id, kind, unit, visible, invalidated_permanently, invalid_reason,
           label, first, second, committed_value, prefer_strict_distance, circle_distance_component);
    }
};

enum class EditOrigin : uint8_t {
    None       = 0,
    FaceEdit   = 1,
    EdgeFinish = 2
};

struct FinishedEdgeRecord {
    MeshEdgeFinish::Kind  kind               = MeshEdgeFinish::Kind::Straight;
    Vec3d                 local_p1           = Vec3d::Zero(); // Straight: start vertex; Rim: local circle center
    Vec3d                 local_p2           = Vec3d::Zero(); // Straight: end vertex;   Rim: local outward plane normal
    bool                  has_endpoints      = false;
    double                local_radius       = 0.;
    double                cut_size           = 0.;
    std::vector<int>      corner_indices;
    std::vector<uint32_t> source_edge_facets;
};

struct EditCorrespondence {
    EditOrigin                                origin          = EditOrigin::None;
    std::vector<MeshFaceEdit::EditedHoleMap>  edited_holes;
    std::vector<MeshFaceEdit::EditedPlaneMap> edited_planes;
    Eigen::Matrix3d                           from_work       = Eigen::Matrix3d::Identity();
    bool                                      has_from_work   = false;

    std::vector<bool>                         cut_faces;
    std::vector<FinishedEdgeRecord>           finished_edges;
    double                                    finish_size     = 0.;

    std::vector<uint32_t>                     source_facets;
    double                                    local_tolerance = 0.;

    EditCorrespondence() = default;

    // Construct directly from MeshFaceEdit::Result (with optional MeshFaceEdit::Analysis for non-unit workspace metric).
    EditCorrespondence(const MeshFaceEdit::Result &face_result,
                       const MeshFaceEdit::Analysis *face_analysis = nullptr);

    // Construct directly from MeshEdgeFinish::Result + finished MeshEdgeFinish::Edge items in volume-local space.
    EditCorrespondence(const MeshEdgeFinish::Result &edge_result,
                       const std::vector<MeshEdgeFinish::Edge> &local_finished_edges,
                       const indexed_triangle_set *source_local_mesh = nullptr,
                       double cut_size = 0.);

    // Construct directly from MeshEdgeFinish::Analysis + selected edge indices + MeshEdgeFinish::Result.
    EditCorrespondence(const MeshEdgeFinish::Analysis &edge_analysis,
                       const std::vector<size_t> &selected_edge_indices,
                       const MeshEdgeFinish::Result &edge_result,
                       double cut_size = 0.);

    static EditCorrespondence from_face_edit(
        const MeshFaceEdit::Result   &face_result,
        const MeshFaceEdit::Analysis *face_analysis = nullptr);

    static EditCorrespondence from_edge_finish_local(
        const MeshEdgeFinish::Result            &edge_result,
        const std::vector<MeshEdgeFinish::Edge> &local_finished_edges,
        const indexed_triangle_set              *source_local_mesh = nullptr,
        double                                   cut_size = 0.);

    static EditCorrespondence from_edge_finish(
        const MeshEdgeFinish::Analysis &edge_analysis,
        const std::vector<size_t>      &selected_edge_indices,
        const MeshEdgeFinish::Result   &edge_result,
        double                          cut_size = 0.);

    // Convert a workspace MeshEdgeFinish::Edge into volume-local space.
    static MeshEdgeFinish::Edge edge_to_local(
        const MeshEdgeFinish::Analysis &edge_analysis,
        const MeshEdgeFinish::Edge     &work_edge);
};

struct PreviewSyncToken {
    uint64_t    volume_uid         = 0;
    uint64_t    base_mesh_topo_sig = 0;
    uint64_t    request_generation = 0;
    Transform3d world_pose         = Transform3d::Identity();
    double      preview_dz         = 0.;

    bool matches_active(
        uint64_t           active_volume_uid,
        uint64_t           active_base_mesh_topo_sig,
        uint64_t           active_request_generation,
        const Transform3d &active_world_pose,
        double             active_preview_dz = 0.,
        double             pose_eps = 1e-6) const noexcept;

    template<int Mode, int Options,
             typename = std::enable_if_t<Mode != Eigen::Affine || Options != Eigen::DontAlign>>
    bool matches_active(
        uint64_t                                          active_volume_uid,
        uint64_t                                          active_base_mesh_topo_sig,
        uint64_t                                          active_request_generation,
        const Eigen::Transform<double, 3, Mode, Options> &active_world_pose,
        double                                            active_preview_dz = 0.,
        double                                            pose_eps = 1e-6) const noexcept
    {
        Transform3d aligned = Transform3d::Identity();
        aligned.matrix() = active_world_pose.matrix();
        return this->matches_active(active_volume_uid, active_base_mesh_topo_sig,
                                    active_request_generation, aligned, active_preview_dz, pose_eps);
    }

    bool matches_active(const PreviewSyncToken &active, double pose_eps = 1e-6) const noexcept
    {
        return this->matches_active(active.volume_uid, active.base_mesh_topo_sig,
                                    active.request_generation, active.world_pose, active.preview_dz, pose_eps);
    }
};

struct VolumeEvalInput {
    uint64_t                    volume_uid             = 0;
    const indexed_triangle_set *committed_mesh         = nullptr;
    Transform3d                 world_trafo            = Transform3d::Identity(); // instance * volume
    const indexed_triangle_set *preview_mesh           = nullptr;                 // optional active preview
    double                      preview_world_dz       = 0.;
    const EditCorrespondence   *preview_correspondence = nullptr;
};

struct VolumeMeshInput {
    uint64_t                    volume_uid = 0;
    const indexed_triangle_set *mesh       = nullptr;
    Eigen::Matrix3d             linear     = Eigen::Matrix3d::Identity();
};

struct EvaluatedItem {
    uint32_t    id              = 0;
    Kind        kind            = Kind::FeaturePair;
    ValueUnit   unit            = ValueUnit::Millimeters;
    EvalStatus  status          = EvalStatus::InvalidatedGeometry;
    std::string status_reason;

    double                committed_value = 0.;
    double                value           = 0.;
    bool                  has_preview     = false;
    std::optional<double> preview_value;
    std::optional<double> preview_delta;

    Vec3d world_from  = Vec3d::Zero();
    Vec3d world_to    = Vec3d::Zero();
    Vec3d world_label = Vec3d::Zero();

    std::optional<Measure::SurfaceFeature>   world_first;
    std::optional<Measure::SurfaceFeature>   world_second;
    std::optional<Measure::AngleAndEdges>    world_angle;
    std::optional<Measure::CircleComparison> circle_comparison;
};

// Provenance-aware anchor builders (all coordinates in volume-local space).
FeatureAnchor make_vertex_anchor(uint64_t volume_uid, uint64_t topo_sig, const Vec3d &local_pt);
FeatureAnchor make_edge_anchor(uint64_t volume_uid, uint64_t topo_sig, const Vec3d &local_start, const Vec3d &local_end,
                               bool measure_center_point = false);
FeatureAnchor make_plane_anchor(uint64_t volume_uid, uint64_t topo_sig, const Vec3d &local_origin, const Vec3d &local_outward_normal);
FeatureAnchor make_hole_anchor(uint64_t volume_uid, uint64_t topo_sig, HoleAnchorRole role,
                               const Vec3d &local_center, const Vec3d &local_outward_axis, double local_radius,
                               double axial_span_min = 0., double axial_span_max = 0.,
                               bool measure_center_point = false);
std::optional<FeatureAnchor> make_three_point_circle_anchor(
    uint64_t volume_uid, uint64_t topo_sig,
    const std::array<Vec3d, 3> &local_sample_pts,
    bool measure_center_point = false);
FeatureAnchor make_section_dependent_anchor(
    uint64_t volume_uid, uint64_t topo_sig,
    const Measure::SurfaceFeature &local_feature,
    const SectionSnapshot &section_snapshot);

// Classify a detected local circle on a volume mesh into a RecognizedHole (OpeningRim / StepRim / BoreStage) if unique.
std::optional<FeatureAnchor> classify_recognized_hole_circle_on_mesh(
    uint64_t volume_uid,
    const indexed_triangle_set &local_mesh,
    const Vec3d &local_circle_center,
    const Vec3d &local_circle_normal,
    double local_circle_radius,
    const Eigen::Matrix3d &volume_linear = Eigen::Matrix3d::Identity());

// Core O(1) / Tier-1 / Tier-2 evaluation engine.
EvaluatedItem evaluate_item(
    const Item                         &item,
    const std::vector<VolumeEvalInput> &volumes,
    const SectionSnapshot              &active_section = {});

std::vector<EvaluatedItem> evaluate_items(
    const std::vector<Item>            &items,
    const std::vector<VolumeEvalInput> &volumes,
    const SectionSnapshot              &active_section = {});

// Tier-1 commit rebind when an edit with explicit EditCorrespondence is applied to a volume.
void commit_edit_rebind(
    std::vector<Item>          &items,
    uint64_t                    volume_uid,
    const indexed_triangle_set &new_mesh,
    const EditCorrespondence   &corr,
    const indexed_triangle_set *old_mesh = nullptr);

// Tier-2 post-reload / unmapped mesh change rebind enforcing strictly unique (count == 1) feature match.
void rebind_items_after_mesh_change(
    std::vector<Item>          &items,
    uint64_t                    volume_uid,
    const indexed_triangle_set &new_mesh,
    const Eigen::Matrix3d      &volume_linear = Eigen::Matrix3d::Identity());

void rebind_items_after_mesh_change(
    std::vector<Item>                  &items,
    const std::vector<VolumeMeshInput> &volumes);

// Volume lifecycle synchronization helpers.
void on_volume_deleted(
    std::vector<Item> &items,
    uint64_t           deleted_volume_uid,
    bool               erase_items = false);

void on_volume_transform_folded(
    std::vector<Item>          &items,
    uint64_t                    volume_uid,
    const Transform3d          &local_mesh_trafo,
    const indexed_triangle_set *updated_local_mesh = nullptr);

template<int Mode, int Options,
         typename = std::enable_if_t<Mode != Eigen::Affine || Options != Eigen::DontAlign>>
inline void on_volume_transform_folded(
    std::vector<Item>                                 &items,
    uint64_t                                           volume_uid,
    const Eigen::Transform<double, 3, Mode, Options>  &local_mesh_trafo,
    const indexed_triangle_set                        *updated_local_mesh = nullptr)
{
    Transform3d aligned = Transform3d::Identity();
    aligned.matrix() = local_mesh_trafo.matrix();
    on_volume_transform_folded(items, volume_uid, aligned, updated_local_mesh);
}

// Versioned ("v1") locale-independent 3MF codec (capped at <= 16 MiB, non-throwing).
std::string encode_3mf(const std::vector<Item> &items, uint32_t next_id);
bool decode_3mf(std::string_view encoded, std::vector<Item> &out_items, uint32_t &out_next_id) noexcept;

} // namespace Slic3r::PinnedMeasure

#endif // slic3r_PinnedMeasurement_hpp_
