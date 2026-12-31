///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_MeshEditRecipe_hpp_
#define slic3r_MeshEditRecipe_hpp_

#include "MeshEdgeFinish.hpp"
#include "MeshFaceEdit.hpp"
#include "Point.hpp"
#include "StepTopology.hpp"

#include <cereal/cereal.hpp>
#include <cereal/types/optional.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <string>
#include <string_view>
#include <vector>

namespace Slic3r::MeshEditRecipe {

inline constexpr size_t kMaxEncodedRecipeBytes = 16u * 1024u * 1024u;
inline constexpr size_t kMaxBaseSnapshotBytes  = 64u * 1024u * 1024u;
inline constexpr size_t kMaxRecipeSteps        = 4096u;
inline constexpr size_t kMaxTargetsPerStep     = 8192u;

enum class StepKind : uint8_t {
    ResizeHoles     = 0,
    MoveHoles       = 1,
    FaceEdit        = 2,
    BedBottomFinish = 3,
    ExplicitEdges   = 4
};

enum class TargetStatus : uint8_t {
    Applied             = 0,
    AlreadySatisfied    = 1,
    SkippedMissing      = 2,
    SkippedSpecChanged  = 3,
    SkippedAmbiguous    = 4,
    BlockedByDependency = 5,
    FailedGeometry      = 6,
    Suppressed          = 7
};

struct HoleTargetSpec {
    Vec3d               local_center          = Vec3d::Zero();
    Vec3d               local_axis            = Vec3d::UnitZ();
    uint8_t             opening_count         = 2;
    double              total_depth           = 0.;
    std::vector<double> before_diameters;
    std::vector<double> after_diameters;
    std::vector<double> stage_deltas;
    Vec3d               expected_after_center = Vec3d::Zero();

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(local_center, local_axis, opening_count, total_depth,
           before_diameters, after_diameters, stage_deltas, expected_after_center);
    }
};

struct PatchTargetSpec {
    Vec3d  local_normal            = Vec3d::UnitZ();
    Vec3d  local_centroid          = Vec3d::Zero();
    double area                    = 0.;
    Vec3d  expected_after_centroid = Vec3d::Zero();
    Vec3d  expected_after_normal   = Vec3d::UnitZ();

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(local_normal, local_centroid, area, expected_after_centroid, expected_after_normal);
    }
};

struct EdgeTargetSpec {
    MeshEdgeFinish::Kind kind             = MeshEdgeFinish::Kind::Straight;
    bool                 outer_rim        = false;
    Vec3d                local_p1         = Vec3d::Zero(); // Straight: start; Rim: circle center
    Vec3d                local_p2         = Vec3d::Zero(); // Straight: end;   Rim: outward normal
    Vec3d                local_normal_a   = Vec3d::Zero();
    Vec3d                local_normal_b   = Vec3d::Zero();
    double               length_or_radius = 0.;

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(kind, outer_rim, local_p1, local_p2, local_normal_a, local_normal_b, length_or_radius);
    }
};

struct Step {
    uint32_t                        step_id           = 0;
    StepKind                        kind              = StepKind::ResizeHoles;
    std::string                     summary;

    // Hole operations (ResizeHoles / MoveHoles)
    MeshFaceEdit::DiameterEditMode  diameter_mode     = MeshFaceEdit::DiameterEditMode::TargetDiameter;
    std::vector<HoleTargetSpec>     hole_targets;
    Vec3d                           local_displacement = Vec3d::Zero();

    // Face operations (FaceEdit)
    MeshFaceEdit::Operation         face_operation    = MeshFaceEdit::Operation::Offset;
    MeshFaceEdit::OffsetAxis        offset_axis       = MeshFaceEdit::OffsetAxis::Normal;
    std::vector<PatchTargetSpec>    patch_targets;
    std::optional<PatchTargetSpec>  reference_patch;
    std::optional<EdgeTargetSpec>   hinge_edge;
    Vec3d                           local_direction   = Vec3d::Zero();
    double                          value             = 0.;
    double                          feature_angle     = 0.;
    bool                            opposite          = false;
    bool                            follow_chamfers   = false;

    // Feature-tree state (SolidWorks-style suppress & last evaluation status)
    bool                            suppressed        = false;
    TargetStatus                    last_status       = TargetStatus::Applied;
    std::string                     last_reason;

    // Edge finish operations (BedBottomFinish / ExplicitEdges)
    MeshEdgeFinish::Operation       edge_operation    = MeshEdgeFinish::Operation::Chamfer;
    double                          finish_size       = 0.;
    double                          reference_wall    = 0.;
    Vec3d                           local_bed_normal  = -Vec3d::UnitZ();
    bool                            include_bed_outer = true;
    bool                            include_bed_rims  = false;
    std::vector<EdgeTargetSpec>     edge_targets;
    std::vector<EdgeTargetSpec>     excluded_edges;

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(step_id, kind, summary,
           diameter_mode, hole_targets, local_displacement,
           face_operation, offset_axis, patch_targets, reference_patch, hinge_edge,
           local_direction, value, feature_angle, opposite, follow_chamfers,
           suppressed, last_status, last_reason,
           edge_operation, finish_size, reference_wall, local_bed_normal,
           include_bed_outer, include_bed_rims, edge_targets, excluded_edges);
    }
};

std::string encode_base_snapshot_binary(
    const indexed_triangle_set &mesh,
    const StepTopology         *step_topo = nullptr);

bool decode_base_snapshot_binary(
    std::string_view               bytes,
    indexed_triangle_set          &out_mesh,
    std::shared_ptr<StepTopology> &out_topo);

struct VolumeRecipe {
    std::string       source_input_file;
    int               source_object_idx      = -1;
    int               source_volume_idx      = -1;
    std::string       source_volume_name;
    Vec3d             source_mesh_offset     = Vec3d::Zero();
    bool              source_in_inches       = false;
    bool              source_in_meters       = false;
    bool              has_step_deflections   = false;
    double            step_linear_deflection = 0.;
    double            step_angle_deflection  = 0.;
    int64_t           source_mtime_sec       = 0;
    std::string       source_fingerprint;
    std::string       source_format;
    std::string       base_snapshot_3mf_path;
    std::shared_ptr<const indexed_triangle_set> base_mesh;
    std::shared_ptr<const StepTopology>         base_step_topology;
    uint32_t          next_step_id           = 1;
    std::vector<Step> steps;

    bool empty() const noexcept { return steps.empty(); }
    bool has_base_snapshot() const noexcept { return base_mesh && !base_mesh->empty(); }
    bool has_suppressed_steps() const noexcept
    {
        for (const Step &s : steps)
            if (s.suppressed)
                return true;
        return false;
    }
    void clear()
    {
        steps.clear();
        next_step_id = 1;
        base_mesh.reset();
        base_step_topology.reset();
        base_snapshot_3mf_path.clear();
    }

    std::string encode_3mf() const;
    static bool decode_3mf(std::string_view text, VolumeRecipe &out);

    template<class Archive>
    void save(Archive &ar) const
    {
        ar(source_input_file, source_object_idx, source_volume_idx, source_volume_name,
           source_mesh_offset, source_in_inches, source_in_meters,
           has_step_deflections, step_linear_deflection, step_angle_deflection,
           source_mtime_sec, source_fingerprint, source_format,
           next_step_id, steps);
        std::string base_blob;
        if (base_mesh && !base_mesh->empty())
            base_blob = encode_base_snapshot_binary(*base_mesh, base_step_topology.get());
        ar(base_blob);
    }

    template<class Archive>
    void load(Archive &ar)
    {
        ar(source_input_file, source_object_idx, source_volume_idx, source_volume_name,
           source_mesh_offset, source_in_inches, source_in_meters,
           has_step_deflections, step_linear_deflection, step_angle_deflection,
           source_mtime_sec, source_fingerprint, source_format,
           next_step_id, steps);
        std::string base_blob;
        ar(base_blob);
        base_mesh.reset();
        base_step_topology.reset();
        if (!base_blob.empty()) {
            indexed_triangle_set its;
            std::shared_ptr<StepTopology> topo;
            if (decode_base_snapshot_binary(base_blob, its, topo)) {
                base_mesh = std::make_shared<const indexed_triangle_set>(std::move(its));
                base_step_topology = std::move(topo);
            }
        }
    }
};

struct ReplayTargetReport {
    std::string  description;
    TargetStatus status = TargetStatus::Applied;
    std::string  reason;
};

struct ReplayStepReport {
    uint32_t                        step_id = 0;
    StepKind                        kind    = StepKind::ResizeHoles;
    std::string                     summary;
    TargetStatus                    overall_status = TargetStatus::Applied;
    std::string                     reason;
    std::vector<ReplayTargetReport> targets;
};

struct FailedZone {
    uint32_t step_id      = 0;
    Vec3d    local_center = Vec3d::Zero();
    Vec3d    local_axis   = Vec3d::Zero();
    double   radius       = 0.;
    double   axial_extent = 0.;
};

struct ReplayZones {
    std::vector<FailedZone> failed_zones;
    std::vector<FailedZone> suppressed_zones;
};

struct ReplayResult {
    indexed_triangle_set                     mesh;
    std::shared_ptr<StepTopology>            step_topology;
    bool                                     any_mesh_modified = false;
    bool                                     cancelled         = false;
    bool                                     has_issues        = false;
    size_t                                   applied_count     = 0;
    size_t                                   satisfied_count   = 0;
    size_t                                   skipped_count     = 0;
    std::vector<ReplayStepReport>            reports;
    ReplayZones                              zones;
    std::vector<MeshFaceEdit::EditedHoleMap> edited_holes;
};

Step make_face_edit_step(
    uint32_t                      step_id,
    const MeshFaceEdit::Analysis &analysis,
    const MeshFaceEdit::Request  &request,
    const MeshFaceEdit::Result   &result);

Step make_edge_finish_step(
    uint32_t                                   step_id,
    const MeshEdgeFinish::Analysis            &analysis,
    const std::vector<size_t>                 &selected_edges,
    MeshEdgeFinish::Operation                  operation,
    double                                     size,
    double                                     reference_wall,
    const MeshEdgeFinish::BedContactSelection *bed_selection = nullptr,
    bool                                       include_bed_rims = false);

ReplayResult replay(
    const indexed_triangle_set      &fresh_mesh,
    const StepTopology              *fresh_step_topo,
    const Transform3d               &world_pose,
    const std::vector<Step>         &steps,
    const MeshEdgeFinish::Cancelled &cancelled = [] { return false; });

bool same_reload_source_path(const std::string &a, const std::string &b);

const char* target_status_label(TargetStatus status) noexcept;

void sync_step_statuses(std::vector<Step> &steps, const ReplayResult &result);

std::string compute_mesh_fingerprint(const indexed_triangle_set &its);
int64_t     query_file_mtime_sec(const std::string &path);
std::string detect_source_format(const std::string &path, bool has_step_topo);
std::string format_mtime_short(int64_t epoch_sec);
std::string format_mtime_full(int64_t epoch_sec);

struct AlignmentCandidate {
    bool            needs_alignment = false;
    bool            ambiguous       = false;
    Eigen::Matrix3d rotation        = Eigen::Matrix3d::Identity();
    Vec3d           translation     = Vec3d::Zero();
    double          confidence      = 0.;
    double          identity_score  = 0.;
    Vec3d           old_size        = Vec3d::Zero();
    Vec3d           new_size        = Vec3d::Zero();
    std::string     rotation_label;
};

AlignmentCandidate detect_stl_alignment(
    const indexed_triangle_set &old_base_mesh,
    const indexed_triangle_set &new_mesh);

indexed_triangle_set apply_rigid_alignment(
    const indexed_triangle_set &mesh,
    const Eigen::Matrix3d      &rotation,
    const Vec3d                &translation);

} // namespace Slic3r::MeshEditRecipe

#endif // slic3r_MeshEditRecipe_hpp_
