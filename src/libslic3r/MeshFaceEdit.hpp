///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_MeshFaceEdit_hpp_
#define slic3r_MeshFaceEdit_hpp_

#include "MeshEdgeFinish.hpp"
#include <cstdint>
#include <vector>

namespace Slic3r::MeshFaceEdit {

using MeshEdgeFinish::Vec3;
using MeshEdgeFinish::Cancelled;
std::optional<MeshEdgeFinish::Result> chamfer_planar_loop(const MeshEdgeFinish::Analysis &a,
    const std::vector<size_t> &ids, double size, const Cancelled &cancelled);

enum class Operation { Offset, Align, Rotate, Translate, Diameter, MoveHole };
enum class Error { None, Cancelled, Selection, Reference, RoundOpening, InvalidSize, Boundary, InvalidMesh,
    OffsetDirection, OffsetSupport, OffsetBoundary, OffsetIntersection, Precision };
enum class OffsetAxis { Normal, X, Y, Z };

enum class HoleSegmentKind : uint8_t { Cylinder, ConicalBevel, PlanarShoulder, FlatBottomCap };
enum class HoleMatchScope : uint8_t { Single, ParallelSameSpec, AllSameSpec };
enum class DiameterEditMode : uint8_t { TargetDiameter, DeltaOffset };

struct HoleSegmentSpec {
    HoleSegmentKind kind       = HoleSegmentKind::Cylinder;
    double          d_start    = 0.; // entrance-side diameter (mm)
    double          d_end      = 0.; // exit-side diameter (mm)
    double          axial_len  = 0.; // axial length (mm)
    double          semi_angle = 0.; // cone half-angle (rad); 0 for Cylinder, pi/2 for PlanarShoulder/FlatBottomCap
};

struct HoleProfile {
    uint8_t                      opening_count = 2; // 1 = blind hole, 2 = through hole
    bool                         has_exact_cad = false;
    uint16_t                     min_gon_sides = 0; // minimum true polygon corner count across hole rings
    double                       total_depth   = 0.;
    Vec3                         oriented_axis = Vec3::UnitZ(); // canonical primary-entrance outward normal
    std::vector<HoleSegmentSpec> segments; // ordered axially from primary entrance toward exit / blind cap
};

struct SkippedHoleInfo {
    size_t coarse_polygon_openings = 0;
    size_t non_closed_or_irregular = 0;
};

struct VertexRadialWeight {
    int    vertex  = -1;
    size_t stage_a = 0;
    size_t stage_b = 0;
    double t       = 0.;
    double r_ref   = 0.;
};

struct BoundaryEdge {
    int from, to, outside;
};

struct Patch {
    std::vector<int> faces;
    std::vector<std::vector<BoundaryEdge>> loops;
};

struct HoleRim {
    Vec3 center;
    double radius;
    int patch;
    int wall_face;
    uint16_t gon_sides = 0;
};

struct Analysis {
    std::shared_ptr<const MeshEdgeFinish::Analysis> geometry;
    std::vector<Patch> patches;
    std::vector<HoleRim> hole_rims;
    std::shared_ptr<MeshEdgeFinish::MeshValidationCache> validation_cache;
};

struct Hole {
    Vec3 center = Vec3::Zero();
    Vec3 axis   = Vec3::UnitZ();
    std::vector<int> faces;
    std::vector<int> planar_patches, openings;
    std::vector<double> diameters;
    HoleProfile profile;
    std::vector<VertexRadialWeight> vertex_weights;
};

struct FeatureFrame {
    int base;
    Vec3 center, normal;
};

struct Request {
    Operation operation = Operation::Offset;
    std::vector<int> patches;
    int reference_patch = -1;
    OffsetAxis offset_axis = OffsetAxis::Normal;
    std::optional<std::array<int, 2>> edge;
    Vec3 direction = Vec3::Zero();
    double value = 0.; // physical millimeters, or degrees for rotation
    double feature_angle = 0.; // in-plane rotation around the feature's attachment
    bool opposite = false;
    bool follow_chamfers = false;
    size_t diameter_index = 0;
    std::vector<double> diameter_targets;
    std::shared_ptr<const Hole> hole;
    bool use_batch_targets = false;
    std::vector<std::shared_ptr<const Hole>> target_holes;
    DiameterEditMode diameter_mode = DiameterEditMode::TargetDiameter;
    std::vector<double> diameter_deltas;
};

// Positions and directions in EditedHoleMap / EditedPlaneMap are in output local mesh (its) coordinates;
// diameters are in workspace physical millimeters.
struct EditedHoleMap {
    Vec3 old_center = Vec3::Zero();
    Vec3 old_axis   = Vec3::UnitZ();
    Vec3 new_center = Vec3::Zero();
    Vec3 new_axis   = Vec3::UnitZ();
    std::vector<double> old_diameters;
    std::vector<double> new_diameters;
};

struct EditedPlaneMap {
    int  old_patch  = -1;
    Vec3 old_origin = Vec3::Zero();
    Vec3 old_normal = Vec3::UnitZ();
    Vec3 new_origin = Vec3::Zero();
    Vec3 new_normal = Vec3::UnitZ();
};

struct Result {
    indexed_triangle_set mesh;
    Error error = Error::None;
    std::vector<EditedHoleMap> edited_holes;
    std::vector<EditedPlaneMap> edited_planes;
    std::vector<uint32_t> source_facets;
};

std::shared_ptr<Analysis> analyze(const indexed_triangle_set &, const Eigen::Matrix3d &, const Cancelled &,
    const StepTopology *step_topo = nullptr);
std::shared_ptr<Hole> find_hole(const Analysis &, int face, const Cancelled &);
std::vector<std::shared_ptr<Hole>> find_all_holes(const Analysis &, const Cancelled &, SkippedHoleInfo *skipped = nullptr);
std::vector<std::shared_ptr<Hole>> match_same_spec_holes(const Analysis &,
    const std::vector<std::shared_ptr<Hole>> &all_holes, const Hole &reference, HoleMatchScope scope);
std::vector<std::pair<int, int>> attached_chamfers(const Analysis &, int patch);
std::optional<FeatureFrame> feature_frame(const Analysis &, const std::vector<int> &patches);
std::optional<Vec3> offset_direction(const Analysis &, int patch, OffsetAxis axis);
std::optional<Vec3> hole_displacement(const Analysis &, const Request &);
Result edit(const Analysis &, const Request &, const Cancelled &);

} // namespace Slic3r::MeshFaceEdit
#endif
