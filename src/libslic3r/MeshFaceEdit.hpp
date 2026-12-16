///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_MeshFaceEdit_hpp_
#define slic3r_MeshFaceEdit_hpp_

#include "MeshEdgeFinish.hpp"

namespace Slic3r::MeshFaceEdit {

using MeshEdgeFinish::Vec3;
using MeshEdgeFinish::Cancelled;

enum class Operation { Offset, Align, Rotate, Translate, Diameter, MoveHole };
enum class Error { None, Cancelled, Selection, Reference, RoundOpening, InvalidSize, Boundary, InvalidMesh,
    OffsetDirection, OffsetSupport, OffsetBoundary, OffsetIntersection, Precision };
enum class OffsetAxis { Normal, X, Y, Z };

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
};

struct Analysis {
    std::shared_ptr<const MeshEdgeFinish::Analysis> geometry;
    std::vector<Patch> patches;
    std::vector<HoleRim> hole_rims;
    std::shared_ptr<MeshEdgeFinish::MeshValidationCache> validation_cache;
};

struct Hole {
    Vec3 center, axis;
    std::vector<int> faces;
    std::vector<int> planar_patches, openings;
    std::vector<double> diameters;
    std::vector<std::vector<int>> diameter_vertices;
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
    size_t diameter_index = 0;
    std::vector<double> diameter_targets;
    std::shared_ptr<const Hole> hole;
};

struct Result {
    indexed_triangle_set mesh;
    Error error = Error::None;
};

std::shared_ptr<Analysis> analyze(const indexed_triangle_set &, const Eigen::Matrix3d &, const Cancelled &);
std::shared_ptr<Hole> find_hole(const Analysis &, int face, const Cancelled &);
std::vector<std::pair<int, int>> attached_chamfers(const Analysis &, int patch);
std::optional<FeatureFrame> feature_frame(const Analysis &, const std::vector<int> &patches);
std::optional<Vec3> offset_direction(const Analysis &, int patch, OffsetAxis axis);
std::optional<Vec3> hole_displacement(const Analysis &, const Request &);
Result edit(const Analysis &, const Request &, const Cancelled &);

} // namespace Slic3r::MeshFaceEdit
#endif
