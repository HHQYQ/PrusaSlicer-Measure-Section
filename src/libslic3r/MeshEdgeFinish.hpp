///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_MeshEdgeFinish_hpp_
#define slic3r_MeshEdgeFinish_hpp_

#include <admesh/stl.h>
#include <Eigen/Geometry>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <type_traits>
#include <vector>

namespace Slic3r {
struct StepTopology;
}

namespace Slic3r::MeshEdgeFinish {

using Vec3 = Eigen::Matrix<double, 3, 1, Eigen::DontAlign>;
using Cancelled = std::function<bool()>;

enum class Kind { Straight, Rim };
enum class Operation { Chamfer, Fillet };
enum class Error { None, Cancelled, InvalidMesh, NoEdges, InvalidSize, Adjacent, TooLarge, Overlap, ProtectedFace, BooleanFailed };

struct Segment {
    int from, to;
    int face, other_face;
};

struct Edge {
    Kind kind = Kind::Straight;
    bool outer_rim = false;
    std::vector<Segment> segments;
    std::vector<int> corners;
    std::vector<int> patches;
    Vec3 normal = Vec3::Zero();   // outward normal of the rim plane
    Vec3 center = Vec3::Zero();   // for spacing the rim picks
    Vec3 side_a = Vec3::Zero();
    Vec3 side_b = Vec3::Zero();
    std::array<int, 2> end_patches{{-1, -1}};
    double retreat = 0.;         // smallest available setback on either supporting face
    double depth = 0.;           // usable length of the original bore wall
    double angle = 0.;           // interior angle of a straight edge
};

struct Surface {
    std::vector<Vec3> vertices;
    std::vector<stl_triangle_vertex_indices> indices;
};

struct FlatAdjacency {
    std::vector<int> offsets;
    std::vector<int> data;
    struct Span {
        const int *first = nullptr, *last = nullptr;
        const int *begin() const { return first; }
        const int *end() const { return last; }
        size_t size() const { return size_t(last - first); }
        bool empty() const { return first == last; }
        int front() const { return *first; }
        int operator[](size_t i) const { return first[i]; }
    };
    Span operator[](size_t v) const { return {data.data() + offsets[v], data.data() + offsets[v + 1]}; }
    size_t size() const { return offsets.empty() ? 0 : offsets.size() - 1; }
    bool empty() const { return size() == 0; }
};

struct MeshValidationCache;

struct Analysis {
    Surface mesh; // centered in the instance's metric, with outward winding
    std::vector<stl_vertex> original_vertices;
    bool all_vertices_used = false;
    Vec3 local_origin = Vec3::Zero();
    Eigen::Matrix3d from_work = Eigen::Matrix3d::Identity();
    bool mirrored = false;
    double tolerance = 0.;
    int64_t euler = 0;
    std::vector<Vec3> patch_normals;
    std::vector<int> face_patch;
    FlatAdjacency incident; // populated for face editing
    std::vector<std::array<int, 3>> face_neighbors; // populated for face editing
    std::vector<Edge> edges;
    // Candidate segments touch these facets, including neighboring coplanar facets.
    std::vector<std::vector<std::pair<size_t, size_t>>> facet_segments;
    std::shared_ptr<const StepTopology> step_topology;
    mutable std::shared_ptr<MeshValidationCache> validation_cache;
    bool rims_extracted = false;
};

struct Limits {
    double maximum = std::numeric_limits<double>::infinity();
    size_t limiting_edge = 0;
    Error error = Error::None;
    std::optional<size_t> other_edge;
    std::vector<std::pair<size_t, size_t>> planar_joints;
};

struct Result {
    indexed_triangle_set mesh;
    Error error = Error::None;
    size_t edge = 0;
    bool thin_wall = false;
    std::optional<size_t> other_edge;
    std::vector<bool> cut_faces; // one tag per stored triangle
    std::vector<uint32_t> source_facets; // parallel to cut_faces: 0-based index in analysis.mesh.indices, or UINT32_MAX
};

enum class BedContactStatus : uint8_t {
    Ok = 0,
    FloatingAboveBed,
    SinkingBelowBed,
    NoFlatBedFace
};

struct SkippedBedLoopInfo {
    size_t count_coarse_circle = 0;
    size_t count_non_circular  = 0;
    size_t count_limit_zero    = 0;
};

struct BedContactSelection {
    BedContactStatus    status = BedContactStatus::Ok;
    double              world_min_z = 0.;
    std::vector<int>    bed_patches;
    std::vector<size_t> outer_contour_edges;
    std::vector<size_t> inner_cutout_straight_edges;
    std::vector<size_t> inner_hole_rims;
    SkippedBedLoopInfo  skipped;
};

std::shared_ptr<Analysis> analyze(const indexed_triangle_set &mesh, const Eigen::Matrix3d &linear,
    const Cancelled &cancelled, bool find_edges = true, const StepTopology *step_topo = nullptr,
    bool find_rims = true);
std::shared_ptr<Analysis> with_rims(const Analysis &base, const Cancelled &cancelled);
std::shared_ptr<MeshValidationCache> make_mesh_validation_cache();
bool valid_edited_mesh(const indexed_triangle_set &mesh, int64_t euler, MeshValidationCache *cache = nullptr);
bool valid_edited_mesh_incremental(const indexed_triangle_set &mesh, const Analysis &source,
    const std::vector<size_t> &changed_output_faces, const std::vector<char> &excluded_source_faces,
    const std::vector<int> *source_to_output_vertex, bool topology_unchanged, MeshValidationCache *cache);
Limits limits(const Analysis &analysis, const std::vector<size_t> &edges, Operation operation);
bool points_span_edge(const Analysis &analysis, size_t edge, const std::vector<Vec3> &points);
Surface make_cutter(const Analysis &analysis, size_t edge, Operation operation, double size,
    std::pair<size_t, size_t> &profile_faces);
Surface make_rectangular_perimeter_cutter(const Analysis &analysis, const std::vector<size_t> &edges,
    Operation operation, double size, std::pair<size_t, size_t> &profile_faces);
Result finish(const Analysis &analysis, const std::vector<size_t> &edges, Operation operation,
    double size, double reference_wall, const Cancelled &cancelled);

BedContactSelection analyze_bed_contact_edges(const Analysis &analysis,
    const Eigen::Transform<double, 3, Eigen::Affine> &world_pose);

template<int Options, std::enable_if_t<Options != Eigen::AutoAlign, int> = 0>
inline BedContactSelection analyze_bed_contact_edges(const Analysis &analysis,
    const Eigen::Transform<double, 3, Eigen::Affine, Options> &world_pose)
{
    Eigen::Transform<double, 3, Eigen::Affine> aligned;
    aligned.matrix() = world_pose.matrix();
    return analyze_bed_contact_edges(analysis, aligned);
}

} // namespace Slic3r::MeshEdgeFinish
#endif
