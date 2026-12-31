///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_GeometryRecognition_hpp_
#define slic3r_GeometryRecognition_hpp_

#include "Point.hpp"

#include <admesh/stl.h>
#include <Eigen/Core>
#include <Eigen/Geometry>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <memory>
#include <mutex>
#include <optional>
#include <vector>

namespace Slic3r {
struct StepTopology;
}

namespace Slic3r::GeometryRecognition {

enum class ProvenanceKind : uint8_t {
    Unknown        = 0,
    StepAnalytical = 1,
    MeshFit        = 2,
    ThreePoint     = 3,
    SectionCut     = 4
};

struct GeometryProvenance {
    ProvenanceKind kind           = ProvenanceKind::Unknown;
    double         local_residual = -1.; // mm (max radial/planar error on picked neighborhood; < 0 if N/A)
    double         max_residual   = -1.; // mm (max error across recognized feature; < 0 if N/A)
    uint16_t       segment_count  = 0;   // polygon/chord count around arc/circle
    bool           partial_arc    = false;
};

struct MetricFrame {
    Vec3d           local_origin = Vec3d::Zero();
    Eigen::Matrix3d to_work      = Eigen::Matrix3d::Identity(); // M (Gram-symmetric metric)
    Eigen::Matrix3d from_work    = Eigen::Matrix3d::Identity(); // M^{-1}
    bool            mirrored     = false;
    double          tolerance    = 1e-5;
};

struct AnalysisCacheKey {
    uint64_t              topo_sig     = 0;
    size_t                vertex_count = 0;
    size_t                facet_count  = 0;
    std::array<double, 7> metric_sig{}; // quantized upper-triangle Gram(M) [6] + det_sign [1]
    uint64_t              step_sig     = 0;

    bool operator==(const AnalysisCacheKey &other) const noexcept
    {
        return topo_sig == other.topo_sig
            && vertex_count == other.vertex_count
            && facet_count == other.facet_count
            && metric_sig == other.metric_sig
            && step_sig == other.step_sig;
    }
};

template<typename T, size_t Capacity = 8>
class SharedAnalysisCache {
public:
    std::shared_ptr<const T> lookup(const AnalysisCacheKey &key) const
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        for (auto it = m_entries.begin(); it != m_entries.end(); ++it) {
            if (it->key == key) {
                auto found = it->value;
                if (it != m_entries.begin())
                    std::rotate(m_entries.begin(), it, it + 1);
                return found;
            }
        }
        return {};
    }

    void store(const AnalysisCacheKey &key, std::shared_ptr<const T> value)
    {
        if (!value)
            return;
        std::lock_guard<std::mutex> lock(m_mutex);
        for (auto it = m_entries.begin(); it != m_entries.end(); ++it) {
            if (it->key == key) {
                it->value = std::move(value);
                if (it != m_entries.begin())
                    std::rotate(m_entries.begin(), it, it + 1);
                return;
            }
        }
        if (m_entries.size() >= Capacity)
            m_entries.pop_back();
        m_entries.insert(m_entries.begin(), Entry{key, std::move(value)});
    }

    void clear()
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        m_entries.clear();
    }

    size_t size() const
    {
        std::lock_guard<std::mutex> lock(m_mutex);
        return m_entries.size();
    }

private:
    struct Entry {
        AnalysisCacheKey         key;
        std::shared_ptr<const T> value;
    };
    mutable std::mutex         m_mutex;
    mutable std::vector<Entry> m_entries;
};

struct PlanarPatchGroup {
    std::vector<Vec3d>              patch_normals;
    std::vector<int>                face_patch;
    std::vector<std::array<int, 3>> face_neighbors;
};

enum class PickMissReason : uint8_t {
    None                     = 0,
    Recognizing              = 1,
    Occluded                 = 2,
    AmbiguousCandidates      = 3,
    InsufficientTessellation = 4,
    UnsupportedGeometry      = 5
};

struct PickDiagnostic {
    PickMissReason reason            = PickMissReason::None;
    size_t         candidate_count   = 0;
    uint16_t       min_segment_count = 0;
};

struct CircleFitResult {
    Vec3d  center       = Vec3d::Zero();
    Vec3d  normal       = Vec3d::UnitZ();
    double radius       = 0.;
    double max_residual = 0.;
    double rms_residual = 0.;
};

// Build Gram-SVD canonical metric frame from local mesh and instance+volume 3x3 linear matrix.
bool build_metric_frame(
    const indexed_triangle_set &mesh,
    const Eigen::Matrix3d      &linear,
    MetricFrame                &out);

// Build cache key from mesh topology signature, vertex/facet counts, quantized Gram metric, and STEP sig.
AnalysisCacheKey make_analysis_cache_key(
    uint64_t                    topo_sig,
    const indexed_triangle_set &mesh,
    const Eigen::Matrix3d      &linear,
    const StepTopology         *step_topo = nullptr);

// Build closed edge-manifold face adjacency (neighbors[f][slot] = opp_face) and optional CSR vertex->face adjacency.
bool build_manifold_topology(
    const std::vector<Vec3d>                         &vertices,
    const std::vector<stl_triangle_vertex_indices>   &indices,
    std::vector<std::array<int, 3>>                  &neighbors,
    std::vector<int>                                 *incident_offsets  = nullptr,
    std::vector<int>                                 *incident_data     = nullptr,
    int64_t                                          *euler             = nullptr,
    bool                                             *all_vertices_used = nullptr);

// Group manifold triangles into coplanar patches (cos(0.5 deg) + tolerance + optional STEP boundary separation).
bool group_planar_patches(
    const std::vector<Vec3d>                         &vertices,
    const std::vector<stl_triangle_vertex_indices>   &indices,
    const std::vector<std::array<int, 3>>            &neighbors,
    double                                            tolerance,
    const StepTopology                               *step_topo,
    PlanarPatchGroup                                 &out,
    const std::function<bool()>                      &cancelled = {});

// Dimensionless turn-angle corner extraction: keeps vertex i iff u.dot(v) <= 0 || |u x v| > sin_eps * |u| * |v|.
std::vector<Vec3d> extract_loop_corners(
    const std::vector<Vec3d> &points,
    double                    dimless_sin_eps = 1e-4);

std::vector<int> extract_loop_corner_indices(
    const std::vector<int>   &loop_vertex_indices,
    const std::vector<Vec3d> &vertices,
    double                    dimless_sin_eps = 1e-4);

// PCA plane + Kasa algebraic init + Gauss-Newton geometric least-squares circle fit.
std::optional<CircleFitResult> fit_circle_pca_2d(
    const std::vector<Vec3d> &points,
    const Vec3d              *hint_normal = nullptr);

} // namespace Slic3r::GeometryRecognition

#endif // slic3r_GeometryRecognition_hpp_
