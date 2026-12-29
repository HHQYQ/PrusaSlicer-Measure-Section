///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_StepTopology_hpp_
#define slic3r_StepTopology_hpp_

#include "occt_wrapper/OCCTWrapper.hpp"

#include <admesh/stl.h>
#include <Eigen/Geometry>
#include <cereal/cereal.hpp>
#include <cereal/types/array.hpp>
#include <cereal/types/memory.hpp>
#include <cereal/types/vector.hpp>

#include <array>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <string>
#include <string_view>
#include <type_traits>
#include <utility>
#include <vector>

namespace Slic3r {

inline constexpr uint32_t kInvalidStepFaceId = UINT32_MAX;

struct StepTopology {
    uint64_t                      mesh_topology_sig = 0;
    uint32_t                      facet_count       = 0;
    std::array<float, 6>          local_bbox{0.f, 0.f, 0.f, 0.f, 0.f, 0.f};
    std::vector<OCCTFaceTopology> faces;
    std::vector<uint32_t>         triangle_face_ids;

    bool empty() const noexcept { return facet_count == 0 || triangle_face_ids.empty(); }

    uint32_t face_id_for_triangle(size_t tri_idx) const noexcept
    {
        return tri_idx < triangle_face_ids.size() ? triangle_face_ids[tri_idx] : kInvalidStepFaceId;
    }

    const OCCTFaceTopology* face_for_triangle(size_t tri_idx) const noexcept
    {
        if (tri_idx >= triangle_face_ids.size())
            return nullptr;
        const uint32_t fid = triangle_face_ids[tri_idx];
        return fid < faces.size() ? &faces[fid] : nullptr;
    }

    static std::array<float, 6> compute_local_bbox(const indexed_triangle_set &its);

    bool matches_mesh(const indexed_triangle_set &its) const;

    static std::shared_ptr<StepTopology> from_occt_repair_safe(
        const std::vector<stl_facet> &raw_facets,
        const OCCTVolumeTopology     &raw_topo,
        const indexed_triangle_set   &repaired_its);

    std::vector<OCCTFaceTopology> transformed_faces(
        const Eigen::Transform<double, 3, Eigen::Affine> &t,
        bool                                              fix_left_handed) const;

    std::shared_ptr<StepTopology> clone_with_transformed_faces(
        const Eigen::Transform<double, 3, Eigen::Affine> &t,
        bool                                              fix_left_handed) const;

    std::shared_ptr<StepTopology> transformed(
        const Eigen::Transform<double, 3, Eigen::Affine> &t,
        bool                                              fix_left_handed,
        const indexed_triangle_set                       &transformed_its) const;

    template<int Mode, int Options,
             typename = std::enable_if_t<Mode != Eigen::Affine || Options != Eigen::AutoAlign>>
    std::shared_ptr<StepTopology> transformed(
        const Eigen::Transform<double, 3, Mode, Options> &t,
        bool                                              fix_left_handed,
        const indexed_triangle_set                       &transformed_its) const
    {
        Eigen::Transform<double, 3, Eigen::Affine> affine;
        affine.matrix() = t.matrix();
        return this->transformed(affine, fix_left_handed, transformed_its);
    }

    std::shared_ptr<StepTopology> remapped_after_edit(
        const indexed_triangle_set                            &new_its,
        const std::vector<uint32_t>                           &source_facets,
        const std::vector<std::pair<uint32_t, OCCTFaceTopology>> &updated_faces = {}) const;

    std::string encode_3mf() const;
    static std::shared_ptr<StepTopology> decode_3mf(
        std::string_view            text,
        const indexed_triangle_set &its);

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(mesh_topology_sig, facet_count, local_bbox, faces, triangle_face_ids);
    }
};

} // namespace Slic3r

#endif // slic3r_StepTopology_hpp_
