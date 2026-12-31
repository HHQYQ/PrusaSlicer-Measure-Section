///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_HoleTable_hpp_
#define slic3r_HoleTable_hpp_

#include "EngineeringDatum.hpp"
#include "GeometryRecognition.hpp"
#include "MeshFaceEdit.hpp"
#include "Point.hpp"

#include <cereal/cereal.hpp>
#include <cereal/types/string.hpp>
#include <cereal/types/vector.hpp>

#include <cstdint>
#include <functional>
#include <string>
#include <string_view>
#include <vector>

struct indexed_triangle_set;

namespace Slic3r {
struct StepTopology;
}

namespace Slic3r::HoleTable {

inline constexpr size_t kMaxEncodedHoleRecords = 8192u;

enum class HoleTypeKind : uint8_t {
    Through     = 0,
    Blind       = 1,
    Counterbore = 2,
    Countersink = 3,
    Stepped     = 4
};

enum class HoleChangeStatus : uint8_t {
    Normal      = 0,
    Modified    = 1,
    Missing     = 2,
    Added       = 3,
    NeedsReview = 4
};

struct HoleStageInfo {
    uint16_t                      stage_index = 0;
    MeshFaceEdit::HoleSegmentKind kind        = MeshFaceEdit::HoleSegmentKind::Cylinder;
    double                        d_start     = 0.; // mm
    double                        d_end       = 0.; // mm
    double                        axial_len   = 0.; // mm
    double                        semi_angle  = 0.; // rad
};

struct HoleEntry {
    std::string                             id;
    bool                                    is_tilted        = false;
    double                                  tilt_deg         = 0.;
    Vec3d                                   local_center     = Vec3d::Zero();
    Vec3d                                   local_axis       = Vec3d::UnitZ();
    Vec3d                                   datum_pos        = Vec3d::Zero();
    double                                  axial_min        = 0.;
    double                                  axial_max        = 0.;
    HoleTypeKind                            type             = HoleTypeKind::Through;
    double                                  primary_diameter = 0.;
    double                                  total_depth      = 0.;
    std::vector<HoleStageInfo>              stages;
    GeometryRecognition::GeometryProvenance provenance;
    HoleChangeStatus                        status           = HoleChangeStatus::Normal;
    int                                     pick_wall_face   = -1;
    std::vector<int>                        mesh_faces;
    std::string                             review_note;
};

struct HoleIdRecord {
    std::string      id;
    bool             is_tilted        = false;
    uint32_t         ordinal          = 0;
    Vec3d            local_center     = Vec3d::Zero();
    Vec3d            local_axis       = Vec3d::UnitZ();
    double           axial_min        = 0.;
    double           axial_max        = 0.;
    double           primary_diameter = 0.;
    double           total_depth      = 0.;
    HoleTypeKind     type             = HoleTypeKind::Through;
    HoleChangeStatus status           = HoleChangeStatus::Normal;

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(id, is_tilted, ordinal, local_center, local_axis,
           axial_min, axial_max, primary_diameter, total_depth, type, status);
    }
};

struct VolumeHoleMap {
    uint32_t                  next_h_ordinal           = 1;
    uint32_t                  next_a_ordinal           = 1;
    uint64_t                  last_reconciled_topo_sig = 0;
    std::vector<HoleIdRecord> records;

    bool empty() const noexcept { return records.empty() && next_h_ordinal == 1 && next_a_ordinal == 1; }
    void clear()
    {
        next_h_ordinal           = 1;
        next_a_ordinal           = 1;
        last_reconciled_topo_sig = 0;
        records.clear();
    }

    void transform_local(const Transform3d &t);

    std::string encode_3mf() const;
    static bool decode_3mf(std::string_view text, VolumeHoleMap &out);

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(next_h_ordinal, next_a_ordinal, last_reconciled_topo_sig, records);
    }
};

std::vector<HoleEntry> extract_hole_entries(
    const indexed_triangle_set          &local_its,
    const Eigen::Matrix3d               &effective_linear,
    const EngineeringDatum::VolumeDatum &effective_datum,
    const StepTopology                  *step_topo             = nullptr,
    const std::function<bool()>         &cancelled             = {},
    bool                                *out_anisotropic_scale = nullptr);

std::vector<HoleEntry> reconcile_hole_map(
    VolumeHoleMap                                  &map,
    const std::vector<HoleEntry>                   &detected,
    uint64_t                                        current_topo_sig,
    const std::vector<MeshFaceEdit::EditedHoleMap> &edited_holes = {},
    bool                                            force        = false);

std::string format_csv_utf8(const std::vector<HoleEntry> &entries);
bool        export_csv_utf8(const std::string &path, const std::vector<HoleEntry> &entries);

const char* hole_type_label(HoleTypeKind type) noexcept;
const char* hole_status_label(HoleChangeStatus status) noexcept;
const char* provenance_label(GeometryRecognition::ProvenanceKind kind) noexcept;

} // namespace Slic3r::HoleTable

#endif // slic3r_HoleTable_hpp_
