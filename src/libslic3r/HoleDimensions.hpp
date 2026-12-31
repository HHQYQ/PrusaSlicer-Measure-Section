///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#pragma once

#include "HoleTable.hpp"

namespace Slic3r::HoleTable {

// Derived from the ordered profile, never stored in the persistent hole ID map.
enum class SectionKind { Cylinder, Shoulder, Bottom, ConicalBottom, Chamfer, Fillet, Countersink, Taper };
enum class SectionSide { Entrance, Interior, Exit };

struct Section {
    SectionKind kind;
    SectionSide side;
    double start, length; // axial distance from the primary opening and physical length, mm
    double d_start, d_end;
    double radius = 0.;
    double half_angle_deg = 0.;
};

struct Dimensions {
    std::vector<Section> sections;
    HoleTypeKind type = HoleTypeKind::Through;
    bool blind = false;
    double bore_length = 0.;
    double counterbore_diameter = 0.;
    double counterbore_depth = 0.;
};

struct FaceGroupInfo {
    std::string key;
    std::string label_en;
    std::string label_zh;
    Vec3d       datum_dir     = Vec3d::UnitZ();
    double      tilt_deg      = 0.;
    bool        is_datum_face = false;
};

Dimensions dimensions(const HoleEntry &entry);

std::vector<FaceGroupInfo> classify_hole_faces(
    const std::vector<HoleEntry>        &entries,
    const Eigen::Matrix3d               &effective_linear,
    const EngineeringDatum::VolumeDatum &effective_datum);

std::string format_csv_bilingual_utf8(
    const std::vector<HoleEntry>     &entries,
    const std::vector<FaceGroupInfo> &faces = {});

} // namespace Slic3r::HoleTable
