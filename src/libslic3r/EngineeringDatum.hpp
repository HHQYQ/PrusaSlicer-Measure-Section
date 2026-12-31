///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#ifndef slic3r_EngineeringDatum_hpp_
#define slic3r_EngineeringDatum_hpp_

#include "Point.hpp"

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <cereal/cereal.hpp>

#include <cstdint>
#include <string>
#include <string_view>

struct indexed_triangle_set;

namespace Slic3r::EngineeringDatum {

enum class DatumPlaneSource : uint8_t {
    DefaultTopZ = 0,
    PlanarPatch = 1
};

enum class DatumOriginSource : uint8_t {
    DefaultPartOrigin = 0,
    HoleCenter        = 1,
    MeshVertex        = 2,
    PlaneCorner       = 3
};

enum class DatumXAxisSource : uint8_t {
    DefaultPartX   = 0,
    StraightEdge   = 1,
    TwoHoleCenters = 2,
    PrincipalAxis  = 3
};

struct VolumeDatum {
    bool              is_custom     = false;
    Vec3d             origin        = Vec3d::Zero();
    Vec3d             x_axis        = Vec3d::UnitX();
    Vec3d             z_axis        = Vec3d::UnitZ();
    DatumPlaneSource  plane_source  = DatumPlaneSource::DefaultTopZ;
    DatumOriginSource origin_source = DatumOriginSource::DefaultPartOrigin;
    DatumXAxisSource  x_source      = DatumXAxisSource::DefaultPartX;

    Vec3d y_axis() const noexcept;
    void  orthonormalize();
    void  flip_z();
    void  flip_x();
    void  reverse_y();

    Vec3d to_datum(const Vec3d &local_pt) const noexcept;
    Vec3d dir_to_datum(const Vec3d &local_dir) const noexcept;
    Vec3d to_local(const Vec3d &datum_pt) const noexcept;
    void  transform_local(const Transform3d &t, bool fix_left_handed = false);

    std::string encode_3mf() const;
    static bool decode_3mf(std::string_view text, VolumeDatum &out);

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(is_custom, origin, x_axis, z_axis, plane_source, origin_source, x_source);
    }
};

VolumeDatum effective_datum(const VolumeDatum &stored, const indexed_triangle_set &local_its);

} // namespace Slic3r::EngineeringDatum

#endif // slic3r_EngineeringDatum_hpp_
