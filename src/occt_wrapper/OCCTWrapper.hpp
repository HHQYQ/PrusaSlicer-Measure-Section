
#ifndef occtwrapper_OCCTWrapper_hpp_
#define occtwrapper_OCCTWrapper_hpp_

#include <array>
#include <cstdint>
#include <optional>
#include <string>
#include <utility>
#include <vector>

struct stl_facet;

namespace Slic3r {

struct OCCTVolume {
    std::string            volume_name;
    std::vector<stl_facet> facets;
};

struct OCCTResult {
    std::string error_str;
    std::string object_name;
    std::vector<OCCTVolume> volumes;
};

enum class OCCTSurfaceKind : uint8_t {
    Other    = 0,
    Plane    = 1,
    Cylinder = 2,
    Cone     = 3
};

struct OCCTFaceTopology {
    OCCTSurfaceKind       kind        = OCCTSurfaceKind::Other;
    bool                  is_internal = false;
    std::array<double, 3> origin{0., 0., 0.};
    std::array<double, 3> axis{0., 0., 1.};
    double                radius      = 0.;
    double                semi_angle  = 0.;

    bool operator==(const OCCTFaceTopology &other) const noexcept
    {
        return kind == other.kind
            && is_internal == other.is_internal
            && origin == other.origin
            && axis == other.axis
            && radius == other.radius
            && semi_angle == other.semi_angle;
    }
    bool operator!=(const OCCTFaceTopology &other) const noexcept { return !(*this == other); }

    template<class Archive>
    void serialize(Archive &ar)
    {
        ar(kind, is_internal, origin, axis, radius, semi_angle);
    }
};

struct OCCTVolumeTopology {
    std::vector<OCCTFaceTopology> faces;
    std::vector<uint32_t>         facet_face_ids;
};

using LoadStepFn = bool (*)(const char *path, OCCTResult* occt_result, std::optional<std::pair<double, double>> deflections);
using LoadStepTopologyFn = bool (*)(const char *path, OCCTResult *occt_result, std::vector<OCCTVolumeTopology> *topologies, std::optional<std::pair<double, double>> deflections);

}; // namespace Slic3r

#endif // occtwrapper_OCCTWrapper_hpp_
