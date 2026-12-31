///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "EngineeringDatum.hpp"

#include <admesh/stl.h>
#include <fast_float.h>

#include <charconv>
#include <cmath>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>

namespace Slic3r::EngineeringDatum {

namespace {

struct DatumTokenReader {
    const char *cur = nullptr;
    const char *end = nullptr;

    explicit DatumTokenReader(std::string_view sv) noexcept : cur(sv.data()), end(sv.data() + sv.size()) {}

    void skip_ws() noexcept
    {
        while (cur < end) {
            const unsigned char ch = static_cast<unsigned char>(*cur);
            if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n')
                ++cur;
            else
                break;
        }
    }

    bool eof() noexcept
    {
        skip_ws();
        return cur >= end;
    }

    bool next_token(std::string_view &out) noexcept
    {
        skip_ws();
        if (cur >= end)
            return false;
        const char *start = cur;
        while (cur < end) {
            const unsigned char ch = static_cast<unsigned char>(*cur);
            if (ch == ' ' || ch == '\t' || ch == '\r' || ch == '\n')
                break;
            ++cur;
        }
        out = std::string_view(start, static_cast<size_t>(cur - start));
        return true;
    }

    template<typename IntT>
    bool next_int(IntT &out) noexcept
    {
        std::string_view tok;
        if (!next_token(tok))
            return false;
        auto [ptr, ec] = std::from_chars(tok.data(), tok.data() + tok.size(), out);
        return ec == std::errc{} && ptr == tok.data() + tok.size();
    }

    bool next_double(double &out) noexcept
    {
        std::string_view tok;
        if (!next_token(tok))
            return false;
        auto [ptr, ec] = fast_float::from_chars(tok.data(), tok.data() + tok.size(), out);
        return ec == std::errc{} && ptr == tok.data() + tok.size() && std::isfinite(out);
    }

    bool next_vec3(Vec3d &v) noexcept
    {
        return next_double(v.x()) && next_double(v.y()) && next_double(v.z());
    }
};

} // namespace

Vec3d VolumeDatum::y_axis() const noexcept
{
    const Vec3d zn = z_axis.squaredNorm() > 1e-24 ? Vec3d(z_axis.normalized()) : Vec3d::UnitZ();
    Vec3d xp = x_axis - x_axis.dot(zn) * zn;
    if (xp.squaredNorm() <= 1e-24)
        xp = zn.unitOrthogonal();
    else
        xp.normalize();
    return zn.cross(xp).normalized();
}

void VolumeDatum::orthonormalize()
{
    if (!origin.allFinite())
        origin = Vec3d::Zero();
    if (!z_axis.allFinite() || z_axis.squaredNorm() <= 1e-24)
        z_axis = Vec3d::UnitZ();
    else
        z_axis.normalize();

    if (!x_axis.allFinite())
        x_axis = Vec3d::UnitX();
    x_axis -= x_axis.dot(z_axis) * z_axis;
    if (x_axis.squaredNorm() <= 1e-24)
        x_axis = z_axis.unitOrthogonal();
    else
        x_axis.normalize();
}

void VolumeDatum::flip_z()
{
    orthonormalize();
    z_axis = -z_axis;
}

void VolumeDatum::flip_x()
{
    orthonormalize();
    x_axis = -x_axis;
}

void VolumeDatum::reverse_y()
{
    flip_x();
}

Vec3d VolumeDatum::to_datum(const Vec3d &local_pt) const noexcept
{
    const Vec3d zn = z_axis.squaredNorm() > 1e-24 ? Vec3d(z_axis.normalized()) : Vec3d::UnitZ();
    Vec3d xn = x_axis - x_axis.dot(zn) * zn;
    if (xn.squaredNorm() <= 1e-24)
        xn = zn.unitOrthogonal();
    else
        xn.normalize();
    const Vec3d yn = zn.cross(xn).normalized();
    const Vec3d d  = local_pt - origin;
    return Vec3d(d.dot(xn), d.dot(yn), d.dot(zn));
}

Vec3d VolumeDatum::dir_to_datum(const Vec3d &local_dir) const noexcept
{
    const Vec3d zn = z_axis.squaredNorm() > 1e-24 ? Vec3d(z_axis.normalized()) : Vec3d::UnitZ();
    Vec3d xn = x_axis - x_axis.dot(zn) * zn;
    if (xn.squaredNorm() <= 1e-24)
        xn = zn.unitOrthogonal();
    else
        xn.normalize();
    const Vec3d yn = zn.cross(xn).normalized();
    return Vec3d(local_dir.dot(xn), local_dir.dot(yn), local_dir.dot(zn));
}

Vec3d VolumeDatum::to_local(const Vec3d &datum_pt) const noexcept
{
    const Vec3d zn = z_axis.squaredNorm() > 1e-24 ? Vec3d(z_axis.normalized()) : Vec3d::UnitZ();
    Vec3d xn = x_axis - x_axis.dot(zn) * zn;
    if (xn.squaredNorm() <= 1e-24)
        xn = zn.unitOrthogonal();
    else
        xn.normalize();
    const Vec3d yn = zn.cross(xn).normalized();
    return origin + datum_pt.x() * xn + datum_pt.y() * yn + datum_pt.z() * zn;
}

void VolumeDatum::transform_local(const Transform3d &t, bool /*fix_left_handed*/)
{
    if (!is_custom)
        return;
    origin = t * origin;
    x_axis = t.linear() * x_axis;
    z_axis = t.linear() * z_axis;
    orthonormalize();
}

std::string VolumeDatum::encode_3mf() const
{
    VolumeDatum norm = *this;
    norm.orthonormalize();
    auto clean = [](double v) { return std::isfinite(v) ? (v == 0. ? 0. : v) : 0.; };
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(17);
    out << "v1"
        << ' ' << (norm.is_custom ? 1u : 0u)
        << ' ' << static_cast<uint32_t>(norm.plane_source)
        << ' ' << static_cast<uint32_t>(norm.origin_source)
        << ' ' << static_cast<uint32_t>(norm.x_source)
        << ' ' << clean(norm.origin.x()) << ' ' << clean(norm.origin.y()) << ' ' << clean(norm.origin.z())
        << ' ' << clean(norm.x_axis.x()) << ' ' << clean(norm.x_axis.y()) << ' ' << clean(norm.x_axis.z())
        << ' ' << clean(norm.z_axis.x()) << ' ' << clean(norm.z_axis.y()) << ' ' << clean(norm.z_axis.z());
    return out.str();
}

bool VolumeDatum::decode_3mf(std::string_view text, VolumeDatum &out)
{
    DatumTokenReader r(text);
    std::string_view ver;
    if (!r.next_token(ver) || ver != "v1")
        return false;

    uint32_t custom_raw = 0, plane_raw = 0, origin_raw = 0, x_raw = 0;
    if (!r.next_int(custom_raw) || custom_raw > 1u)
        return false;
    if (!r.next_int(plane_raw) || plane_raw > static_cast<uint32_t>(DatumPlaneSource::PlanarPatch))
        return false;
    if (!r.next_int(origin_raw) || origin_raw > static_cast<uint32_t>(DatumOriginSource::PlaneCorner))
        return false;
    if (!r.next_int(x_raw) || x_raw > static_cast<uint32_t>(DatumXAxisSource::PrincipalAxis))
        return false;

    VolumeDatum parsed;
    parsed.is_custom     = (custom_raw == 1u);
    parsed.plane_source  = static_cast<DatumPlaneSource>(plane_raw);
    parsed.origin_source = static_cast<DatumOriginSource>(origin_raw);
    parsed.x_source      = static_cast<DatumXAxisSource>(x_raw);

    if (!r.next_vec3(parsed.origin) || !r.next_vec3(parsed.x_axis) || !r.next_vec3(parsed.z_axis))
        return false;
    if (!r.eof())
        return false;

    const double xn = parsed.x_axis.norm();
    const double zn = parsed.z_axis.norm();
    if (xn <= 1e-12 || zn <= 1e-12)
        return false;
    if (std::abs((parsed.x_axis / xn).dot(parsed.z_axis / zn)) > 0.999)
        return false;

    parsed.orthonormalize();
    out = parsed;
    return true;
}

VolumeDatum effective_datum(const VolumeDatum &stored, const indexed_triangle_set &local_its)
{
    if (stored.is_custom) {
        VolumeDatum out = stored;
        out.orthonormalize();
        return out;
    }
    VolumeDatum def;
    def.is_custom     = false;
    def.plane_source  = DatumPlaneSource::DefaultTopZ;
    def.origin_source = DatumOriginSource::DefaultPartOrigin;
    def.x_source      = DatumXAxisSource::DefaultPartX;
    def.x_axis        = Vec3d::UnitX();
    def.z_axis        = Vec3d::UnitZ();
    if (!local_its.vertices.empty()) {
        Vec3d mn = Vec3d::Constant(std::numeric_limits<double>::infinity());
        for (const stl_vertex &v : local_its.vertices)
            mn = mn.cwiseMin(v.cast<double>());
        if (mn.allFinite())
            def.origin = mn;
    }
    return def;
}

} // namespace Slic3r::EngineeringDatum
