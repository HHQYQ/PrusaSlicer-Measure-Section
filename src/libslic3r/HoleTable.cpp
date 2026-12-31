///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "HoleDimensions.hpp"
#include "StepTopology.hpp"

#include <Eigen/SVD>
#include <fast_float.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <limits>
#include <locale>
#include <map>
#include <set>
#include <sstream>
#include <unordered_set>

namespace Slic3r::HoleTable {

namespace {

namespace FE = Slic3r::MeshFaceEdit;
namespace GR = Slic3r::GeometryRecognition;

constexpr double kPi            = 3.1415926535897932384626433832795;
constexpr double kTiltThreshDeg = 2.0;
constexpr double kAxisAlignCos  = 0.9961946980917455; // cos(5 deg)

std::string hex_encode(const std::string &s)
{
    if (s.empty())
        return "-";
    static constexpr char kHex[] = "0123456789abcdef";
    std::string out;
    out.reserve(s.size() * 2u + 1u);
    out.push_back('h');
    for (unsigned char c : s) {
        out.push_back(kHex[(c >> 4) & 0x0f]);
        out.push_back(kHex[c & 0x0f]);
    }
    return out;
}

int hex_nibble(char c) noexcept
{
    if (c >= '0' && c <= '9') return c - '0';
    if (c >= 'a' && c <= 'f') return c - 'a' + 10;
    if (c >= 'A' && c <= 'F') return c - 'A' + 10;
    return -1;
}

bool hex_decode(std::string_view tok, std::string &out) noexcept
{
    try {
        if (tok == "-") {
            out.clear();
            return true;
        }
        if (tok.empty() || tok[0] != 'h' || ((tok.size() - 1u) % 2u) != 0u)
            return false;
        out.clear();
        out.reserve((tok.size() - 1u) / 2u);
        for (size_t i = 1; i < tok.size(); i += 2) {
            const int hi = hex_nibble(tok[i]);
            const int lo = hex_nibble(tok[i + 1]);
            if (hi < 0 || lo < 0)
                return false;
            out.push_back(static_cast<char>((hi << 4) | lo));
        }
        return true;
    } catch (...) {
        return false;
    }
}

struct TokenReader {
    const char *cur = nullptr;
    const char *end = nullptr;

    explicit TokenReader(std::string_view sv) noexcept : cur(sv.data()), end(sv.data() + sv.size()) {}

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

    bool next_str(std::string &out) noexcept
    {
        std::string_view tok;
        return next_token(tok) && hex_decode(tok, out);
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

    bool next_bool(bool &out) noexcept
    {
        uint32_t v = 0;
        if (!next_int(v) || v > 1u)
            return false;
        out = (v == 1u);
        return true;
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

double dist_line_to_line(const Vec3d &p1, const Vec3d &d1_raw, const Vec3d &p2, const Vec3d &d2_raw)
{
    const Vec3d d1 = d1_raw.normalized();
    const Vec3d d2 = d2_raw.normalized();
    const Vec3d n  = d1.cross(d2);
    const double n_norm = n.norm();
    const Vec3d diff = p2 - p1;
    if (n_norm <= 1e-6) {
        const Vec3d perp = diff - diff.dot(d1) * d1;
        return perp.norm();
    }
    // Evaluate midpoint separation between the closest points on the two near-parallel lines.
    // Using the common-normal distance alone can under-report skew crossing lines far from the hole centers.
    const double skew_dist = std::abs(diff.dot(n)) / n_norm;
    const Vec3d perp1 = diff - diff.dot(d1) * d1;
    const Vec3d perp2 = (-diff) - (-diff).dot(d2) * d2;
    return std::max(skew_dist, 0.5 * (perp1.norm() + perp2.norm()));
}

double quantize_val(double v, double step)
{
    if (!std::isfinite(v) || step <= 0.)
        return 0.;
    const double q = std::round(v / step) * step;
    return q == 0. ? 0. : q;
}

std::string make_hole_id(const std::string &prefix, uint32_t ordinal)
{
    return prefix + std::to_string(ordinal);
}

std::string id_letter_prefix(const std::string &id)
{
    size_t n = 0;
    while (n < id.size() && ((id[n] >= 'A' && id[n] <= 'Z') || (id[n] >= 'a' && id[n] <= 'z')))
        ++n;
    return n > 0 ? id.substr(0, n) : std::string("A");
}

// Non-datum face group letters: A, B, ..., G, I, ..., Z, AA, AB, ... (reserving 'H' exclusively for datum face).
std::string non_datum_prefix_for_index(size_t idx)
{
    static constexpr char kLetters[] = "ABCDEFGIJKLMNOPQRSTUVWXYZ"; // 25 letters (H reserved)
    constexpr size_t kBase = 25;
    std::string out;
    size_t n = idx;
    do {
        out.push_back(kLetters[n % kBase]);
        if (n < kBase)
            break;
        n = n / kBase - 1;
    } while (true);
    std::reverse(out.begin(), out.end());
    return out;
}

bool is_blind_entry(const HoleEntry &e)
{
    if (e.stages.empty())
        return false;
    const auto &last = e.stages.back();
    return last.kind == FE::HoleSegmentKind::FlatBottomCap ||
           (last.kind == FE::HoleSegmentKind::ConicalBevel && last.d_end <= 1e-6);
}

// Canonicalize a non-datum direction for grouping: blind holes preserve entrance sign so +X and -X
// blind faces stay distinct; symmetric through holes align to a canonical sign so parallel through
// holes on the same face share one group.
Vec3d canonical_group_dir(const Vec3d &dir_in, bool blind)
{
    Vec3d d = dir_in.squaredNorm() > 1e-24 ? Vec3d(dir_in.normalized()) : Vec3d::UnitZ();
    if (!blind) {
        int dom = 0;
        if (std::abs(d.y()) > std::abs(d[dom]) + 1e-6) dom = 1;
        if (std::abs(d.z()) > std::abs(d[dom]) + 1e-6) dom = 2;
        if (d[dom] < 0.)
            d = -d;
    }
    return d;
}

bool same_face_direction(const Vec3d &a, bool a_blind, const Vec3d &b, bool b_blind)
{
    const double dot = a.dot(b);
    if (a_blind && b_blind)
        return dot >= kAxisAlignCos;
    return std::abs(dot) >= kAxisAlignCos;
}

std::string csv_escape(std::string_view field)
{
    bool needs_quote = false;
    for (char c : field) {
        if (c == ',' || c == '"' || c == '\n' || c == '\r') {
            needs_quote = true;
            break;
        }
    }
    if (!needs_quote)
        return std::string(field);
    std::string out;
    out.reserve(field.size() + 4);
    out.push_back('"');
    for (char c : field) {
        if (c == '"')
            out.push_back('"');
        out.push_back(c);
    }
    out.push_back('"');
    return out;
}

double compute_perp_tolerance(double d1, double d2)
{
    const double min_d = std::min(d1, d2);
    return std::min(0.40, std::max(0.10, 0.15 * min_d));
}

double compute_axial_overlap(
    const Vec3d &anchor_center,
    const Vec3d &anchor_axis,
    double       anchor_zmin,
    double       anchor_zmax,
    const HoleEntry &c)
{
    const Vec3d a = anchor_axis.normalized();
    Vec3d c_ax = c.local_axis.normalized();
    double dot = c_ax.dot(a);
    if (dot < 0.) {
        c_ax = -c_ax;
        dot = -dot;
    }
    const double c_base = (c.local_center - anchor_center).dot(a);
    const double c_z0 = c_base + c.axial_min * dot;
    const double c_z1 = c_base + c.axial_max * dot;
    const double c_zmin = std::min(c_z0, c_z1);
    const double c_zmax = std::max(c_z0, c_z1);
    return std::min(anchor_zmax, c_zmax) - std::max(anchor_zmin, c_zmin);
}

bool is_entry_modified(const HoleIdRecord &r, const HoleEntry &c, double tol_perp)
{
    constexpr double tol_dim = 0.015;
    if (std::abs(c.primary_diameter - r.primary_diameter) > tol_dim)
        return true;
    if (std::abs(c.total_depth - r.total_depth) > tol_dim)
        return true;
    if (c.type != r.type)
        return true;
    if ((c.local_center - r.local_center).norm() > tol_perp * 0.5)
        return true;
    return false;
}

HoleEntry make_missing_ghost_row(const HoleIdRecord &r)
{
    HoleEntry ghost;
    ghost.id               = r.id;
    ghost.is_tilted        = r.is_tilted;
    ghost.local_center     = r.local_center;
    ghost.local_axis       = r.local_axis;
    ghost.axial_min        = r.axial_min;
    ghost.axial_max        = r.axial_max;
    ghost.type             = r.type;
    ghost.primary_diameter = r.primary_diameter;
    ghost.total_depth      = r.total_depth;
    ghost.status           = HoleChangeStatus::Missing;
    ghost.pick_wall_face   = -1;
    ghost.review_note      = "Hole not found on current mesh";
    return ghost;
}

} // namespace

Dimensions dimensions(const HoleEntry &entry)
{
    using Kind = FE::HoleSegmentKind;
    const auto &stages = entry.stages;
    Dimensions result;
    if (stages.empty())
        return result;
    result.blind = stages.back().kind == Kind::FlatBottomCap ||
                   (stages.back().kind == Kind::ConicalBevel && stages.back().d_end <= 1e-6);
    size_t cylinders = 0, shoulders = 0;
    double shoulder_depth = 0.;
    bool has_sink = false;
    double depth = 0.;
    for (size_t i = 0; i < stages.size();) {
        const auto &s = stages[i];
        size_t end = i + 1;
        Section part{SectionKind::Cylinder, SectionSide::Interior, depth, s.axial_len, s.d_start, s.d_end};
        switch (s.kind) {
        case Kind::Cylinder:
            ++cylinders;
            if (std::abs(s.d_start - entry.primary_diameter) < 1e-5)
                result.bore_length += s.axial_len;
            break;
        case Kind::PlanarShoulder:
            part.kind = SectionKind::Shoulder;
            ++shoulders;
            shoulder_depth = depth;
            break;
        case Kind::FlatBottomCap:
            part.kind = SectionKind::Bottom;
            break;
        case Kind::ConicalBevel: {
            if (s.d_end <= 1e-6) {
                part.kind = SectionKind::ConicalBottom;
                part.half_angle_deg = s.semi_angle * 180. / kPi;
                break;
            }
            // Revolved rounds appear as successive frustums. Fit in the axial/radial
            // plane and require tangency to both a cylinder and a transverse face.
            size_t last = end;
            while (last < stages.size() && stages[last].kind == Kind::ConicalBevel &&
                   (stages[last].d_end - stages[last].d_start) * (s.d_end - s.d_start) > 0.)
                ++last;
            if (last - i >= 3) {
                std::vector<Vec3d> points{{0., 0.5 * s.d_start, 0.}};
                double length = 0.;
                for (size_t j = i; j < last; ++j) {
                    length += stages[j].axial_len;
                    points.emplace_back(length, 0.5 * stages[j].d_end, 0.);
                }
                const auto fit = GR::fit_circle_pca_2d(points);
                if (fit && fit->radius > 0.) {
                    const double tol = std::max(0.003, 0.015 * fit->radius);
                    const Vec3d a = points.front() - fit->center;
                    const Vec3d b = points.back() - fit->center;
                    if (fit->max_residual <= tol &&
                        std::min(std::max(std::abs(a.x()), std::abs(b.y())),
                                 std::max(std::abs(a.y()), std::abs(b.x()))) <= 3. * tol) {
                        part.kind = SectionKind::Fillet;
                        part.radius = fit->radius;
                        part.length = length;
                        part.d_end = stages[last - 1].d_end;
                        end = last;
                        break;
                    }
                }
            }
            part.half_angle_deg = s.semi_angle * 180. / kPi;
            const bool at_mouth = (i == 0 && s.d_start > s.d_end) ||
                                  (end == stages.size() && s.d_end > s.d_start);
            const double width = 0.5 * std::abs(s.d_end - s.d_start);
            const double adjacent = std::min(s.d_start, s.d_end);
            if (width <= 0.2 * adjacent + 1e-6)
                part.kind = SectionKind::Chamfer;
            else if (at_mouth) {
                part.kind = SectionKind::Countersink;
                has_sink = true;
            } else
                part.kind = SectionKind::Taper;
            break;
        }
        }
        if (i == 0)
            part.side = SectionSide::Entrance;
        else if (end == stages.size() && !result.blind)
            part.side = SectionSide::Exit;
        result.sections.push_back(part);
        depth += part.length;
        i = end;
    }

    if (cylinders == 2 && shoulders == 1) {
        result.type = HoleTypeKind::Counterbore;
        for (const auto &part : result.sections)
            if (part.kind == SectionKind::Cylinder && part.d_start > result.counterbore_diameter) {
                result.counterbore_diameter = part.d_start;
                result.counterbore_depth = part.start < shoulder_depth ? shoulder_depth : entry.total_depth - shoulder_depth;
            }
    } else if (cylinders > 1 || shoulders > 0)
        result.type = HoleTypeKind::Stepped;
    else if (has_sink)
        result.type = HoleTypeKind::Countersink;
    else
        result.type = result.blind ? HoleTypeKind::Blind : HoleTypeKind::Through;
    return result;
}

void VolumeHoleMap::transform_local(const Transform3d &t)
{
    for (HoleIdRecord &rec : records) {
        const Vec3d old_center = rec.local_center;
        const Vec3d old_axis   = rec.local_axis.squaredNorm() > 1e-24 ? Vec3d(rec.local_axis.normalized()) : Vec3d::UnitZ();
        const Vec3d p_min      = t * (old_center + rec.axial_min * old_axis);
        const Vec3d p_max      = t * (old_center + rec.axial_max * old_axis);

        rec.local_center = t * old_center;
        Vec3d new_axis   = t.linear() * old_axis;
        const double ax_scale = new_axis.norm();
        if (ax_scale > 1e-12)
            new_axis /= ax_scale;
        else
            new_axis = Vec3d::UnitZ();
        rec.local_axis = new_axis;

        const double a0 = (p_min - rec.local_center).dot(new_axis);
        const double a1 = (p_max - rec.local_center).dot(new_axis);
        rec.axial_min = std::min(a0, a1);
        rec.axial_max = std::max(a0, a1);
        rec.total_depth *= ax_scale;

        const Vec3d u = old_axis.unitOrthogonal();
        const Vec3d v = old_axis.cross(u).normalized();
        const Vec3d tu = t.linear() * u;
        const Vec3d tv = t.linear() * v;
        const double ru = (tu - tu.dot(new_axis) * new_axis).norm();
        const double rv = (tv - tv.dot(new_axis) * new_axis).norm();
        rec.primary_diameter *= 0.5 * (ru + rv);
    }
}

std::string VolumeHoleMap::encode_3mf() const
{
    if (empty())
        return {};
    auto clean = [](double v) { return std::isfinite(v) ? (v == 0. ? 0. : v) : 0.; };
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(17);
    out << "v1"
        << ' ' << next_h_ordinal
        << ' ' << next_a_ordinal
        << ' ' << last_reconciled_topo_sig
        << ' ' << records.size();
    for (const HoleIdRecord &r : records) {
        out << ' ' << hex_encode(r.id)
            << ' ' << (r.is_tilted ? 1u : 0u)
            << ' ' << r.ordinal
            << ' ' << clean(r.local_center.x()) << ' ' << clean(r.local_center.y()) << ' ' << clean(r.local_center.z())
            << ' ' << clean(r.local_axis.x())   << ' ' << clean(r.local_axis.y())   << ' ' << clean(r.local_axis.z())
            << ' ' << clean(r.axial_min)
            << ' ' << clean(r.axial_max)
            << ' ' << clean(r.primary_diameter)
            << ' ' << clean(r.total_depth)
            << ' ' << static_cast<uint32_t>(r.type)
            << ' ' << static_cast<uint32_t>(r.status);
    }
    return out.str();
}

bool VolumeHoleMap::decode_3mf(std::string_view text, VolumeHoleMap &out)
{
    TokenReader r(text);
    std::string_view ver;
    if (!r.next_token(ver) || ver != "v1")
        return false;

    VolumeHoleMap parsed;
    size_t count = 0;
    if (!r.next_int(parsed.next_h_ordinal) || parsed.next_h_ordinal == 0u)
        return false;
    if (!r.next_int(parsed.next_a_ordinal) || parsed.next_a_ordinal == 0u)
        return false;
    if (!r.next_int(parsed.last_reconciled_topo_sig))
        return false;
    if (!r.next_int(count) || count > kMaxEncodedHoleRecords)
        return false;

    parsed.records.resize(count);
    std::unordered_set<std::string> seen_ids;
    seen_ids.reserve(count);

    for (size_t i = 0; i < count; ++i) {
        HoleIdRecord &rec = parsed.records[i];
        uint32_t type_raw = 0, status_raw = 0;
        if (!r.next_str(rec.id) || rec.id.empty())
            return false;
        if (!seen_ids.insert(rec.id).second)
            return false;
        if (!r.next_bool(rec.is_tilted))
            return false;
        if (!r.next_int(rec.ordinal) || rec.ordinal == 0u)
            return false;
        if (!rec.is_tilted && rec.ordinal >= parsed.next_h_ordinal)
            return false;
        if (rec.is_tilted && rec.ordinal >= parsed.next_a_ordinal)
            return false;
        if (!r.next_vec3(rec.local_center) || !r.next_vec3(rec.local_axis))
            return false;
        const double ax_n = rec.local_axis.norm();
        if (ax_n <= 1e-12)
            return false;
        rec.local_axis /= ax_n;
        if (!r.next_double(rec.axial_min) || !r.next_double(rec.axial_max))
            return false;
        if (rec.axial_min > rec.axial_max + 1e-6)
            return false;
        if (!r.next_double(rec.primary_diameter) || rec.primary_diameter <= 0.)
            return false;
        if (!r.next_double(rec.total_depth) || rec.total_depth < 0.)
            return false;
        if (!r.next_int(type_raw) || type_raw > static_cast<uint32_t>(HoleTypeKind::Stepped))
            return false;
        if (!r.next_int(status_raw) || status_raw > static_cast<uint32_t>(HoleChangeStatus::NeedsReview))
            return false;
        rec.type   = static_cast<HoleTypeKind>(type_raw);
        rec.status = static_cast<HoleChangeStatus>(status_raw);
    }
    if (!r.eof())
        return false;

    out = std::move(parsed);
    return true;
}

std::vector<HoleEntry> extract_hole_entries(
    const indexed_triangle_set          &local_its,
    const Eigen::Matrix3d               &effective_linear,
    const EngineeringDatum::VolumeDatum &effective_datum,
    const StepTopology                  *step_topo,
    const std::function<bool()>         &cancelled,
    bool                                *out_anisotropic_scale)
{
    if (out_anisotropic_scale)
        *out_anisotropic_scale = false;

    if (local_its.indices.size() < 4 || local_its.vertices.size() < 4 ||
        !effective_linear.allFinite() || effective_linear.determinant() == 0.)
        return {};

    const Eigen::JacobiSVD<Eigen::Matrix3d> svd(effective_linear);
    const auto sv = svd.singularValues();
    const double min_sv = sv.minCoeff();
    const double max_sv = sv.maxCoeff();
    const bool anisotropic = (min_sv <= 1e-12) || ((max_sv / min_sv - 1.0) > 1e-4);
    if (out_anisotropic_scale)
        *out_anisotropic_scale = anisotropic;

    const FE::Cancelled cancel_fn = cancelled ? cancelled : FE::Cancelled([]() { return false; });
    auto fe_a = FE::analyze(local_its, effective_linear, cancel_fn, step_topo);
    if (!fe_a)
        return {};

    const auto all_holes = FE::find_all_holes(*fe_a, cancel_fn);
    if (all_holes.empty())
        return {};

    const auto &a = *fe_a->geometry;
    const Eigen::Matrix3d to_work = a.from_work.inverse();

    EngineeringDatum::VolumeDatum datum = effective_datum;
    datum.orthonormalize();
    const Vec3d datum_x_local = datum.x_axis;
    const Vec3d datum_y_local = datum.y_axis();
    const Vec3d datum_z_local = datum.z_axis;
    const Vec3d datum_z_work  = (to_work * datum_z_local).normalized();

    const double scale_dx = (effective_linear * datum_x_local).norm();
    const double scale_dy = (effective_linear * datum_y_local).norm();
    const double scale_dz = (effective_linear * datum_z_local).norm();

    std::vector<HoleEntry> entries;
    entries.reserve(all_holes.size());

    for (const auto &h : all_holes) {
        if (!h)
            continue;
        if (cancel_fn())
            return {};

        HoleEntry entry;
        const Vec3d work_ax = (h->profile.segments.empty() ? h->axis : h->profile.oriented_axis).normalized();
        entry.local_center  = a.local_origin + a.from_work * h->center;
        const Vec3d loc_ax_raw = a.from_work * work_ax;
        entry.local_axis    = loc_ax_raw.norm() > 1e-12 ? Vec3d(loc_ax_raw / loc_ax_raw.norm()) : Vec3d::UnitZ();

        const Vec3d datum_raw = datum.to_datum(entry.local_center);
        entry.datum_pos = Vec3d(datum_raw.x() * scale_dx, datum_raw.y() * scale_dy, datum_raw.z() * scale_dz);

        const double dot_z = std::clamp(std::abs(work_ax.dot(datum_z_work)), 0., 1.);
        entry.tilt_deg  = std::acos(dot_z) * 180.0 / kPi;
        entry.is_tilted = (entry.tilt_deg > kTiltThreshDeg);

        entry.total_depth = h->profile.total_depth;

        double min_cyl_d = std::numeric_limits<double>::infinity();
        entry.stages.reserve(h->profile.segments.size());
        for (size_t si = 0; si < h->profile.segments.size(); ++si) {
            const auto &seg = h->profile.segments[si];
            entry.stages.push_back(HoleStageInfo{
                static_cast<uint16_t>(si),
                seg.kind,
                seg.d_start,
                seg.d_end,
                seg.axial_len,
                seg.semi_angle
            });
            if (seg.kind == FE::HoleSegmentKind::Cylinder)
                min_cyl_d = std::min(min_cyl_d, seg.d_start);
        }
        if (std::isfinite(min_cyl_d))
            entry.primary_diameter = min_cyl_d;
        else if (!h->diameters.empty())
            entry.primary_diameter = h->diameters.front();
        entry.type = dimensions(entry).type;

        // Axial extent along local_axis relative to local_center (in part-local coords).
        double zmin = std::numeric_limits<double>::infinity();
        double zmax = -std::numeric_limits<double>::infinity();
        for (int fi : h->faces) {
            if (fi < 0 || size_t(fi) >= local_its.indices.size())
                continue;
            const auto &tri = local_its.indices[size_t(fi)];
            for (int k = 0; k < 3; ++k) {
                const Vec3d vp = local_its.vertices[size_t(tri[k])].cast<double>();
                const double z = (vp - entry.local_center).dot(entry.local_axis);
                zmin = std::min(zmin, z);
                zmax = std::max(zmax, z);
            }
        }
        if (!std::isfinite(zmin) || !std::isfinite(zmax)) {
            zmin = -0.5 * entry.total_depth;
            zmax = 0.5 * entry.total_depth;
        }
        entry.axial_min = zmin;
        entry.axial_max = zmax;

        // Provenance: STEP analytical vs MeshFit residual across wall vertex weights.
        entry.provenance.segment_count = h->profile.min_gon_sides;
        if (h->profile.has_exact_cad && !anisotropic) {
            entry.provenance.kind           = GR::ProvenanceKind::StepAnalytical;
            entry.provenance.local_residual = 0.;
            entry.provenance.max_residual   = 0.;
        } else {
            double max_res = 0.;
            for (const FE::VertexRadialWeight &w : h->vertex_weights) {
                if (w.vertex < 0 || size_t(w.vertex) >= a.mesh.vertices.size())
                    continue;
                const Vec3d d = a.mesh.vertices[size_t(w.vertex)] - h->center;
                const double r_act = (d - d.dot(work_ax) * work_ax).norm();
                max_res = std::max(max_res, std::abs(r_act - w.r_ref));
            }
            entry.provenance.kind           = GR::ProvenanceKind::MeshFit;
            entry.provenance.local_residual = max_res;
            entry.provenance.max_residual   = max_res;
        }

        // Wall facet for HoleEdit handoff (exclude planar cap/shoulder patches).
        std::unordered_set<int> planar_set(h->planar_patches.begin(), h->planar_patches.end());
        entry.mesh_faces = h->faces;
        for (int fi : h->faces) {
            if (fi >= 0 && size_t(fi) < a.face_patch.size() && !planar_set.count(a.face_patch[size_t(fi)])) {
                entry.pick_wall_face = fi;
                break;
            }
        }
        if (entry.pick_wall_face < 0 && !h->faces.empty())
            entry.pick_wall_face = h->faces.front();

        entries.push_back(std::move(entry));
    }

    // Deterministic ordering: H# (non-tilted) then A# (tilted).
    std::sort(entries.begin(), entries.end(), [](const HoleEntry &x, const HoleEntry &y) {
        if (x.is_tilted != y.is_tilted)
            return !x.is_tilted;
        if (!x.is_tilted) {
            return std::make_tuple(
                       quantize_val(x.datum_pos.x(), 0.01),
                       quantize_val(x.datum_pos.y(), 0.01),
                       quantize_val(x.datum_pos.z(), 0.01),
                       quantize_val(x.primary_diameter, 0.01)) <
                   std::make_tuple(
                       quantize_val(y.datum_pos.x(), 0.01),
                       quantize_val(y.datum_pos.y(), 0.01),
                       quantize_val(y.datum_pos.z(), 0.01),
                       quantize_val(y.primary_diameter, 0.01));
        }
        return std::make_tuple(
                   quantize_val(x.tilt_deg, 0.1),
                   quantize_val(x.datum_pos.x(), 0.01),
                   quantize_val(x.datum_pos.y(), 0.01),
                   quantize_val(x.datum_pos.z(), 0.01)) <
               std::make_tuple(
                   quantize_val(y.tilt_deg, 0.1),
                   quantize_val(y.datum_pos.x(), 0.01),
                   quantize_val(y.datum_pos.y(), 0.01),
                   quantize_val(y.datum_pos.z(), 0.01));
    });

    return entries;
}

std::vector<HoleEntry> reconcile_hole_map(
    VolumeHoleMap                      &map,
    const std::vector<HoleEntry>       &detected,
    uint64_t                            current_topo_sig,
    const std::vector<FE::EditedHoleMap> &edited_holes,
    bool                                force)
{
    std::vector<HoleEntry> output = detected;

    // Case 1: Idempotency guard — preserve existing status flags on read-only re-query.
    if (!force && !map.empty() && map.last_reconciled_topo_sig == current_topo_sig && edited_holes.empty()) {
        const size_t n_rec = map.records.size();
        const size_t n_det = output.size();
        struct CandEdge {
            size_t other;
            double d_perp;
        };
        std::vector<std::vector<CandEdge>> rec_adj(n_rec);
        std::vector<std::vector<CandEdge>> det_adj(n_det);

        for (size_t ri = 0; ri < n_rec; ++ri) {
            const HoleIdRecord &r = map.records[ri];
            if (r.status == HoleChangeStatus::Missing)
                continue;
            const Vec3d r_ax = r.local_axis.normalized();
            for (size_t ci = 0; ci < n_det; ++ci) {
                const HoleEntry &c = output[ci];
                if (std::abs(r_ax.dot(c.local_axis.normalized())) < kAxisAlignCos)
                    continue;
                const double tol_perp = compute_perp_tolerance(r.primary_diameter, c.primary_diameter);
                const double d_perp   = dist_line_to_line(r.local_center, r.local_axis, c.local_center, c.local_axis);
                if (d_perp > tol_perp)
                    continue;
                if (compute_axial_overlap(r.local_center, r.local_axis, r.axial_min, r.axial_max, c) <= -0.25)
                    continue;
                rec_adj[ri].push_back({ci, d_perp});
                det_adj[ci].push_back({ri, d_perp});
            }
        }

        std::vector<char> rec_done(n_rec, 0);
        std::vector<char> det_done(n_det, 0);

        for (size_t seed_r = 0; seed_r < n_rec; ++seed_r) {
            if (map.records[seed_r].status == HoleChangeStatus::Missing || rec_done[seed_r])
                continue;
            std::vector<size_t> comp_r, comp_c;
            std::vector<std::pair<bool, size_t>> q;
            q.emplace_back(true, seed_r);
            rec_done[seed_r] = 1;
            for (size_t qi = 0; qi < q.size(); ++qi) {
                const auto [is_rec, idx] = q[qi];
                if (is_rec) {
                    comp_r.push_back(idx);
                    for (const CandEdge &e : rec_adj[idx]) {
                        if (!det_done[e.other]) {
                            det_done[e.other] = 1;
                            q.emplace_back(false, e.other);
                        }
                    }
                } else {
                    comp_c.push_back(idx);
                    for (const CandEdge &e : det_adj[idx]) {
                        if (!rec_done[e.other]) {
                            rec_done[e.other] = 1;
                            q.emplace_back(true, e.other);
                        }
                    }
                }
            }
            if (comp_c.empty())
                continue;

            bool any_needs_review = false;
            for (size_t ri : comp_r)
                if (map.records[ri].status == HoleChangeStatus::NeedsReview)
                    any_needs_review = true;

            if (comp_r.size() == 1 && comp_c.size() == 1) {
                const HoleIdRecord &r = map.records[comp_r.front()];
                HoleEntry &c = output[comp_c.front()];
                c.status = r.status;
                c.id     = (r.status == HoleChangeStatus::NeedsReview) ? (r.id + "?") : r.id;
                if (r.status == HoleChangeStatus::NeedsReview)
                    c.review_note = "Ambiguous match with " + r.id;
                continue;
            }

            if (!any_needs_review && comp_r.size() == 1 && comp_c.size() >= 2) {
                const size_t ri = comp_r.front();
                auto edges = rec_adj[ri];
                std::sort(edges.begin(), edges.end(), [](const CandEdge &a, const CandEdge &b) { return a.d_perp < b.d_perp; });
                if (edges[0].d_perp <= 0.05 && edges[0].d_perp < 0.1 * edges[1].d_perp) {
                    const HoleIdRecord &r = map.records[ri];
                    HoleEntry &c = output[edges[0].other];
                    c.status = r.status;
                    c.id     = r.id;
                    continue;
                }
            } else if (!any_needs_review && comp_c.size() == 1 && comp_r.size() >= 2) {
                const size_t ci = comp_c.front();
                auto edges = det_adj[ci];
                std::sort(edges.begin(), edges.end(), [](const CandEdge &a, const CandEdge &b) { return a.d_perp < b.d_perp; });
                if (edges[0].d_perp <= 0.05 && edges[0].d_perp < 0.1 * edges[1].d_perp) {
                    const HoleIdRecord &r = map.records[edges[0].other];
                    HoleEntry &c = output[ci];
                    c.status = r.status;
                    c.id     = r.id;
                    continue;
                }
            }

            std::sort(comp_r.begin(), comp_r.end());
            std::string combined_ids;
            for (size_t k = 0; k < comp_r.size(); ++k) {
                if (k > 0)
                    combined_ids += "/";
                combined_ids += map.records[comp_r[k]].id;
            }
            for (size_t ci : comp_c) {
                HoleEntry &c = output[ci];
                c.status      = HoleChangeStatus::NeedsReview;
                c.id          = combined_ids + "?";
                c.review_note = (comp_r.size() == 1)
                    ? ("Ambiguous match with " + combined_ids)
                    : ("Ambiguous match between " + combined_ids);
            }
        }

        for (const HoleIdRecord &r : map.records) {
            if (r.status == HoleChangeStatus::Missing)
                output.push_back(make_missing_ghost_row(r));
        }
        return output;
    }

    // Case 2: Initial population when VolumeHoleMap is brand new.
    if (map.records.empty() && map.next_h_ordinal == 1u && map.next_a_ordinal == 1u && map.last_reconciled_topo_sig == 0ull) {
        // Cluster non-datum holes by face/axis direction so each distinct face receives its own letter (A, B, C...).
        struct DirCluster {
            Vec3d dir = Vec3d::UnitX();
            bool has_blind = false;
            std::vector<size_t> indices;
            std::string prefix;
        };
        std::vector<DirCluster> clusters;
        for (size_t ci = 0; ci < output.size(); ++ci) {
            const HoleEntry &c = output[ci];
            if (!c.is_tilted)
                continue;
            const bool blind = is_blind_entry(c);
            const Vec3d cdir = canonical_group_dir(c.local_axis, blind);
            size_t found = clusters.size();
            for (size_t k = 0; k < clusters.size(); ++k) {
                if (same_face_direction(clusters[k].dir, clusters[k].has_blind, cdir, blind)) {
                    found = k;
                    break;
                }
            }
            if (found == clusters.size()) {
                clusters.push_back(DirCluster{cdir, blind, {ci}, {}});
            } else {
                clusters[found].indices.push_back(ci);
                if (blind && !clusters[found].has_blind) {
                    clusters[found].has_blind = true;
                    clusters[found].dir = cdir;
                }
            }
        }
        // Deterministic ordering: larger hole count first, then deterministic direction tie-break.
        std::sort(clusters.begin(), clusters.end(), [](const DirCluster &x, const DirCluster &y) {
            if (x.indices.size() != y.indices.size())
                return x.indices.size() > y.indices.size();
            return std::make_tuple(
                       quantize_val(x.dir.x(), 0.01),
                       quantize_val(x.dir.y(), 0.01),
                       quantize_val(x.dir.z(), 0.01)) <
                   std::make_tuple(
                       quantize_val(y.dir.x(), 0.01),
                       quantize_val(y.dir.y(), 0.01),
                       quantize_val(y.dir.z(), 0.01));
        });
        std::vector<std::string> entry_prefix(output.size(), "H");
        std::map<std::string, uint32_t> prefix_next_ord;
        for (size_t k = 0; k < clusters.size(); ++k) {
            const std::string pfx = non_datum_prefix_for_index(k);
            prefix_next_ord[pfx] = 1u;
            for (size_t ci : clusters[k].indices)
                entry_prefix[ci] = pfx;
        }

        for (size_t ci = 0; ci < output.size(); ++ci) {
            HoleEntry &c = output[ci];
            const std::string &pfx = entry_prefix[ci];
            uint32_t ord = 1u;
            if (!c.is_tilted) {
                ord = map.next_h_ordinal++;
            } else {
                ord = prefix_next_ord[pfx]++;
                map.next_a_ordinal = std::max(map.next_a_ordinal, ord + 1u);
            }
            c.id     = make_hole_id(pfx, ord);
            c.status = HoleChangeStatus::Normal;
            HoleIdRecord rec;
            rec.id               = c.id;
            rec.is_tilted        = c.is_tilted;
            rec.ordinal          = ord;
            rec.local_center     = c.local_center;
            rec.local_axis       = c.local_axis;
            rec.axial_min        = c.axial_min;
            rec.axial_max        = c.axial_max;
            rec.primary_diameter = c.primary_diameter;
            rec.total_depth      = c.total_depth;
            rec.type             = c.type;
            rec.status           = HoleChangeStatus::Normal;
            map.records.push_back(std::move(rec));
        }
        map.last_reconciled_topo_sig = current_topo_sig;
        return output;
    }

    // Case 3: Full reconciliation against existing VolumeHoleMap.
    const size_t n_rec = map.records.size();
    const size_t n_det = output.size();

    struct WorkingAnchor {
        bool   active = false;
        Vec3d  center = Vec3d::Zero();
        Vec3d  axis   = Vec3d::UnitZ();
        double zmin   = 0.;
        double zmax   = 0.;
    };
    std::vector<WorkingAnchor> anchors(n_rec);
    for (size_t ri = 0; ri < n_rec; ++ri) {
        const HoleIdRecord &r = map.records[ri];
        if (r.status == HoleChangeStatus::Missing)
            continue;
        anchors[ri] = WorkingAnchor{true, r.local_center, r.local_axis.normalized(), r.axial_min, r.axial_max};
    }

    // Pre-pass: apply EditedHoleMap move tracking before geometric matching.
    for (const FE::EditedHoleMap &em : edited_holes) {
        if ((em.new_center - em.old_center).norm() <= 1e-4)
            continue;
        const double em_old_d = em.old_diameters.empty() ? 0.5 : em.old_diameters.front();
        const Vec3d em_old_ax = em.old_axis.squaredNorm() > 1e-24 ? Vec3d(em.old_axis.normalized()) : Vec3d::UnitZ();
        int match_ri = -1;
        int matches  = 0;
        for (size_t ri = 0; ri < n_rec; ++ri) {
            if (!anchors[ri].active)
                continue;
            if (std::abs(anchors[ri].axis.dot(em_old_ax)) < kAxisAlignCos)
                continue;
            const double tol = compute_perp_tolerance(map.records[ri].primary_diameter, em_old_d);
            const double d_perp = dist_line_to_line(anchors[ri].center, anchors[ri].axis, em.old_center, em_old_ax);
            if (d_perp <= tol) {
                match_ri = int(ri);
                ++matches;
            }
        }
        if (matches == 1 && match_ri >= 0) {
            anchors[size_t(match_ri)].center = em.new_center;
            if (em.new_axis.squaredNorm() > 1e-24)
                anchors[size_t(match_ri)].axis = em.new_axis.normalized();
        }
    }

    // Build bipartite candidate graph.
    struct CandEdge {
        size_t other;
        double d_perp;
    };
    std::vector<std::vector<CandEdge>> rec_adj(n_rec);
    std::vector<std::vector<CandEdge>> det_adj(n_det);

    for (size_t ri = 0; ri < n_rec; ++ri) {
        if (!anchors[ri].active)
            continue;
        const HoleIdRecord &r = map.records[ri];
        for (size_t ci = 0; ci < n_det; ++ci) {
            const HoleEntry &c = output[ci];
            if (std::abs(anchors[ri].axis.dot(c.local_axis.normalized())) < kAxisAlignCos)
                continue;
            const double tol_perp = compute_perp_tolerance(r.primary_diameter, c.primary_diameter);
            const double d_perp   = dist_line_to_line(anchors[ri].center, anchors[ri].axis, c.local_center, c.local_axis);
            if (d_perp > tol_perp)
                continue;
            if (compute_axial_overlap(anchors[ri].center, anchors[ri].axis, anchors[ri].zmin, anchors[ri].zmax, c) <= -0.25)
                continue;
            rec_adj[ri].push_back({ci, d_perp});
            det_adj[ci].push_back({ri, d_perp});
        }
    }

    std::vector<char> rec_done(n_rec, 0);
    std::vector<char> det_done(n_det, 0);
    std::vector<HoleIdRecord> newly_added;

    auto commit_unique_match = [&](size_t ri, size_t ci) {
        HoleIdRecord &r = map.records[ri];
        HoleEntry    &c = output[ci];
        const double tol_perp = compute_perp_tolerance(r.primary_diameter, c.primary_diameter);
        const bool modified = is_entry_modified(r, c, tol_perp);
        c.id     = r.id;
        c.status = modified ? HoleChangeStatus::Modified : HoleChangeStatus::Normal;
        r.local_center     = c.local_center;
        r.local_axis       = c.local_axis;
        r.axial_min        = c.axial_min;
        r.axial_max        = c.axial_max;
        r.primary_diameter = c.primary_diameter;
        r.total_depth      = c.total_depth;
        r.type             = c.type;
        r.status           = c.status;
    };

    std::map<std::string, uint32_t> used_prefix_max;
    std::vector<std::tuple<std::string, Vec3d, bool>> known_face_prefixes;
    for (const HoleIdRecord &r : map.records) {
        const std::string pfx = id_letter_prefix(r.id);
        used_prefix_max[pfx] = std::max(used_prefix_max[pfx], r.ordinal);
        if (r.is_tilted && pfx != "H") {
            const bool r_blind = (r.type == HoleTypeKind::Blind);
            known_face_prefixes.emplace_back(pfx, canonical_group_dir(r.local_axis, r_blind), r_blind);
        }
    }

    auto commit_unmatched_det = [&](size_t ci) {
        HoleEntry &c = output[ci];
        std::string pfx = "H";
        uint32_t ord = 1u;
        if (!c.is_tilted) {
            ord = map.next_h_ordinal++;
            used_prefix_max["H"] = std::max(used_prefix_max["H"], ord);
        } else {
            const bool blind = is_blind_entry(c);
            const Vec3d cdir = canonical_group_dir(c.local_axis, blind);
            pfx.clear();
            for (const auto &[kpfx, kdir, kblind] : known_face_prefixes) {
                if (same_face_direction(kdir, kblind, cdir, blind)) {
                    pfx = kpfx;
                    break;
                }
            }
            if (pfx.empty()) {
                for (size_t k = 0;; ++k) {
                    const std::string cand = non_datum_prefix_for_index(k);
                    if (!used_prefix_max.count(cand)) {
                        pfx = cand;
                        break;
                    }
                }
                known_face_prefixes.emplace_back(pfx, cdir, blind);
            }
            ord = used_prefix_max[pfx] + 1u;
            used_prefix_max[pfx] = ord;
            map.next_a_ordinal = std::max(map.next_a_ordinal, ord + 1u);
        }
        c.id     = make_hole_id(pfx, ord);
        c.status = HoleChangeStatus::Added;
        HoleIdRecord rec;
        rec.id               = c.id;
        rec.is_tilted        = c.is_tilted;
        rec.ordinal          = ord;
        rec.local_center     = c.local_center;
        rec.local_axis       = c.local_axis;
        rec.axial_min        = c.axial_min;
        rec.axial_max        = c.axial_max;
        rec.primary_diameter = c.primary_diameter;
        rec.total_depth      = c.total_depth;
        rec.type             = c.type;
        rec.status           = HoleChangeStatus::Added;
        newly_added.push_back(std::move(rec));
    };

    // Traverse connected components of the bipartite graph.
    for (size_t seed_r = 0; seed_r < n_rec; ++seed_r) {
        if (!anchors[seed_r].active || rec_done[seed_r])
            continue;
        std::vector<size_t> comp_r, comp_c;
        std::vector<std::pair<bool, size_t>> q;
        q.emplace_back(true, seed_r);
        rec_done[seed_r] = 1;
        for (size_t qi = 0; qi < q.size(); ++qi) {
            const auto [is_rec, idx] = q[qi];
            if (is_rec) {
                comp_r.push_back(idx);
                for (const CandEdge &e : rec_adj[idx]) {
                    if (!det_done[e.other]) {
                        det_done[e.other] = 1;
                        q.emplace_back(false, e.other);
                    }
                }
            } else {
                comp_c.push_back(idx);
                for (const CandEdge &e : det_adj[idx]) {
                    if (!rec_done[e.other]) {
                        rec_done[e.other] = 1;
                        q.emplace_back(true, e.other);
                    }
                }
            }
        }

        if (comp_r.size() == 1 && comp_c.empty()) {
            map.records[comp_r.front()].status = HoleChangeStatus::Missing;
            continue;
        }
        if (comp_r.size() == 1 && comp_c.size() == 1) {
            commit_unique_match(comp_r.front(), comp_c.front());
            continue;
        }
        // Check strict gap tie-breaker for 1-to-many or many-to-1.
        if (comp_r.size() == 1 && comp_c.size() >= 2) {
            const size_t ri = comp_r.front();
            auto edges = rec_adj[ri];
            std::sort(edges.begin(), edges.end(), [](const CandEdge &a, const CandEdge &b) { return a.d_perp < b.d_perp; });
            if (edges[0].d_perp <= 0.05 && edges[0].d_perp < 0.1 * edges[1].d_perp) {
                commit_unique_match(ri, edges[0].other);
                for (size_t k = 1; k < edges.size(); ++k)
                    commit_unmatched_det(edges[k].other);
                continue;
            }
        } else if (comp_c.size() == 1 && comp_r.size() >= 2) {
            const size_t ci = comp_c.front();
            auto edges = det_adj[ci];
            std::sort(edges.begin(), edges.end(), [](const CandEdge &a, const CandEdge &b) { return a.d_perp < b.d_perp; });
            if (edges[0].d_perp <= 0.05 && edges[0].d_perp < 0.1 * edges[1].d_perp) {
                commit_unique_match(edges[0].other, ci);
                for (size_t k = 1; k < edges.size(); ++k)
                    map.records[edges[k].other].status = HoleChangeStatus::Missing;
                continue;
            }
        }

        // Ambiguous component: NEVER consume ordinals, mark NeedsReview.
        std::string combined_ids;
        for (size_t k = 0; k < comp_r.size(); ++k) {
            HoleIdRecord &r = map.records[comp_r[k]];
            r.status = HoleChangeStatus::NeedsReview;
            if (k > 0)
                combined_ids += "/";
            combined_ids += r.id;
        }
        for (size_t ci : comp_c) {
            HoleEntry &c = output[ci];
            c.status      = HoleChangeStatus::NeedsReview;
            c.id          = combined_ids + "?";
            c.review_note = "Ambiguous match between " + combined_ids;
        }
    }

    // Unmatched newly detected holes (never matched to any prior record).
    for (size_t ci = 0; ci < n_det; ++ci) {
        if (!det_done[ci])
            commit_unmatched_det(ci);
    }

    for (HoleIdRecord &rec : newly_added)
        map.records.push_back(std::move(rec));

    map.last_reconciled_topo_sig = current_topo_sig;

    // Append ghost rows for Missing records (never recycled).
    for (const HoleIdRecord &r : map.records) {
        if (r.status == HoleChangeStatus::Missing)
            output.push_back(make_missing_ghost_row(r));
    }
    return output;
}

std::vector<FaceGroupInfo> classify_hole_faces(
    const std::vector<HoleEntry>        &entries,
    const Eigen::Matrix3d               &effective_linear,
    const EngineeringDatum::VolumeDatum &effective_datum)
{
    std::vector<FaceGroupInfo> result(entries.size());
    if (entries.empty())
        return result;

    EngineeringDatum::VolumeDatum datum = effective_datum;
    datum.orthonormalize();
    auto norm_vec = [](const Vec3d &v, const Vec3d &fallback) {
        const double n = v.norm();
        return n > 1e-12 ? Vec3d(v / n) : fallback;
    };
    const Vec3d dx_w = norm_vec(effective_linear * datum.x_axis, Vec3d::UnitX());
    const Vec3d dy_w = norm_vec(effective_linear * datum.y_axis(), Vec3d::UnitY());
    const Vec3d dz_w = norm_vec(effective_linear * datum.z_axis, Vec3d::UnitZ());

    struct AngledCluster {
        Vec3d dir = Vec3d::UnitX();
        bool has_blind = false;
        double tilt_deg = 0.;
        size_t idx = 0;
    };
    std::vector<AngledCluster> angled_clusters;
    constexpr double kOrthoCos = 0.9993908270190958; // cos(2 deg)

    for (size_t i = 0; i < entries.size(); ++i) {
        const HoleEntry &e = entries[i];
        const Vec3d ax_w = norm_vec(effective_linear * e.local_axis, dz_w);
        const Vec3d d_dir = norm_vec(Vec3d(ax_w.dot(dx_w), ax_w.dot(dy_w), ax_w.dot(dz_w)), Vec3d::UnitZ());
        const double tilt = std::acos(std::clamp(std::abs(d_dir.z()), 0., 1.)) * 180.0 / kPi;
        const bool blind = is_blind_entry(e);

        FaceGroupInfo &info = result[i];
        info.datum_dir = d_dir;
        info.tilt_deg  = tilt;

        if (tilt <= kTiltThreshDeg) {
            info.is_datum_face = true;
            info.key           = "Datum_Z";
            info.label_en      = "Datum (±Z)";
            info.label_zh      = "基准面 (±Z)";
        } else if (std::abs(d_dir.x()) >= kOrthoCos) {
            if (blind) {
                const bool pos = d_dir.x() >= 0.;
                info.key      = pos ? "Side_+X" : "Side_-X";
                info.label_en = pos ? "Side (+X)" : "Side (-X)";
                info.label_zh = pos ? "侧面 (+X)" : "侧面 (-X)";
            } else {
                info.key      = "Side_±X";
                info.label_en = "Side (±X)";
                info.label_zh = "侧面 (±X)";
            }
        } else if (std::abs(d_dir.y()) >= kOrthoCos) {
            if (blind) {
                const bool pos = d_dir.y() >= 0.;
                info.key      = pos ? "Side_+Y" : "Side_-Y";
                info.label_en = pos ? "Side (+Y)" : "Side (-Y)";
                info.label_zh = pos ? "侧面 (+Y)" : "侧面 (-Y)";
            } else {
                info.key      = "Side_±Y";
                info.label_en = "Side (±Y)";
                info.label_zh = "侧面 (±Y)";
            }
        } else {
            const Vec3d cdir = canonical_group_dir(d_dir, blind);
            size_t found = angled_clusters.size();
            for (size_t k = 0; k < angled_clusters.size(); ++k) {
                if (same_face_direction(angled_clusters[k].dir, angled_clusters[k].has_blind, cdir, blind)) {
                    found = k;
                    break;
                }
            }
            if (found == angled_clusters.size())
                angled_clusters.push_back(AngledCluster{cdir, blind, tilt, found + 1});
            char deg_buf[32];
            std::snprintf(deg_buf, sizeof(deg_buf), "%.1f", angled_clusters[found].tilt_deg);
            info.key      = "Angled_" + std::to_string(angled_clusters[found].idx);
            info.label_en = std::string("Angled #") + std::to_string(angled_clusters[found].idx) + " (" + deg_buf + "°)";
            info.label_zh = std::string("斜面 #") + std::to_string(angled_clusters[found].idx) + " (" + deg_buf + "°)";
        }
    }

    // If an orthogonal side has both through holes (Side_±X) and only one blind side (e.g. Side_+X, no Side_-X),
    // unify the through holes onto that side label so they stay grouped together cleanly.
    auto unify_single_side = [&](const char *both_key, const char *pos_key, const char *neg_key) {
        bool has_pos = false, has_neg = false;
        FaceGroupInfo pos_info, neg_info;
        for (const auto &f : result) {
            if (f.key == pos_key) { has_pos = true; pos_info = f; }
            else if (f.key == neg_key) { has_neg = true; neg_info = f; }
        }
        if (has_pos != has_neg) {
            const FaceGroupInfo &target = has_pos ? pos_info : neg_info;
            for (auto &f : result) {
                if (f.key == both_key) {
                    f.key      = target.key;
                    f.label_en = target.label_en;
                    f.label_zh = target.label_zh;
                }
            }
        }
    };
    unify_single_side("Side_±X", "Side_+X", "Side_-X");
    unify_single_side("Side_±Y", "Side_+Y", "Side_-Y");
    return result;
}

std::string format_csv_bilingual_utf8(
    const std::vector<HoleEntry>     &entries,
    const std::vector<FaceGroupInfo> &faces)
{
    std::vector<Dimensions> profiles;
    profiles.reserve(entries.size());
    size_t count = 0;
    for (const auto &e : entries) {
        profiles.push_back(dimensions(e));
        count = std::max(count, profiles.back().sections.size());
    }

    auto type_bi = [](HoleTypeKind t) -> const char* {
        switch (t) {
        case HoleTypeKind::Through:     return "通孔(Through)";
        case HoleTypeKind::Blind:       return "盲孔(Blind)";
        case HoleTypeKind::Counterbore: return "柱形沉孔(Counterbore)";
        case HoleTypeKind::Countersink: return "锥形沉头孔(Countersink)";
        case HoleTypeKind::Stepped:     return "阶梯孔(Stepped)";
        }
        return "未知(Unknown)";
    };
    auto status_bi = [](HoleChangeStatus s) -> const char* {
        switch (s) {
        case HoleChangeStatus::Normal:      return "正常(Normal)";
        case HoleChangeStatus::Modified:    return "已修改(Modified)";
        case HoleChangeStatus::Missing:     return "缺失(Missing)";
        case HoleChangeStatus::Added:       return "新增(Added)";
        case HoleChangeStatus::NeedsReview: return "待复核(NeedsReview)";
        }
        return "未知(Unknown)";
    };
    auto prov_bi = [](GR::ProvenanceKind p) -> const char* {
        switch (p) {
        case GR::ProvenanceKind::StepAnalytical: return "STEP解析(STEP)";
        case GR::ProvenanceKind::MeshFit:        return "网格拟合(MeshFit)";
        case GR::ProvenanceKind::ThreePoint:     return "三点拟合(ThreePoint)";
        case GR::ProvenanceKind::SectionCut:     return "剖面拟合(SectionCut)";
        case GR::ProvenanceKind::Unknown:        return "未知(Unknown)";
        }
        return "未知(Unknown)";
    };
    auto kind_bi = [](SectionKind k) -> const char* {
        switch (k) {
        case SectionKind::Cylinder:      return "圆柱(Cylinder)";
        case SectionKind::Shoulder:      return "平面台阶(Shoulder)";
        case SectionKind::Bottom:        return "平底(FlatBottom)";
        case SectionKind::ConicalBottom: return "锥形钻底(ConicalBottom)";
        case SectionKind::Chamfer:       return "倒角(Chamfer)";
        case SectionKind::Fillet:        return "圆角(Fillet)";
        case SectionKind::Countersink:   return "锥形沉头(Countersink)";
        case SectionKind::Taper:         return "锥段(Taper)";
        }
        return "未知(Unknown)";
    };
    auto side_bi = [](SectionSide s) -> const char* {
        switch (s) {
        case SectionSide::Entrance: return "入口(Entrance)";
        case SectionSide::Interior: return "内部(Interior)";
        case SectionSide::Exit:     return "出口(Exit)";
        }
        return "内部(Interior)";
    };

    std::ostringstream out;
    out.imbue(std::locale::classic());
    // UTF-8 BOM so Microsoft Excel renders Chinese headers/values cleanly without encoding prompts.
    out << "\xEF\xBB\xBF";
    out << "序号(ID),所在面(Face),分组(Group),基准X_mm(DatumX_mm),基准Y_mm(DatumY_mm),基准Z_mm(DatumZ_mm),"
           "倾角_deg(TiltDeg),孔型(Type),主孔径_mm(Diameter_mm),总深_mm(Depth_mm),段数(Stages),"
           "识别来源(Provenance),最大残差_mm(Residual_mm),状态(Status),底端类型(EndCondition),"
           "主孔直壁长_mm(BoreStraightLength_mm),沉孔直径_mm(CounterboreDiameter_mm),沉孔深度_mm(CounterboreDepth_mm),"
           "倒角数(ChamferCount),圆角数(FilletCount)";
    for (size_t j = 1; j <= count; ++j) {
        out << ",S" << j << "_类型(Kind)"
            << ",S" << j << "_位置(Side)"
            << ",S" << j << "_起始深度_mm(StartDepth_mm)"
            << ",S" << j << "_轴向长度_mm(Length_mm)"
            << ",S" << j << "_起始直径_mm(StartDiameter_mm)"
            << ",S" << j << "_结束直径_mm(EndDiameter_mm)"
            << ",S" << j << "_径向宽度_mm(RadialWidth_mm)"
            << ",S" << j << "_半角_deg(HalfAngle_deg)"
            << ",S" << j << "_包含角_deg(IncludedAngle_deg)"
            << ",S" << j << "_圆角半径_mm(Radius_mm)";
    }
    out << '\n' << std::fixed;
    for (size_t i = 0; i < entries.size(); ++i) {
        const HoleEntry &e = entries[i];
        const Dimensions &d = profiles[i];
        std::string face_cell;
        if (i < faces.size() && !faces[i].label_zh.empty())
            face_cell = faces[i].label_zh + " / " + faces[i].label_en;
        else
            face_cell = e.is_tilted ? "非基准面(OtherFace)" : "基准面(Datum)";
        out << csv_escape(e.id) << ','
            << csv_escape(face_cell) << ','
            << (e.is_tilted ? "非基准面孔(OtherFace)" : "垂直孔(Perpendicular)") << ','
            << std::setprecision(3) << e.datum_pos.x() << ',' << e.datum_pos.y() << ',' << e.datum_pos.z() << ','
            << std::setprecision(2) << e.tilt_deg << ','
            << csv_escape(type_bi(e.type)) << ','
            << std::setprecision(3) << e.primary_diameter << ',' << e.total_depth << ',' << d.sections.size() << ','
            << csv_escape(prov_bi(e.provenance.kind)) << ',';
        if (e.provenance.max_residual >= 0.)
            out << std::setprecision(4) << e.provenance.max_residual;
        else
            out << "N/A";
        out << ',' << csv_escape(status_bi(e.status)) << std::setprecision(3);
        if (d.sections.empty()) {
            out << ",,,,,,";
        } else {
            out << ',' << (d.blind ? "盲孔(Blind)" : "通孔(Through)") << ',' << d.bore_length << ',';
            if (d.counterbore_diameter > 0.)
                out << d.counterbore_diameter << ',' << d.counterbore_depth;
            else
                out << ',';
            for (SectionKind kind : {SectionKind::Chamfer, SectionKind::Fillet})
                out << ',' << std::count_if(d.sections.begin(), d.sections.end(), [kind](const Section &s) { return s.kind == kind; });
        }
        for (const Section &s : d.sections) {
            out << ',' << csv_escape(kind_bi(s.kind)) << ',' << csv_escape(side_bi(s.side))
                << ',' << s.start << ',' << s.length << ',' << s.d_start << ',';
            if (s.kind != SectionKind::Bottom)
                out << s.d_end;
            out << ',';
            if (s.kind != SectionKind::Bottom && s.kind != SectionKind::Cylinder)
                out << 0.5 * std::abs(s.d_start - s.d_end);
            out << ',';
            if (s.half_angle_deg > 0.)
                out << s.half_angle_deg << ',' << 2. * s.half_angle_deg;
            else
                out << ',';
            out << ',';
            if (s.radius > 0.)
                out << s.radius;
        }
        for (size_t j = d.sections.size(); j < count; ++j)
            out << ",,,,,,,,,,";
        out << '\n';
    }
    return out.str();
}

std::string format_csv_utf8(const std::vector<HoleEntry> &entries)
{
    std::vector<Dimensions> profiles;
    profiles.reserve(entries.size());
    size_t count = 0;
    for (const auto &e : entries) {
        profiles.push_back(dimensions(e));
        count = std::max(count, profiles.back().sections.size());
    }
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << "ID,Group,DatumX_mm,DatumY_mm,DatumZ_mm,TiltDeg,Type,Diameter_mm,Depth_mm,Stages,Provenance,Residual_mm,Status"
           ",EndCondition,BoreStraightLength_mm,CounterboreDiameter_mm,CounterboreDepth_mm,ChamferCount,FilletCount";
    for (size_t j = 1; j <= count; ++j)
        for (const char *field : {"Kind", "Side", "StartDepth_mm", "Length_mm", "StartDiameter_mm", "EndDiameter_mm",
                                  "RadialWidth_mm", "HalfAngle_deg", "IncludedAngle_deg", "Radius_mm"})
            out << ",S" << j << '_' << field;
    out << '\n' << std::fixed;
    for (size_t i = 0; i < entries.size(); ++i) {
        const HoleEntry &e = entries[i];
        const Dimensions &d = profiles[i];
        out << csv_escape(e.id) << ',' << (e.is_tilted ? "Tilted" : "Perpendicular") << ','
            << std::setprecision(3) << e.datum_pos.x() << ',' << e.datum_pos.y() << ',' << e.datum_pos.z() << ','
            << std::setprecision(2) << e.tilt_deg << ',' << hole_type_label(e.type) << ','
            << std::setprecision(3) << e.primary_diameter << ',' << e.total_depth << ',' << d.sections.size() << ','
            << provenance_label(e.provenance.kind) << ',';
        if (e.provenance.max_residual >= 0.)
            out << std::setprecision(4) << e.provenance.max_residual;
        else
            out << "N/A";
        out << ',' << hole_status_label(e.status) << std::setprecision(3);
        if (d.sections.empty()) {
            out << ",,,,,,";
        } else {
            out << ',' << (d.blind ? "Blind" : "Through") << ',' << d.bore_length << ',';
            if (d.counterbore_diameter > 0.)
                out << d.counterbore_diameter << ',' << d.counterbore_depth;
            else
                out << ',';
            for (SectionKind kind : {SectionKind::Chamfer, SectionKind::Fillet})
                out << ',' << std::count_if(d.sections.begin(), d.sections.end(), [kind](const Section &s) { return s.kind == kind; });
        }
        for (const Section &s : d.sections) {
            static constexpr const char *names[] = {"Cylinder", "Shoulder", "FlatBottom", "ConicalBottom", "Chamfer", "Fillet", "Countersink", "Taper"};
            static constexpr const char *sides[] = {"Entrance", "Interior", "Exit"};
            out << ',' << names[size_t(s.kind)] << ',' << sides[size_t(s.side)] << ',' << s.start << ',' << s.length
                << ',' << s.d_start << ',';
            if (s.kind != SectionKind::Bottom)
                out << s.d_end;
            out << ',';
            if (s.kind != SectionKind::Bottom && s.kind != SectionKind::Cylinder)
                out << 0.5 * std::abs(s.d_start - s.d_end);
            out << ',';
            if (s.half_angle_deg > 0.)
                out << s.half_angle_deg << ',' << 2. * s.half_angle_deg;
            else
                out << ',';
            out << ',';
            if (s.radius > 0.)
                out << s.radius;
        }
        for (size_t j = d.sections.size(); j < count; ++j)
            out << ",,,,,,,,,,";
        out << '\n';
    }
    return out.str();
}

bool export_csv_utf8(const std::string &path, const std::vector<HoleEntry> &entries)
{
    if (path.empty())
        return false;
    std::ofstream ofs(path, std::ios::binary | std::ios::trunc);
    if (!ofs.is_open())
        return false;
    const std::string csv = format_csv_utf8(entries);
    ofs.write(csv.data(), static_cast<std::streamsize>(csv.size()));
    return ofs.good();
}

const char* hole_type_label(HoleTypeKind type) noexcept
{
    switch (type) {
    case HoleTypeKind::Through:     return "Through";
    case HoleTypeKind::Blind:       return "Blind";
    case HoleTypeKind::Counterbore: return "Counterbore";
    case HoleTypeKind::Countersink: return "Countersink";
    case HoleTypeKind::Stepped:     return "Stepped";
    }
    return "Unknown";
}

const char* hole_status_label(HoleChangeStatus status) noexcept
{
    switch (status) {
    case HoleChangeStatus::Normal:      return "Normal";
    case HoleChangeStatus::Modified:    return "Modified";
    case HoleChangeStatus::Missing:     return "Missing";
    case HoleChangeStatus::Added:       return "Added";
    case HoleChangeStatus::NeedsReview: return "NeedsReview";
    }
    return "Unknown";
}

const char* provenance_label(GR::ProvenanceKind kind) noexcept
{
    switch (kind) {
    case GR::ProvenanceKind::Unknown:        return "Unknown";
    case GR::ProvenanceKind::StepAnalytical: return "STEP";
    case GR::ProvenanceKind::MeshFit:        return "MeshFit";
    case GR::ProvenanceKind::ThreePoint:     return "ThreePoint";
    case GR::ProvenanceKind::SectionCut:     return "SectionCut";
    }
    return "Unknown";
}

} // namespace Slic3r::HoleTable
