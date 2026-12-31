///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "libslic3r/EngineeringDatum.hpp"
#include "libslic3r/Format/3mf.hpp"
#include "libslic3r/GeometryRecognition.hpp"
#include "libslic3r/HoleTable.hpp"
#include "libslic3r/Measure.hpp"
#include "libslic3r/MeshFaceEdit.hpp"
#include "libslic3r/Model.hpp"
#include "libslic3r/PrintConfig.hpp"
#include "libslic3r/StepTopology.hpp"
#include "libslic3r/TriangleMesh.hpp"
#include "libslic3r/ViewTransparency.hpp"
#include "libslic3r/miniz_extension.hpp"

#include <cereal/archives/binary.hpp>

#include <cmath>
#include <filesystem>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <tuple>
#include <vector>

namespace ED = Slic3r::EngineeringDatum;
namespace FE = Slic3r::MeshFaceEdit;
namespace GR = Slic3r::GeometryRecognition;
namespace HT = Slic3r::HoleTable;
namespace fs = std::filesystem;

namespace {

constexpr double kPi = 3.1415926535897932384626433832795;

void require(bool cond, const std::string &msg)
{
    if (!cond)
        throw std::runtime_error("HOLE_DATUM_TEST_FAIL: " + msg);
}

bool near(double a, double b, double eps = 1e-4)
{
    return std::isfinite(a) && std::isfinite(b) && std::abs(a - b) <= eps;
}

struct CellHoleSpec {
    bool   has_hole = false;
    double hx       = 0.;
    double hy       = 0.;
    double radius   = 0.;
    double tilt_deg = 0.; // tilted in +X/+Z plane around cell center
    int    segs     = 32;
};

// Build a watertight 2-manifold rectangular plate [0, W] x [0, D] x [0, H] partitioned into
// an nx x ny cell grid where each cell has an identical outer perimeter subdivision (per_side
// segments per side => 4*per_side outer loop vertices) so adjacent cells share identical edge vertices.
indexed_triangle_set make_grid_plate(
    int                              nx,
    int                              ny,
    double                           cell_w,
    double                           cell_d,
    double                           height,
    const std::vector<CellHoleSpec> &cells,
    int                              per_side = 8)
{
    using namespace Slic3r;
    require(nx >= 1 && ny >= 1 && int(cells.size()) == nx * ny && per_side >= 2, "valid grid parameters");

    const int segs = 4 * per_side;
    indexed_triangle_set its;

    auto add_tri = [&](const Vec3d &a, const Vec3d &b, const Vec3d &c) {
        const int base = int(its.vertices.size());
        its.vertices.push_back(a.cast<float>());
        its.vertices.push_back(b.cast<float>());
        its.vertices.push_back(c.cast<float>());
        its.indices.emplace_back(base, base + 1, base + 2);
    };
    auto add_quad = [&](const Vec3d &a, const Vec3d &b, const Vec3d &c, const Vec3d &d) {
        add_tri(a, b, c);
        add_tri(a, c, d);
    };

    for (int iy = 0; iy < ny; ++iy) {
        for (int ix = 0; ix < nx; ++ix) {
            const CellHoleSpec &spec = cells[size_t(iy * nx + ix)];
            const double x0 = ix * cell_w;
            const double x1 = (ix + 1) * cell_w;
            const double y0 = iy * cell_d;
            const double y1 = (iy + 1) * cell_d;

            // Counter-clockwise outer perimeter of cell [x0,x1] x [y0,y1], starting at (x0, y0).
            std::vector<Vec2d> outer;
            outer.reserve(size_t(segs));
            for (int k = 0; k < per_side; ++k)
                outer.emplace_back(x0 + (x1 - x0) * k / per_side, y0);
            for (int k = 0; k < per_side; ++k)
                outer.emplace_back(x1, y0 + (y1 - y0) * k / per_side);
            for (int k = 0; k < per_side; ++k)
                outer.emplace_back(x1 - (x1 - x0) * k / per_side, y1);
            for (int k = 0; k < per_side; ++k)
                outer.emplace_back(x0, y1 - (y1 - y0) * k / per_side);

            if (spec.has_hole) {
                require(spec.segs == segs || spec.segs < segs, "cell hole segs check");
                // Use `segs` ring vertices (when spec.segs == segs) or connect 1-to-1 when equal;
                // for simplicity support spec.segs == segs (32) or a divisor (e.g., 16/12 via general fan).
                const double tilt_rad = spec.tilt_deg * kPi / 180.0;
                const Vec3d ax(std::sin(tilt_rad), 0., std::cos(tilt_rad));
                const Vec3d u(std::cos(tilt_rad), 0., -std::sin(tilt_rad));
                const Vec3d v(0., 1., 0.);
                const Vec3d mid(spec.hx, spec.hy, 0.5 * height);

                auto ring_pt = [&](int k, int nseg, double z_target) -> Vec3d {
                    // Angle starts at -3*pi/4 so k=0 aligns toward bottom-left (x0, y0).
                    const double ang = -0.75 * kPi + 2.0 * kPi * k / nseg;
                    const Vec3d radial = spec.radius * (std::cos(ang) * u + std::sin(ang) * v);
                    const double t = (z_target - (mid.z() + radial.z())) / ax.z();
                    return mid + radial + t * ax;
                };

                if (spec.segs == segs && std::abs(spec.tilt_deg) > 1e-6) {
                    // Tilted circular hole through an angled boss/pad perpendicular to the hole axis,
                    // ensuring true circular HoleRims on both openings while seamlessly stitching to the flat plate.
                    const double r_pad = spec.radius + 1.5;
                    const double half_len = 0.5 * height + 1.5;
                    const Vec3d mid_top = mid + half_len * ax;
                    const Vec3d mid_bot = mid - half_len * ax;
                    std::vector<Vec3d> top_in(segs), top_pad(segs), bot_in(segs), bot_pad(segs);
                    for (int k = 0; k < segs; ++k) {
                        const double ang = -0.75 * kPi + 2.0 * kPi * k / segs;
                        const Vec3d dir = std::cos(ang) * u + std::sin(ang) * v;
                        top_in[k]  = mid_top + spec.radius * dir;
                        top_pad[k] = mid_top + r_pad * dir;
                        bot_in[k]  = mid_bot + spec.radius * dir;
                        bot_pad[k] = mid_bot + r_pad * dir;
                    }
                    for (int k = 0; k < segs; ++k) {
                        const int kn = (k + 1) % segs;
                        const Vec3d to(outer[k].x(), outer[k].y(), height);
                        const Vec3d ton(outer[kn].x(), outer[kn].y(), height);
                        const Vec3d bo(outer[k].x(), outer[k].y(), 0.0);
                        const Vec3d bon(outer[kn].x(), outer[kn].y(), 0.0);
                        // Tilted top planar pad + transition skirt to flat plate
                        add_quad(top_in[k], top_pad[k], top_pad[kn], top_in[kn]);
                        add_quad(top_pad[k], to, ton, top_pad[kn]);
                        // Tilted bottom planar pad + transition skirt to flat plate
                        add_quad(bot_in[k], bot_in[kn], bot_pad[kn], bot_pad[k]);
                        add_quad(bot_pad[k], bot_pad[kn], bon, bo);
                        // Tilted cylindrical bore wall
                        add_quad(bot_in[k], top_in[k], top_in[kn], bot_in[kn]);
                    }
                } else if (spec.segs == segs) {
                    std::vector<Vec3d> top_in(segs), bot_in(segs);
                    for (int k = 0; k < segs; ++k) {
                        top_in[k] = ring_pt(k, segs, height);
                        bot_in[k] = ring_pt(k, segs, 0.0);
                    }
                    for (int k = 0; k < segs; ++k) {
                        const int kn = (k + 1) % segs;
                        const Vec3d to(outer[k].x(), outer[k].y(), height);
                        const Vec3d ton(outer[kn].x(), outer[kn].y(), height);
                        const Vec3d bo(outer[k].x(), outer[k].y(), 0.0);
                        const Vec3d bon(outer[kn].x(), outer[kn].y(), 0.0);
                        // Top face (+Z)
                        add_quad(top_in[k], to, ton, top_in[kn]);
                        // Bottom face (-Z)
                        add_quad(bot_in[k], bot_in[kn], bon, bo);
                        // Bore wall (inward normal toward hole center)
                        add_quad(bot_in[k], top_in[k], top_in[kn], bot_in[kn]);
                    }
                } else {
                    // Coarse hole (e.g. 12-seg) cleanly stitched to 32-seg outer cell perimeter via midpoint fan.
                    const int hs = spec.segs;
                    std::vector<Vec3d> top_in(hs), bot_in(hs);
                    for (int k = 0; k < hs; ++k) {
                        top_in[k] = ring_pt(k, hs, height);
                        bot_in[k] = ring_pt(k, hs, 0.0);
                    }
                    for (int k = 0; k < hs; ++k) {
                        const int kn = (k + 1) % hs;
                        add_quad(bot_in[k], top_in[k], top_in[kn], bot_in[kn]);
                    }
                    // Map outer vertices evenly to inner vertices by angle around cell center.
                    auto nearest_inner = [&](const Vec2d &op) -> int {
                        double ang = std::atan2(op.y() - spec.hy, op.x() - spec.hx) + 0.75 * kPi;
                        while (ang < 0.) ang += 2.0 * kPi;
                        while (ang >= 2.0 * kPi) ang -= 2.0 * kPi;
                        return int(std::round(ang * hs / (2.0 * kPi))) % hs;
                    };
                    std::vector<int> mapped(segs);
                    for (int k = 0; k < segs; ++k)
                        mapped[k] = nearest_inner(outer[k]);
                    for (int k = 0; k < segs; ++k) {
                        const int kn = (k + 1) % segs;
                        const Vec3d to(outer[k].x(), outer[k].y(), height);
                        const Vec3d ton(outer[kn].x(), outer[kn].y(), height);
                        const Vec3d bo(outer[k].x(), outer[k].y(), 0.0);
                        const Vec3d bon(outer[kn].x(), outer[kn].y(), 0.0);
                        const int i0 = mapped[k], i1 = mapped[kn];
                        add_tri(top_in[i0], to, ton);
                        add_tri(bot_in[i0], bon, bo);
                        if (i0 != i1) {
                            int cur = i0;
                            while (cur != i1) {
                                int nxt = (cur + 1) % hs;
                                add_tri(top_in[cur], ton, top_in[nxt]);
                                add_tri(bot_in[cur], bot_in[nxt], bon);
                                cur = nxt;
                            }
                        }
                    }
                }
            } else {
                // Solid cell: top and bottom fans around cell center.
                const Vec3d tc(0.5 * (x0 + x1), 0.5 * (y0 + y1), height);
                const Vec3d bc(0.5 * (x0 + x1), 0.5 * (y0 + y1), 0.0);
                for (int k = 0; k < segs; ++k) {
                    const int kn = (k + 1) % segs;
                    add_tri(tc, Vec3d(outer[k].x(), outer[k].y(), height), Vec3d(outer[kn].x(), outer[kn].y(), height));
                    add_tri(bc, Vec3d(outer[kn].x(), outer[kn].y(), 0.0), Vec3d(outer[k].x(), outer[k].y(), 0.0));
                }
            }

            // Exterior side walls on outer perimeter of the plate.
            for (int k = 0; k < segs; ++k) {
                const int kn = (k + 1) % segs;
                const int side = k / per_side; // 0=bottom(y0), 1=right(x1), 2=top(y1), 3=left(x0)
                const bool emit =
                    (side == 0 && iy == 0) ||
                    (side == 1 && ix + 1 == nx) ||
                    (side == 2 && iy + 1 == ny) ||
                    (side == 3 && ix == 0);
                if (emit) {
                    add_quad(
                        Vec3d(outer[k].x(), outer[k].y(), 0.0),
                        Vec3d(outer[kn].x(), outer[kn].y(), 0.0),
                        Vec3d(outer[kn].x(), outer[kn].y(), height),
                        Vec3d(outer[k].x(), outer[k].y(), height));
                }
            }
        }
    }

    its_merge_vertices(its);
    return its;
}

const HT::HoleEntry* find_by_id(const std::vector<HT::HoleEntry> &entries, const std::string &id)
{
    for (const auto &e : entries)
        if (e.id == id)
            return &e;
    return nullptr;
}

const HT::HoleEntry* find_near_local(const std::vector<HT::HoleEntry> &entries, double x, double y, double tol = 0.25)
{
    for (const auto &e : entries)
        if (e.status != HT::HoleChangeStatus::Missing &&
            std::hypot(e.local_center.x() - x, e.local_center.y() - y) <= tol)
            return &e;
    return nullptr;
}

// ----------------------------------------------------------------------------
// 1. Shared Geometry Recognition & Cache (R1)
// ----------------------------------------------------------------------------
void test_geometry_recognition_and_cache()
{
    using namespace Slic3r;

    // 720-seg Ø2.5 mm hole on a 200x200x6 plate (tests dimensionless scale invariance)
    indexed_triangle_set plate_fine;
    {
        constexpr int segs = 720;
        const double r_in = 1.25;
        auto add_quad = [&](const Vec3f &a, const Vec3f &b, const Vec3f &c, const Vec3f &d) {
            const int base = int(plate_fine.vertices.size());
            plate_fine.vertices.insert(plate_fine.vertices.end(), {a, b, c, d});
            plate_fine.indices.emplace_back(base, base + 1, base + 2);
            plate_fine.indices.emplace_back(base, base + 2, base + 3);
        };
        std::vector<Vec2d> rin, rout;
        for (int k = 0; k < segs; ++k) {
            const double ang = 2.0 * kPi * k / segs;
            const double dx = std::cos(ang), dy = std::sin(ang);
            rin.emplace_back(r_in * dx, r_in * dy);
            const double s = 100.0 / std::max(std::abs(dx), std::abs(dy));
            rout.emplace_back(s * dx, s * dy);
        }
        for (int k = 0; k < segs; ++k) {
            const int kn = (k + 1) % segs;
            add_quad({float(rin[k].x()), float(rin[k].y()), 6.f},
                     {float(rout[k].x()), float(rout[k].y()), 6.f},
                     {float(rout[kn].x()), float(rout[kn].y()), 6.f},
                     {float(rin[kn].x()), float(rin[kn].y()), 6.f});
            add_quad({float(rin[k].x()), float(rin[k].y()), 0.f},
                     {float(rin[kn].x()), float(rin[kn].y()), 0.f},
                     {float(rout[kn].x()), float(rout[kn].y()), 0.f},
                     {float(rout[k].x()), float(rout[k].y()), 0.f});
            add_quad({float(rin[k].x()), float(rin[k].y()), 0.f},
                     {float(rin[k].x()), float(rin[k].y()), 6.f},
                     {float(rin[kn].x()), float(rin[kn].y()), 6.f},
                     {float(rin[kn].x()), float(rin[kn].y()), 0.f});
            add_quad({float(rout[k].x()), float(rout[k].y()), 0.f},
                     {float(rout[kn].x()), float(rout[kn].y()), 0.f},
                     {float(rout[kn].x()), float(rout[kn].y()), 6.f},
                     {float(rout[k].x()), float(rout[k].y()), 6.f});
        }
        its_merge_vertices(plate_fine);
    }

    // extract_loop_corners dimensionless scale invariance: 720-seg Ø2.5 mm vs Ø35 mm + straight collinear filter
    {
        std::vector<Vec3d> fine_loop, large_loop;
        for (int k = 0; k < 720; ++k) {
            const double ang = 2.0 * kPi * k / 720;
            fine_loop.emplace_back(1.25 * std::cos(ang), 1.25 * std::sin(ang), 6.0);
            large_loop.emplace_back(17.5 * std::cos(ang), 17.5 * std::sin(ang), 6.0);
        }
        require(GR::extract_loop_corners(fine_loop).size() == 720,
                "R1: 720-seg Ø2.5 mm loop must retain all 720 corners (no length-scaled drop)");
        require(GR::extract_loop_corners(large_loop).size() == 720,
                "R1: 720-seg Ø35 mm loop must retain all 720 corners");

        std::vector<Vec3d> rect_subdiv{
            {0., 0., 0.}, {50., 0., 0.}, {100., 0., 0.}, {150., 0., 0.}, {200., 0., 0.},
            {200., 100., 0.}, {200., 200., 0.}, {100., 200., 0.}, {0., 200., 0.}, {0., 100., 0.}
        };
        require(GR::extract_loop_corners(rect_subdiv).size() == 4,
                "R1: subdivided rectangle must collapse collinear vertices to 4 corners");
    }

    // build_metric_frame & make_analysis_cache_key rigid invariance vs scale/mirror/STEP invalidation
    {
        GR::MetricFrame mf;
        const Eigen::Matrix3d rot = Eigen::AngleAxisd(0.73, Vec3d(1., 2., 3.).normalized()).toRotationMatrix();
        require(GR::build_metric_frame(plate_fine, rot, mf) && !mf.mirrored, "R1: rigid metric frame");

        GR::MetricFrame mf_mir;
        Eigen::Matrix3d mir = Eigen::Matrix3d::Identity();
        mir(0, 0) = -1.0;
        require(GR::build_metric_frame(plate_fine, mir, mf_mir) && mf_mir.mirrored, "R1: mirrored metric frame");

        GR::MetricFrame mf_bad;
        require(!GR::build_metric_frame(plate_fine, Eigen::Matrix3d::Zero(), mf_bad), "R1: reject singular metric");

        const uint64_t sig = ViewTransparency::topology_signature(plate_fine);
        const auto k_id  = GR::make_analysis_cache_key(sig, plate_fine, Eigen::Matrix3d::Identity());
        const auto k_rot = GR::make_analysis_cache_key(sig, plate_fine, rot);
        const auto k_scl = GR::make_analysis_cache_key(sig, plate_fine, 1.5 * Eigen::Matrix3d::Identity());
        const auto k_mir = GR::make_analysis_cache_key(sig, plate_fine, mir);
        require(k_id == k_rot, "R1: rigid rotation must preserve AnalysisCacheKey");
        require(!(k_id == k_scl), "R1: scale change must invalidate AnalysisCacheKey");
        require(!(k_id == k_mir), "R1: mirroring must invalidate AnalysisCacheKey");

        // SharedAnalysisCache LRU eviction (capacity 8)
        GR::SharedAnalysisCache<int, 8> cache;
        for (int i = 0; i < 8; ++i) {
            auto ki = k_id;
            ki.topo_sig += uint64_t(i + 1);
            cache.store(ki, std::make_shared<int>(i));
        }
        require(cache.size() == 8, "R1: cache holds 8 entries");
        auto k1 = k_id;
        k1.topo_sig += 1;
        require(cache.lookup(k1) && *cache.lookup(k1) == 0, "R1: touch oldest entry to promote MRU");
        auto k9 = k_id;
        k9.topo_sig += 9;
        cache.store(k9, std::make_shared<int>(9));
        require(cache.size() == 8, "R1: cache stays capped at 8");
        require(cache.lookup(k1) != nullptr, "R1: promoted entry must survive eviction");
        auto k2 = k_id;
        k2.topo_sig += 2;
        require(cache.lookup(k2) == nullptr, "R1: LRU entry k2 must be evicted");
    }

    // fit_circle_pca_2d on full circle and partial 90-deg arc
    {
        std::vector<Vec3d> arc_pts;
        const Vec3d true_c(12., -5., 3.);
        const double true_r = 4.25;
        for (int i = 0; i < 12; ++i) {
            const double a = (0.5 * kPi) * double(i) / 11.0;
            arc_pts.emplace_back(true_c.x() + true_r * std::cos(a), true_c.y() + true_r * std::sin(a), true_c.z());
        }
        const auto fit = GR::fit_circle_pca_2d(arc_pts);
        require(fit.has_value() && near(fit->radius, true_r, 1e-6) &&
                (fit->center - true_c).norm() < 1e-6 && fit->max_residual < 1e-6,
                "R1: fit_circle_pca_2d recovers partial arc center & radius");
    }

    std::cout << "  [1] Shared GeometryRecognition & Cache PASSED\n";
}

// ----------------------------------------------------------------------------
// 2. Engineering Datum (R4)
// ----------------------------------------------------------------------------
void test_engineering_datum(const fs::path &tmp_dir)
{
    using namespace Slic3r;

    const indexed_triangle_set plate = make_grid_plate(2, 1, 20., 20., 6., {
        {true, 10., 10., 2.0, 0., 32},
        {true, 30., 10., 2.0, 0., 32}
    });

    // Default fallback (is_custom == false)
    {
        ED::VolumeDatum stored;
        const ED::VolumeDatum eff = ED::effective_datum(stored, plate);
        require(!eff.is_custom &&
                eff.plane_source == ED::DatumPlaneSource::DefaultTopZ &&
                eff.origin_source == ED::DatumOriginSource::DefaultPartOrigin &&
                eff.x_source == ED::DatumXAxisSource::DefaultPartX &&
                eff.origin.isZero(1e-6) &&
                eff.x_axis.isApprox(Vec3d::UnitX(), 1e-6) &&
                eff.z_axis.isApprox(Vec3d::UnitZ(), 1e-6),
                "R4: default datum fallback");
    }

    // Custom datum + orthonormalize + flip_z + flip_x + reverse_y (right-hand rule preserved)
    {
        ED::VolumeDatum d;
        d.is_custom     = true;
        d.origin        = Vec3d(10., 10., 6.);
        d.z_axis        = Vec3d(0., 0., 2.);
        d.x_axis        = Vec3d(1., 1., 0.25); // non-orthogonal to Z
        d.plane_source  = ED::DatumPlaneSource::PlanarPatch;
        d.origin_source = ED::DatumOriginSource::HoleCenter;
        d.x_source      = ED::DatumXAxisSource::TwoHoleCenters;
        d.orthonormalize();
        require(near(d.z_axis.norm(), 1., 1e-12) && near(d.x_axis.norm(), 1., 1e-12) &&
                std::abs(d.x_axis.dot(d.z_axis)) < 1e-12,
                "R4: orthonormalize produces unit orthogonal axes");
        auto check_rhr = [&](const ED::VolumeDatum &vd, const char *tag) {
            const Vec3d y = vd.y_axis();
            require(vd.x_axis.cross(y).isApprox(vd.z_axis, 1e-9), std::string("R4: right-hand rule ") + tag);
        };
        check_rhr(d, "initial");
        const Vec3d y0 = d.y_axis();
        const Vec3d z0 = d.z_axis;
        d.reverse_y();
        require(d.z_axis.isApprox(z0, 1e-12) && d.y_axis().isApprox(-y0, 1e-12),
                "R4: reverse_y flips +Y while keeping +Z");
        check_rhr(d, "after reverse_y");
        d.flip_z();
        require(d.z_axis.isApprox(-z0, 1e-12), "R4: flip_z flips +Z");
        check_rhr(d, "after flip_z");
        d.flip_x();
        check_rhr(d, "after flip_x");

        const Vec3d pt_local(15., 12., 4.);
        const Vec3d pt_datum = d.to_datum(pt_local);
        require(d.to_local(pt_datum).isApprox(pt_local, 1e-9), "R4: to_datum / to_local round-trip");
    }

    // 3MF codec validation (valid + hostile rejection)
    {
        ED::VolumeDatum d;
        d.is_custom     = true;
        d.origin        = Vec3d(10., 10., 6.);
        d.x_axis        = Vec3d(0., 1., 0.);
        d.z_axis        = Vec3d(0., 0., 1.);
        d.plane_source  = ED::DatumPlaneSource::PlanarPatch;
        d.origin_source = ED::DatumOriginSource::MeshVertex;
        d.x_source      = ED::DatumXAxisSource::StraightEdge;
        const std::string enc = d.encode_3mf();
        ED::VolumeDatum dec;
        require(ED::VolumeDatum::decode_3mf(enc, dec) && dec.is_custom &&
                dec.origin.isApprox(d.origin, 1e-12) &&
                dec.x_axis.isApprox(d.x_axis, 1e-12) &&
                dec.z_axis.isApprox(d.z_axis, 1e-12) &&
                dec.plane_source == d.plane_source &&
                dec.origin_source == d.origin_source &&
                dec.x_source == d.x_source,
                "R4: encode_3mf / decode_3mf round-trip");

        ED::VolumeDatum bad;
        require(!ED::VolumeDatum::decode_3mf("", bad), "R4: reject empty");
        require(!ED::VolumeDatum::decode_3mf("v2 1 1 1 1 0 0 0 1 0 0 0 0 1", bad), "R4: reject v2");
        require(!ED::VolumeDatum::decode_3mf("v1 1 1 1 1 NaN 0 0 1 0 0 0 0 1", bad), "R4: reject NaN");
        require(!ED::VolumeDatum::decode_3mf("v1 1 1 1 1 0 0 0 0 0 0 0 0 1", bad), "R4: reject zero x_axis");
        require(!ED::VolumeDatum::decode_3mf("v1 1 1 1 1 0 0 0 0 0 1 0 0 1", bad), "R4: reject collinear x/z");
        require(!ED::VolumeDatum::decode_3mf("v1 1 9 1 1 0 0 0 1 0 0 0 0 1", bad), "R4: reject enum out of range");
        require(!ED::VolumeDatum::decode_3mf(enc + " extra", bad), "R4: reject trailing tokens");
    }

    // Rigid bed placement invariance + uniform/anisotropic scaling + Model bake + 3MF round-trip + legacy 3MF
    {
        const fs::path custom_3mf = tmp_dir / "datum_custom.3mf";
        const fs::path legacy_3mf = tmp_dir / "datum_legacy.3mf";

        Model m;
        ModelObject *obj = m.add_object("datum_plate", "datum_plate.stl", TriangleMesh(plate));
        ModelInstance *inst = obj->add_instance();
        ModelVolume *vol = obj->volumes.front();

        vol->engineering_datum.is_custom     = true;
        vol->engineering_datum.origin        = Vec3d(10., 10., 6.) - vol->source.mesh_offset;
        vol->engineering_datum.x_axis        = Vec3d(1., 0., 0.);
        vol->engineering_datum.z_axis        = Vec3d(0., 0., 1.);
        vol->engineering_datum.plane_source  = ED::DatumPlaneSource::PlanarPatch;
        vol->engineering_datum.origin_source = ED::DatumOriginSource::HoleCenter;
        vol->engineering_datum.x_source      = ED::DatumXAxisSource::TwoHoleCenters;

        // Baseline hole extraction
        const auto base_entries = HT::extract_hole_entries(
            vol->mesh().its, Eigen::Matrix3d::Identity(),
            ED::effective_datum(vol->engineering_datum, vol->mesh().its));
        require(base_entries.size() == 2, "R4: extract 2 baseline holes");
        require(base_entries[0].datum_pos.head<2>().isZero(1e-3), "R4: hole 1 at datum (0,0)");
        require((base_entries[1].datum_pos.head<2>() - Vec2d(20., 0.)).norm() < 1e-3, "R4: hole 2 at datum (20,0)");

        // Rigid bed move + rotation on ModelInstance: datum XY must remain invariant (< 1e-6 mm)
        inst->set_offset(Vec3d(125., -60., 0.));
        inst->set_rotation(Vec3d(0., 0., 0.85));
        const Eigen::Matrix3d rig_lin = (inst->get_matrix_no_offset() * vol->get_matrix_no_offset()).linear();
        bool aniso = false;
        const auto rig_entries = HT::extract_hole_entries(
            vol->mesh().its, rig_lin,
            ED::effective_datum(vol->engineering_datum, vol->mesh().its), nullptr, {}, &aniso);
        require(!aniso && rig_entries.size() == 2, "R4: rigid pose is isotropic");
        for (size_t i = 0; i < 2; ++i)
            require((rig_entries[i].datum_pos.head<2>() - base_entries[i].datum_pos.head<2>()).norm() < 1e-6,
                    "R4: rigid bed translation/rotation keeps datum XY invariant (< 1e-6 mm)");

        // Uniform 2x scale
        inst->set_scaling_factor(Vec3d(2.0, 2.0, 2.0));
        const Eigen::Matrix3d uni_lin = (inst->get_matrix_no_offset() * vol->get_matrix_no_offset()).linear();
        const auto uni_entries = HT::extract_hole_entries(
            vol->mesh().its, uni_lin,
            ED::effective_datum(vol->engineering_datum, vol->mesh().its), nullptr, {}, &aniso);
        require(!aniso && uni_entries.size() == 2 &&
                near(uni_entries[1].datum_pos.x(), 40.0, 1e-3) &&
                near(uni_entries[1].primary_diameter, 8.0, 1e-3),
                "R4: uniform 2x scale updates datum coords & diameter");

        // Anisotropic XY scale distorts circularity (aniso=true); anisotropic Z scale keeps circularity, updates depth, and demotes STEP to MeshFit
        inst->set_scaling_factor(Vec3d(1.5, 0.8, 1.0));
        const Eigen::Matrix3d aniso_xy_lin = (inst->get_matrix_no_offset() * vol->get_matrix_no_offset()).linear();
        HT::extract_hole_entries(
            vol->mesh().its, aniso_xy_lin,
            ED::effective_datum(vol->engineering_datum, vol->mesh().its), nullptr, {}, &aniso);
        require(aniso, "R4: anisotropic XY scale flagged");

        inst->set_scaling_factor(Vec3d(1.0, 1.0, 1.5));
        const Eigen::Matrix3d aniso_z_lin = (inst->get_matrix_no_offset() * vol->get_matrix_no_offset()).linear();
        const auto aniso_entries = HT::extract_hole_entries(
            vol->mesh().its, aniso_z_lin,
            ED::effective_datum(vol->engineering_datum, vol->mesh().its), nullptr, {}, &aniso);
        require(aniso && aniso_entries.size() == 2 &&
                near(aniso_entries.front().total_depth, 9.0, 0.02) &&
                aniso_entries.front().provenance.kind == GR::ProvenanceKind::MeshFit,
                "R4: anisotropic Z scale flagged, updates depth, and uses MeshFit");
        inst->set_scaling_factor(Vec3d(1.0, 1.0, 1.0));

        // 3MF save + reload round-trip
        DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config();
        require(store_3mf(custom_3mf.string().c_str(), &m, &cfg, false), "R4: store custom 3mf");
        Model reloaded;
        ConfigSubstitutionContext subs(ForwardCompatibilitySubstitutionRule::Disable);
        boost::optional<Semver> ver;
        require(load_3mf(custom_3mf.string().c_str(), cfg, subs, &reloaded, false, ver), "R4: load custom 3mf");
        const auto *rvol = reloaded.objects.front()->volumes.front();
        require(rvol->engineering_datum.is_custom &&
                rvol->engineering_datum.origin.isApprox(vol->engineering_datum.origin, 1e-9) &&
                rvol->engineering_datum.x_axis.isApprox(vol->engineering_datum.x_axis, 1e-9) &&
                rvol->engineering_datum.z_axis.isApprox(vol->engineering_datum.z_axis, 1e-9) &&
                rvol->engineering_datum.origin_source == ED::DatumOriginSource::HoleCenter,
                "R4: 3MF round-trip restores custom engineering datum");

        // Legacy 3MF without engineering_datum or hole_id_map loads cleanly
        Model m_leg;
        ModelObject *lobj = m_leg.add_object("legacy", "legacy.stl", TriangleMesh(plate));
        lobj->add_instance();
        require(store_3mf(legacy_3mf.string().c_str(), &m_leg, &cfg, false), "R4: store legacy 3mf");
        Model m_leg_loaded;
        require(load_3mf(legacy_3mf.string().c_str(), cfg, subs, &m_leg_loaded, false, ver), "R4: load legacy 3mf");
        const auto *lvol = m_leg_loaded.objects.front()->volumes.front();
        require(!lvol->engineering_datum.is_custom && lvol->hole_map.empty(),
                "R4: legacy 3MF without datum/hole_map loads cleanly");

        // ModelObject::bake_xy_rotation_into_meshes updates custom datum
        inst->set_rotation(Vec3d(0., 0., 0.5 * kPi));
        obj->bake_xy_rotation_into_meshes(0);
        require(vol->engineering_datum.is_custom &&
                vol->engineering_datum.x_axis.isApprox(Vec3d(0., 1., 0.), 1e-6),
                "R4: bake_xy_rotation_into_meshes transforms custom engineering_datum");
    }

    std::cout << "  [2] EngineeringDatum PASSED\n";
}

// ----------------------------------------------------------------------------
// 3. Mandatory 12-Hole Reload / Remesh Regression Test (R5 / R6)
// ----------------------------------------------------------------------------
void test_twelve_hole_reload_remesh_regression(const fs::path &tmp_dir)
{
    using namespace Slic3r;

    // 4 x 4 grid of 20x20x6 cells => [0, 80] x [0, 80] x [0, 6]
    // Cells 0..11: 12 identical-diameter Ø4.0 mm perpendicular holes (r=2.0)
    // Cell 12: 1 tilted Ø4.0 mm hole (15 deg tilt => A1, excluded from H# 2D table)
    // Cells 13..15: spare solid cells (cell 14 will receive a new Ø4.0 mm hole on reload)
    const auto make_base_cells = []() {
        std::vector<CellHoleSpec> cells(16);
        for (int i = 0; i < 12; ++i) {
            const int ix = i % 4, iy = i / 4;
            cells[size_t(i)] = {true, ix * 20. + 10., iy * 20. + 10., 2.0, 0.0, 32};
        }
        // Cell 12 (ix=0, iy=3): 15 deg tilted hole
        cells[12] = {true, 10., 70., 2.0, 15.0, 32};
        return cells;
    };

    const indexed_triangle_set its_v1 = make_grid_plate(4, 4, 20., 20., 6., make_base_cells());
    {
        TriangleMesh tm(its_v1);
        require(tm.stats().manifold() && tm.stats().open_edges == 0,
                "R5/R6: 12+1 hole v1 plate must be closed manifold");
    }

    ED::VolumeDatum datum = ED::effective_datum(ED::VolumeDatum{}, its_v1);
    const auto det_v1 = HT::extract_hole_entries(its_v1, Eigen::Matrix3d::Identity(), datum);
    require(det_v1.size() == 13, "R5/R6: expected 12 perpendicular + 1 tilted = 13 holes, got " + std::to_string(det_v1.size()));

    HT::VolumeHoleMap map;
    const uint64_t sig_v1 = ViewTransparency::mesh_signature(its_v1);
    const auto tbl_v1 = HT::reconcile_hole_map(map, det_v1, sig_v1);
    require(tbl_v1.size() == 13 && map.next_h_ordinal == 13 && map.next_a_ordinal == 2,
            "R5/R6: initial map assigns H1..H12 and A1");

    int h_count = 0, a_count = 0;
    for (const auto &e : tbl_v1) {
        if (!e.is_tilted) {
            require(e.id.size() >= 2 && e.id[0] == 'H' && e.tilt_deg <= 2.0, "R5: H# perpendicular");
            ++h_count;
        } else {
            require(e.id == "A1" && std::abs(e.tilt_deg - 15.0) < 0.5,
                    "R5: tilted hole A1 separated with explicit ~15 deg tilt");
            ++a_count;
        }
        require(e.status == HT::HoleChangeStatus::Normal, "R5/R6: initial status Normal");
    }
    require(h_count == 12 && a_count == 1, "R5: 12 H# + 1 A#");

    // Step A: Edit 4 mounting holes (resize H1, H4, H7, H10 from Ø4.0 -> Ø4.5 mm via remesh/edit)
    std::vector<std::pair<double, double>> edited_xy;
    std::vector<std::string> edited_ids;
    {
        std::vector<CellHoleSpec> cells_edited = make_base_cells();
        // Pick 4 specific perpendicular holes by cell index (0, 3, 6, 9) and look up their assigned IDs
        for (int ci : {0, 3, 6, 9}) {
            const double hx = (ci % 4) * 20. + 10.;
            const double hy = (ci / 4) * 20. + 10.;
            const auto *orig = find_near_local(tbl_v1, hx, hy);
            require(orig != nullptr, "R6: locate mounting hole before edit");
            edited_xy.emplace_back(hx, hy);
            edited_ids.push_back(orig->id);
            cells_edited[size_t(ci)].radius = 2.25; // Ø4.50 mm
        }
        const indexed_triangle_set its_edited = make_grid_plate(4, 4, 20., 20., 6., cells_edited);
        const uint64_t sig_ed = ViewTransparency::mesh_signature(its_edited);
        const auto det_ed = HT::extract_hole_entries(its_edited, Eigen::Matrix3d::Identity(), datum);
        const auto tbl_ed = HT::reconcile_hole_map(map, det_ed, sig_ed);
        require(tbl_ed.size() == 13 && map.next_h_ordinal == 13 && map.next_a_ordinal == 2,
                "R6: editing 4 holes must retain H1..H12 without consuming ordinals");
        int mod_count = 0;
        for (const auto &id : edited_ids) {
            const auto *e = find_by_id(tbl_ed, id);
            require(e && e->status == HT::HoleChangeStatus::Modified && near(e->primary_diameter, 4.5, 0.02),
                    "R6: edited hole " + id + " keeps ID and is marked Modified");
            ++mod_count;
        }
        require(mod_count == 4, "R6: 4 edited holes marked Modified");

        // Idempotent re-query with same topology sig must preserve Modified status!
        const auto tbl_idem = HT::reconcile_hole_map(map, det_ed, sig_ed, {}, /*force=*/false);
        for (const auto &id : edited_ids) {
            const auto *e = find_by_id(tbl_idem, id);
            require(e && e->status == HT::HoleChangeStatus::Modified,
                    "R6: idempotent re-extraction must NOT wipe Modified status");
        }
    }

    // Step B: Reload where 1 hole (cell 2) is deleted and 1 new same-diameter (Ø4.0 mm) hole is added in cell 14!
    std::string deleted_id;
    {
        const double del_x = 2 * 20. + 10.;
        const double del_y = 0 * 20. + 10.;
        const auto *del_entry = find_near_local(tbl_v1, del_x, del_y);
        require(del_entry != nullptr, "R6: locate hole to delete");
        deleted_id = del_entry->id;

        std::vector<CellHoleSpec> cells_reload = make_base_cells();
        for (int ci : {0, 3, 6, 9})
            cells_reload[size_t(ci)].radius = 2.25; // keep edited holes at Ø4.50
        cells_reload[2].has_hole = false;          // delete hole in cell 2
        cells_reload[14] = {true, 2 * 20. + 10., 3 * 20. + 10., 2.0, 0.0, 32}; // new Ø4.0 mm hole in cell 14!

        const indexed_triangle_set its_rel = make_grid_plate(4, 4, 20., 20., 6., cells_reload);
        const uint64_t sig_rel = ViewTransparency::mesh_signature(its_rel);
        const auto det_rel = HT::extract_hole_entries(its_rel, Eigen::Matrix3d::Identity(), datum);
        require(det_rel.size() == 13, "R6: 11 kept + 1 added + 1 tilted = 13 live holes");
        const auto tbl_rel = HT::reconcile_hole_map(map, det_rel, sig_rel, {}, true);

        // Must have 13 live + 1 Missing ghost = 14 rows; deleted_id is Missing; new hole gets H13 (NO backfill!)
        require(tbl_rel.size() == 14, "R6: 13 live + 1 Missing ghost row");
        require(map.next_h_ordinal == 14, "R6: next_h_ordinal advances to 14 after H13");

        const auto *missing_row = find_by_id(tbl_rel, deleted_id);
        require(missing_row && missing_row->status == HT::HoleChangeStatus::Missing && missing_row->pick_wall_face == -1,
                "R6: deleted hole shows Missing with pick_wall_face=-1");

        const auto *added_row = find_by_id(tbl_rel, "H13");
        require(added_row && added_row->status == HT::HoleChangeStatus::Added &&
                near(added_row->primary_diameter, 4.0, 0.02) &&
                std::hypot(added_row->local_center.x() - 50., added_row->local_center.y() - 70.) < 0.1,
                "R6: new same-diameter hole receives H13 (Added), never backfills deleted " + deleted_id);

        const auto *a1_row = find_by_id(tbl_rel, "A1");
        require(a1_row && a1_row->is_tilted && a1_row->status == HT::HoleChangeStatus::Normal,
                "R6: tilted A1 keeps ID across reload");

        // Idempotent re-query preserves Missing & Added
        const auto tbl_idem2 = HT::reconcile_hole_map(map, det_rel, sig_rel, {}, false);
        require(find_by_id(tbl_idem2, deleted_id)->status == HT::HoleChangeStatus::Missing &&
                find_by_id(tbl_idem2, "H13")->status == HT::HoleChangeStatus::Added,
                "R6: idempotent re-query preserves Missing and Added");

        // Rigid bed translation/rotation leaves all datum XY coordinates invariant (< 1e-6 mm)
        Transform3d bed_pose = Transform3d::Identity();
        bed_pose.translate(Vec3d(180., -90., 0.));
        bed_pose.rotate(Eigen::AngleAxisd(1.1, Vec3d::UnitZ()));
        const auto det_rig = HT::extract_hole_entries(its_rel, bed_pose.linear(), datum);
        const auto tbl_rig = HT::reconcile_hole_map(map, det_rig, sig_rel, {}, false);
        require(tbl_rig.size() == tbl_rel.size(), "R6: rigid pose same entry count");
        for (const auto &e : tbl_rel) {
            if (e.status == HT::HoleChangeStatus::Missing)
                continue;
            const auto *er = find_by_id(tbl_rig, e.id);
            require(er && (er->datum_pos.head<2>() - e.datum_pos.head<2>()).norm() < 1e-6,
                    "R6: rigid pose keeps datum XY invariant (< 1e-6 mm) for " + e.id);
        }

        // UTF-8 CSV export schema & headers check
        const std::string csv = HT::format_csv_utf8(tbl_rel);
        require(csv.rfind("ID,Group,DatumX_mm,DatumY_mm,DatumZ_mm,TiltDeg,Type,Diameter_mm,Depth_mm,Stages,Provenance,Residual_mm,Status,EndCondition,", 0) == 0,
                "R5: UTF-8 CSV header schema");
        require(csv.find("H13,Perpendicular,") != std::string::npos &&
                csv.find(",Added,Through,") != std::string::npos &&
                csv.find(",Missing,,,,,,,") != std::string::npos &&
                csv.find("A1,Tilted,") != std::string::npos,
                "R5: UTF-8 CSV contains H13 Added, Missing, and A1 Tilted rows");

        // 3MF round-trip of VolumeHoleMap + hostile decode rejection
        Model m_save;
        ModelObject *sobj = m_save.add_object("hole_map_part", "hole_map_part.stl", TriangleMesh(its_rel));
        sobj->add_instance();
        sobj->volumes.front()->engineering_datum = datum;
        sobj->volumes.front()->hole_map = map;
        const fs::path hole_3mf = tmp_dir / "hole_map_roundtrip.3mf";
        DynamicPrintConfig cfg = DynamicPrintConfig::full_print_config();
        require(store_3mf(hole_3mf.string().c_str(), &m_save, &cfg, false), "R6: store_3mf with VolumeHoleMap");

        Model m_load;
        ConfigSubstitutionContext subs(ForwardCompatibilitySubstitutionRule::Disable);
        boost::optional<Semver> ver;
        require(load_3mf(hole_3mf.string().c_str(), cfg, subs, &m_load, false, ver), "R6: load_3mf with VolumeHoleMap");
        const auto &lmap = m_load.objects.front()->volumes.front()->hole_map;
        require(lmap.next_h_ordinal == map.next_h_ordinal &&
                lmap.next_a_ordinal == map.next_a_ordinal &&
                lmap.records.size() == map.records.size(),
                "R6: 3MF round-trip preserves VolumeHoleMap records & ordinals");

        HT::VolumeHoleMap bad_map;
        require(!HT::VolumeHoleMap::decode_3mf("", bad_map), "R6: reject empty hole map");
        require(!HT::VolumeHoleMap::decode_3mf("v99 2 1 0 0", bad_map), "R6: reject bad version");
        require(!HT::VolumeHoleMap::decode_3mf("v1 1 1 0 1 h4831 0 1 0 0 0 0 0 1 -3 3 4 6 0 0", bad_map),
                "R6: reject ordinal >= next_h_ordinal");
    }

    // Step C: Ambiguous remesh (close candidate tie within tol_perp) -> flagged NeedsReview without consuming ordinals
    {
        HT::VolumeHoleMap amb_map;
        HT::HoleEntry h_orig;
        h_orig.id               = "H1";
        h_orig.local_center     = Vec3d(10., 10., 3.);
        h_orig.local_axis       = Vec3d::UnitZ();
        h_orig.axial_min        = -3.;
        h_orig.axial_max        = 3.;
        h_orig.primary_diameter = 4.0;
        h_orig.total_depth      = 6.0;
        HT::reconcile_hole_map(amb_map, {h_orig}, 100ull);
        require(amb_map.next_h_ordinal == 2, "R6: baseline amb_map next_h_ordinal == 2");

        // Two equally close candidates at ±0.12 mm (< tol_perp = 0.40 mm) around (10, 10)
        HT::HoleEntry c1 = h_orig;
        c1.id.clear();
        c1.local_center = Vec3d(9.88, 10., 3.);
        HT::HoleEntry c2 = h_orig;
        c2.id.clear();
        c2.local_center = Vec3d(10.12, 10., 3.);

        // 1 -> 2 ambiguous split ("H1?" on both, NeedsReview), preserved across force=false idempotent re-query
        const uint32_t ord_before = amb_map.next_h_ordinal;
        const auto res = HT::reconcile_hole_map(amb_map, {c1, c2}, 200ull, {}, true);
        require(res.size() == 2 &&
                res[0].status == HT::HoleChangeStatus::NeedsReview &&
                res[1].status == HT::HoleChangeStatus::NeedsReview &&
                res[0].id == "H1?" && res[1].id == "H1?" &&
                amb_map.next_h_ordinal == ord_before &&
                amb_map.records.front().status == HT::HoleChangeStatus::NeedsReview,
                "R6: 1->2 ambiguous candidate tie flags NeedsReview ('H1?') without guessing or consuming ordinals");

        const auto res_idem = HT::reconcile_hole_map(amb_map, {c1, c2}, 200ull, {}, false);
        require(res_idem.size() == 2 &&
                res_idem[0].status == HT::HoleChangeStatus::NeedsReview &&
                res_idem[1].status == HT::HoleChangeStatus::NeedsReview &&
                res_idem[0].id == "H1?" && res_idem[1].id == "H1?" &&
                amb_map.next_h_ordinal == ord_before,
                "R6: idempotent force=false preserves 1->2 NeedsReview ('H1?') on both candidates without advancing ordinal");
    }

    // Step D: 2 -> 1 ambiguous merge ("H1/H2?", NeedsReview), preserved across force=false idempotent re-query
    {
        HT::VolumeHoleMap merge_map;
        HT::HoleEntry h1;
        h1.id               = "H1";
        h1.local_center     = Vec3d(9.88, 10., 3.);
        h1.local_axis       = Vec3d::UnitZ();
        h1.axial_min        = -3.;
        h1.axial_max        = 3.;
        h1.primary_diameter = 4.0;
        h1.total_depth      = 6.0;
        HT::HoleEntry h2 = h1;
        h2.id           = "H2";
        h2.local_center = Vec3d(10.12, 10., 3.);
        HT::reconcile_hole_map(merge_map, {h1, h2}, 300ull);
        require(merge_map.next_h_ordinal == 3, "R6: baseline merge_map next_h_ordinal == 3");

        HT::HoleEntry c_mid = h1;
        c_mid.id.clear();
        c_mid.local_center = Vec3d(10.0, 10., 3.);
        const uint32_t ord_before = merge_map.next_h_ordinal;
        const auto res_m = HT::reconcile_hole_map(merge_map, {c_mid}, 400ull, {}, true);
        require(res_m.size() == 1 &&
                res_m[0].status == HT::HoleChangeStatus::NeedsReview &&
                res_m[0].id == "H1/H2?" &&
                merge_map.next_h_ordinal == ord_before &&
                merge_map.records[0].status == HT::HoleChangeStatus::NeedsReview &&
                merge_map.records[1].status == HT::HoleChangeStatus::NeedsReview,
                "R6: 2->1 ambiguous merge flags NeedsReview ('H1/H2?') without consuming ordinals");

        const auto res_m_idem = HT::reconcile_hole_map(merge_map, {c_mid}, 400ull, {}, false);
        require(res_m_idem.size() == 1 &&
                res_m_idem[0].status == HT::HoleChangeStatus::NeedsReview &&
                res_m_idem[0].id == "H1/H2?" &&
                merge_map.next_h_ordinal == ord_before,
                "R6: idempotent force=false preserves 2->1 NeedsReview ('H1/H2?') without advancing ordinal or dropping IDs");
    }

    std::cout << "  [3] Mandatory 12-Hole Reload/Remesh Regression PASSED\n";
}

// ----------------------------------------------------------------------------
// 4. Direct-Pick Miss Diagnostics (R2)
// ----------------------------------------------------------------------------
void test_direct_pick_miss_diagnostics()
{
    using namespace Slic3r;
    using Reason = GR::PickMissReason;

    // 4a. InsufficientTessellation: coarse 12-seg hole (< 24 segs) without STEP topology
    {
        const indexed_triangle_set coarse_plate = make_grid_plate(1, 1, 20., 20., 6., {
            {true, 10., 10., 3.0, 0., 12}
        });
        Measure::Measuring meas(coarse_plate);
        // Find a facet on the 12-seg bore wall
        int bore_face = -1;
        Vec3d bore_pt = Vec3d::Zero();
        for (size_t f = 0; f < coarse_plate.indices.size(); ++f) {
            const auto &t = coarse_plate.indices[f];
            const Vec3d p0 = coarse_plate.vertices[t[0]].cast<double>();
            const Vec3d p1 = coarse_plate.vertices[t[1]].cast<double>();
            const Vec3d p2 = coarse_plate.vertices[t[2]].cast<double>();
            const Vec3d c = (p0 + p1 + p2) / 3.0;
            const Vec3d n = (p1 - p0).cross(p2 - p0).normalized();
            if (std::abs(n.z()) < 0.1 && std::hypot(c.x() - 10., c.y() - 10.) < 3.2) {
                bore_face = int(f);
                bore_pt = c;
                break;
            }
        }
        require(bore_face >= 0, "R2: locate 12-seg bore facet");
        const auto feat = meas.get_feature(size_t(bore_face), bore_pt);
        require(!feat || feat->get_type() != Measure::SurfaceFeatureType::Circle,
                "R2: 12-seg coarse bore must not auto-detect as Circle");
        const auto diag = meas.diagnose_pick_miss(size_t(bore_face), bore_pt, /*want_circle=*/true);
        require(diag.reason == Reason::InsufficientTessellation && diag.min_segment_count == 12,
                "R2: diagnose_pick_miss reports InsufficientTessellation (12 segs < 24)");
    }

    // 4b. AmbiguousCandidates: narrow slot (0.10 mm wide) on top of a box -> 2 close parallel edges
    {
        indexed_triangle_set narrow_strip;
        narrow_strip.vertices = {
            {0.f, 0.f, 0.f}, {10.f, 0.f, 0.f}, {10.f, 0.10f, 0.f}, {0.f, 0.10f, 0.f},
            {0.f, 0.f, 5.f}, {10.f, 0.f, 5.f}, {10.f, 0.10f, 5.f}, {0.f, 0.10f, 5.f}
        };
        narrow_strip.indices = {
            {0, 2, 1}, {0, 3, 2},
            {4, 5, 6}, {4, 6, 7},
            {0, 1, 5}, {0, 5, 4},
            {1, 2, 6}, {1, 6, 5},
            {2, 3, 7}, {2, 7, 6},
            {3, 0, 4}, {3, 4, 7}
        };
        Measure::Measuring meas(narrow_strip);
        const auto diag = meas.diagnose_pick_miss(2, Vec3d(5.0, 0.05, 5.0), /*want_circle=*/false);
        require(diag.reason == Reason::AmbiguousCandidates && diag.candidate_count >= 2,
                "R2: diagnose_pick_miss reports AmbiguousCandidates near close parallel edges");
    }

    // 4c. UnsupportedGeometry: center of a large flat face far from any edge or circle
    {
        indexed_triangle_set box;
        box.vertices = {
            {0.f, 0.f, 0.f}, {40.f, 0.f, 0.f}, {40.f, 40.f, 0.f}, {0.f, 40.f, 0.f},
            {0.f, 0.f, 10.f}, {40.f, 0.f, 10.f}, {40.f, 40.f, 10.f}, {0.f, 40.f, 10.f}
        };
        box.indices = {
            {0, 2, 1}, {0, 3, 2},
            {4, 5, 6}, {4, 6, 7},
            {0, 1, 5}, {0, 5, 4},
            {1, 2, 6}, {1, 6, 5},
            {2, 3, 7}, {2, 7, 6},
            {3, 0, 4}, {3, 4, 7}
        };
        Measure::Measuring meas(box);
        const auto diag_c = meas.diagnose_pick_miss(2, Vec3d(20.0, 20.0, 10.0), /*want_circle=*/true);
        const auto diag_e = meas.diagnose_pick_miss(2, Vec3d(20.0, 20.0, 10.0), /*want_circle=*/false);
        require(diag_c.reason == Reason::UnsupportedGeometry && diag_e.reason == Reason::UnsupportedGeometry,
                "R2: flat face interior reports UnsupportedGeometry");
    }

    std::cout << "  [4] Direct-Pick Miss Diagnostics PASSED\n";
}

} // namespace

int main()
{
    try {
        const fs::path tmp_dir = fs::temp_directory_path() / "prusaslicer_hole_manager_datum_tests";
        std::error_code ec;
        fs::remove_all(tmp_dir, ec);
        fs::create_directories(tmp_dir, ec);

        test_geometry_recognition_and_cache();
        test_engineering_datum(tmp_dir);
        test_twelve_hole_reload_remesh_regression(tmp_dir);
        test_direct_pick_miss_diagnostics();

        fs::remove_all(tmp_dir, ec);
        std::cout << "All hole_manager_datum_tests passed!\n";
        return 0;
    } catch (const std::exception &ex) {
        std::cerr << ex.what() << '\n';
        return 1;
    }
}
