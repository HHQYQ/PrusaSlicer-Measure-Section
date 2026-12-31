///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "GeometryRecognition.hpp"
#include "StepTopology.hpp"

#include <Eigen/Eigenvalues>
#include <Eigen/LU>
#include <Eigen/SVD>

#include <algorithm>
#include <cmath>
#include <limits>

namespace Slic3r::GeometryRecognition {

namespace {
constexpr double kPlaneAngleCos = 0.999962; // cos(0.5 deg)
} // namespace

bool build_metric_frame(
    const indexed_triangle_set &mesh,
    const Eigen::Matrix3d      &linear,
    MetricFrame                &out)
{
    if (mesh.vertices.empty() || mesh.indices.empty() || !linear.allFinite() || linear.determinant() == 0.)
        return false;

    out.local_origin = mesh.vertices.front().cast<double>();
    const Eigen::Matrix3d gram = linear.transpose() * linear;
    if (!gram.allFinite())
        return false;

    Eigen::Matrix3d metric = gram.diagonal().cwiseSqrt().asDiagonal();
    const Eigen::Matrix3d diagonal = gram.diagonal().asDiagonal();
    if ((gram - diagonal).norm() > 32. * std::numeric_limits<double>::epsilon() * diagonal.norm()) {
        const Eigen::JacobiSVD<Eigen::Matrix3d> svd(linear, Eigen::ComputeFullV);
        metric = svd.matrixV() * svd.singularValues().asDiagonal() * svd.matrixV().transpose();
    }
    const Eigen::Matrix3d inv = metric.inverse();
    if (!metric.allFinite() || !inv.allFinite())
        return false;

    out.to_work   = metric;
    out.from_work = inv;
    out.mirrored  = linear.determinant() < 0.;

    Vec3d lower = Vec3d::Zero(), upper = Vec3d::Zero();
    for (const stl_vertex &v : mesh.vertices) {
        const Vec3d p = metric * (v.cast<double>() - out.local_origin);
        if (!p.allFinite())
            return false;
        lower = lower.cwiseMin(p);
        upper = upper.cwiseMax(p);
    }
    out.tolerance = std::max(1e-5, (upper - lower).norm() * 8. * std::numeric_limits<float>::epsilon());
    return std::isfinite(out.tolerance);
}

AnalysisCacheKey make_analysis_cache_key(
    uint64_t                    topo_sig,
    const indexed_triangle_set &mesh,
    const Eigen::Matrix3d      &linear,
    const StepTopology         *step_topo)
{
    AnalysisCacheKey key;
    key.topo_sig     = topo_sig;
    key.vertex_count = mesh.vertices.size();
    key.facet_count  = mesh.indices.size();

    const Eigen::Matrix3d gram = linear.transpose() * linear;
    auto q = [](double v) {
        if (!std::isfinite(v))
            return 0.;
        const double r = std::round(v * 1e9) * 1e-9;
        return r == 0. ? 0. : r;
    };
    key.metric_sig = {
        q(gram(0, 0)), q(gram(0, 1)), q(gram(0, 2)),
        q(gram(1, 1)), q(gram(1, 2)), q(gram(2, 2)),
        linear.determinant() < 0. ? -1. : 1.
    };
    if (step_topo && step_topo->matches_mesh(mesh))
        key.step_sig = step_topo->mesh_topology_sig;
    return key;
}

bool build_manifold_topology(
    const std::vector<Vec3d>                       &vertices,
    const std::vector<stl_triangle_vertex_indices> &indices,
    std::vector<std::array<int, 3>>                &neighbors,
    std::vector<int>                               *incident_offsets,
    std::vector<int>                               *incident_data,
    int64_t                                        *euler,
    bool                                           *all_vertices_used)
{
    const int num_faces = int(indices.size());
    const int num_verts = int(vertices.size());
    if (num_faces < 4 || num_verts < 4)
        return false;

    std::vector<int> local_inc_offsets;
    std::vector<int> local_inc_data;
    std::vector<int> &inc_off = incident_offsets ? *incident_offsets : local_inc_offsets;
    std::vector<int> &inc_dat = incident_data ? *incident_data : local_inc_data;

    inc_off.assign(size_t(num_verts) + 1, 0);
    std::vector<int> bucket_offsets(size_t(num_verts) + 1, 0);
    for (int f = 0; f < num_faces; ++f) {
        const auto &v = indices[f];
        if (v[0] < 0 || v[1] < 0 || v[2] < 0 ||
            v[0] >= num_verts || v[1] >= num_verts || v[2] >= num_verts ||
            v[0] == v[1] || v[1] == v[2] || v[2] == v[0])
            return false;
        ++inc_off[v[0] + 1];
        ++inc_off[v[1] + 1];
        ++inc_off[v[2] + 1];
        ++bucket_offsets[std::min(v[0], v[1]) + 1];
        ++bucket_offsets[std::min(v[1], v[2]) + 1];
        ++bucket_offsets[std::min(v[2], v[0]) + 1];
    }

    int64_t used_vertices = 0;
    for (int i = 1; i <= num_verts; ++i) {
        if (inc_off[i] > 0)
            ++used_vertices;
        inc_off[i] += inc_off[i - 1];
        bucket_offsets[i] += bucket_offsets[i - 1];
    }
    if (all_vertices_used)
        *all_vertices_used = (used_vertices == num_verts);

    struct HalfEdgeEntry {
        int     hi;
        int     face;
        uint8_t slot;
        uint8_t forward;
    };
    inc_dat.resize(size_t(num_faces) * 3);
    std::vector<HalfEdgeEntry> buckets(size_t(num_faces) * 3);
    std::vector<int> inc_cursor = inc_off;
    std::vector<int> bkt_cursor = bucket_offsets;
    for (int f = 0; f < num_faces; ++f) {
        const auto &v = indices[f];
        for (int i = 0; i < 3; ++i) {
            const int a = v[i], b = v[(i + 1) % 3];
            inc_dat[inc_cursor[a]++] = f;
            const int lo = std::min(a, b), hi = std::max(a, b);
            buckets[bkt_cursor[lo]++] = {hi, f, uint8_t(i), uint8_t(a == lo)};
        }
    }

    neighbors.assign(num_faces, {{-1, -1, -1}});
    int64_t num_edges = 0;
    for (int u = 0; u < num_verts; ++u) {
        const int begin = bucket_offsets[u], end = bucket_offsets[u + 1];
        const int count = end - begin;
        if (count == 0)
            continue;
        if ((count & 1) != 0)
            return false;
        HalfEdgeEntry *span = buckets.data() + begin;
        if (count <= 24) {
            for (int i = 0; i < count; ++i) {
                if (span[i].hi < 0)
                    continue;
                int match = -1;
                for (int j = i + 1; j < count; ++j) {
                    if (span[j].hi == span[i].hi) {
                        if (match >= 0 || span[j].forward == span[i].forward)
                            return false;
                        match = j;
                    }
                }
                if (match < 0)
                    return false;
                neighbors[span[i].face][span[i].slot] = span[match].face;
                neighbors[span[match].face][span[match].slot] = span[i].face;
                span[match].hi = -1;
                ++num_edges;
            }
        } else {
            std::sort(span, span + count, [](const HalfEdgeEntry &x, const HalfEdgeEntry &y) { return x.hi < y.hi; });
            for (int i = 0; i < count; i += 2) {
                if (span[i].hi != span[i + 1].hi || span[i].forward == span[i + 1].forward ||
                    (i + 2 < count && span[i + 2].hi == span[i].hi))
                    return false;
                neighbors[span[i].face][span[i].slot] = span[i + 1].face;
                neighbors[span[i + 1].face][span[i + 1].slot] = span[i].face;
                ++num_edges;
            }
        }
    }

    std::vector<int> queue;
    queue.reserve(num_faces);
    queue.push_back(0);
    std::vector<uint8_t> seen(num_faces, 0);
    seen[0] = 1;
    for (size_t i = 0; i < queue.size(); ++i)
        for (int next : neighbors[queue[i]])
            if (!seen[next]) {
                seen[next] = 1;
                queue.push_back(next);
            }
    if (int(queue.size()) != num_faces)
        return false;

    for (int vertex = 0; vertex < num_verts; ++vertex) {
        const int fbegin = inc_off[vertex];
        const int fend   = inc_off[vertex + 1];
        const size_t fcount = size_t(fend - fbegin);
        if (fcount == 0)
            continue;
        const int start_face = inc_dat[fbegin];
        int cur = start_face;
        size_t steps = 0;
        do {
            const auto &f = indices[cur];
            const int slot = f[0] == vertex ? 2 : (f[1] == vertex ? 0 : 1);
            cur = neighbors[cur][slot];
            ++steps;
        } while (cur != start_face && steps <= fcount);
        if (cur != start_face || steps != fcount)
            return false;
    }

    if (euler)
        *euler = used_vertices - num_edges + int64_t(num_faces);
    return true;
}

bool group_planar_patches(
    const std::vector<Vec3d>                       &vertices,
    const std::vector<stl_triangle_vertex_indices> &indices,
    const std::vector<std::array<int, 3>>          &neighbors,
    double                                          tolerance,
    const StepTopology                             *step_topo,
    PlanarPatchGroup                               &out,
    const std::function<bool()>                    &cancelled)
{
    out.patch_normals.clear();
    out.face_patch.assign(indices.size(), -1);
    out.face_neighbors = neighbors;

    std::vector<Vec3d> normals;
    normals.reserve(indices.size());
    for (const auto &f : indices) {
        const Vec3d cross = (vertices[f[1]] - vertices[f[0]]).cross(vertices[f[2]] - vertices[f[0]]);
        if (!cross.allFinite() || cross.squaredNorm() == 0.)
            return false;
        normals.push_back(cross.normalized());
    }

    std::vector<int> queue;
    for (int f = 0; f < int(indices.size()); ++f) {
        if (out.face_patch[f] != -1)
            continue;
        if (cancelled && cancelled())
            return false;

        const int patch = int(out.patch_normals.size());
        const Vec3d &normal = normals[f];
        const Vec3d &origin = vertices[indices[f][0]];
        const uint32_t seed_fid = step_topo ? step_topo->face_id_for_triangle(size_t(f)) : kInvalidStepFaceId;
        const OCCTFaceTopology *seed_ft = step_topo ? step_topo->face_for_triangle(size_t(f)) : nullptr;

        Vec3d patch_normal = normal;
        if (seed_ft && seed_ft->kind == OCCTSurfaceKind::Plane) {
            const Vec3d cad_n(seed_ft->axis[0], seed_ft->axis[1], seed_ft->axis[2]);
            if (cad_n.norm() > 1e-12 && cad_n.normalized().dot(normal) > 0.99)
                patch_normal = cad_n.normalized();
        }
        out.patch_normals.push_back(patch_normal);
        queue.assign(1, f);
        out.face_patch[f] = patch;

        for (size_t i = 0; i < queue.size(); ++i) {
            for (int n : neighbors[queue[i]]) {
                if (n < 0 || out.face_patch[n] != -1 || normals[n].dot(normal) < kPlaneAngleCos)
                    continue;
                if (step_topo) {
                    const uint32_t nb_fid = step_topo->face_id_for_triangle(size_t(n));
                    const OCCTFaceTopology *nb_ft = step_topo->face_for_triangle(size_t(n));
                    const bool seed_is_plane = seed_ft && seed_ft->kind == OCCTSurfaceKind::Plane;
                    const bool nb_is_plane   = nb_ft && nb_ft->kind == OCCTSurfaceKind::Plane;
                    if (seed_is_plane != nb_is_plane)
                        continue;
                    if (seed_is_plane && nb_is_plane && seed_fid != nb_fid)
                        continue;
                    const bool seed_is_curved = seed_ft && (seed_ft->kind == OCCTSurfaceKind::Cylinder || seed_ft->kind == OCCTSurfaceKind::Cone);
                    const bool nb_is_curved   = nb_ft && (nb_ft->kind == OCCTSurfaceKind::Cylinder || nb_ft->kind == OCCTSurfaceKind::Cone);
                    if (seed_is_plane && nb_is_curved)
                        continue;
                    if (seed_is_curved && nb_is_plane)
                        continue;
                }
                const auto &ids = indices[n];
                if (std::abs(normal.dot(vertices[ids[0]] - origin)) <= tolerance &&
                    std::abs(normal.dot(vertices[ids[1]] - origin)) <= tolerance &&
                    std::abs(normal.dot(vertices[ids[2]] - origin)) <= tolerance) {
                    out.face_patch[n] = patch;
                    queue.push_back(n);
                }
            }
        }
    }
    return true;
}

std::vector<Vec3d> extract_loop_corners(
    const std::vector<Vec3d> &points,
    double                    dimless_sin_eps)
{
    const size_t n = points.size();
    if (n < 3)
        return points;
    std::vector<Vec3d> corners;
    corners.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const Vec3d &p    = points[i];
        const Vec3d &prev = points[(i + n - 1) % n];
        const Vec3d &next = points[(i + 1) % n];
        const Vec3d u = p - prev;
        const Vec3d v = next - p;
        const double u_len = u.norm();
        const double v_len = v.norm();
        if (u_len <= 1e-12 || v_len <= 1e-12)
            continue;
        if (u.dot(v) <= 0. || u.cross(v).norm() > dimless_sin_eps * u_len * v_len)
            corners.push_back(p);
    }
    return corners;
}

std::vector<int> extract_loop_corner_indices(
    const std::vector<int>   &loop_vertex_indices,
    const std::vector<Vec3d> &vertices,
    double                    dimless_sin_eps)
{
    const size_t n = loop_vertex_indices.size();
    if (n < 3)
        return loop_vertex_indices;
    std::vector<int> corners;
    corners.reserve(n);
    for (size_t i = 0; i < n; ++i) {
        const int    vi   = loop_vertex_indices[i];
        const Vec3d &p    = vertices[size_t(vi)];
        const Vec3d &prev = vertices[size_t(loop_vertex_indices[(i + n - 1) % n])];
        const Vec3d &next = vertices[size_t(loop_vertex_indices[(i + 1) % n])];
        const Vec3d u = p - prev;
        const Vec3d v = next - p;
        const double u_len = u.norm();
        const double v_len = v.norm();
        if (u_len <= 1e-12 || v_len <= 1e-12)
            continue;
        if (u.dot(v) <= 0. || u.cross(v).norm() > dimless_sin_eps * u_len * v_len)
            corners.push_back(vi);
    }
    return corners;
}

std::optional<CircleFitResult> fit_circle_pca_2d(
    const std::vector<Vec3d> &points,
    const Vec3d              *hint_normal)
{
    if (points.size() < 3)
        return std::nullopt;

    Vec3d centroid = Vec3d::Zero();
    for (const Vec3d &p : points) {
        if (!p.allFinite())
            return std::nullopt;
        centroid += p;
    }
    centroid /= double(points.size());

    Eigen::Matrix3d cov3 = Eigen::Matrix3d::Zero();
    for (const Vec3d &p : points) {
        const Vec3d d = p - centroid;
        cov3 += d * d.transpose();
    }
    Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> eig(cov3);
    if (eig.info() != Eigen::Success)
        return std::nullopt;

    Vec3d normal = Vec3d::UnitZ();
    Vec3d u      = Vec3d::UnitX();
    if (hint_normal && hint_normal->squaredNorm() > 1e-16) {
        normal = hint_normal->normalized();
        const Vec3d major = eig.eigenvectors().col(2);
        const Vec3d proj  = major - major.dot(normal) * normal;
        if (proj.norm() > 1e-9)
            u = proj.normalized();
        else
            u = normal.unitOrthogonal();
    } else {
        normal = eig.eigenvectors().col(0).normalized();
        if (points.size() >= 3) {
            const Vec3d ref_normal = (points.back() - points.front()).cross(points[points.size() / 2] - points.front());
            if (ref_normal.norm() > 1e-12 && normal.dot(ref_normal) < 0.)
                normal = -normal;
        }
        u = eig.eigenvectors().col(2).normalized();
    }
    const Vec3d v = normal.cross(u).normalized();

    std::vector<Vec2d> pts2;
    pts2.reserve(points.size());
    Eigen::Matrix2d cov2 = Eigen::Matrix2d::Zero();
    Vec2d rhs = Vec2d::Zero();
    for (const Vec3d &p : points) {
        const Vec3d d = p - centroid;
        const Vec2d q(d.dot(u), d.dot(v));
        pts2.push_back(q);
        cov2 += q * q.transpose();
        rhs += q.squaredNorm() * q;
    }

    const double trace = cov2.trace();
    if (!std::isfinite(trace) || trace <= 0. || cov2.determinant() <= 1e-12 * trace * trace)
        return std::nullopt;

    Vec2d c = 0.5 * cov2.inverse() * rhs;
    double radius = 0.;
    for (const Vec2d &q : pts2)
        radius += (q - c).norm();
    radius /= double(pts2.size());
    if (!c.allFinite() || !std::isfinite(radius) || radius < 1e-5)
        return std::nullopt;

    auto sse = [&](const Vec2d &ctr, double rad) {
        double s = 0.;
        for (const Vec2d &q : pts2) {
            const double e = (q - ctr).norm() - rad;
            s += e * e;
        }
        return s;
    };

    double cur_sse = sse(c, radius);
    for (int iter = 0; iter < 8; ++iter) {
        Eigen::Matrix3d jtj = Eigen::Matrix3d::Zero();
        Eigen::Vector3d jtr = Eigen::Vector3d::Zero();
        bool valid = true;
        for (const Vec2d &q : pts2) {
            const Vec2d d = q - c;
            const double dist = d.norm();
            if (dist < 1e-9) {
                valid = false;
                break;
            }
            const Eigen::Vector3d j(-d.x() / dist, -d.y() / dist, -1.);
            const double r = dist - radius;
            jtj += j * j.transpose();
            jtr += j * r;
        }
        if (!valid || jtj.determinant() <= 1e-16)
            break;
        const Eigen::Vector3d step = jtj.ldlt().solve(-jtr);
        if (!step.allFinite() || step.norm() > 0.5 * radius)
            break;
        const Vec2d next_c = c + step.head<2>();
        const double next_r = radius + step.z();
        if (next_r < 1e-5)
            break;
        const double next_sse = sse(next_c, next_r);
        if (next_sse < cur_sse) {
            c = next_c;
            radius = next_r;
            cur_sse = next_sse;
            if (step.norm() < 1e-11)
                break;
        } else {
            break;
        }
    }

    CircleFitResult out;
    out.center = centroid + c.x() * u + c.y() * v;
    out.normal = normal;
    out.radius = radius;
    double max_res = 0., sq_sum = 0.;
    for (const Vec3d &p : points) {
        const Vec3d d = p - out.center;
        const double z = std::abs(d.dot(normal));
        const double r = std::abs((d - d.dot(normal) * normal).norm() - radius);
        const double err = std::max(z, r);
        max_res = std::max(max_res, err);
        sq_sum += err * err;
    }
    out.max_residual = max_res;
    out.rms_residual = std::sqrt(sq_sum / double(points.size()));
    return out;
}

} // namespace Slic3r::GeometryRecognition
