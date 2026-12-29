///|/ PrusaSlicer is released under the terms of the AGPLv3 or higher
#include "MeshEdgeFinishCutter.hpp"
#include "MeshFaceEdit.hpp"
#include "AABBTreeIndirect.hpp"

#include <CGAL/AABB_face_graph_triangle_primitive.h>
#include <CGAL/AABB_traits.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/Exact_predicates_exact_constructions_kernel.h>
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/connected_components.h>
#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Polygon_mesh_processing/intersection.h>
#include <CGAL/Polygon_mesh_processing/manifoldness.h>
#include <CGAL/Polygon_mesh_processing/measure.h>
#include <CGAL/Polygon_mesh_processing/orientation.h>
#include <CGAL/Polygon_mesh_processing/self_intersections.h>
#include <CGAL/Polygon_mesh_processing/shape_predicates.h>
#include <CGAL/Side_of_triangle_mesh.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/boost/graph/Euler_operations.h>
#include <CGAL/squared_distance_3.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <map>
#include <mutex>
#include <set>
#include <stdexcept>
#include <unordered_map>
#include <unordered_set>

namespace Slic3r::MeshEdgeFinish {
namespace {
using Kernel = CGAL::Exact_predicates_exact_constructions_kernel;
using Point = Kernel::Point_3;
using Triangle = Kernel::Triangle_3;
using ExactMesh = CGAL::Surface_mesh<Point>;
using CheckKernel = CGAL::Exact_predicates_inexact_constructions_kernel;
using CheckPoint3 = CheckKernel::Point_3;
using CheckPoint2 = CheckKernel::Point_2;
using BoundsTree = AABBTreeIndirect::Tree<3, float>;
using BoundsTree2D = AABBTreeIndirect::Tree<2, float>;

struct TriangleBounds {
    size_t face;
    BoundsTree::BoundingBox bounds;
    size_t idx() const { return face; }
    BoundsTree::VectorType centroid() const { return bounds.center(); }
    const BoundsTree::BoundingBox &bbox() const { return bounds; }
};

struct SegmentBounds2D {
    size_t seg;
    BoundsTree2D::BoundingBox bounds;
    size_t idx() const { return seg; }
    BoundsTree2D::VectorType centroid() const { return bounds.center(); }
    const BoundsTree2D::BoundingBox &bbox() const { return bounds; }
};

template<class Vertices>
BoundsTree::BoundingBox triangle_bounds(const Vertices &vertices, const stl_triangle_vertex_indices &tri)
{
    const Vec3f p0 = vertices[tri[0]].template cast<float>();
    const Vec3f p1 = vertices[tri[1]].template cast<float>();
    const Vec3f p2 = vertices[tri[2]].template cast<float>();
    return BoundsTree::BoundingBox(p0.cwiseMin(p1).cwiseMin(p2), p0.cwiseMax(p1).cwiseMax(p2));
}

using Face = ExactMesh::Face_index;
using Vertex = ExactMesh::Vertex_index;
using Tree = CGAL::AABB_tree<CGAL::AABB_traits<Kernel, CGAL::AABB_face_graph_triangle_primitive<ExactMesh>>>;
namespace PMP = CGAL::Polygon_mesh_processing;
using CutFaces = ExactMesh::Property_map<Face, bool>;
using SourceFacets = ExactMesh::Property_map<Face, uint32_t>;
constexpr char cut_property[] = "f:edge_finish_cut";
constexpr char source_property[] = "f:edge_finish_src";

struct CutVisitor : PMP::Corefinement::Default_visitor<ExactMesh> {
    const ExactMesh &cutter;
    CutFaces input, tool, output;
    SourceFacets input_src, tool_src, output_src;
    bool splitting_cut_face = false;
    uint32_t splitting_src_face = UINT32_MAX;

    CutVisitor(const ExactMesh &cutter, CutFaces input, CutFaces tool, CutFaces output,
        SourceFacets input_src, SourceFacets tool_src, SourceFacets output_src)
        : cutter(cutter), input(input), tool(tool), output(output),
          input_src(input_src), tool_src(tool_src), output_src(output_src) {}

    CutFaces &tags(const ExactMesh &mesh) { return &mesh == &cutter ? tool : input; }
    SourceFacets &sources(const ExactMesh &mesh) { return &mesh == &cutter ? tool_src : input_src; }

    void before_subface_creations(Face old_face, ExactMesh &mesh)
    {
        splitting_cut_face = tags(mesh)[old_face];
        splitting_src_face = sources(mesh)[old_face];
    }

    void after_subface_created(Face new_face, ExactMesh &mesh)
    {
        tags(mesh)[new_face] = splitting_cut_face;
        sources(mesh)[new_face] = splitting_src_face;
    }

    void after_face_copy(Face old_face, const ExactMesh &mesh, Face new_face, ExactMesh &)
    {
        output[new_face] = tags(mesh)[old_face];
        output_src[new_face] = sources(mesh)[old_face];
    }
};

Point point(const Vec3 &v) { return {v.x(), v.y(), v.z()}; }

template<class Mesh = ExactMesh, class Vertices>
Mesh make_mesh(const Vertices &vertices, const std::vector<stl_triangle_vertex_indices> &indices)
{
    Mesh mesh;
    std::vector<typename Mesh::Vertex_index> handles(vertices.size(), Mesh::null_vertex());
    for (const auto &f : indices) {
        for (int i = 0; i < 3; ++i)
            if (handles[f[i]] == Mesh::null_vertex()) {
                const auto &v = vertices[f[i]];
                handles[f[i]] = mesh.add_vertex(typename Mesh::Point(double(v.x()), double(v.y()), double(v.z())));
            }
        if (mesh.add_face(handles[f[0]], handles[f[1]], handles[f[2]]) == Mesh::null_face())
            return {};
    }
    return mesh;
}

Triangle triangle(const ExactMesh &mesh, Face face)
{
    const auto he = mesh.halfedge(face);
    return {mesh.point(mesh.source(he)), mesh.point(mesh.target(he)), mesh.point(mesh.target(mesh.next(he)))};
}

// -----------------------------------------------------------------------------
// Fast exact predicate validation engine (replaces full-mesh CGAL Surface_mesh
// construction, PMP::does_self_intersect, and PMP::is_outward_oriented).
// -----------------------------------------------------------------------------

template<class V>
CheckPoint3 to_check_pt3(const V &v)
{
    return CheckPoint3(double(v.x()), double(v.y()), double(v.z()));
}

CheckPoint2 project_2d(const CheckPoint3 &p, int drop)
{
    return drop == 0 ? CheckPoint2(p.y(), p.z()) : (drop == 1 ? CheckPoint2(p.x(), p.z()) : CheckPoint2(p.x(), p.y()));
}

// Exact 2D orientation using Shewchuk's Theorem 18 static error bound before falling back
// to CGAL's interval/exact predicate (avoids FPU MXCSR rounding-mode pipeline flushes).
template<class V>
CGAL::Orientation fast_exact_orient2d(const V &pa, const V &pb, const V &pc, int drop)
{
    double ax, ay, bx, by, cx, cy;
    if (drop == 0) {
        ax = double(pa.y()); ay = double(pa.z());
        bx = double(pb.y()); by = double(pb.z());
        cx = double(pc.y()); cy = double(pc.z());
    } else if (drop == 1) {
        ax = double(pa.x()); ay = double(pa.z());
        bx = double(pb.x()); by = double(pb.z());
        cx = double(pc.x()); cy = double(pc.z());
    } else {
        ax = double(pa.x()); ay = double(pa.y());
        bx = double(pb.x()); by = double(pb.y());
        cx = double(pc.x()); cy = double(pc.y());
    }
    const double detleft = (ax - cx) * (by - cy);
    const double detright = (ay - cy) * (bx - cx);
    const double det = detleft - detright;
    const double errbound = 3.3306690738754716e-16 * (std::abs(detleft) + std::abs(detright));
    if (det > errbound)
        return CGAL::POSITIVE;
    if (det < -errbound)
        return CGAL::NEGATIVE;
    return CGAL::orientation(CheckPoint2(ax, ay), CheckPoint2(bx, by), CheckPoint2(cx, cy));
}

// Exact 3D orientation using Shewchuk's Theorem 19 static error bound before falling back
// to CGAL's interval/exact predicate.
template<class V>
CGAL::Orientation fast_exact_orient3d(const V &pa, const V &pb, const V &pc, const V &pd)
{
    const double adx = double(pa.x()) - double(pd.x());
    const double bdx = double(pb.x()) - double(pd.x());
    const double cdx = double(pc.x()) - double(pd.x());
    const double ady = double(pa.y()) - double(pd.y());
    const double bdy = double(pb.y()) - double(pd.y());
    const double cdy = double(pc.y()) - double(pd.y());
    const double adz = double(pa.z()) - double(pd.z());
    const double bdz = double(pb.z()) - double(pd.z());
    const double cdz = double(pc.z()) - double(pd.z());

    const double bdxcdy = bdx * cdy, cdxbdy = cdx * bdy;
    const double cdxady = cdx * ady, adxcdy = adx * cdy;
    const double adxbdy = adx * bdy, bdxady = bdx * ady;

    // CGAL::orientation(a,b,c,d) has opposite row sign convention to Shewchuk orient3d:
    // CGAL det = det([b-a, c-a, d-a]) = -det([a-d, b-d, c-d]).
    const double shewc_det = adz * (bdxcdy - cdxbdy) + bdz * (cdxady - adxcdy) + cdz * (adxbdy - bdxady);
    const double permanent = (std::abs(bdxcdy) + std::abs(cdxbdy)) * std::abs(adz)
                           + (std::abs(cdxady) + std::abs(adxcdy)) * std::abs(bdz)
                           + (std::abs(adxbdy) + std::abs(bdxady)) * std::abs(cdz);
    const double errbound = 7.7715611723760958e-16 * permanent;
    if (shewc_det > errbound)
        return CGAL::NEGATIVE;
    if (shewc_det < -errbound)
        return CGAL::POSITIVE;
    return CGAL::orientation(to_check_pt3(pa), to_check_pt3(pb), to_check_pt3(pc), to_check_pt3(pd));
}

// Given Q coplanar with non-degenerate triangle (P0, P1, P2), test exact Q in triangle via 2D bijection.
template<class V>
bool coplanar_point_in_triangle_exact(const V &p0, const V &p1, const V &p2, const V &q, int drop_hint)
{
    int drop = drop_hint;
    for (int k = 0; k < 3; ++k, drop = (drop + 1) % 3) {
        const auto tri_ori = fast_exact_orient2d(p0, p1, p2, drop);
        if (tri_ori == CGAL::COLLINEAR)
            continue;
        if (tri_ori == CGAL::POSITIVE) {
            return fast_exact_orient2d(p0, p1, q, drop) != CGAL::NEGATIVE &&
                   fast_exact_orient2d(p1, p2, q, drop) != CGAL::NEGATIVE &&
                   fast_exact_orient2d(p2, p0, q, drop) != CGAL::NEGATIVE;
        } else {
            return fast_exact_orient2d(p0, p2, q, drop) != CGAL::NEGATIVE &&
                   fast_exact_orient2d(p2, p1, q, drop) != CGAL::NEGATIVE &&
                   fast_exact_orient2d(p1, p0, q, drop) != CGAL::NEGATIVE;
        }
    }
    return true;
}

template<class V>
Vec2f project_2df(const V &p, int drop)
{
    return drop == 0 ? Vec2f(float(p.y()), float(p.z())) :
        (drop == 1 ? Vec2f(float(p.x()), float(p.z())) : Vec2f(float(p.x()), float(p.y())));
}

int dominant_normal_axis(const CheckPoint3 &p0, const CheckPoint3 &p1, const CheckPoint3 &p2)
{
    const Vec3 u(p1.x() - p0.x(), p1.y() - p0.y(), p1.z() - p0.z());
    const Vec3 v(p2.x() - p0.x(), p2.y() - p0.y(), p2.z() - p0.z());
    const Vec3 n = u.cross(v).cwiseAbs();
    return (n.x() >= n.y() && n.x() >= n.z()) ? 0 : (n.y() >= n.z() ? 1 : 2);
}

template<class Vertices>
bool is_non_degenerate_triangle(const Vertices &vertices, const stl_triangle_vertex_indices &f)
{
    const Vec3 a = vertices[f[0]].template cast<double>();
    const Vec3 u = vertices[f[1]].template cast<double>() - a;
    const Vec3 v = vertices[f[2]].template cast<double>() - a;
    if (!a.allFinite() || !u.allFinite() || !v.allFinite())
        return false;
    const Vec3 c = u.cross(v);
    const double u2 = u.squaredNorm(), v2 = v.squaredNorm();
    if (u2 == 0. || v2 == 0.)
        return false;
    const double c2 = c.squaredNorm();
    if (c2 > 1e-18 * u2 * v2)
        return true;
    return !CGAL::collinear(to_check_pt3(vertices[f[0]]), to_check_pt3(vertices[f[1]]), to_check_pt3(vertices[f[2]]));
}

template<class Vertices>
double triangle_volume6(const Vertices &vertices, const stl_triangle_vertex_indices &f, const Vec3 &origin)
{
    const Vec3 a = vertices[f[0]].template cast<double>() - origin;
    const Vec3 b = vertices[f[1]].template cast<double>() - origin;
    const Vec3 c = vertices[f[2]].template cast<double>() - origin;
    return a.dot(b.cross(c));
}

template<class Vertices>
bool positive_signed_volume_exact(const Vertices &vertices, const std::vector<stl_triangle_vertex_indices> &indices,
    double *out_vol6 = nullptr)
{
    if (indices.empty())
        return false;
    const Vec3 origin = vertices[indices[0][0]].template cast<double>();
    double sum = 0., abs_bound = 0.;
    for (const auto &f : indices) {
        const Vec3 a = vertices[f[0]].template cast<double>() - origin;
        const Vec3 b = vertices[f[1]].template cast<double>() - origin;
        const Vec3 c = vertices[f[2]].template cast<double>() - origin;
        const double term = a.dot(b.cross(c));
        sum += term;
        abs_bound += a.cwiseAbs().maxCoeff() * b.cwiseAbs().maxCoeff() * c.cwiseAbs().maxCoeff();
    }
    if (out_vol6)
        *out_vol6 = sum;
    const double err = 64. * std::numeric_limits<double>::epsilon() * abs_bound;
    if (sum > err)
        return true;
    if (sum < -err)
        return false;
    const Point o(origin.x(), origin.y(), origin.z());
    Kernel::FT exact_sum = 0;
    for (const auto &f : indices) {
        const auto &va = vertices[f[0]], &vb = vertices[f[1]], &vc = vertices[f[2]];
        const Kernel::Vector_3 a = Point(double(va.x()), double(va.y()), double(va.z())) - o;
        const Kernel::Vector_3 b = Point(double(vb.x()), double(vb.y()), double(vb.z())) - o;
        const Kernel::Vector_3 c = Point(double(vc.x()), double(vc.y()), double(vc.z())) - o;
        exact_sum += a * CGAL::cross_product(b, c);
    }
    return exact_sum > 0;
}

template<class Vertices>
bool fast_valid_surface(const Vertices &vertices, const std::vector<stl_triangle_vertex_indices> &indices,
    std::optional<int64_t> euler, std::vector<std::array<int, 3>> *out_neighbors = nullptr,
    FlatAdjacency *out_incident = nullptr, double *out_vol6 = nullptr)
{
    const int num_faces = int(indices.size());
    const int num_verts = int(vertices.size());
    if (num_faces < 4 || num_verts < 4)
        return false;

    FlatAdjacency local_inc;
    FlatAdjacency &incident = out_incident ? *out_incident : local_inc;
    incident.offsets.assign(size_t(num_verts) + 1, 0);
    std::vector<int> bucket_offsets(size_t(num_verts) + 1, 0);
    for (int f = 0; f < num_faces; ++f) {
        const auto &v = indices[f];
        if (v[0] < 0 || v[1] < 0 || v[2] < 0 || v[0] >= num_verts || v[1] >= num_verts || v[2] >= num_verts ||
            v[0] == v[1] || v[1] == v[2] || v[2] == v[0])
            return false;
        ++incident.offsets[v[0] + 1];
        ++incident.offsets[v[1] + 1];
        ++incident.offsets[v[2] + 1];
        ++bucket_offsets[std::min(v[0], v[1]) + 1];
        ++bucket_offsets[std::min(v[1], v[2]) + 1];
        ++bucket_offsets[std::min(v[2], v[0]) + 1];
    }
    int64_t used_vertices = 0;
    for (int i = 1; i <= num_verts; ++i) {
        if (incident.offsets[i] > 0)
            ++used_vertices;
        incident.offsets[i] += incident.offsets[i - 1];
        bucket_offsets[i] += bucket_offsets[i - 1];
    }

    struct HalfEdgeEntry { int hi; int face; uint8_t slot; uint8_t forward; };
    incident.data.resize(size_t(num_faces) * 3);
    std::vector<HalfEdgeEntry> buckets(size_t(num_faces) * 3);
    std::vector<int> inc_cursor = incident.offsets;
    std::vector<int> bkt_cursor = bucket_offsets;
    for (int f = 0; f < num_faces; ++f) {
        const auto &v = indices[f];
        for (int i = 0; i < 3; ++i) {
            const int a = v[i], b = v[(i + 1) % 3];
            incident.data[inc_cursor[a]++] = f;
            const int lo = std::min(a, b), hi = std::max(a, b);
            buckets[bkt_cursor[lo]++] = {hi, f, uint8_t(i), uint8_t(a == lo)};
        }
    }

    std::vector<std::array<int, 3>> local_nbr;
    auto &neighbors = out_neighbors ? *out_neighbors : local_nbr;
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

    if (euler && (used_vertices - num_edges + int64_t(num_faces)) != *euler)
        return false;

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
        const auto fan = incident[vertex];
        if (fan.empty())
            continue;
        const int start_face = fan.front();
        int cur = start_face;
        size_t steps = 0;
        do {
            const auto &f = indices[cur];
            const int slot = f[0] == vertex ? 2 : (f[1] == vertex ? 0 : 1);
            cur = neighbors[cur][slot];
            ++steps;
        } while (cur != start_face && steps <= fan.size());
        if (cur != start_face || steps != fan.size())
            return false;
    }

    for (const auto &f : indices)
        if (!is_non_degenerate_triangle(vertices, f))
            return false;

    return positive_signed_volume_exact(vertices, indices, out_vol6);
}

// Exact triangle-triangle improper intersection predicate matching CGAL PMP::does_self_intersect,
// with 3D half-space and 2D exact orientation SAT filters to avoid GMP fallback on coplanar meshes.
template<class Vertices>
bool triangles_intersect_exact(const Vertices &vertices, const stl_triangle_vertex_indices &ta,
    const stl_triangle_vertex_indices &tb)
{
    int shared = 0;
    int sa[3], sb[3];
    for (int i = 0; i < 3; ++i)
        for (int j = 0; j < 3; ++j)
            if (ta[i] == tb[j]) {
                sa[shared] = i;
                sb[shared] = j;
                ++shared;
            }
    if (shared == 3)
        return true;

    if (shared == 2) {
        const auto &vs0 = vertices[ta[sa[0]]], &vs1 = vertices[ta[sa[1]]];
        const auto &vpa = vertices[ta[3 - sa[0] - sa[1]]], &vpb = vertices[tb[3 - sb[0] - sb[1]]];
        if (fast_exact_orient3d(vs0, vs1, vpa, vpb) != CGAL::COPLANAR)
            return false;
        const CheckPoint3 S0 = to_check_pt3(vs0), S1 = to_check_pt3(vs1), PA = to_check_pt3(vpa);
        int drop = dominant_normal_axis(S0, S1, PA);
        for (int k = 0; k < 3; ++k, drop = (drop + 1) % 3) {
            const auto side_a = fast_exact_orient2d(vs0, vs1, vpa, drop);
            if (side_a == CGAL::COLLINEAR)
                continue;
            const auto side_b = fast_exact_orient2d(vs0, vs1, vpb, drop);
            return side_b == CGAL::COLLINEAR || side_a == side_b;
        }
        return true;
    }

    if (shared == 1) {
        const auto &vs  = vertices[ta[sa[0]]];
        const auto &va1 = vertices[ta[(sa[0] + 1) % 3]], &va2 = vertices[ta[(sa[0] + 2) % 3]];
        const auto &vb1 = vertices[tb[(sb[0] + 1) % 3]], &vb2 = vertices[tb[(sb[0] + 2) % 3]];
        const auto oa1 = fast_exact_orient3d(vs, vb1, vb2, va1);
        const auto oa2 = fast_exact_orient3d(vs, vb1, vb2, va2);
        const CheckPoint3 S = to_check_pt3(vs), B1 = to_check_pt3(vb1), B2 = to_check_pt3(vb2);
        if (oa1 == CGAL::COPLANAR && oa2 == CGAL::COPLANAR) {
            const CheckPoint3 A1 = to_check_pt3(va1), A2 = to_check_pt3(va2);
            int drop = dominant_normal_axis(S, B1, B2);
            for (int k = 0; k < 3; ++k, drop = (drop + 1) % 3) {
                const auto ou = fast_exact_orient2d(vs, va1, va2, drop);
                const auto ov = fast_exact_orient2d(vs, vb1, vb2, drop);
                if (ou == CGAL::COLLINEAR || ov == CGAL::COLLINEAR)
                    continue;
                const auto &u1v = (ou == CGAL::NEGATIVE) ? va2 : va1;
                const auto &u2v = (ou == CGAL::NEGATIVE) ? va1 : va2;
                const auto &v1v = (ov == CGAL::NEGATIVE) ? vb2 : vb1;
                const auto &v2v = (ov == CGAL::NEGATIVE) ? vb1 : vb2;
                if (fast_exact_orient2d(vs, u2v, v1v, drop) == CGAL::POSITIVE && fast_exact_orient2d(vs, u2v, v2v, drop) == CGAL::POSITIVE)
                    return false;
                if (fast_exact_orient2d(vs, u1v, v1v, drop) == CGAL::NEGATIVE && fast_exact_orient2d(vs, u1v, v2v, drop) == CGAL::NEGATIVE)
                    return false;
                if (fast_exact_orient2d(u1v, u2v, v1v, drop) == CGAL::NEGATIVE && fast_exact_orient2d(u1v, u2v, v2v, drop) == CGAL::NEGATIVE)
                    return false;
                if (fast_exact_orient2d(v1v, v2v, u1v, drop) == CGAL::NEGATIVE && fast_exact_orient2d(v1v, v2v, u2v, drop) == CGAL::NEGATIVE)
                    return false;
                const CheckPoint2 s2 = project_2d(S, drop);
                CheckPoint2 u1 = project_2d(A1, drop), u2 = project_2d(A2, drop);
                CheckPoint2 v1 = project_2d(B1, drop), v2 = project_2d(B2, drop);
                if (ou == CGAL::NEGATIVE) std::swap(u1, u2);
                if (ov == CGAL::NEGATIVE) std::swap(v1, v2);
                return CGAL::do_intersect(CheckKernel::Segment_2(u1, u2), CheckKernel::Triangle_2(s2, v1, v2)) ||
                    CGAL::do_intersect(CheckKernel::Segment_2(v1, v2), CheckKernel::Triangle_2(s2, u1, u2));
            }
        }
        // Single-endpoint touch theorem: if exactly one endpoint of (A1, A2) lies on plane(Tb),
        // the segment meets plane(Tb) uniquely at that endpoint!
        if (oa1 == CGAL::COPLANAR && oa2 != CGAL::COPLANAR) {
            if (coplanar_point_in_triangle_exact(vs, vb1, vb2, va1, dominant_normal_axis(S, B1, B2)))
                return true;
        } else if (oa2 == CGAL::COPLANAR && oa1 != CGAL::COPLANAR) {
            if (coplanar_point_in_triangle_exact(vs, vb1, vb2, va2, dominant_normal_axis(S, B1, B2)))
                return true;
        } else if (oa1 != oa2) {
            if (CGAL::do_intersect(CheckKernel::Segment_3(to_check_pt3(va1), to_check_pt3(va2)), CheckKernel::Triangle_3(S, B1, B2)))
                return true;
        }

        const auto ob1 = fast_exact_orient3d(vs, va1, va2, vb1);
        const auto ob2 = fast_exact_orient3d(vs, va1, va2, vb2);
        const CheckPoint3 A1 = to_check_pt3(va1), A2 = to_check_pt3(va2);
        if (ob1 == CGAL::COPLANAR && ob2 != CGAL::COPLANAR) {
            if (coplanar_point_in_triangle_exact(vs, va1, va2, vb1, dominant_normal_axis(S, A1, A2)))
                return true;
        } else if (ob2 == CGAL::COPLANAR && ob1 != CGAL::COPLANAR) {
            if (coplanar_point_in_triangle_exact(vs, va1, va2, vb2, dominant_normal_axis(S, A1, A2)))
                return true;
        } else if (!(ob1 != CGAL::COPLANAR && ob1 == ob2)) {
            if (CGAL::do_intersect(CheckKernel::Segment_3(B1, B2), CheckKernel::Triangle_3(S, A1, A2)))
                return true;
        }
        return false;
    }

    const auto &va0 = vertices[ta[0]], &va1 = vertices[ta[1]], &va2 = vertices[ta[2]];
    const auto &vb0 = vertices[tb[0]], &vb1 = vertices[tb[1]], &vb2 = vertices[tb[2]];
    const auto oa0 = fast_exact_orient3d(vb0, vb1, vb2, va0);
    const auto oa1 = fast_exact_orient3d(vb0, vb1, vb2, va1);
    const auto oa2 = fast_exact_orient3d(vb0, vb1, vb2, va2);
    if (oa0 != CGAL::COPLANAR && oa0 == oa1 && oa0 == oa2)
        return false;
    const CheckPoint3 A0 = to_check_pt3(va0), A1 = to_check_pt3(va1), A2 = to_check_pt3(va2);
    const CheckPoint3 B0 = to_check_pt3(vb0), B1 = to_check_pt3(vb1), B2 = to_check_pt3(vb2);
    if (oa0 == CGAL::COPLANAR && oa1 == CGAL::COPLANAR && oa2 == CGAL::COPLANAR) {
        int drop = dominant_normal_axis(B0, B1, B2);
        for (int k = 0; k < 3; ++k, drop = (drop + 1) % 3) {
            const auto sa2 = fast_exact_orient2d(va0, va1, va2, drop);
            const auto sb2 = fast_exact_orient2d(vb0, vb1, vb2, drop);
            if (sa2 == CGAL::COLLINEAR || sb2 == CGAL::COLLINEAR)
                continue;
            CheckPoint2 a[3]{project_2d(A0, drop), project_2d(A1, drop), project_2d(A2, drop)};
            CheckPoint2 b[3]{project_2d(B0, drop), project_2d(B1, drop), project_2d(B2, drop)};
            if (sa2 == CGAL::NEGATIVE) std::swap(a[1], a[2]);
            if (sb2 == CGAL::NEGATIVE) std::swap(b[1], b[2]);
            const int ai1 = (sa2 == CGAL::NEGATIVE) ? 2 : 1, ai2 = (sa2 == CGAL::NEGATIVE) ? 1 : 2;
            const int bi1 = (sb2 == CGAL::NEGATIVE) ? 2 : 1, bi2 = (sb2 == CGAL::NEGATIVE) ? 1 : 2;
            const decltype(&va0) av[3]{&va0, ai1 == 1 ? &va1 : &va2, ai2 == 2 ? &va2 : &va1};
            const decltype(&vb0) bv[3]{&vb0, bi1 == 1 ? &vb1 : &vb2, bi2 == 2 ? &vb2 : &vb1};
            for (int e = 0; e < 3; ++e) {
                const auto &p = *av[e], &q = *av[(e + 1) % 3];
                if (fast_exact_orient2d(p, q, *bv[0], drop) == CGAL::NEGATIVE &&
                    fast_exact_orient2d(p, q, *bv[1], drop) == CGAL::NEGATIVE &&
                    fast_exact_orient2d(p, q, *bv[2], drop) == CGAL::NEGATIVE)
                    return false;
            }
            for (int e = 0; e < 3; ++e) {
                const auto &p = *bv[e], &q = *bv[(e + 1) % 3];
                if (fast_exact_orient2d(p, q, *av[0], drop) == CGAL::NEGATIVE &&
                    fast_exact_orient2d(p, q, *av[1], drop) == CGAL::NEGATIVE &&
                    fast_exact_orient2d(p, q, *av[2], drop) == CGAL::NEGATIVE)
                    return false;
            }
            return CGAL::do_intersect(CheckKernel::Triangle_2(a[0], a[1], a[2]), CheckKernel::Triangle_2(b[0], b[1], b[2]));
        }
    }
    const auto ob0 = fast_exact_orient3d(va0, va1, va2, vb0);
    if (ob0 != CGAL::COPLANAR && ob0 == fast_exact_orient3d(va0, va1, va2, vb1) && ob0 == fast_exact_orient3d(va0, va1, va2, vb2))
        return false;
    return CGAL::do_intersect(CheckKernel::Triangle_3(A0, A1, A2), CheckKernel::Triangle_3(B0, B1, B2));
}

// Verify a single planar patch as a globally injective 2D projection so intra-patch
// triangle pairs are provably free of 3D self-intersections.
template<class Vertices>
bool verify_single_patch_2d_injective(const Vertices &vertices,
    const std::vector<stl_triangle_vertex_indices> &indices, const std::vector<std::array<int, 3>> &neighbors,
    const FlatAdjacency &incident, const std::vector<int> &patch_faces, const std::vector<int> &patch_of,
    int cand_id, std::vector<int> &boundary_mark, std::vector<int> &vert_seen,
    std::vector<int> &next_edge, std::vector<int> &in_degree, int &token)
{
    if (patch_faces.size() < 64)
        return false;

    const auto &t0 = indices[patch_faces[0]];
    const Vec3 a0 = vertices[t0[0]].template cast<double>();
    const Vec3 n0 = (vertices[t0[1]].template cast<double>() - a0)
        .cross(vertices[t0[2]].template cast<double>() - a0);
    const Vec3 an = n0.cwiseAbs();
    const int drop = (an.x() >= an.y() && an.x() >= an.z()) ? 0 : (an.y() >= an.z() ? 1 : 2);
    const auto pt2 = [&](int vid) -> CheckPoint2 { return project_2d(to_check_pt3(vertices[vid]), drop); };
    const auto pt2f = [&](int vid) -> Vec2f { return project_2df(vertices[vid], drop); };

    const auto sign = fast_exact_orient2d(vertices[t0[0]], vertices[t0[1]], vertices[t0[2]], drop);
    if (sign == CGAL::COLLINEAR)
        return false;
    const bool flip = (sign == CGAL::NEGATIVE);

    for (size_t i = 1; i < patch_faces.size(); ++i) {
        const auto &t = indices[patch_faces[i]];
        const int i1 = flip ? t[2] : t[1], i2 = flip ? t[1] : t[2];
        if (fast_exact_orient2d(vertices[t[0]], vertices[i1], vertices[i2], drop) != CGAL::POSITIVE)
            return false;
    }

    ++token;
    struct Edge2 { int from, to; };
    std::vector<Edge2> b_edges;
    for (int f : patch_faces) {
        const auto &t = indices[f];
        for (int slot = 0; slot < 3; ++slot) {
            if (patch_of[neighbors[f][slot]] != cand_id) {
                const int a = t[slot], b = t[(slot + 1) % 3];
                const int from = flip ? b : a, to = flip ? a : b;
                b_edges.push_back({from, to});
                boundary_mark[from] = token;
                boundary_mark[to] = token;
            }
        }
    }
    if (b_edges.size() < 3)
        return false;

    auto upper_half = [&](const Vec2f &center, const Vec2f &p) {
        return (p.y() > center.y()) || (p.y() == center.y() && p.x() > center.x());
    };
    for (int f : patch_faces) {
        for (int v : indices[f]) {
            if (boundary_mark[v] == token || vert_seen[v] == token)
                continue;
            vert_seen[v] = token;
            const Vec2f cv = pt2f(v);
            int crossings = 0;
            for (int inc_f : incident[v]) {
                const auto &tf = indices[inc_f];
                const int pos = tf[0] == v ? 0 : (tf[1] == v ? 1 : 2);
                const int w1 = flip ? tf[(pos + 2) % 3] : tf[(pos + 1) % 3];
                const int w2 = flip ? tf[(pos + 1) % 3] : tf[(pos + 2) % 3];
                if (!upper_half(cv, pt2f(w1)) && upper_half(cv, pt2f(w2)))
                    ++crossings;
            }
            if (crossings != 1)
                return false;
        }
    }

    bool simple_degrees = true;
    for (size_t i = 0; i < b_edges.size(); ++i) {
        const auto [u, w] = b_edges[i];
        if (next_edge[u] != -1 || in_degree[w] != 0) {
            simple_degrees = false;
            break;
        }
        next_edge[u] = int(i);
        in_degree[w] = 1;
    }
    auto reset_boundary_tables = [&] {
        for (const auto &e : b_edges) {
            next_edge[e.from] = -1;
            in_degree[e.to] = 0;
        }
    };
    if (!simple_degrees) {
        reset_boundary_tables();
        return false;
    }

    std::vector<std::vector<int>> loops;
    std::vector<uint8_t> visited_edge(b_edges.size(), 0);
    bool loops_ok = true;
    for (size_t i = 0; i < b_edges.size(); ++i) {
        if (visited_edge[i])
            continue;
        auto &loop = loops.emplace_back();
        int cur = int(i);
        while (cur >= 0 && !visited_edge[cur]) {
            visited_edge[cur] = 1;
            loop.push_back(cur);
            cur = next_edge[b_edges[cur].to];
        }
        if (cur != int(i) || loop.size() < 3) {
            loops_ok = false;
            break;
        }
        for (size_t k = 0; k < loop.size(); ++k) {
            const auto &e0 = b_edges[loop[k]];
            const auto &e1 = b_edges[loop[(k + 1) % loop.size()]];
            if (fast_exact_orient2d(vertices[e0.from], vertices[e0.to], vertices[e1.to], drop) == CGAL::COLLINEAR) {
                const Vec2f p0 = pt2f(e0.from), p1 = pt2f(e0.to), p2 = pt2f(e1.to);
                if (((p1.x() - p0.x()) * (p2.x() - p1.x()) + (p1.y() - p0.y()) * (p2.y() - p1.y())) <= 0.f) {
                    loops_ok = false;
                    break;
                }
            }
        }
        if (!loops_ok)
            break;
    }
    reset_boundary_tables();
    if (!loops_ok)
        return false;

    auto segs_intersect = [&](size_t i, size_t j) {
        const auto &ei = b_edges[i], &ej = b_edges[j];
        if (ei.from == ej.from || ei.from == ej.to || ei.to == ej.from || ei.to == ej.to)
            return false;
        return CGAL::do_intersect(CheckKernel::Segment_2(pt2(ei.from), pt2(ei.to)),
            CheckKernel::Segment_2(pt2(ej.from), pt2(ej.to)));
    };
    if (b_edges.size() <= 96) {
        std::vector<BoundsTree2D::BoundingBox> boxes(b_edges.size());
        for (size_t i = 0; i < b_edges.size(); ++i) {
            const Vec2f a = pt2f(b_edges[i].from), b = pt2f(b_edges[i].to);
            boxes[i] = BoundsTree2D::BoundingBox(a.cwiseMin(b), a.cwiseMax(b));
        }
        for (size_t i = 0; i < b_edges.size(); ++i)
            for (size_t j = i + 1; j < b_edges.size(); ++j)
                if (boxes[i].intersects(boxes[j]) && segs_intersect(i, j))
                    return false;
    } else {
        std::vector<SegmentBounds2D> items(b_edges.size());
        for (size_t i = 0; i < b_edges.size(); ++i) {
            const Vec2f a = pt2f(b_edges[i].from), b = pt2f(b_edges[i].to);
            items[i] = {i, BoundsTree2D::BoundingBox(a.cwiseMin(b), a.cwiseMax(b))};
        }
        BoundsTree2D seg_tree;
        seg_tree.build(std::move(items));
        bool boundary_clean = true;
        for (size_t i = 0; i < b_edges.size() && boundary_clean; ++i) {
            const Vec2f a = pt2f(b_edges[i].from), b = pt2f(b_edges[i].to);
            const BoundsTree2D::BoundingBox box(a.cwiseMin(b), a.cwiseMax(b));
            AABBTreeIndirect::traverse(seg_tree, AABBTreeIndirect::intersecting(box),
                [&](const BoundsTree2D::Node &node) {
                    if (node.idx > i && segs_intersect(i, node.idx)) {
                        boundary_clean = false;
                        return false;
                    }
                    return true;
                });
        }
        if (!boundary_clean)
            return false;
    }

    int outer_idx = -1;
    for (size_t li = 0; li < loops.size(); ++li) {
        const auto &loop = loops[li];
        const Vec2f o = pt2f(b_edges[loop[0]].from);
        double area2 = 0., bound = 0.;
        for (int eid : loop) {
            const Vec2f u = pt2f(b_edges[eid].from) - o;
            const Vec2f w = pt2f(b_edges[eid].to) - o;
            area2 += double(u.x()) * double(w.y()) - double(u.y()) * double(w.x());
            bound += double(u.cwiseAbs().maxCoeff()) * double(w.cwiseAbs().maxCoeff());
        }
        const double err = 32. * std::numeric_limits<double>::epsilon() * bound;
        if (std::abs(area2) <= err)
            return false;
        if (area2 > 0.) {
            if (outer_idx >= 0)
                return false;
            outer_idx = int(li);
        }
    }
    if (outer_idx < 0)
        return false;

    if (loops.size() > 1) {
        auto point_in_loop = [&](int q_vid, const std::vector<int> &loop) {
            const CheckPoint2 q = pt2(q_vid);
            bool inside = false;
            for (int eid : loop) {
                const CheckPoint2 u = pt2(b_edges[eid].from), w = pt2(b_edges[eid].to);
                if ((u.y() > q.y()) != (w.y() > q.y())) {
                    const auto ori = (w.y() > u.y()) ? CGAL::orientation(u, w, q) : CGAL::orientation(w, u, q);
                    if (ori == CGAL::POSITIVE)
                        inside = !inside;
                }
            }
            return inside;
        };
        for (size_t li = 0; li < loops.size(); ++li) {
            const int sample_v = b_edges[loops[li][0]].from;
            for (size_t lj = 0; lj < loops.size(); ++lj) {
                if (li == lj)
                    continue;
                const bool inside = point_in_loop(sample_v, loops[lj]);
                const bool expected = (int(li) != outer_idx && int(lj) == outer_idx);
                if (inside != expected)
                    return false;
            }
        }
    }
    return true;
}

template<class Vertices>
std::vector<int> compute_verified_planar_patches(const Vertices &vertices,
    const std::vector<stl_triangle_vertex_indices> &indices, const std::vector<std::array<int, 3>> &neighbors,
    const FlatAdjacency &incident)
{
    const int num_faces = int(indices.size());
    const int num_verts = int(vertices.size());
    std::vector<int> safe_patch(num_faces, -1);
    if (num_faces < 64)
        return safe_patch;

    std::vector<Vec3> normals(num_faces);
    for (int f = 0; f < num_faces; ++f) {
        const auto &t = indices[f];
        const Vec3 a = vertices[t[0]].template cast<double>();
        normals[f] = (vertices[t[1]].template cast<double>() - a)
            .cross(vertices[t[2]].template cast<double>() - a).normalized();
    }

    std::vector<int> patch_of(num_faces, -1);
    std::vector<int> patch_faces;
    patch_faces.reserve(num_faces);
    std::vector<int> boundary_mark(num_verts, -1);
    std::vector<int> vert_seen(num_verts, -1);
    std::vector<int> next_edge(num_verts, -1);
    std::vector<int> in_degree(num_verts, 0);
    int next_safe_id = 0;
    int token = 0;

    for (int seed = 0; seed < num_faces; ++seed) {
        if (patch_of[seed] != -1)
            continue;
        const int cand_id = seed;
        const Vec3 &n0 = normals[seed];
        patch_faces.clear();
        patch_faces.push_back(seed);
        patch_of[seed] = cand_id;
        for (size_t i = 0; i < patch_faces.size(); ++i) {
            for (int nb : neighbors[patch_faces[i]]) {
                if (patch_of[nb] == -1 && normals[nb].dot(n0) >= 0.9995) {
                    patch_of[nb] = cand_id;
                    patch_faces.push_back(nb);
                }
            }
        }
        if (verify_single_patch_2d_injective(vertices, indices, neighbors, incident, patch_faces, patch_of,
                cand_id, boundary_mark, vert_seen, next_edge, in_degree, token)) {
            const int assigned = next_safe_id++;
            for (int f : patch_faces)
                safe_patch[f] = assigned;
        }
    }
    return safe_patch;
}

template<class Vertices>
BoundsTree build_bounds_tree(const Vertices &vertices, const std::vector<stl_triangle_vertex_indices> &indices)
{
    std::vector<TriangleBounds> items;
    items.reserve(indices.size());
    for (size_t f = 0; f < indices.size(); ++f)
        items.push_back({f, triangle_bounds(vertices, indices[f])});
    BoundsTree tree;
    tree.build(std::move(items));
    return tree;
}

std::vector<int> build_node_patch_tags(const BoundsTree &tree, const std::vector<int> &safe_patch)
{
    const auto &nodes = tree.nodes();
    std::vector<int> tags(nodes.size(), -2);
    for (size_t i = nodes.size(); i-- > 0;) {
        const auto &node = nodes[i];
        if (!node.is_valid())
            continue;
        if (node.is_leaf()) {
            tags[i] = safe_patch[node.idx];
        } else {
            const size_t l = BoundsTree::left_child_idx(i), r = BoundsTree::right_child_idx(i);
            const int tl = l < nodes.size() ? tags[l] : -2;
            const int tr = r < nodes.size() ? tags[r] : -2;
            if (tl == -2)
                tags[i] = tr;
            else if (tr == -2 || tl == tr)
                tags[i] = tl;
            else
                tags[i] = -1;
        }
    }
    return tags;
}

template<class Vertices>
bool bvh_does_self_intersect(const Vertices &vertices, const std::vector<stl_triangle_vertex_indices> &indices,
    const BoundsTree &tree, const std::vector<int> &node_patch)
{
    if (tree.empty())
        return false;
    const auto &nodes = tree.nodes();
    struct Pair { size_t a, b; };
    std::vector<Pair> stack;
    stack.reserve(128);
    stack.push_back({0, 0});
    while (!stack.empty()) {
        const auto [a, b] = stack.back();
        stack.pop_back();
        const auto &na = nodes[a], &nb = nodes[b];
        if (!na.is_valid() || !nb.is_valid())
            continue;
        if (a == b) {
            if (na.is_leaf() || node_patch[a] >= 0)
                continue;
            const size_t l = BoundsTree::left_child_idx(a), r = BoundsTree::right_child_idx(a);
            stack.push_back({l, r});
            stack.push_back({r, r});
            stack.push_back({l, l});
            continue;
        }
        if (node_patch[a] >= 0 && node_patch[a] == node_patch[b])
            continue;
        if (!na.bbox.intersects(nb.bbox))
            continue;
        if (na.is_leaf() && nb.is_leaf()) {
            if (triangles_intersect_exact(vertices, indices[na.idx], indices[nb.idx]))
                return true;
            continue;
        }
        if (nb.is_leaf() || (!na.is_leaf() && na.bbox.sizes().maxCoeff() >= nb.bbox.sizes().maxCoeff())) {
            stack.push_back({BoundsTree::right_child_idx(a), b});
            stack.push_back({BoundsTree::left_child_idx(a), b});
        } else {
            stack.push_back({a, BoundsTree::right_child_idx(b)});
            stack.push_back({a, BoundsTree::left_child_idx(b)});
        }
    }
    return false;
}

template<class Vertices>
bool fast_valid_mesh_full(const Vertices &vertices, const std::vector<stl_triangle_vertex_indices> &indices,
    std::optional<int64_t> euler, BoundsTree *out_tree = nullptr, double *out_vol6 = nullptr)
{
    std::vector<std::array<int, 3>> neighbors;
    FlatAdjacency incident;
    if (!fast_valid_surface(vertices, indices, euler, &neighbors, &incident, out_vol6))
        return false;
    BoundsTree local_tree = build_bounds_tree(vertices, indices);
    const std::vector<int> safe_patch = compute_verified_planar_patches(vertices, indices, neighbors, incident);
    const std::vector<int> node_patch = build_node_patch_tags(local_tree, safe_patch);
    if (bvh_does_self_intersect(vertices, indices, local_tree, node_patch))
        return false;
    if (out_tree)
        *out_tree = std::move(local_tree);
    return true;
}

// Fast source validation and patch-level spatial index builder reusing Analysis topology:
// 1. Avoids re-running half-edge pairing / BFS / normal extraction.
// 2. Verifies large planar patches in 2D and builds a tiny border-zone BVH ONLY over
//    triangles whose bbox overlaps a neighboring patch's bbox (or unverified patches).
// 3. Stores per-patch bboxes so incremental edits only build BVHs for touched patches.
bool validate_source_with_analysis(const Analysis &source, std::vector<std::vector<int>> &patch_faces,
    std::vector<BoundsTree::BoundingBox> &patch_boxes, BoundsTree &fallback_bounds, double &out_vol6)
{
    const auto &verts = source.original_vertices;
    const auto &indices = source.mesh.indices;
    const size_t num_faces = indices.size();
    const size_t num_patches = source.patch_normals.size();

    for (const auto &f : indices)
        if (!is_non_degenerate_triangle(verts, f))
            return false;
    if (!positive_signed_volume_exact(verts, indices, &out_vol6))
        return false;

    // For meshes with thousands of tiny patches (organic sculptures), use a single flat BVH.
    if (num_patches == 0 || num_patches > 512) {
        fallback_bounds = build_bounds_tree(verts, indices);
        const std::vector<int> safe_patch = compute_verified_planar_patches(
            verts, indices, source.face_neighbors, source.incident);
        const std::vector<int> node_patch = build_node_patch_tags(fallback_bounds, safe_patch);
        return !bvh_does_self_intersect(verts, indices, fallback_bounds, node_patch);
    }

    patch_faces.assign(num_patches, {});
    patch_boxes.assign(num_patches, BoundsTree::BoundingBox());
    for (size_t f = 0; f < num_faces; ++f) {
        const int p = source.face_patch[f];
        patch_faces[p].push_back(int(f));
        patch_boxes[p].extend(triangle_bounds(verts, indices[f]));
    }

    const int num_verts = int(verts.size());
    std::vector<int> boundary_mark(num_verts, -1), vert_seen(num_verts, -1);
    std::vector<int> next_edge(num_verts, -1), in_degree(num_verts, 0);
    int token = 0;
    std::vector<uint8_t> patch_safe(num_patches, 0);
    for (size_t p = 0; p < num_patches; ++p) {
        if (verify_single_patch_2d_injective(verts, indices, source.face_neighbors, source.incident,
                patch_faces[p], source.face_patch, int(p), boundary_mark, vert_seen, next_edge, in_degree, token))
            patch_safe[p] = 1;
    }

    // Collect only triangles that can possibly participate in an inter-patch (or unverified intra-patch) intersection.
    std::vector<TriangleBounds> active_items;
    std::vector<int> active_safe_patch(num_faces, -1);
    std::vector<BoundsTree::BoundingBox> neighbor_boxes;
    for (size_t p = 0; p < num_patches; ++p) {
        if (!patch_safe[p]) {
            for (int f : patch_faces[p])
                active_items.push_back({size_t(f), triangle_bounds(verts, indices[f])});
            continue;
        }
        neighbor_boxes.clear();
        for (size_t q = 0; q < num_patches; ++q)
            if (q != p && patch_boxes[p].intersects(patch_boxes[q]))
                neighbor_boxes.push_back(patch_boxes[p].intersection(patch_boxes[q]));
        if (neighbor_boxes.empty())
            continue;
        for (int f : patch_faces[p]) {
            const auto tb = triangle_bounds(verts, indices[f]);
            for (const auto &nb : neighbor_boxes) {
                if (tb.intersects(nb)) {
                    active_items.push_back({size_t(f), tb});
                    active_safe_patch[f] = int(p);
                    break;
                }
            }
        }
    }
    if (active_items.size() <= 1)
        return true;
    BoundsTree active_tree;
    active_tree.build(std::move(active_items));
    const std::vector<int> node_patch = build_node_patch_tags(active_tree, active_safe_patch);
    return !bvh_does_self_intersect(verts, indices, active_tree, node_patch);
}

ExactMesh tagged_cutter(const Surface &surface, const std::pair<size_t, size_t> &profile_faces)
{
    ExactMesh cutter = make_mesh(surface.vertices, surface.indices);
    if (cutter.number_of_faces() != 0) {
        auto tags = cutter.add_property_map<Face, bool>(cut_property, false).first;
        cutter.add_property_map<Face, uint32_t>(source_property, UINT32_MAX);
        for (size_t f = profile_faces.first; f < profile_faces.second; ++f)
            tags[Face(static_cast<ExactMesh::size_type>(f))] = true;
    }
    return cutter;
}

void append_cutter_mesh(ExactMesh &dst, const ExactMesh &src)
{
    auto dst_cut = dst.add_property_map<Face, bool>(cut_property, false).first;
    auto dst_src = dst.add_property_map<Face, uint32_t>(source_property, UINT32_MAX).first;
    const auto [src_cut, has_cut] = src.property_map<Face, bool>(cut_property);
    std::vector<Vertex> vmap(src.num_vertices(), ExactMesh::null_vertex());
    for (Vertex v : src.vertices())
        vmap[v.idx()] = dst.add_vertex(src.point(v));
    for (Face f : src.faces()) {
        const auto he = src.halfedge(f);
        const Face nf = dst.add_face(
            vmap[src.source(he).idx()],
            vmap[src.target(he).idx()],
            vmap[src.target(src.next(he)).idx()]);
        if (nf != ExactMesh::null_face()) {
            dst_cut[nf] = has_cut ? src_cut[f] : false;
            dst_src[nf] = UINT32_MAX;
        }
    }
}

Kernel::Iso_cuboid_3 expanded_box(const CGAL::Bbox_3 &b, double d)
{
    return {Point(b.xmin() - d, b.ymin() - d, b.zmin() - d), Point(b.xmax() + d, b.ymax() + d, b.zmax() + d)};
}

CGAL::Bbox_3 expanded_mesh_bbox(const ExactMesh &mesh, double d)
{
    auto vit = mesh.vertices().begin();
    const auto vend = mesh.vertices().end();
    if (vit == vend)
        return {};
    CGAL::Bbox_3 box = mesh.point(*vit).bbox();
    for (++vit; vit != vend; ++vit)
        box += mesh.point(*vit).bbox();
    return expanded_box(box, d).bbox();
}

bool subtract(ExactMesh &body, ExactMesh &tool, ExactMesh &out)
{
    const auto body_tags = body.add_property_map<Face, bool>(cut_property, false).first;
    const auto tool_tags = tool.add_property_map<Face, bool>(cut_property, false).first;
    const auto out_tags = out.add_property_map<Face, bool>(cut_property, false).first;
    const auto body_src = body.add_property_map<Face, uint32_t>(source_property, UINT32_MAX).first;
    const auto tool_src = tool.add_property_map<Face, uint32_t>(source_property, UINT32_MAX).first;
    const auto out_src = out.add_property_map<Face, uint32_t>(source_property, UINT32_MAX).first;
    CutVisitor visitor(tool, body_tags, tool_tags, out_tags, body_src, tool_src, out_src);
    return PMP::corefine_and_compute_difference(body, tool, out, CGAL::parameters::visitor(visitor));
}

bool near_triangles(const Triangle &a, const Triangle &b, const Kernel::FT &distance_sq)
{
    if (CGAL::do_intersect(a, b))
        return true;
    for (int i = 0; i < 3; ++i) {
        if (CGAL::squared_distance(a[i], b) <= distance_sq || CGAL::squared_distance(b[i], a) <= distance_sq)
            return true;
        const Kernel::Segment_3 edge(a[i], a[(i + 1) % 3]);
        for (int j = 0; j < 3; ++j)
            if (CGAL::squared_distance(edge, Kernel::Segment_3(b[j], b[(j + 1) % 3])) <= distance_sq)
                return true;
    }
    return false;
}

bool near_mesh(const Tree &tree, const ExactMesh &mesh, const Triangle &tri, double clearance)
{
    std::vector<Face> nearby;
    tree.all_intersected_primitives(expanded_box(tri.bbox(), clearance), std::back_inserter(nearby));
    const Kernel::FT distance_sq = clearance * clearance;
    return std::any_of(nearby.begin(), nearby.end(), [&](Face f) {
        return near_triangles(tri, triangle(mesh, f), distance_sq);
    });
}

// Only the supporting faces and the ends of this feature may be cut. This
// checks all other surface triangles, even a wall completely inside a cutter.
bool check_protected_faces(const Analysis &a, const BoundsTree *work_bvh, const std::vector<int> &patches,
    const ExactMesh &cutter, double reference_wall, bool &thin, const Cancelled &cancelled)
{
    const Tree tree(cutter.faces().begin(), cutter.faces().end(), cutter);
    const CGAL::Side_of_triangle_mesh<ExactMesh, Kernel> side(tree);
    const auto region = expanded_box(tree.bbox(), std::max(a.tolerance, reference_wall)).bbox();
    const std::unordered_set<int> allowed(patches.begin(), patches.end());

    auto test_face = [&](size_t i) -> bool {
        if (allowed.count(a.face_patch[i]) > 0)
            return true;
        const auto &f = a.mesh.indices[i];
        const Vec3 &p = a.mesh.vertices[f[0]], &q = a.mesh.vertices[f[1]], &r = a.mesh.vertices[f[2]];
        const Vec3 lo = p.cwiseMin(q).cwiseMin(r), hi = p.cwiseMax(q).cwiseMax(r);
        if (!CGAL::do_overlap(region, CGAL::Bbox_3(lo.x(), lo.y(), lo.z(), hi.x(), hi.y(), hi.z())))
            return true;
        const Triangle tri(point(p), point(q), point(r));
        if (side(tri[0]) != CGAL::ON_UNBOUNDED_SIDE || near_mesh(tree, cutter, tri, a.tolerance))
            return false;
        if (!thin && reference_wall > a.tolerance && near_mesh(tree, cutter, tri, reference_wall))
            thin = true;
        return true;
    };

    if (work_bvh && !work_bvh->empty()) {
        const float pad = float(a.tolerance * 4. + 1e-4);
        const BoundsTree::BoundingBox query(
            Vec3f(float(region.xmin()) - pad, float(region.ymin()) - pad, float(region.zmin()) - pad),
            Vec3f(float(region.xmax()) + pad, float(region.ymax()) + pad, float(region.zmax()) + pad));
        bool ok = true;
        size_t visited = 0;
        AABBTreeIndirect::traverse(*work_bvh, AABBTreeIndirect::intersecting(query),
            [&](const BoundsTree::Node &node) {
                if ((++visited % 256 == 0 && cancelled()) || !test_face(node.idx)) {
                    ok = false;
                    return false;
                }
                return true;
            });
        return ok && !cancelled();
    }

    for (size_t i = 0; i < a.mesh.indices.size(); ++i) {
        if (i % 512 == 0 && cancelled())
            return false;
        if (!test_face(i))
            return false;
    }
    return true;
}

bool overlap(const ExactMesh &a, const ExactMesh &b, double tolerance)
{
    if (PMP::do_intersect(a, b, CGAL::parameters::do_overlap_test_of_bounded_sides(true)))
        return true;
    const Tree tree(a.faces().begin(), a.faces().end(), a);
    const auto bounds = expanded_box(tree.bbox(), tolerance).bbox();
    return std::any_of(b.faces().begin(), b.faces().end(), [&](Face f) {
        const Triangle tri = triangle(b, f);
        return CGAL::do_overlap(bounds, tri.bbox()) && near_mesh(tree, a, tri, tolerance);
    });
}

struct FloatVertexHash {
    size_t operator()(const std::array<uint32_t, 3> &k) const noexcept
    {
        uint64_t h = 14695981039346656037ull;
        for (uint32_t w : k) {
            h ^= w;
            h *= 1099511628211ull;
        }
        return size_t(h);
    }
};

std::array<uint32_t, 3> float_bits_key(const stl_vertex &v)
{
    std::array<uint32_t, 3> bits;
    for (int i = 0; i < 3; ++i) {
        const float c = v[i] == 0.f ? 0.f : v[i];
        std::memcpy(&bits[i], &c, sizeof(uint32_t));
    }
    return bits;
}

indexed_triangle_set store_mesh(const Analysis &a, const ExactMesh &mesh, CutFaces tags,
    const SourceFacets *src_tags, std::vector<bool> &cut_faces, std::vector<uint32_t> &source_facets)
{
    indexed_triangle_set result;
    result.vertices.reserve(mesh.number_of_vertices());
    result.indices.reserve(mesh.number_of_faces());
    std::unordered_map<std::array<uint32_t, 3>, int, FloatVertexHash> rounded;
    rounded.reserve(mesh.number_of_vertices() * 2);
    std::vector<int> index(mesh.num_vertices(), -1);
    const Eigen::Matrix3d to_work = a.from_work.inverse();
    const double tol_sq = a.tolerance * a.tolerance;
    for (Vertex v : mesh.vertices()) {
        const Point &p = mesh.point(v);
        const Vec3 work(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()));
        const stl_vertex local = (a.local_origin + a.from_work * work).cast<float>();
        if (!local.allFinite() || (to_work * (local.cast<double>() - a.local_origin) - work).squaredNorm() > tol_sq)
            return {};
        const auto [it, added] = rounded.emplace(float_bits_key(local), int(result.vertices.size()));
        if (added)
            result.vertices.push_back(local);
        index[v.idx()] = it->second;
    }
    const uint32_t num_orig_facets = static_cast<uint32_t>(a.mesh.indices.size());
    for (Face f : mesh.faces()) {
        const auto he = mesh.halfedge(f);
        const int i0 = index[mesh.source(he).idx()], i1 = index[mesh.target(he).idx()], i2 = index[mesh.target(mesh.next(he)).idx()];
        // Two exact intersections may round to the same stored coordinate.
        if (i0 != i1 && i1 != i2 && i0 != i2) {
            result.indices.emplace_back(i0, i1, i2);
            const bool is_cut = tags[f];
            cut_faces.push_back(is_cut);
            const uint32_t sf = (!is_cut && src_tags) ? (*src_tags)[f] : UINT32_MAX;
            source_facets.push_back(sf < num_orig_facets ? sf : UINT32_MAX);
        }
    }
    return result;
}

bool valid_surface_exact(ExactMesh &mesh, std::optional<int64_t> euler)
{
    if (mesh.number_of_faces() < 4 || !CGAL::is_closed(mesh) || !CGAL::is_triangle_mesh(mesh))
        return false;
    if (euler && int64_t(mesh.number_of_vertices()) - int64_t(mesh.number_of_edges()) +
            int64_t(mesh.number_of_faces()) != *euler)
        return false;
    auto components = mesh.add_property_map<Face, size_t>("f:edge_finish_component", 0).first;
    if (PMP::connected_components(mesh, components) != 1)
        return false;
    mesh.remove_property_map(components);
    std::vector<ExactMesh::Halfedge_index> non_manifold;
    PMP::non_manifold_vertices(mesh, std::back_inserter(non_manifold));
    if (!non_manifold.empty())
        return false;
    for (auto f : mesh.faces())
        if (PMP::is_degenerate_triangle_face(f, mesh))
            return false;
    return true;
}

bool valid_cutter_body(ExactMesh &mesh, int64_t euler)
{
    return valid_surface_exact(mesh, euler) && PMP::volume(mesh) > 0 && !PMP::does_self_intersect(mesh);
}

bool workspace_frame_triangles_valid(const indexed_triangle_set &stored, const Eigen::Matrix3d &metric,
    const Vec3 &origin, bool check_positive_volume)
{
    if (stored.vertices.size() < 4 || stored.indices.size() < 4)
        return false;
    std::vector<Vec3> work_verts;
    work_verts.reserve(stored.vertices.size());
    for (const stl_vertex &v : stored.vertices) {
        const Vec3 p = metric * (v.cast<double>() - origin);
        if (!p.allFinite())
            return false;
        work_verts.push_back(p);
    }
    double vol6 = 0.;
    for (const auto &f : stored.indices) {
        const Vec3 &p0 = work_verts[f[0]], &p1 = work_verts[f[1]], &p2 = work_verts[f[2]];
        const Vec3 cross = (p1 - p0).cross(p2 - p0);
        if (!cross.allFinite() || cross.squaredNorm() <= 0.)
            return false;
        if (check_positive_volume)
            vol6 += p0.dot(p1.cross(p2));
    }
    return !check_positive_volume || (std::isfinite(vol6) && vol6 > 0.);
}

bool all_workspace_triangles_valid(const Analysis &a, const indexed_triangle_set &stored)
{
    if (stored.vertices.empty() || stored.indices.empty())
        return false;
    const Eigen::Matrix3d to_work = a.from_work.inverse();
    if (!to_work.allFinite())
        return false;
    if (!workspace_frame_triangles_valid(stored, to_work, a.local_origin, true))
        return false;
    const Vec3 new_origin = stored.vertices.front().cast<double>();
    if ((new_origin - a.local_origin).squaredNorm() > 0. &&
        !workspace_frame_triangles_valid(stored, to_work, new_origin, true))
        return false;
    if ((to_work - Eigen::Matrix3d::Identity()).squaredNorm() > 1e-24 &&
        !workspace_frame_triangles_valid(stored, Eigen::Matrix3d::Identity(), new_origin, true))
        return false;
    return true;
}

Result store_checked(const Analysis &a, const ExactMesh &mesh, bool thin, size_t edge)
{
    std::vector<bool> cut_faces;
    std::vector<uint32_t> source_facets;
    cut_faces.reserve(mesh.number_of_faces());
    source_facets.reserve(mesh.number_of_faces());
    const auto [src_map, has_src] = mesh.property_map<Face, uint32_t>(source_property);
    indexed_triangle_set stored = store_mesh(
        a, mesh, mesh.property_map<Face, bool>(cut_property).first,
        has_src ? &src_map : nullptr, cut_faces, source_facets);
    if (!fast_valid_mesh_full(stored.vertices, stored.indices, a.euler) ||
        !all_workspace_triangles_valid(a, stored))
        return {{}, Error::BooleanFailed, edge};
    return {std::move(stored), Error::None, 0, thin, {}, std::move(cut_faces), std::move(source_facets)};
}

Result store_result(const Analysis &a, const ExactMesh &mesh, bool thin, size_t edge, const Cancelled &cancelled)
{
    Result stored = store_checked(a, mesh, thin, edge);
    // Tiny cut edges can survive the first float conversion but collapse on a
    // subsequent bore resize. Prefer a checked simplification in that case too.

    std::set<std::array<double, 3>> original;
    for (const Vec3 &v : a.mesh.vertices)
        original.insert({v.x(), v.y(), v.z()});

    // Float rounding can fold a needle triangle at the end of a newly machined face or where
    // a cut edge meets an existing vertex within sub-tolerance distance. Retry after collapsing
    // only sub-tolerance cut edges while keeping every input vertex strictly fixed in place.
    for (double max_len : {a.tolerance / 2., a.tolerance / 8.}) {
        if (cancelled())
            return {{}, Error::Cancelled};
        ExactMesh repaired = mesh;
        auto input_vertex = [&](Vertex v) {
            const Point &p = repaired.point(v);
            return original.count({CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())}) != 0;
        };
        using MeshEdge = ExactMesh::Edge_index;
        std::vector<MeshEdge> short_edges;
        const Kernel::FT max_length_sq = max_len * max_len;
        for (MeshEdge e : repaired.edges()) {
            const auto h = repaired.halfedge(e);
            const Vertex u = repaired.source(h), v = repaired.target(h);
            const bool in_u = input_vertex(u), in_v = input_vertex(v);
            if (in_u && in_v)
                continue;
            if (CGAL::squared_distance(repaired.point(u), repaired.point(v)) <= max_length_sq)
                short_edges.push_back(e);
        }
        if (short_edges.empty())
            continue;

        std::set<Vertex> moved;
        bool collapsed_any = false;
        for (MeshEdge e : short_edges) {
            if (cancelled())
                return {{}, Error::Cancelled};
            if (repaired.is_removed(e))
                continue;
            const auto h = repaired.halfedge(e);
            const Vertex u = repaired.source(h), v = repaired.target(h);
            const bool in_u = input_vertex(u), in_v = input_vertex(v);
            if (in_u && in_v)
                continue;
            if (CGAL::squared_distance(repaired.point(u), repaired.point(v)) > max_length_sq)
                continue;
            if (in_u != in_v) {
                const Vertex v_in  = in_u ? u : v;
                const Vertex v_cut = in_u ? v : u;
                if (moved.count(v_cut) || !CGAL::Euler::does_satisfy_link_condition(e, repaired))
                    continue;
                const Point fixed_pt = repaired.point(v_in);
                const Vertex survivor = CGAL::Euler::collapse_edge(e, repaired);
                repaired.point(survivor) = fixed_pt;
                collapsed_any = true;
            } else {
                if (moved.count(u) || moved.count(v) || !CGAL::Euler::does_satisfy_link_condition(e, repaired))
                    continue;
                // Never move a non-input survivor a second time, so each vertex displacement stays bounded.
                moved.insert(CGAL::Euler::collapse_edge(e, repaired));
                collapsed_any = true;
            }
        }
        if (!collapsed_any || !valid_surface_exact(repaired, a.euler) || PMP::volume(repaired) <= 0)
            continue;
        Result candidate = store_checked(a, repaired, thin, edge);
        if (candidate.error == Error::None)
            return candidate;
    }

    // When a fillet/chamfer rim lands tangentially on an existing flat-face edge,
    // exact corefinement can produce a sub-micron-tall triangle (A, B, C) whose
    // vertex A lies virtually on the long edge BC and rounds collinear in float32.
    // Flipping BC -> AD splits the adjacent coplanar face cleanly at A without
    // moving any vertex.
    {
        ExactMesh repaired = mesh;
        auto cut_map = repaired.property_map<Face, bool>(cut_property).first;
        auto [src_map, has_src] = repaired.property_map<Face, uint32_t>(source_property);
        const Eigen::Matrix3d to_work = a.from_work.inverse();
        auto stored_pt = [&](Vertex v) -> Vec3 {
            const Point &p = repaired.point(v);
            const Vec3 work(CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z()));
            const stl_vertex local = (a.local_origin + a.from_work * work).cast<float>();
            return to_work * (local.cast<double>() - a.local_origin);
        };
        auto exact_pt = [&](Vertex v) -> Vec3 {
            const Point &p = repaired.point(v);
            return {CGAL::to_double(p.x()), CGAL::to_double(p.y()), CGAL::to_double(p.z())};
        };
        bool flipped_any = false;
        for (int pass = 0; pass < 3; ++pass) {
            bool pass_flipped = false;
            std::vector<Face> deg_faces;
            for (Face f : repaired.faces()) {
                const auto he = repaired.halfedge(f);
                const Vec3 p0 = stored_pt(repaired.source(he));
                const Vec3 p1 = stored_pt(repaired.target(he));
                const Vec3 p2 = stored_pt(repaired.target(repaired.next(he)));
                if ((p1 - p0).cross(p2 - p0).squaredNorm() <= 0.)
                    deg_faces.push_back(f);
            }
            if (deg_faces.empty())
                break;
            for (Face f : deg_faces) {
                if (cancelled())
                    return {{}, Error::Cancelled};
                if (repaired.is_removed(f))
                    continue;
                const auto h0 = repaired.halfedge(f);
                const auto h1 = repaired.next(h0);
                const auto h2 = repaired.next(h1);
                // Re-check degeneracy in case an earlier flip already resolved this face.
                const Vec3 sp0 = stored_pt(repaired.source(h0));
                const Vec3 sp1 = stored_pt(repaired.target(h0));
                const Vec3 sp2 = stored_pt(repaired.target(h1));
                if ((sp1 - sp0).cross(sp2 - sp0).squaredNorm() > 0.)
                    continue;
                // Choose the longest edge (B -> C) opposite vertex A.
                std::array<ExactMesh::Halfedge_index, 3> hs{h0, h1, h2};
                ExactMesh::Halfedge_index he_long = hs[0];
                double max_len2 = -1.;
                for (auto h : hs) {
                    const double d2 = (exact_pt(repaired.target(h)) - exact_pt(repaired.source(h))).squaredNorm();
                    if (d2 > max_len2) {
                        max_len2 = d2;
                        he_long = h;
                    }
                }
                const auto opp = repaired.opposite(he_long);
                if (repaired.is_border(opp) || repaired.is_border(he_long))
                    continue;
                const Face opp_f = repaired.face(opp);
                if (opp_f == f)
                    continue;
                const Vertex vb = repaired.source(he_long);
                const Vertex vc = repaired.target(he_long);
                const Vertex va = repaired.target(repaired.next(he_long));
                const Vertex vd = repaired.target(repaired.next(opp));
                if (va == vd || CGAL::edge(va, vd, repaired).second)
                    continue;
                // Confirm A lies near the open segment (B, C) and nearly coplanar with opp_f.
                const Vec3 pb = exact_pt(vb), pc = exact_pt(vc), pa = exact_pt(va), pd = exact_pt(vd);
                const Vec3 bc = pc - pb;
                const double bc2 = bc.squaredNorm();
                if (bc2 <= 0.)
                    continue;
                const double t = (pa - pb).dot(bc) / bc2;
                if (t <= 1e-4 || t >= 1. - 1e-4)
                    continue;
                const Vec3 opp_n_raw = (pb - pc).cross(pd - pc);
                const double opp_n_len = opp_n_raw.norm();
                if (opp_n_len <= 0.)
                    continue;
                const Vec3 opp_n = opp_n_raw / opp_n_len;
                const double plane_dist = std::abs(opp_n.dot(pa - pc));
                if (plane_dist > a.tolerance * 0.25)
                    continue;
                // Ensure both resulting triangles (B, D, A) and (D, C, A) are non-degenerate in float32
                // and oriented consistently with opp_f (same outward normal direction).
                const Vec3 sb = stored_pt(vb), sc = stored_pt(vc), sa = stored_pt(va), sd = stored_pt(vd);
                const Vec3 n1 = (sd - sb).cross(sa - sb);
                const Vec3 n2 = (sc - sd).cross(sa - sd);
                if (n1.squaredNorm() <= 0. || n2.squaredNorm() <= 0.)
                    continue;
                if (n1.normalized().dot(opp_n) < 0.99 || n2.normalized().dot(opp_n) < 0.99)
                    continue;
                const bool opp_cut = cut_map[opp_f];
                const uint32_t opp_src = has_src ? src_map[opp_f] : UINT32_MAX;
                CGAL::Euler::flip_edge(he_long, repaired);
                const Face nf0 = repaired.face(he_long);
                const Face nf1 = repaired.face(repaired.opposite(he_long));
                if (nf0 != ExactMesh::null_face()) {
                    cut_map[nf0] = opp_cut;
                    if (has_src) src_map[nf0] = opp_src;
                }
                if (nf1 != ExactMesh::null_face()) {
                    cut_map[nf1] = opp_cut;
                    if (has_src) src_map[nf1] = opp_src;
                }
                flipped_any = true;
                pass_flipped = true;
            }
            if (!pass_flipped)
                break;
        }
        if (flipped_any && valid_surface_exact(repaired, a.euler) && PMP::volume(repaired) > 0) {
            Result candidate = store_checked(a, repaired, thin, edge);
            if (candidate.error == Error::None)
                return candidate;
        }
    }
    return stored;
}
} // namespace

struct MeshValidationCache {
    std::mutex mutex;
    // Incremental validation state (bound to Analysis::original_vertices / source.mesh.indices)
    bool inc_initialized = false;
    bool inc_source_valid = false;
    double inc_source_vol6 = 0.;
    BoundsTree inc_bounds;

    // Hierarchical per-patch lazy BVHs for O(changed_boundary) cold-start validation
    std::vector<std::vector<int>> patch_faces;
    std::vector<BoundsTree::BoundingBox> patch_boxes;
    std::vector<BoundsTree> patch_trees;

    // Full edited-mesh validation state (bound to valid_edited_mesh() reference mesh)
    bool full_initialized = false;
    bool full_valid = false;
    double full_vol6 = 0.;
    indexed_triangle_set full_reference;
    BoundsTree full_bounds;

    // Cached work-space BVH and validity for edge-finishing operations
    bool work_initialized = false;
    bool work_valid = false;
    BoundsTree work_bounds;
};

std::shared_ptr<MeshValidationCache> make_mesh_validation_cache()
{
    return std::make_shared<MeshValidationCache>();
}

namespace {
bool check_changed_faces_internal(const indexed_triangle_set &mesh, const std::vector<size_t> &changed_output_faces,
    const Analysis *topology_unchanged_source)
{
    for (size_t f : changed_output_faces)
        if (!is_non_degenerate_triangle(mesh.vertices, mesh.indices[f]))
            return false;
    if (changed_output_faces.size() <= 1)
        return true;

    if (changed_output_faces.size() <= 48) {
        std::vector<BoundsTree::BoundingBox> boxes(changed_output_faces.size());
        for (size_t i = 0; i < changed_output_faces.size(); ++i)
            boxes[i] = triangle_bounds(mesh.vertices, mesh.indices[changed_output_faces[i]]);
        for (size_t i = 0; i < changed_output_faces.size(); ++i)
            for (size_t j = i + 1; j < changed_output_faces.size(); ++j)
                if (boxes[i].intersects(boxes[j]) &&
                    triangles_intersect_exact(mesh.vertices, mesh.indices[changed_output_faces[i]], mesh.indices[changed_output_faces[j]]))
                    return false;
        return true;
    }

    // When a large planar patch moves rigidly/affinely with unchanged topology (e.g., dense-boss cap),
    // verify its 2D injectivity on the output mesh and prune intra-patch pairs!
    if (topology_unchanged_source && changed_output_faces.size() >= 128) {
        const auto &src = *topology_unchanged_source;
        std::unordered_map<int, std::vector<int>> by_patch;
        for (size_t f : changed_output_faces)
            by_patch[src.face_patch[f]].push_back(int(f));

        std::vector<int> sub_patch_of;
        std::vector<int> local_safe_patch(changed_output_faces.size(), -1);
        std::unordered_map<size_t, size_t> face_to_local;
        bool has_large = false;
        for (const auto &[p, list] : by_patch)
            if (list.size() >= 64) {
                has_large = true;
                break;
            }
        if (has_large) {
            sub_patch_of.assign(mesh.indices.size(), -1);
            face_to_local.reserve(changed_output_faces.size() * 2);
            for (size_t i = 0; i < changed_output_faces.size(); ++i) {
                const size_t f = changed_output_faces[i];
                sub_patch_of[f] = src.face_patch[f];
                face_to_local.emplace(f, i);
            }
            const int nv = int(mesh.vertices.size());
            std::vector<int> b_mark(nv, -1), v_seen(nv, -1), nxt(nv, -1), indeg(nv, 0);
            int tok = 0;
            for (const auto &[p, list] : by_patch) {
                if (list.size() >= 64 &&
                    verify_single_patch_2d_injective(mesh.vertices, mesh.indices, src.face_neighbors, src.incident,
                        list, sub_patch_of, p, b_mark, v_seen, nxt, indeg, tok)) {
                    for (int f : list)
                        local_safe_patch[face_to_local[size_t(f)]] = p;
                }
            }
        }
        // Only insert unverified changed faces and verified-patch faces touching another group's bbox!
        std::unordered_map<int, BoundsTree::BoundingBox> group_boxes;
        BoundsTree::BoundingBox unverified_box;
        bool has_unverified = false;
        std::vector<BoundsTree::BoundingBox> local_boxes(changed_output_faces.size());
        for (size_t i = 0; i < changed_output_faces.size(); ++i) {
            local_boxes[i] = triangle_bounds(mesh.vertices, mesh.indices[changed_output_faces[i]]);
            const int sp = local_safe_patch[i];
            if (sp >= 0)
                group_boxes[sp].extend(local_boxes[i]);
            else {
                unverified_box.extend(local_boxes[i]);
                has_unverified = true;
            }
        }
        std::vector<TriangleBounds> local_items;
        std::vector<int> filtered_safe_patch;
        std::vector<size_t> filtered_faces;
        for (size_t i = 0; i < changed_output_faces.size(); ++i) {
            const int sp = local_safe_patch[i];
            bool keep = (sp < 0);
            if (!keep) {
                if (has_unverified && local_boxes[i].intersects(unverified_box))
                    keep = true;
                else {
                    for (const auto &[other_p, obox] : group_boxes)
                        if (other_p != sp && local_boxes[i].intersects(obox)) {
                            keep = true;
                            break;
                        }
                }
            }
            if (keep) {
                const size_t idx = filtered_faces.size();
                filtered_faces.push_back(changed_output_faces[i]);
                filtered_safe_patch.push_back(sp);
                local_items.push_back({idx, local_boxes[i]});
            }
        }
        if (local_items.size() <= 1)
            return true;
        BoundsTree local_tree;
        local_tree.build(std::move(local_items));
        const std::vector<int> node_patch = build_node_patch_tags(local_tree, filtered_safe_patch);

        // Dual-tree traversal over local_tree mapping local index -> filtered_faces[idx]
        const auto &nodes = local_tree.nodes();
        struct Pair { size_t a, b; };
        std::vector<Pair> stack;
        stack.reserve(64);
        stack.push_back({0, 0});
        while (!stack.empty()) {
            const auto [a, b] = stack.back();
            stack.pop_back();
            const auto &na = nodes[a], &nb = nodes[b];
            if (!na.is_valid() || !nb.is_valid())
                continue;
            if (a == b) {
                if (na.is_leaf() || node_patch[a] >= 0)
                    continue;
                const size_t l = BoundsTree::left_child_idx(a), r = BoundsTree::right_child_idx(a);
                stack.push_back({l, r});
                stack.push_back({r, r});
                stack.push_back({l, l});
                continue;
            }
            if (node_patch[a] >= 0 && node_patch[a] == node_patch[b])
                continue;
            if (!na.bbox.intersects(nb.bbox))
                continue;
            if (na.is_leaf() && nb.is_leaf()) {
                const size_t fa = filtered_faces[na.idx], fb = filtered_faces[nb.idx];
                if (triangles_intersect_exact(mesh.vertices, mesh.indices[fa], mesh.indices[fb]))
                    return false;
                continue;
            }
            if (nb.is_leaf() || (!na.is_leaf() && na.bbox.sizes().maxCoeff() >= nb.bbox.sizes().maxCoeff())) {
                stack.push_back({BoundsTree::right_child_idx(a), b});
                stack.push_back({BoundsTree::left_child_idx(a), b});
            } else {
                stack.push_back({a, BoundsTree::right_child_idx(b)});
                stack.push_back({a, BoundsTree::left_child_idx(b)});
            }
        }
        return true;
    }

    std::vector<TriangleBounds> local_items;
    local_items.reserve(changed_output_faces.size());
    for (size_t i = 0; i < changed_output_faces.size(); ++i)
        local_items.push_back({i, triangle_bounds(mesh.vertices, mesh.indices[changed_output_faces[i]])});
    BoundsTree local_tree;
    local_tree.build(std::move(local_items));
    bool hit = false;
    for (size_t i = 0; i < changed_output_faces.size() && !hit; ++i) {
        const size_t fa = changed_output_faces[i];
        const auto box = triangle_bounds(mesh.vertices, mesh.indices[fa]);
        AABBTreeIndirect::traverse(local_tree, AABBTreeIndirect::intersecting(box),
            [&](const BoundsTree::Node &node) {
                if (node.idx > i &&
                    triangles_intersect_exact(mesh.vertices, mesh.indices[fa], mesh.indices[changed_output_faces[node.idx]])) {
                    hit = true;
                    return false;
                }
                return true;
            });
    }
    return !hit;
}

bool check_changed_faces_against_bvh(const indexed_triangle_set &mesh, const BoundsTree &source_bounds,
    const std::vector<stl_triangle_vertex_indices> &source_indices, const std::vector<size_t> &changed_output_faces,
    const std::vector<char> *excluded_source_faces, const std::vector<int> *source_to_output_vertex)
{
    if (!check_changed_faces_internal(mesh, changed_output_faces, nullptr))
        return false;

    bool hit = false;
    for (size_t fa : changed_output_faces) {
        const auto &ta = mesh.indices[fa];
        const auto box = triangle_bounds(mesh.vertices, ta);
        AABBTreeIndirect::traverse(source_bounds, AABBTreeIndirect::intersecting(box),
            [&](const BoundsTree::Node &node) {
                const size_t src_f = node.idx;
                if (excluded_source_faces && (*excluded_source_faces)[src_f])
                    return true;
                stl_triangle_vertex_indices tb = source_indices[src_f];
                if (source_to_output_vertex) {
                    tb[0] = (*source_to_output_vertex)[tb[0]];
                    tb[1] = (*source_to_output_vertex)[tb[1]];
                    tb[2] = (*source_to_output_vertex)[tb[2]];
                }
                if (triangles_intersect_exact(mesh.vertices, ta, tb)) {
                    hit = true;
                    return false;
                }
                return true;
            });
        if (hit)
            return false;
    }
    return true;
}
} // namespace

bool valid_edited_mesh_incremental(const indexed_triangle_set &mesh, const Analysis &source,
    const std::vector<size_t> &changed_output_faces, const std::vector<char> &excluded_source_faces,
    const std::vector<int> *source_to_output_vertex, bool topology_unchanged, MeshValidationCache *storage)
{
    if (!storage || changed_output_faces.size() > mesh.indices.size() / 3)
        return fast_valid_mesh_full(mesh.vertices, mesh.indices, source.euler);

    auto &cache = *storage;
    std::unique_lock lock(cache.mutex);
    if (!cache.inc_initialized) {
        cache.inc_source_valid = validate_source_with_analysis(
            source, cache.patch_faces, cache.patch_boxes, cache.inc_bounds, cache.inc_source_vol6);
        if (cache.inc_source_valid && !cache.patch_faces.empty())
            cache.patch_trees.resize(cache.patch_faces.size());
        cache.inc_initialized = true;
    }
    if (!cache.inc_source_valid)
        return false;

    if (!topology_unchanged) {
        if (!fast_valid_surface(mesh.vertices, mesh.indices, source.euler))
            return false;
    } else {
        if (changed_output_faces.empty())
            return true;
        const Vec3 origin = source.original_vertices[source.mesh.indices[0][0]].cast<double>();
        double vol6 = cache.inc_source_vol6;
        for (size_t f : changed_output_faces) {
            vol6 -= triangle_volume6(source.original_vertices, source.mesh.indices[f], origin);
            vol6 += triangle_volume6(mesh.vertices, mesh.indices[f], origin);
        }
        if (vol6 <= 1e-6 && !positive_signed_volume_exact(mesh.vertices, mesh.indices))
            return false;
    }

    if (!check_changed_faces_internal(mesh, changed_output_faces, topology_unchanged ? &source : nullptr))
        return false;

    // If fallback global BVH was built (many small patches), query it directly.
    if (cache.patch_faces.empty()) {
        bool hit = false;
        for (size_t fa : changed_output_faces) {
            const auto &ta = mesh.indices[fa];
            const auto box = triangle_bounds(mesh.vertices, ta);
            AABBTreeIndirect::traverse(cache.inc_bounds, AABBTreeIndirect::intersecting(box),
                [&](const BoundsTree::Node &node) {
                    const size_t src_f = node.idx;
                    if (excluded_source_faces[src_f])
                        return true;
                    stl_triangle_vertex_indices tb = source.mesh.indices[src_f];
                    if (source_to_output_vertex) {
                        tb[0] = (*source_to_output_vertex)[tb[0]];
                        tb[1] = (*source_to_output_vertex)[tb[1]];
                        tb[2] = (*source_to_output_vertex)[tb[2]];
                    }
                    if (triangles_intersect_exact(mesh.vertices, ta, tb)) {
                        hit = true;
                        return false;
                    }
                    return true;
                });
            if (hit)
                return false;
        }
        return true;
    }

    // Hierarchical per-patch query: skip untouched patches completely and lazily build BVHs
    // only for patches whose bbox overlaps the changed faces' bboxes.
    std::vector<BoundsTree::BoundingBox> changed_boxes(changed_output_faces.size());
    BoundsTree::BoundingBox total_changed_box;
    for (size_t i = 0; i < changed_output_faces.size(); ++i) {
        changed_boxes[i] = triangle_bounds(mesh.vertices, mesh.indices[changed_output_faces[i]]);
        total_changed_box.extend(changed_boxes[i]);
    }

    for (size_t p = 0; p < cache.patch_faces.size(); ++p) {
        if (!cache.patch_boxes[p].intersects(total_changed_box))
            continue;
        const auto &pbox = cache.patch_boxes[p];
        const BoundsTree::BoundingBox overlap_box = pbox.intersection(total_changed_box);
        std::vector<size_t> active_changed;
        for (size_t i = 0; i < changed_output_faces.size(); ++i)
            if (changed_boxes[i].intersects(overlap_box))
                active_changed.push_back(i);
        if (active_changed.empty())
            continue;

        const auto &pfaces = cache.patch_faces[p];
        if (cache.patch_trees[p].empty()) {
            // Before building a full patch BVH, check how many non-excluded source faces actually touch overlap_box.
            std::vector<TriangleBounds> overlap_src;
            for (int f : pfaces) {
                if (excluded_source_faces[f])
                    continue;
                const auto sb = triangle_bounds(source.original_vertices, source.mesh.indices[f]);
                if (sb.intersects(overlap_box))
                    overlap_src.push_back({size_t(f), sb});
            }
            if (overlap_src.empty())
                continue;
            if (overlap_src.size() <= 128 && active_changed.size() <= 128) {
                for (size_t ci : active_changed) {
                    const auto &cbox = changed_boxes[ci];
                    const auto &ta = mesh.indices[changed_output_faces[ci]];
                    for (const auto &sitem : overlap_src) {
                        if (!cbox.intersects(sitem.bounds))
                            continue;
                        stl_triangle_vertex_indices tb = source.mesh.indices[sitem.face];
                        if (source_to_output_vertex) {
                            tb[0] = (*source_to_output_vertex)[tb[0]];
                            tb[1] = (*source_to_output_vertex)[tb[1]];
                            tb[2] = (*source_to_output_vertex)[tb[2]];
                        }
                        if (triangles_intersect_exact(mesh.vertices, ta, tb))
                            return false;
                    }
                }
                continue;
            }
            std::vector<TriangleBounds> items;
            items.reserve(pfaces.size());
            for (int f : pfaces)
                items.push_back({size_t(f), triangle_bounds(source.original_vertices, source.mesh.indices[f])});
            cache.patch_trees[p].build(std::move(items));
        }

        bool hit = false;
        const auto &ptree = cache.patch_trees[p];
        for (size_t ci : active_changed) {
            const auto &ta = mesh.indices[changed_output_faces[ci]];
            AABBTreeIndirect::traverse(ptree, AABBTreeIndirect::intersecting(changed_boxes[ci]),
                [&](const BoundsTree::Node &node) {
                    const size_t src_f = node.idx;
                    if (excluded_source_faces[src_f])
                        return true;
                    stl_triangle_vertex_indices tb = source.mesh.indices[src_f];
                    if (source_to_output_vertex) {
                        tb[0] = (*source_to_output_vertex)[tb[0]];
                        tb[1] = (*source_to_output_vertex)[tb[1]];
                        tb[2] = (*source_to_output_vertex)[tb[2]];
                    }
                    if (triangles_intersect_exact(mesh.vertices, ta, tb)) {
                        hit = true;
                        return false;
                    }
                    return true;
                });
            if (hit)
                return false;
        }
    }
    return true;
}

bool valid_edited_mesh(const indexed_triangle_set &mesh, int64_t euler, MeshValidationCache *storage)
{
    if (!storage)
        return fast_valid_mesh_full(mesh.vertices, mesh.indices, euler);

    auto &cache = *storage;
    std::unique_lock lock(cache.mutex);
    if (!cache.full_initialized) {
        BoundsTree tree;
        double vol6 = 0.;
        if (!fast_valid_mesh_full(mesh.vertices, mesh.indices, euler, &tree, &vol6))
            return false;
        cache.full_reference = mesh;
        cache.full_bounds = std::move(tree);
        cache.full_vol6 = vol6;
        cache.full_valid = true;
        cache.full_initialized = true;
        return true;
    }
    if (!cache.full_valid || cache.full_reference.vertices.size() != mesh.vertices.size() ||
        cache.full_reference.indices != mesh.indices) {
        lock.unlock();
        return fast_valid_mesh_full(mesh.vertices, mesh.indices, euler);
    }

    std::vector<char> modified(mesh.vertices.size(), false);
    bool any_modified = false;
    for (size_t i = 0; i < modified.size(); ++i)
        if (cache.full_reference.vertices[i] != mesh.vertices[i]) {
            modified[i] = true;
            any_modified = true;
        }
    if (!any_modified)
        return true;

    const size_t limit = mesh.indices.size() / 3;
    std::vector<char> excluded(mesh.indices.size(), false);
    std::vector<size_t> changed_faces;
    for (size_t f = 0; f < mesh.indices.size(); ++f) {
        const auto &t = mesh.indices[f];
        if (modified[t[0]] || modified[t[1]] || modified[t[2]]) {
            excluded[f] = true;
            changed_faces.push_back(f);
            if (changed_faces.size() > limit) {
                lock.unlock();
                return fast_valid_mesh_full(mesh.vertices, mesh.indices, euler);
            }
        }
    }

    const Vec3 origin = cache.full_reference.vertices[cache.full_reference.indices[0][0]].cast<double>();
    double vol6 = cache.full_vol6;
    for (size_t f : changed_faces) {
        vol6 -= triangle_volume6(cache.full_reference.vertices, cache.full_reference.indices[f], origin);
        vol6 += triangle_volume6(mesh.vertices, mesh.indices[f], origin);
    }
    if (vol6 <= 1e-6 && !positive_signed_volume_exact(mesh.vertices, mesh.indices))
        return false;

    return check_changed_faces_against_bvh(mesh, cache.full_bounds, cache.full_reference.indices, changed_faces, &excluded, nullptr);
}

static Result finish_once(const Analysis &a, const std::vector<size_t> &edges, Operation operation,
    double size, double reference_wall, const Cancelled &cancelled, bool extend_bore)
{
    const Limits limit = limits(a, edges, operation);
    if (limit.error != Error::None)
        return {{}, limit.error, limit.limiting_edge, false, limit.other_edge};
    if (!std::isfinite(size) || size <= a.tolerance)
        return {{}, Error::InvalidSize};
    if (size > limit.maximum)
        return {{}, Error::TooLarge, limit.limiting_edge, false, limit.other_edge};
    size_t active = edges.front();
    try {
        if (cancelled())
            return {{}, Error::Cancelled};

        if (!a.validation_cache)
            a.validation_cache = make_mesh_validation_cache();
        const BoundsTree *work_bvh = nullptr;
        {
            std::unique_lock lock(a.validation_cache->mutex);
            if (!a.validation_cache->work_initialized) {
                a.validation_cache->work_valid = fast_valid_mesh_full(
                    a.mesh.vertices, a.mesh.indices, a.euler, &a.validation_cache->work_bounds);
                a.validation_cache->work_initialized = true;
            }
            if (!a.validation_cache->work_valid)
                return {{}, Error::InvalidMesh};
            work_bvh = &a.validation_cache->work_bounds;
        }

        auto is_closed_planar_chamfer_loop = [&]() -> bool {
            if (operation != Operation::Chamfer || edges.size() < 3 || limit.planar_joints.size() != edges.size())
                return false;
            if (std::any_of(edges.begin(), edges.end(), [&](size_t id) { return a.edges[id].kind != Kind::Straight; }))
                return false;
            std::unordered_map<size_t, size_t> slot;
            slot.reserve(edges.size() * 2);
            for (size_t i = 0; i < edges.size(); ++i)
                slot.emplace(edges[i], i);
            std::vector<std::vector<size_t>> adj(edges.size());
            for (const auto &[ea, eb] : limit.planar_joints) {
                const auto ia = slot.find(ea), ib = slot.find(eb);
                if (ia == slot.end() || ib == slot.end() || ia->second == ib->second)
                    return false;
                adj[ia->second].push_back(ib->second);
                adj[ib->second].push_back(ia->second);
            }
            if (std::any_of(adj.begin(), adj.end(), [](const auto &nb) { return nb.size() != 2; }))
                return false;
            std::vector<uint8_t> seen(edges.size(), 0);
            std::vector<size_t> stack{0};
            seen[0] = 1;
            size_t count = 1;
            while (!stack.empty()) {
                const size_t u = stack.back();
                stack.pop_back();
                for (size_t v : adj[u])
                    if (!seen[v]) {
                        seen[v] = 1;
                        ++count;
                        stack.push_back(v);
                    }
            }
            if (count != edges.size())
                return false;
            return edges.size() != 4 ||
                std::any_of(edges.begin(), edges.end(), [&](size_t id) { return std::abs(std::cos(a.edges[id].angle)) > 1e-6; });
        };

        if (is_closed_planar_chamfer_loop()) {
            if (auto result = MeshFaceEdit::chamfer_planar_loop(a, edges, size, cancelled))
                return std::move(*result);
        }

        std::vector<ExactMesh> cutters;
        std::vector<CGAL::Bbox_3> cutter_boxes;
        std::vector<bool> possible_thin;
        cutters.reserve(edges.size());
        cutter_boxes.reserve(edges.size());
        possible_thin.reserve(edges.size());
        for (size_t id : edges) {
            active = id;
            if (cancelled())
                return {{}, Error::Cancelled};
            std::pair<size_t, size_t> profile_faces;
            const Surface surface = make_cutter(a, id, operation, size, profile_faces, extend_bore);
            ExactMesh cutter = tagged_cutter(surface, profile_faces);
            if (!valid_cutter_body(cutter, a.edges[id].outer_rim ? 0 : 2))
                return {{}, Error::TooLarge, id};
            bool near_protected = false;
            if (!check_protected_faces(a, work_bvh, a.edges[id].patches, cutter, reference_wall, near_protected, cancelled))
                return {{}, cancelled() ? Error::Cancelled : Error::ProtectedFace, id};
            cutter_boxes.push_back(expanded_mesh_bbox(cutter, a.tolerance));
            possible_thin.push_back(near_protected);
            cutters.push_back(std::move(cutter));
        }

        ExactMesh original = make_mesh(a.mesh.vertices, a.mesh.indices);
        {
            auto orig_src = original.add_property_map<Face, uint32_t>(source_property, UINT32_MAX).first;
            uint32_t idx = 0;
            for (Face f : original.faces())
                orig_src[f] = idx++;
        }
        const Kernel::FT initial_volume = PMP::volume(original);
        if (initial_volume <= 0)
            return {{}, Error::InvalidMesh};

        std::vector<std::optional<ExactMesh>> removed(cutters.size());
        auto footprint = [&](size_t i) -> const ExactMesh & {
            if (!removed[i]) {
                ExactMesh body = original, knife = cutters[i];
                removed[i].emplace();
                if (!PMP::corefine_and_compute_intersection(body, knife, *removed[i]) ||
                    removed[i]->number_of_faces() < 4 || !CGAL::is_closed(*removed[i]))
                    throw std::runtime_error("Invalid edge finishing footprint");
            }
            return *removed[i];
        };
        auto is_planar_joint = [&](size_t edge_a, size_t edge_b) {
            return std::find(limit.planar_joints.begin(), limit.planar_joints.end(), std::make_pair(edge_a, edge_b)) != limit.planar_joints.end() ||
                   std::find(limit.planar_joints.begin(), limit.planar_joints.end(), std::make_pair(edge_b, edge_a)) != limit.planar_joints.end();
        };
        // An annular tool encloses the bore's bounding box without touching
        // the bore tool. Cut both together to avoid re-splitting the cap.
        std::set<std::pair<size_t, size_t>> disjoint_nested;
        for (size_t i = 0; i < cutters.size(); ++i)
            for (size_t j = 0; j < i; ++j) {
                if (cancelled())
                    return {{}, Error::Cancelled};
                // A coplanar joint intentionally shares material at the corner.
                if (is_planar_joint(edges[j], edges[i]))
                    continue;
                if (!CGAL::do_overlap(cutter_boxes[j], cutter_boxes[i]))
                    continue;
                if (!overlap(cutters[j], cutters[i], a.tolerance)) {
                    if (a.edges[edges[j]].outer_rim || a.edges[edges[i]].outer_rim)
                        disjoint_nested.emplace(j, i);
                    continue;
                }
                if (overlap(footprint(j), footprint(i), a.tolerance))
                    return {{}, Error::Overlap, edges[i], false, edges[j]};
            }
        bool thin = false;
        if (reference_wall > a.tolerance)
            for (size_t i = 0; i < cutters.size() && !thin; ++i) {
                if (cancelled())
                    return {{}, Error::Cancelled};
                if (possible_thin[i] && !check_protected_faces(a, work_bvh, a.edges[edges[i]].patches, footprint(i), reference_wall, thin, cancelled))
                    return {{}, cancelled() ? Error::Cancelled : Error::ProtectedFace, edges[i]};
            }
        const double min_removed = a.tolerance * a.tolerance * a.tolerance;

        auto subtract_slots_sequential = [&](ExactMesh &body, Kernel::FT &cur_vol,
                                             const std::vector<size_t> &slots, Error &err_out) -> bool {
            for (size_t slot : slots) {
                active = edges[slot];
                if (cancelled()) {
                    err_out = Error::Cancelled;
                    return false;
                }
                ExactMesh knife = cutters[slot], next;
                if (!subtract(body, knife, next) || !valid_surface_exact(next, a.euler)) {
                    err_out = Error::BooleanFailed;
                    return false;
                }
                const Kernel::FT next_volume = PMP::volume(next);
                if (next_volume <= 0) {
                    err_out = Error::BooleanFailed;
                    return false;
                }
                if (cur_vol - next_volume <= min_removed) {
                    err_out = Error::InvalidSize;
                    return false;
                }
                cur_vol = next_volume;
                body = std::move(next);
            }
            err_out = Error::None;
            return true;
        };

        // Detect any 4 straight edges whose planar_joints form a closed 4-cycle on a single
        // support plane, so rectangular outer perimeters use one unified ring cutter even
        // when hole rims or other edges are machined in the same operation.
        std::unordered_map<size_t, size_t> edge_to_slot;
        edge_to_slot.reserve(edges.size() * 2);
        for (size_t i = 0; i < edges.size(); ++i)
            edge_to_slot.emplace(edges[i], i);
        std::vector<std::vector<size_t>> joint_adj(edges.size());
        for (const auto &[ea, eb] : limit.planar_joints) {
            const auto ita = edge_to_slot.find(ea), itb = edge_to_slot.find(eb);
            if (ita != edge_to_slot.end() && itb != edge_to_slot.end() && ita->second != itb->second) {
                const size_t u = ita->second, v = itb->second;
                if (std::find(joint_adj[u].begin(), joint_adj[u].end(), v) == joint_adj[u].end()) {
                    joint_adj[u].push_back(v);
                    joint_adj[v].push_back(u);
                }
            }
        }
        std::vector<std::vector<size_t>> four_cycles;
        std::vector<uint8_t> comp_visited(edges.size(), 0);
        for (size_t i = 0; i < edges.size(); ++i) {
            if (comp_visited[i] || joint_adj[i].empty())
                continue;
            std::vector<size_t> comp;
            comp.push_back(i);
            comp_visited[i] = 1;
            for (size_t k = 0; k < comp.size(); ++k)
                for (size_t nb : joint_adj[comp[k]])
                    if (!comp_visited[nb]) {
                        comp_visited[nb] = 1;
                        comp.push_back(nb);
                    }
            if (comp.size() == 4 &&
                std::all_of(comp.begin(), comp.end(), [&](size_t s) {
                    return joint_adj[s].size() == 2 && a.edges[edges[s]].kind == Kind::Straight;
                }))
                four_cycles.push_back(std::move(comp));
        }

        ExactMesh current_body = original;
        Kernel::FT current_volume = initial_volume;
        std::vector<uint8_t> handled_by_ring(cutters.size(), 0);
        bool any_ring_applied = false;

        for (const auto &cycle_slots : four_cycles) {
            try {
                if (cancelled())
                    return {{}, Error::Cancelled};
                std::vector<size_t> ring_edges;
                ring_edges.reserve(4);
                std::vector<int> patches;
                for (size_t slot : cycle_slots) {
                    const size_t id = edges[slot];
                    ring_edges.push_back(id);
                    patches.insert(patches.end(), a.edges[id].patches.begin(), a.edges[id].patches.end());
                }
                active = ring_edges.front();
                std::pair<size_t, size_t> profiles;
                const Surface surface = make_rectangular_perimeter_cutter(a, ring_edges, operation, size, profiles);
                ExactMesh ring = tagged_cutter(surface, profiles);
                bool unused = false;
                if (valid_cutter_body(ring, 0) && check_protected_faces(a, work_bvh, patches, ring, 0., unused, cancelled)) {
                    if (cancelled())
                        return {{}, Error::Cancelled};
                    ExactMesh body_copy = current_body, next;
                    if (subtract(body_copy, ring, next) && valid_surface_exact(next, a.euler)) {
                        const Kernel::FT next_volume = PMP::volume(next);
                        if (next_volume > 0 && current_volume - next_volume > min_removed) {
                            if (cancelled())
                                return {{}, Error::Cancelled};
                            if (cutters.size() == 4) {
                                Result batch = store_result(a, next, thin, active, cancelled);
                                if (batch.error == Error::None)
                                    return batch;
                            } else {
                                current_body = std::move(next);
                                current_volume = next_volume;
                                for (size_t slot : cycle_slots)
                                    handled_by_ring[slot] = 1;
                                any_ring_applied = true;
                            }
                        }
                    }
                }
            } catch (const std::exception &) {
                // Fall back to individual cutters for this 4-cycle if the ring cannot be applied safely.
            }
        }

        std::vector<size_t> remaining_slots;
        remaining_slots.reserve(cutters.size());
        for (size_t i = 0; i < cutters.size(); ++i)
            if (!handled_by_ring[i])
                remaining_slots.push_back(i);

        // Group remaining cutters into strictly bbox-disjoint batches so plates with many
        // disjoint hole rims (e.g. 32 or 128 holes) execute one multi-component corefinement
        // instead of O(N) full-mesh corefinements, with seamless per-batch sequential fallback.
        std::vector<std::vector<size_t>> disjoint_batches;
        for (size_t slot : remaining_slots) {
            bool placed = false;
            for (auto &batch : disjoint_batches) {
                const bool overlaps_any = std::any_of(batch.begin(), batch.end(), [&](size_t other_slot) {
                    return (CGAL::do_overlap(cutter_boxes[other_slot], cutter_boxes[slot]) &&
                            !disjoint_nested.count({other_slot, slot})) ||
                           is_planar_joint(edges[other_slot], edges[slot]);
                });
                if (!overlaps_any) {
                    batch.push_back(slot);
                    placed = true;
                    break;
                }
            }
            if (!placed)
                disjoint_batches.push_back({slot});
        }

        bool used_multi_batch = false;
        bool remaining_ok = true;
        Error remaining_err = Error::None;
        for (const auto &batch : disjoint_batches) {
            if (cancelled())
                return {{}, Error::Cancelled};
            if (batch.size() > 1) {
                bool batch_applied = false;
                try {
                    active = edges[batch.front()];
                    ExactMesh batch_tool;
                    for (size_t slot : batch)
                        append_cutter_mesh(batch_tool, cutters[slot]);
                    ExactMesh body_copy = current_body, next;
                    if (subtract(body_copy, batch_tool, next) && valid_surface_exact(next, a.euler)) {
                        const Kernel::FT next_volume = PMP::volume(next);
                        if (next_volume > 0 && current_volume - next_volume > double(batch.size()) * min_removed) {
                            current_body = std::move(next);
                            current_volume = next_volume;
                            batch_applied = true;
                            used_multi_batch = true;
                        }
                    }
                } catch (const std::exception &) {
                    batch_applied = false;
                }
                if (batch_applied)
                    continue;
            }
            if (!subtract_slots_sequential(current_body, current_volume, batch, remaining_err)) {
                remaining_ok = false;
                break;
            }
        }

        if (cancelled())
            return {{}, Error::Cancelled};

        if (remaining_ok) {
            Result out_res = store_result(a, current_body, thin, active, cancelled);
            if (out_res.error == Error::None || out_res.error == Error::Cancelled)
                return out_res;
            if (!any_ring_applied && !used_multi_batch)
                return out_res;
        } else if (remaining_err == Error::Cancelled || remaining_err == Error::InvalidSize) {
            return {{}, remaining_err, active};
        } else if (!any_ring_applied && !used_multi_batch) {
            return {{}, remaining_err, active};
        }

        // Safety fallback: run all individual cutters sequentially on the original mesh.
        std::vector<size_t> all_slots(cutters.size());
        for (size_t i = 0; i < cutters.size(); ++i)
            all_slots[i] = i;
        ExactMesh fallback_body = std::move(original);
        Kernel::FT fallback_vol = initial_volume;
        Error fallback_err = Error::None;
        if (!subtract_slots_sequential(fallback_body, fallback_vol, all_slots, fallback_err))
            return {{}, fallback_err, active};
        if (cancelled())
            return {{}, Error::Cancelled};
        return store_result(a, fallback_body, thin, active, cancelled);
    } catch (const std::exception &) {
        return {{}, cancelled() ? Error::Cancelled : Error::BooleanFailed, active};
    }
}

Result finish(const Analysis &a, const std::vector<size_t> &edges, Operation operation,
    double size, double reference_wall, const Cancelled &cancelled)
{
    Result result = finish_once(a, edges, operation, size, reference_wall, cancelled, false);
    // Preserve the simpler, measurable two-ring band whenever possible.
    // Retry only a failed Boolean, with the same size and all safety checks.
    if (result.error == Error::BooleanFailed && !cancelled() &&
        std::any_of(edges.begin(), edges.end(), [&](size_t id) {
            return a.edges[id].kind == Kind::Rim && !a.edges[id].outer_rim;
        }))
        return finish_once(a, edges, operation, size, reference_wall, cancelled, true);
    return result;
}
} // namespace Slic3r::MeshEdgeFinish
