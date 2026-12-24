#include "OCCTWrapper.hpp"

#include "occtwrapper_export.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstring>

#include "BRepAdaptor_Surface.hxx"
#include "BRepBuilderAPI_Transform.hxx"
#include "BRepMesh_IncrementalMesh.hxx"
#include "BRep_Tool.hxx"
#include "GeomAbs_SurfaceType.hxx"
#include "STEPCAFControl_Reader.hxx"
#include "TDataStd_Name.hxx"
#include "TopExp_Explorer.hxx"
#include "TopoDS.hxx"
#include "TopoDS_Builder.hxx"
#include "XCAFApp_Application.hxx"
#include "XCAFDoc_DocumentTool.hxx"
#include "XCAFDoc_ShapeTool.hxx"
#include "gp_Cone.hxx"
#include "gp_Cylinder.hxx"
#include "gp_Pln.hxx"
#include "admesh/stl.h"
#include "libslic3r/Point.hpp"

const double STEP_TRANS_CHORD_ERROR = 0.005;
const double STEP_TRANS_ANGLE_RES = 1;

namespace Slic3r {

struct NamedSolid {
    NamedSolid(const TopoDS_Shape& s,
               const std::string& n) : solid{s}, name{n} {}
    const TopoDS_Shape solid;
    const std::string  name;
};

static void getNamedSolids(const TopLoc_Location& location, const Handle(XCAFDoc_ShapeTool) shapeTool,
                           const TDF_Label label, std::vector<NamedSolid>& namedSolids)
{
    TDF_Label referredLabel{label};
    if (shapeTool->IsReference(label))
        shapeTool->GetReferredShape(label, referredLabel);

    std::string name;
    Handle(TDataStd_Name) shapeName;
    if (referredLabel.FindAttribute(TDataStd_Name::GetID(), shapeName))
        name = TCollection_AsciiString(shapeName->Get()).ToCString();

    TopLoc_Location localLocation = location * shapeTool->GetLocation(label);
    TDF_LabelSequence components;
    if (shapeTool->GetComponents(referredLabel, components)) {
        for (Standard_Integer compIndex = 1; compIndex <= components.Length(); ++compIndex) {
            getNamedSolids(localLocation, shapeTool, components.Value(compIndex), namedSolids);
        }
    } else {
        TopoDS_Shape shape;
        shapeTool->GetShape(referredLabel, shape);
        TopAbs_ShapeEnum shape_type = shape.ShapeType();
        BRepBuilderAPI_Transform transform(shape, localLocation, Standard_True);
        switch (shape_type) {
        case TopAbs_COMPOUND:
            namedSolids.emplace_back(TopoDS::Compound(transform.Shape()), name);
            break;
        case TopAbs_COMPSOLID:
            namedSolids.emplace_back(TopoDS::CompSolid(transform.Shape()), name);
            break;
        case TopAbs_SOLID:
            namedSolids.emplace_back(TopoDS::Solid(transform.Shape()), name);
            break;
        default:
            break;
        }
    }
}

static OCCTFaceTopology extractFaceTopology(const TopoDS_Face &face, const stl_facet *first_facet, size_t num_facets)
{
    OCCTFaceTopology topo;
    const TopAbs_Orientation orient = face.Orientation();
    if (orient != TopAbs_FORWARD && orient != TopAbs_REVERSED)
        return topo;

    const bool reversed = (orient == TopAbs_REVERSED);
    try {
        // BRepAdaptor_Surface incorporates face.Location() into Plane(), Cylinder(), and Cone(),
        // placing analytical origin/axis/radius in the exact same mm frame as the transformed mesh nodes.
        BRepAdaptor_Surface surf(face, Standard_False);
        switch (surf.GetType()) {
        case GeomAbs_Plane: {
            const gp_Pln pln = surf.Plane();
            const gp_Pnt loc = pln.Location();
            gp_Dir       dir = pln.Axis().Direction();
            // Intrinsic parametric normal dP/dU x dP/dV aligns with +Z iff pln.Direct() is true.
            if (!pln.Direct())
                dir.Reverse();
            if (reversed)
                dir.Reverse();
            topo.kind        = OCCTSurfaceKind::Plane;
            topo.is_internal = false;
            topo.origin      = {loc.X(), loc.Y(), loc.Z()};
            topo.axis        = {dir.X(), dir.Y(), dir.Z()};
            topo.radius      = 0.;
            topo.semi_angle  = 0.;
            break;
        }
        case GeomAbs_Cylinder: {
            const gp_Cylinder cyl = surf.Cylinder();
            if (cyl.Radius() <= 0.)
                break;
            const gp_Pnt loc = cyl.Location();
            const gp_Dir dir = cyl.Axis().Direction();
            topo.kind        = OCCTSurfaceKind::Cylinder;
            // Intrinsic normal dP/dU x dP/dV points radially outward iff cyl.Direct() is true.
            // With face reversal, solid outward normal points radially inward (internal bore) iff Direct() == reversed.
            topo.is_internal = (bool(cyl.Direct()) == reversed);
            topo.origin      = {loc.X(), loc.Y(), loc.Z()};
            topo.axis        = {dir.X(), dir.Y(), dir.Z()};
            topo.radius      = cyl.Radius();
            topo.semi_angle  = 0.;
            break;
        }
        case GeomAbs_Cone: {
            const gp_Cone cone = surf.Cone();
            double        semi_ang   = cone.SemiAngle();
            double        ref_radius = cone.RefRadius();
            if (std::abs(semi_ang) <= 1e-12 || ref_radius < 0.)
                break;

            gp_Pnt loc = cone.Location();
            gp_Dir dir = cone.Axis().Direction();

            // Canonicalize so semi_angle > 0 and r(h) = radius + h * tan(semi_angle) >= 0 on the active nappe.
            bool  opposite_nappe = false;
            Vec3d sample_pt      = Vec3d::Zero();
            if (first_facet != nullptr && num_facets > 0) {
                sample_pt = (first_facet[0].vertex[0].cast<double>()
                           + first_facet[0].vertex[1].cast<double>()
                           + first_facet[0].vertex[2].cast<double>()) / 3.0;
                const Vec3d  o(loc.X(), loc.Y(), loc.Z());
                const Vec3d  a(dir.X(), dir.Y(), dir.Z());
                const double v_param = (sample_pt - o).dot(a);
                if (ref_radius + v_param * std::tan(semi_ang) < -1e-6)
                    opposite_nappe = true;
            }
            if (opposite_nappe) {
                loc        = cone.Apex();
                ref_radius = 0.;
                const Vec3d apex_vec(loc.X(), loc.Y(), loc.Z());
                const Vec3d a(dir.X(), dir.Y(), dir.Z());
                if ((sample_pt - apex_vec).dot(a) < 0.)
                    dir.Reverse();
                semi_ang = std::abs(semi_ang);
            } else if (semi_ang < 0.) {
                dir.Reverse();
                semi_ang = -semi_ang;
            }

            topo.kind        = OCCTSurfaceKind::Cone;
            topo.is_internal = (bool(cone.Direct()) == reversed);
            topo.origin      = {loc.X(), loc.Y(), loc.Z()};
            topo.axis        = {dir.X(), dir.Y(), dir.Z()};
            topo.radius      = ref_radius;
            topo.semi_angle  = semi_ang;
            break;
        }
        default:
            break;
        }
    } catch (...) {
        return OCCTFaceTopology{};
    }
    return topo;
}

extern "C" OCCTWRAPPER_EXPORT bool load_step_with_topology(
    const char *path,
    OCCTResult *res,
    std::vector<OCCTVolumeTopology> *topologies,
    std::optional<std::pair<double, double>> deflections)
{
    if (res == nullptr || path == nullptr)
        return false;

    res->error_str.clear();
    res->object_name.clear();
    res->volumes.clear();
    if (topologies != nullptr)
        topologies->clear();

    try {
        std::vector<NamedSolid> namedSolids;
        Handle(TDocStd_Document) document;
        Handle(XCAFApp_Application) application = XCAFApp_Application::GetApplication();
        application->NewDocument(path, document);
        STEPCAFControl_Reader reader;
        reader.SetNameMode(true);
        IFSelect_ReturnStatus stat = reader.ReadFile(path);
        if (stat != IFSelect_RetDone || !reader.Transfer(document)) {
            application->Close(document);
            res->error_str = std::string{"Could not read '"} + path + "'";
            return false;
        }
        Handle(XCAFDoc_ShapeTool) shapeTool = XCAFDoc_DocumentTool::ShapeTool(document->Main());
        TDF_LabelSequence topLevelShapes;
        shapeTool->GetFreeShapes(topLevelShapes);

        Standard_Integer topShapeLength = topLevelShapes.Length() + 1;
        for (Standard_Integer iLabel = 1; iLabel < topShapeLength; ++iLabel)
            getNamedSolids(TopLoc_Location{}, shapeTool, topLevelShapes.Value(iLabel), namedSolids);

        // Support both native and forward-slash path separators on Windows & POSIX.
        const char *last_backslash = std::strrchr(path, '\\');
        const char *last_fwdslash  = std::strrchr(path, '/');
        const char *last_slash     = (last_backslash && last_fwdslash)
                                       ? (std::max)(last_backslash, last_fwdslash)
                                       : (last_backslash ? last_backslash : last_fwdslash);
        res->object_name = std::string((last_slash == nullptr) ? path : last_slash + 1);

        for (const NamedSolid &namedSolid : namedSolids) {
            BRepMesh_IncrementalMesh mesh(
                namedSolid.solid,
                deflections.has_value() ? deflections.value().first  : STEP_TRANS_CHORD_ERROR,
                false,
                deflections.has_value() ? deflections.value().second : STEP_TRANS_ANGLE_RES,
                true);

            res->volumes.emplace_back();
            if (topologies != nullptr)
                topologies->emplace_back();

            std::vector<Vec3f>      vertices;
            std::vector<stl_facet> &facets   = res->volumes.back().facets;
            OCCTVolumeTopology     *vol_topo = (topologies != nullptr) ? &topologies->back() : nullptr;

            for (TopExp_Explorer anExpSF(namedSolid.solid, TopAbs_FACE); anExpSF.More(); anExpSF.Next()) {
                const int           aNodeOffset = int(vertices.size());
                const TopoDS_Shape &aFace       = anExpSF.Current();
                TopLoc_Location     aLoc;
                Handle(Poly_Triangulation) aTriangulation = BRep_Tool::Triangulation(TopoDS::Face(aFace), aLoc);
                if (aTriangulation.IsNull() || aTriangulation->NbTriangles() <= 0)
                    continue;

                // Copy face triangulation vertices transformed into volume coordinates.
                gp_Trsf aTrsf = aLoc.Transformation();
                for (Standard_Integer aNodeIter = 1; aNodeIter <= aTriangulation->NbNodes(); ++aNodeIter) {
                    gp_Pnt aPnt = aTriangulation->Node(aNodeIter);
                    aPnt.Transform(aTrsf);
                    vertices.emplace_back(float(aPnt.X()), float(aPnt.Y()), float(aPnt.Z()));
                }

                const size_t             first_facet_idx = facets.size();
                const TopAbs_Orientation anOrientation   = aFace.Orientation();
                for (Standard_Integer aTriIter = 1; aTriIter <= aTriangulation->NbTriangles(); ++aTriIter) {
                    Poly_Triangle aTri = aTriangulation->Triangle(aTriIter);

                    Standard_Integer anId[3];
                    aTri.Get(anId[0], anId[1], anId[2]);
                    if (anOrientation == TopAbs_REVERSED)
                        std::swap(anId[1], anId[2]);

                    stl_facet facet;
                    facet.vertex[0] = vertices[anId[0] + aNodeOffset - 1];
                    facet.vertex[1] = vertices[anId[1] + aNodeOffset - 1];
                    facet.vertex[2] = vertices[anId[2] + aNodeOffset - 1];
                    facet.normal    = (facet.vertex[1] - facet.vertex[0]).cross(facet.vertex[2] - facet.vertex[1]).normalized();
                    facet.extra[0]  = 0;
                    facet.extra[1]  = 0;
                    facets.emplace_back(std::move(facet));
                }

                if (vol_topo != nullptr) {
                    const size_t   emitted_count = facets.size() - first_facet_idx;
                    const uint32_t face_id       = static_cast<uint32_t>(vol_topo->faces.size());
                    vol_topo->faces.push_back(
                        extractFaceTopology(TopoDS::Face(aFace), facets.data() + first_facet_idx, emitted_count));
                    vol_topo->facet_face_ids.insert(vol_topo->facet_face_ids.end(), emitted_count, face_id);
                }
            }

            res->volumes.back().volume_name = namedSolid.name;

            if (vertices.empty() || facets.empty()) {
                res->volumes.pop_back();
                if (topologies != nullptr)
                    topologies->pop_back();
            }
        }

        shapeTool.reset(nullptr);
        application->Close(document);

        if (res->volumes.empty()) {
            if (topologies != nullptr)
                topologies->clear();
            return false;
        }
    } catch (const std::exception &ex) {
        res->error_str = ex.what();
        res->volumes.clear();
        if (topologies != nullptr)
            topologies->clear();
        return false;
    } catch (...) {
        res->error_str = "An exception was thrown in load_step_with_topology.";
        res->volumes.clear();
        if (topologies != nullptr)
            topologies->clear();
        return false;
    }

    return true;
}

extern "C" OCCTWRAPPER_EXPORT bool load_step_internal(
    const char *path,
    OCCTResult *res,
    std::optional<std::pair<double, double>> deflections)
{
    return load_step_with_topology(path, res, nullptr, deflections);
}

}; // namespace Slic3r
