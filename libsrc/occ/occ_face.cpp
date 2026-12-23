#pragma clang diagnostic push
#pragma clang diagnostic ignored "-Wdeprecated-declarations"

#include <BRepGProp.hxx>
#include <BRep_Tool.hxx>
#include <BRepTools.hxx>
#include <Poly_Triangulation.hxx>

#pragma clang diagnostic pop

#include "occ_edge.hpp"
#include "occ_face.hpp"
#include "occgeom.hpp"

namespace netgen
{
    OCCFace::OCCFace(TopoDS_Shape dshape)
        : face(TopoDS::Face(dshape))
    {
        bbox = ::netgen::GetBoundingBox(face);

        surface = BRep_Tool::Surface(face);
        shape_analysis = new ShapeAnalysis_Surface( surface );
        tolerance = BRep_Tool::Tolerance( face );
        reversed = face.Orientation() == TopAbs_REVERSED;

        double umin, umax, vmin, vmax;
        BRepTools::UVBounds (face, umin, umax, vmin, vmax);
        domain.face = Box<2>(Point<2>(umin, vmin), Point<2>(umax, vmax));
        surface->Bounds (umin, umax, vmin, vmax);
        domain.surface = Box<2>(Point<2>(umin, vmin), Point<2>(umax, vmax));
        if (surface->IsUPeriodic()) domain.uperiod = surface->UPeriod();
        if (surface->IsVPeriodic()) domain.vperiod = surface->VPeriod();
    }

    void OCCFace::AddEdgeUse(const TopoDS_Edge & edge, GeometryEdge & gedge)
    {
        auto add = [&] (const TopoDS_Edge & e, bool edge_reversed)
          {
            edgeuses.Append (EdgeUse { &gedge, edge_reversed != reversed });
            use_edges.Append (e);
          };
        auto orientation = edge.Orientation();
        if (orientation == TopAbs_FORWARD || orientation == TopAbs_INTERNAL)
            add (edge, false);
        if (orientation == TopAbs_REVERSED)
            add (edge, true);
        if (orientation == TopAbs_INTERNAL)
            add (TopoDS::Edge(edge.Reversed()), true);
    }

    Point<3> OCCFace::GetCenter() const
    {
        std::call_once (props_flag, [&] { BRepGProp::SurfaceProperties (face, props); });
        return occ2ng( props.CentreOfMass() );
    }

    optional<double> OCCFace::GetArea() const
    {
        GProp_GProps sprops;
        BRepGProp::SurfaceProperties (face, sprops, 1e-2);
        return sprops.Mass();
    }

    PointGeomInfo OCCFace::Project(Point<3>& p) const
    {
        auto suval = shape_analysis->ValueOfUV(ng2occ(p), tolerance);
        double u,v;
        suval.Coord(u, v);
        p = occ2ng(surface->Value( u, v ));

        PointGeomInfo gi;
        gi.trignum = nr+1;
        gi.u = u;
        gi.v = v;
        return gi;
    }

    bool OCCFace::Evaluate(double u, double v, Point<3>& p, Vec<3>& du, Vec<3>& dv) const
    {
        gp_Pnt pnt;
        gp_Vec d1u, d1v;
        surface->D1 (u, v, pnt, d1u, d1v);
        p = occ2ng(pnt);
        du = occ2ng(d1u);
        dv = occ2ng(d1v);
        return true;
    }

    bool OCCFace::EvaluateSecond(double u, double v, Vec<3>& duu, Vec<3>& duv, Vec<3>& dvv) const
    {
        gp_Pnt pnt;
        gp_Vec d1u, d1v, d2u, d2v, d2uv;
        surface->D2 (u, v, pnt, d1u, d1v, d2u, d2v, d2uv);
        duu = occ2ng(d2u);
        duv = occ2ng(d2uv);
        dvv = occ2ng(d2v);
        return true;
    }

    optional<Point<2>> OCCFace::GetEdgeUseUV(int i, double t) const
    {
        std::call_once (use_curves_flag, [&]
          {
            use_curves.SetSize (use_edges.Size());
            for (auto j : Range(use_edges))
              {
                auto & c = use_curves[j];
                c.curve = BRep_Tool::CurveOnSurface (use_edges[j], face, c.s0, c.s1);
              }
          });
        auto & c = use_curves[i];
        if (c.curve.IsNull())
            return nullopt;
        auto uv = c.curve->Value (c.s0 + t*(c.s1-c.s0));
        return Point<2>(uv.X(), uv.Y());
    }

    Array<std::array<Point<2>,3>> OCCFace::GetParameterTriangulation() const
    {
        Array<std::array<Point<2>,3>> trigs;
        TopLoc_Location loc;
        Handle(Poly_Triangulation) triangulation = BRep_Tool::Triangulation (face, loc);
        if (triangulation.IsNull())
            return trigs;
        trigs.SetSize (triangulation->NbTriangles());
        for (auto i : Range(trigs))
            for (auto j : Range(3))
              {
                auto uv = triangulation->UVNode (triangulation->Triangle(i+1)(j+1));
                trigs[i][j] = Point<2>(uv.X(), uv.Y());
              }
        return trigs;
    }
}
