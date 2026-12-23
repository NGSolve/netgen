#ifndef FILE_OCC_FACE_INCLUDED
#define FILE_OCC_FACE_INCLUDED

// #pragma clang diagnostic push
// #pragma clang diagnostic ignored "-Wdeprecated-declarations"

#include <mutex>

#include <GProp_GProps.hxx>
#include <TopoDS.hxx>
#include <TopoDS_Edge.hxx>
#include <TopoDS_Face.hxx>
#include <Geom2d_Curve.hxx>
#include <ShapeAnalysis_Surface.hxx>

// #pragma clang diagnostic pop

#include "occ_vertex.hpp"
#include "meshing.hpp"

namespace netgen
{
    class OCCFace : public GeometryFace 
    {
        TopoDS_Face face;
        mutable GProp_GProps props; // set by GetCenter
        mutable std::once_flag props_flag;
        Box<3> bbox;

        Handle( Geom_Surface ) surface;
        Handle( ShapeAnalysis_Surface ) shape_analysis;
        double tolerance;
        ParameterDomain domain;

        // oriented edges and their curves in the parameter domain, by edgeuses
        struct EdgeCurve { Handle( Geom2d_Curve ) curve; double s0, s1; };
        Array<TopoDS_Edge> use_edges;
        mutable Array<EdgeCurve> use_curves;
        mutable std::once_flag use_curves_flag;

        public:
        OCCFace(TopoDS_Shape dshape);

        const TopoDS_Face Shape() const { return face; }

        Point<3> GetCenter() const override;
        Box<3> GetBoundingBox() const override { return bbox; }
        optional<double> GetArea() const override;
        PointGeomInfo Project(Point<3>& p) const override;

        bool HasParametrization() const override { return true; }
        ParameterDomain GetParameterDomain() const override { return domain; }
        bool Evaluate(double u, double v, Point<3>& p, Vec<3>& du, Vec<3>& dv) const override;
        bool EvaluateSecond(double u, double v, Vec<3>& duu, Vec<3>& duv, Vec<3>& dvv) const override;
        optional<Point<2>> GetEdgeUseUV(int i, double t) const override;
        // of the triangulation stored in the shape, empty without one
        Array<std::array<Point<2>,3>> GetParameterTriangulation() const override;

        void AddEdgeUse(const TopoDS_Edge & edge, GeometryEdge & gedge);
    };
}

#endif // FILE_OCC_FACE_INCLUDED
