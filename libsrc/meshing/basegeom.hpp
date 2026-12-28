#ifndef FILE_BASEGEOM
#define FILE_BASEGEOM

/**************************************************************************/
/* File:   basegeom.hpp                                                   */
/* Author: Joachim Schoeberl                                              */
/* Date:   23. Aug. 09                                                    */
/**************************************************************************/

#include <gprim/geomobjects.hpp>
#include <gprim/transform3d.hpp>

#include "meshtype.hpp"
#include "meshclass.hpp"

struct Tcl_Interp;

namespace netgen
{
  class Refinement;

  struct ShapeProperties
  {
    optional<string> name;
    optional<Vec<4>> col;
    double maxh = 1e99;
    double hpref = 0;  // number of hp refinement levels (will be multiplied by factor later)
    optional<string> hpref_into; // 2d edges: refine only into domains matching this regex
    int layer = 1;
    optional<bool> quad_dominated;
    optional<Array<double>> partition;
    void Merge(const ShapeProperties & prop2)
    {
      if (!name && prop2.name) name = prop2.name;
      if (!col && prop2.col) col = prop2.col;
      if (!partition && prop2.partition) partition = prop2.partition;
      if (!hpref_into && prop2.hpref_into) hpref_into = prop2.hpref_into;
      maxh = min2(maxh, prop2.maxh);
      hpref = max2(hpref, prop2.hpref);
      if(!quad_dominated.has_value()) quad_dominated = prop2.quad_dominated;
      layer = max(layer, prop2.layer);
    }

    string GetName() const { return name ? *name : "default"; }
    Vec<4> GetColor() { return col ? *col : Vec<4>{0., 1., 0., 1.}; }

    void DoArchive(Archive& ar);
  };

  class GeometryShape;

  struct ShapeIdentification
  {
    GeometryShape * from;
    GeometryShape * to;
    optional<Transformation<3>> trafo;
    Identifications::ID_TYPE type;
    string name = "";
    bool derived = false;  // added by ProcessIdentifications
  };

  class DLL_HEADER GeometryShape
  {
  public:
    int nr = -1;  // stays -1 if blended out with a seam
    int layer = 1;
    ShapeProperties properties;
    Array<ShapeIdentification> identifications;
    GeometryShape * primary;
    optional<Transformation<3>> primary_to_me = nullopt;

    virtual ~GeometryShape() {}
    virtual bool IsMappedShape( const GeometryShape & other, const Transformation<3> & trafo, double tolerance ) const;
  };


  class DLL_HEADER GeometryVertex : public GeometryShape
  {
  public:
    virtual Point<3> GetPoint() const = 0;
    virtual bool IsMappedShape( const GeometryShape & other, const Transformation<3> & trafo, double tolerance ) const override;
  };

  class DLL_HEADER GeometryEdge : public GeometryShape
  {
  protected:
      GeometryVertex *start, *end;
  public:
    // Neighboring domains in 2d
    // In 3d unused, EXCEPT for free floating edges in a domain,
    // then both are pointing to the containing domain
    int domin=-1, domout=-1;

    GeometryEdge( GeometryVertex &start_, GeometryVertex &end_ )
        : start(&start_), end(&end_)
    {}

    virtual const GeometryVertex& GetStartVertex() const { return *start; }
    virtual const GeometryVertex& GetEndVertex() const { return *end; }
    virtual GeometryVertex& GetStartVertex() { return *start; }
    virtual GeometryVertex& GetEndVertex() { return *end; }

    // the edge is parametrized by t in [0,1], only GetPoint and GetTangent
    // are required, the other functions have generic default implementations
    virtual Point<3> GetPoint(double t) const = 0;
    // derivative with respect to t
    virtual Vec<3> GetTangent(double t) const = 0;
    // second derivative with respect to t, default by finite differences
    virtual Vec<3> GetSecondDerivative(double t) const;
    virtual double GetCurvature(double t) const;
    virtual double GetLength() const;
    virtual Point<3> GetCenter() const { return GetPoint(0.5); }
    // default by sampling
    virtual Box<3> GetBoundingBox() const;
    // Calculate parameter step respecting edges sag value
    virtual double CalcStep(double t, double sag) const;
    virtual bool IsDegenerated(double tol = 1e-10) const {
      return GetLength() < tol;
    }
    // closest point on the edge, default by sampling and Newton's method
    virtual void ProjectPoint(Point<3>& p, EdgePointGeomInfo* gi) const;
    // For closed edges, the closing vertex (parameter 0 or 1) takes the
    // value on the side of the other point
    virtual void AlignGeomInfo(EdgePointGeomInfo& gi1, EdgePointGeomInfo& gi2) const
    {
      if (start != end) return;
      const double eps = 1e-10;
      bool v1 = gi1.dist < eps || gi1.dist > 1-eps;
      bool v2 = gi2.dist < eps || gi2.dist > 1-eps;
      if (v1 && v2) { gi1.dist = 0; gi2.dist = 1; }
      else if (v1) gi1.dist = gi2.dist < 0.5 ? 0 : 1;
      else if (v2) gi2.dist = gi1.dist < 0.5 ? 0 : 1;
    }
    virtual void PointBetween(const Point<3>& p1,
                              const Point<3>& p2,
                              double secpoint,
                              const EdgePointGeomInfo& gi1,
                              const EdgePointGeomInfo& gi2,
                              Point<3>& newp,
                              EdgePointGeomInfo& newgi) const
    {
      EdgePointGeomInfo g1 = gi1, g2 = gi2;
      AlignGeomInfo (g1, g2);
      newp = p1 + secpoint * (p2-p1);
      newgi = gi1;

      double t0 = g1.dist + secpoint * (g2.dist - g1.dist);
      double tmin = min (g1.dist, g2.dist), tmax = max (g1.dist, g2.dist);
      double tol = 1e-8 * (tmax - tmin);
      double t = t0;
      bool converged = false, out = false;
      for (int it = 0; it < 20 && !converged; it++)
        {
          Vec<3> d = GetTangent (t);
          double dd = d.Length2();
          if (dd == 0) break;
          double dt = (GetPoint (t) - newp) * d / dd;
          t -= dt;
          if (!std::isfinite (t)) break;
          // a non-uniform parametrisation can make a step overshoot the
          // segment: clamp once, give up if it wants out again
          if (!(t >= tmin - tol && t <= tmax + tol))
            {
              if (out) break;
              out = true;
              t = std::clamp (t, tmin, tmax);
              continue;
            }
          out = false;
          converged = fabs (dt) < 1e-12;
        }
      if (!converged)
        {
          ProjectPoint (newp, &newgi);
          return;
        }
      t = std::clamp (t, tmin, tmax);
      newgi.dist = t;
      newp = GetPoint (t);
    }
    virtual bool IsMappedShape( const GeometryShape & other, const Transformation<3> & trafo, double tolerance ) const override;
    virtual void Divide(const MeshingParameters & mparam, const Mesh & mesh, Array<Point<3>> & points, Array<double> & params);
    // piece of a joined edge at t and its own parameter
    virtual std::pair<int, double> Locate(double t) const { return { 0, t }; }
  };

  // edges split only by a seam as one, parametrized by the share of the length
  class DLL_HEADER JoinedEdge : public GeometryEdge
  {
  public:
    struct Piece
    {
      const GeometryEdge * edge;
      bool reversed;
    };

    JoinedEdge(FlatArray<Piece> apieces, GeometryVertex & start_, GeometryVertex & end_);

    std::pair<int, double> Locate(double t) const override;
    Point<3> GetPoint(double t) const override;
    Vec<3> GetTangent(double t) const override;
    double GetCurvature(double t) const override;
    double GetLength() const override { return length; }
    Box<3> GetBoundingBox() const override;
    void ProjectPoint(Point<3>& p, EdgePointGeomInfo* gi) const override;

  private:
    Array<Piece> pieces;
    Array<double> params;
    double length = 0;
  };

  class DLL_HEADER GeometryFace : public GeometryShape
  {
  public:
    // one oriented occurrence of an edge in the boundary of the face,
    // the face is on the left side (with respect to du x dv),
    // a seam edge occurs twice
    struct EdgeUse
    {
      GeometryEdge * edge;
      bool reversed;
      // position in the CAD kernel's face for each piece of the edge, empty
      // if it is the one here
      Array<int> kernel_uses = Array<int>();
    };

    struct ParameterDomain
    {
      Box<2> face;      // parameter range of the face
      Box<2> surface;   // range projections stay in, not used for periodic parameters
      double uperiod = 0, vperiod = 0;
    };

    // a boundary curve of the parameter domain that is one point of the
    // surface (pole, apex), given by samples in the parameter domain
    struct SingularPoint
    {
      Point<3> p;
      Array<Point<2>> uv;
    };

    Array<GeometryEdge*> edges;
    // needed by the default GetBoundary
    Array<EdgeUse> edgeuses;
    int domin=-1, domout=-1;
    // face normal is -(du x dv) of the parametrization
    bool reversed = false;
    // the seams are blended out, meshed across the period
    bool seamless = false;
    // set if degenerated edges are blended out with the seams
    Array<SingularPoint> singular_points;

    virtual Point<3> GetCenter() const = 0;
    // signed area, negative if the boundary runs the wrong way. Limits the
    // meshed area if available
    virtual optional<double> GetArea() const { return nullopt; }
    virtual Array<Segment> GetBoundary(const Mesh& mesh) const;

    // Optional parametrization (u,v) -> x of the face. If provided, generic
    // implementations of the following functions are used: GetPoint,
    // ProjectPointGI, GetNormal, AlignGeomInfo, GetCurvature, RestrictH,
    // GetBoundary and faces are meshed in parameter space.
    virtual bool HasParametrization() const { return false; }
    virtual ParameterDomain GetParameterDomain() const;
    // point and first derivatives for all (u,v), also outside of the domain
    // (extrapolated or clamped), false if there are no derivatives (apex)
    virtual bool Evaluate(double u, double v, Point<3> & p, Vec<3> & du, Vec<3> & dv) const;
    // second derivatives, default by finite differences
    virtual bool EvaluateSecond(double u, double v, Vec<3> & duu, Vec<3> & duv, Vec<3> & dvv) const;
    // (u,v) of the i-th edge use of the CAD kernel's face at the parameter t of
    // its edge, nullopt if not available
    virtual optional<Point<2>> GetEdgeUseUV(int i, double t) const { return nullopt; }
    // the same for edgeuses[i]
    optional<Point<2>> GetUV(int i, double t) const
    {
      auto & use = edgeuses[i];
      if(use.kernel_uses.Size() == 0)
        return GetEdgeUseUV(i, t);
      auto [k, s] = use.edge->Locate(t);
      return GetEdgeUseUV(use.kernel_uses[k], s);
    }
    // coarse triangles of the parameter domain to sample the curvature on,
    // default is a grid of the domain's box
    virtual Array<std::array<Point<2>,3>> GetParameterTriangulation() const;
    // default are the degenerated edges in edgeuses
    virtual Array<SingularPoint> GetSingularPoints() const;
    // du, dv do not span the tangent plane (pole, apex)
    bool IsSingular(const PointGeomInfo & gi) const;

    // closest point on the face
    virtual PointGeomInfo Project(Point<3>& p) const = 0;
    // Project point using geo info. Fast if point is close to
    // parametrization in geo info.
    virtual bool ProjectPointGI(Point<3>& p, PointGeomInfo& gi) const;
    // geominfo of the point p on the face, gi is the start value
    void UpdateGeomInfo(const Point<3>& p, PointGeomInfo& gi) const
    {
      Point<3> pp = p;
      if (ProjectPointGI(pp, gi)) return;
      pp = p;
      gi = Project(pp);
    }
    virtual bool CalcPointGeomInfo(const Point<3>& p, PointGeomInfo& gi) const
    {
      auto pnew = p;
      gi = Project(pnew);
      return (p-pnew).Length() < 1e-10 * GetBoundingBox().Diam() ;
    }
    virtual Point<3> GetPoint(const PointGeomInfo& gi) const;
    // makes the parameters of two points consistent for interpolation:
    // periodic parameters, at singular points (poles) the other one's parameter
    virtual void AlignGeomInfo(PointGeomInfo& gi1, PointGeomInfo& gi2) const;
    virtual Box<3> GetBoundingBox() const = 0;

    // Get curvature in point from local coordinates in PointGeomInfo
    virtual double GetCurvature(const PointGeomInfo& gi) const;

    virtual void RestrictH(Mesh& mesh, const MeshingParameters& mparam) const;
    // at singular points, by the curvature one local h away
    void RestrictHSingular(Mesh& mesh, const MeshingParameters& mparam) const;
    virtual Vec<3> GetNormal(const Point<3>& p, const PointGeomInfo* gi = nullptr) const;

    virtual void PointBetween(const Point<3>& p1,
                              const Point<3>& p2,
                              double secpoint,
                              const PointGeomInfo& gi1,
                              const PointGeomInfo& gi2,
                              Point<3>& newp,
                              PointGeomInfo& newgi) const
    {
      newp = p1 + secpoint * (p2-p1);
      newgi.trignum = gi1.trignum;
      PointGeomInfo g1 = gi1, g2 = gi2;
      AlignGeomInfo (g1, g2);
      newgi.u = g1.u + secpoint*(g2.u - g1.u);
      newgi.v = g1.v + secpoint*(g2.v - g1.v);
      if(!ProjectPointGI(newp, newgi))
        newgi = Project(newp);
    }

    virtual bool IsMappedShape( const GeometryShape & other, const Transformation<3> & trafo, double tolerance ) const override;
    virtual bool IsConnectingCloseSurfaces() const;

  protected:
    void RestrictHTrig(Mesh& mesh,
                       const PointGeomInfo& gi0,
                       const PointGeomInfo& gi1,
                       const PointGeomInfo& gi2,
                       const MeshingParameters& mparam,
                       int depth = 0, double h = 0.) const;
  };

  class DLL_HEADER GeometrySolid : public GeometryShape
  {
  public:
    Array<GeometryEdge*> free_edges; // edges with no adjacent face
  };

  // triangulation of faces and polylines of edges for drawing
  struct GeometryVisualizationData
  {
    std::vector<float> vertices;        // 3 points per triangle
    std::vector<float> normals;         // per triangle point
    std::vector<uint32_t> indices;      // face number per triangle
    std::vector<float> edges;           // 2 points per segment
    std::vector<uint32_t> edge_indices; // edge number per segment
    std::vector<float> face_colors, edge_colors;
    std::vector<float> vertex_points, vertex_colors;
    std::vector<float> min, max;        // bounding box
  };

  class DLL_HEADER NetgenGeometry
  {
    unique_ptr<Refinement> ref;
    bool identifications_changed = false;
  protected:
    Array<unique_ptr<GeometryVertex>> vertices;
    Array<unique_ptr<GeometryEdge>> edges;
    Array<unique_ptr<GeometryFace>> faces;
    Array<unique_ptr<GeometrySolid>> solids;
    Array<std::pair<Point<3>, double>> restricted_h;
    Box<3> bounding_box;
    int dimension = 3;
    // shorter edges do not restrict the mesh size
    double min_edge_length = 0;

    // see BlendSeams
    bool seamless = false;
    Array<unique_ptr<GeometryEdge>> blended_edges;
    Array<unique_ptr<GeometryVertex>> blended_vertices;
    // all edges and vertices of the CAD kernel, empty if none is blended out
    Array<GeometryEdge*> kernel_edges;
    Array<GeometryVertex*> kernel_vertices;

    GeometryEdge & GetKernelEdge(int i) const
    { return kernel_edges.Size() ? *kernel_edges[i] : *edges[i]; }
    GeometryVertex & GetKernelVertex(int i) const
    { return kernel_vertices.Size() ? *kernel_vertices[i] : *vertices[i]; }

  public:

    NetgenGeometry()
    {
      ref = make_unique<Refinement>(*this);
    }
    virtual ~NetgenGeometry () { ; }

    size_t GetNVertices() const { return vertices.Size(); }
    size_t GetNEdges() const { return edges.Size(); }
    size_t GetNFaces() const { return faces.Size(); }
    size_t GetNSolids() const { return solids.Size(); }

    const GeometrySolid & GetSolid(int i) const { return *solids[i]; }
    const GeometryFace & GetFace(int i) const { return *faces[i]; }
    const GeometryEdge & GetEdge(int i) const { return *edges[i]; }
    const GeometryVertex & GetVertex(int i) const { return *vertices[i]; }

    auto Solids() const { return FlatArray{solids}; }
    auto Faces() const { return FlatArray{faces}; }
    auto Edges() const { return FlatArray{edges}; }
    auto Vertices() const { return FlatArray{vertices}; }

    virtual Array<const GeometryVertex*> GetFaceVertices(const GeometryFace& face) const { return Array<const GeometryVertex*>{}; }

    void Clear();

    // Takes the seams of periodic faces (cylinders, spheres, ...) out of the
    // edges and joins the edges split only by a seam. This changes the numbers
    // of edges and vertices, call it before meshing.
    void BlendSeams();

    // identify shape me with shape you (vertices, edges or faces),
    // trafo maps me onto you, default is the translation of the centers
    void Identify(GeometryShape & me, GeometryShape & you, string name,
                  Identifications::ID_TYPE type, optional<Transformation<3>> trafo = nullopt);
    bool HaveIdentifications(Identifications::ID_TYPE type) const;

    // maxh of solids and faces restricts maxh of their faces and edges
    void PropagateMaxH();

    virtual int GenerateMesh (shared_ptr<Mesh> & mesh, MeshingParameters & mparam);

    void RestrictH(const Point<3>& pnt, double maxh)
    {
      restricted_h.Append({pnt, maxh});
    }

    virtual const Refinement & GetRefinement () const
    {
      return *ref;
    }

    virtual void DoArchive(Archive&)
  { throw NgException("DoArchive not implemented for " + Demangle(typeid(*this).name())); }

    virtual Mesh::GEOM_TYPE GetGeomType() const { return Mesh::NO_GEOM; }
    virtual void ProcessIdentifications();
    virtual void Analyse(Mesh& mesh,
                         const MeshingParameters& mparam) const;
    virtual void FindEdges(Mesh& mesh, const MeshingParameters& mparam) const;

    // hp refinement levels per vertex and per side of edges (left = domin,
    // 2d only), vertices where refined edges end or meet other boundaries
    // marked automatically so that the refined mesh stays conforming
    struct HPRefMarks
    {
      Array<double> vertex, edge_left, edge_right;
    };
    HPRefMarks ComputeHPRefinement() const;
    virtual void MeshSurface(Mesh& mesh, const MeshingParameters& mparam) const;
    virtual bool MeshFace(Mesh& mesh, const MeshingParameters& mparam,
                     int nr, FlatArray<int, PointIndex> glob2loc) const;
    virtual void MapSurfaceMesh( Mesh & mesh, const GeometryFace & dst, std::map<tuple<PointIndex, int>, PointIndex> & mapto) const;
    virtual void OptimizeSurface(Mesh& mesh, const MeshingParameters& mparam) const;
    // surface edges turning by more are split
    virtual double BentEdgeAngle(const MeshingParameters& mparam) const
    {
      if (mparam.curvaturesafety <= 0) return 0;
      return min (max (1.0 / mparam.curvaturesafety, M_PI/3), 0.5*M_PI);
    }
    void SplitBentEdges(Mesh& mesh, const MeshingParameters& mparam, int first = 0) const;

    virtual void FinalizeMesh(Mesh& mesh) const;

    virtual PointGeomInfo ProjectPoint (int surfind, Point<3> & p) const
    {
      if(surfind <= faces.Size() && surfind > 0)
        return faces[surfind-1]->Project(p);
      return PointGeomInfo();
    }

  virtual void ProjectPointEdge (int surfind, int surfind2, Point<3> & p, EdgePointGeomInfo* gi = nullptr, int edgenr = -1) const
  {
    if(edgenr > 0 && edgenr-1 < edges.Size())
      edges[edgenr-1]->ProjectPoint(p, gi);
  }

    virtual bool CalcPointGeomInfo(int surfind, PointGeomInfo& gi, const Point<3> & p3) const
    {
      return faces[surfind-1]->CalcPointGeomInfo(p3, gi);
    }
    virtual bool ProjectPointGI (int surfind, Point<3> & p, PointGeomInfo & gi) const
    {
      if(surfind > 0 && surfind <= faces.Size())
        return faces[surfind-1]->ProjectPointGI(p, gi);
      return false;
    }

    virtual Vec<3> GetNormal(int surfind, const Point<3> & p, const PointGeomInfo* gi = nullptr) const
    {
      if(surfind > 0 && surfind <= faces.Size())
        return faces[surfind-1]->GetNormal(p, gi);
      else
        return {0., 0., 0.};
    }

    virtual void PointBetween (const Point<3> & p1,
                               const Point<3> & p2, double secpoint,
                               int surfi,
                               const PointGeomInfo & gi1,
                               const PointGeomInfo & gi2,
                               Point<3> & newp,
                               PointGeomInfo & newgi) const
    {
      if(faces.Size() >= surfi && surfi > 0)
        {
          faces[surfi-1]->PointBetween(p1, p2, secpoint, gi1, gi2, newp, newgi);
          return;
        }
      newp = p1 + secpoint * (p2-p1);
    }

    virtual void PointBetweenEdge(const Point<3> & p1,
                                  const Point<3> & p2, double secpoint,
                                  int surfi1, int surfi2,
                                  const EdgePointGeomInfo & ap1,
                                  const EdgePointGeomInfo & ap2,
                                  Point<3> & newp,
                                  EdgePointGeomInfo & newgi,
                                  int edgenr) const
    {
      if(edgenr > 0 && edgenr-1 < edges.Size())
        {
          edges[edgenr-1]->PointBetween(p1, p2, secpoint,
                                          ap1, ap2, newp, newgi);
          return;
        }
      newp = p1+secpoint*(p2-p1);
      newgi.dist = ap1.dist + secpoint*(ap2.dist-ap1.dist);
    }

    virtual Vec<3> GetTangent(const Point<3> & p, int surfi1,
                              int surfi2,
                              const EdgePointGeomInfo & egi,
                              int edgenr = -1) const
    {
      if(edgenr > 0 && edgenr-1 < edges.Size())
        {
          auto t = edges[edgenr-1]->GetTangent(egi.dist);
          t.Normalize();
          return t;
        }
      throw Exception("Base geometry get tangent called");
    }

    // deflection is relative to the bounding box, angle in radians
    virtual GeometryVisualizationData GetVisualizationData (double deflection, double angle) const;

    virtual void Save (const filesystem::path & filename) const;
    virtual void SaveToMeshFile (ostream & /* ost */) const { ; }
  };





  class DLL_HEADER GeometryRegister
  {
  public:
    virtual ~GeometryRegister();
    virtual NetgenGeometry * Load (const filesystem::path & filename) const = 0;
    virtual NetgenGeometry * LoadFromMeshFile (istream & /* ist */, string) const { return NULL; }
    virtual class VisualScene * GetVisualScene (const NetgenGeometry * /* geom */) const
    { return NULL; }
    virtual void SetParameters (Tcl_Interp * /* interp */) { ; }
  };

  class DLL_HEADER GeometryRegisterArray : public Array<GeometryRegister*>
  {
  public:
    virtual ~GeometryRegisterArray()
    {
      for (int i = 0; i < Size(); i++)
        delete (*this)[i];
    }

    virtual shared_ptr<NetgenGeometry> LoadFromMeshFile (istream & ist) const;
  };

  DLL_HEADER GeometryRegisterArray& GeometryRegister();
}



#endif
