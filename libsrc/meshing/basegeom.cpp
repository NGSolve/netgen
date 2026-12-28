#include <set>

#include <mystdlib.h>
#include "meshing.hpp"
#include <regex>
#include "boundarylayer.hpp"
#include <core/register_archive.hpp>

namespace netgen
{
  struct PointTree
  {
      std::map<int, BoxTree<3, PointIndex>> tree;
      Box<3> bounding_box;

      PointTree( Box<3> bb ) : bounding_box(bb) {}

      void Insert(Point<3> p, PointIndex n, int index)
      {
        if(tree.count(index) == 0)
          tree.emplace(index, bounding_box);
        tree.at(index).Insert(p, p, n);
      }

      PointIndex Find(Point<3> p, int index) const
      {
          ArrayMem<PointIndex, 1> points;
          tree.at(index).GetIntersecting(p, p, points);
          if(points.Size()==0)
              throw Exception("cannot find mapped point " + ToString(p));
          return points[0];
      }
  };

  void ShapeProperties :: DoArchive( Archive & ar )
  {
      ar & name & col & maxh & hpref & layer;
      if(ar.GetVersion("netgen") > "v6.2.2506-14")
          ar & partition & quad_dominated;
      if(ar.GetVersion("netgen") > "v6.2.2608-127")
          ar & hpref_into;
  }

  NetgenGeometry::HPRefMarks NetgenGeometry :: ComputeHPRefinement() const
  {
    HPRefMarks marks;
    marks.vertex.SetSize(vertices.Size());
    marks.edge_left.SetSize(edges.Size());
    marks.edge_right.SetSize(edges.Size());
    for (auto i : Range(vertices))
      marks.vertex[i] = vertices[i]->properties.hpref;

    auto into = [&] (const GeometryEdge & e, int dom) -> double
    {
      double h = e.properties.hpref;
      if (h == 0 || !e.properties.hpref_into || dimension != 2)
        return h;
      if (dom < 0 || dom >= faces.Size())
        return 0;
      return std::regex_match(faces[dom]->properties.GetName(),
                              std::regex(*e.properties.hpref_into)) ? h : 0;
    };
    for (auto i : Range(edges))
      {
        marks.edge_left[i] = into(*edges[i], edges[i]->domin);
        marks.edge_right[i] = into(*edges[i], edges[i]->domout);
      }

    // identified edges are refined alike, into their own domains
    for (auto i : Range(edges))
      for (auto & ident : edges[i]->identifications)
        for (auto other : { ident.from, ident.to })
          {
            auto j = other->nr;
            if (j == i || j < 0 || j >= edges.Size()) continue;
            double h = max(marks.edge_left[j], marks.edge_right[j]);
            if (h == 0 || max(marks.edge_left[i], marks.edge_right[i]) > 0) continue;
            if (edges[i]->domin >= 0) marks.edge_left[i] = h;
            if (edges[i]->domout >= 0) marks.edge_right[i] = h;
          }

    if (dimension != 2)
      return marks;

    // a vertex needs a point singularity where a domain refined at it meets a
    // meshed domain that is not, except inside a smooth layer: two edges
    // between the same domains, refined into the same of them
    Array<ArrayMem<int, 4>> at(vertices.Size());
    for (auto i : Range(edges))
      {
        at[edges[i]->GetStartVertex().nr].Append(i);
        if (&edges[i]->GetEndVertex() != &edges[i]->GetStartVertex())
          at[edges[i]->GetEndVertex().nr].Append(i);
      }
    auto refined_into = [&] (int e, int dom)
    {
      return (edges[e]->domin == dom && marks.edge_left[e] > 0)
        || (edges[e]->domout == dom && marks.edge_right[e] > 0);
    };
    auto same_layer = [&] (int e1, int e2)
    {
      auto d1 = minmax(edges[e1]->domin, edges[e1]->domout);
      auto d2 = minmax(edges[e2]->domin, edges[e2]->domout);
      return d1 == d2 && refined_into(e1, d1.first) == refined_into(e2, d1.first)
        && refined_into(e1, d1.second) == refined_into(e2, d1.second);
    };
    for (auto v : Range(vertices))
      {
        double h = 0;
        ArrayMem<int, 8> doms, refined;
        for (auto e : at[v])
          {
            h = max(h, max(marks.edge_left[e], marks.edge_right[e]));
            for (auto d : { edges[e]->domin, edges[e]->domout })
              if (d >= 0)
                {
                  if (!doms.Contains(d)) doms.Append(d);
                  if (refined_into(e, d) && !refined.Contains(d)) refined.Append(d);
                }
          }
        if (h == 0 || refined.Size() == doms.Size()
            || (at[v].Size() == 2 && same_layer(at[v][0], at[v][1])))
          continue;
        marks.vertex[v] = max(marks.vertex[v], h);
      }

    // identified vertices alike
    for (auto v : Range(vertices))
      for (auto & ident : vertices[v]->identifications)
        for (auto other : { ident.from, ident.to })
          if (other->nr >= 0 && other->nr < vertices.Size())
            marks.vertex[v] = max(marks.vertex[v], marks.vertex[other->nr]);
    return marks;
  }

  GeometryRegisterArray& GeometryRegister()
  {
    static GeometryRegisterArray geometryregister;
    return geometryregister;
  }

  GeometryRegister :: ~GeometryRegister()
  { ; }

  bool GeometryShape :: IsMappedShape( const GeometryShape & other_, const Transformation<3> & trafo, double tol ) const
  {
      throw Exception("GeometryShape::IsMappedShape not implemented for class " + Demangle(typeid(this).name()));
  }

  bool GeometryVertex :: IsMappedShape( const GeometryShape & other_, const Transformation<3> & trafo, double tol ) const
  {
      const auto other_ptr = dynamic_cast<const GeometryVertex*>(&other_);
      if(!other_ptr)
          return false;

      return Dist(trafo(GetPoint()), other_ptr->GetPoint()) < tol;
  }

  bool GeometryEdge :: IsMappedShape( const GeometryShape & other_, const Transformation<3> & trafo, double tol ) const
  {
      const auto other_ptr = dynamic_cast<const GeometryEdge*>(&other_);
      if(!other_ptr)
          return false;
      auto & e = *other_ptr;
      if (IsDegenerated(tol) || e.IsDegenerated(tol))
        return false;

      if(tol < Dist(trafo(GetCenter()), e.GetCenter()))
          return false;

      auto v0 = trafo(GetStartVertex().GetPoint());
      auto v1 = trafo(GetEndVertex().GetPoint());
      auto w0 = e.GetStartVertex().GetPoint();
      auto w1 = e.GetEndVertex().GetPoint();

      // have two closed edges, use midpoints to compare
      if(Dist(v0,v1) < tol && Dist(w0,w1) < tol)
      {
          v1 = trafo(GetPoint(0.5));
          w1 = other_ptr->GetPoint(0.5);
      }

      return( (Dist(v0, w0) < tol && Dist(v1, w1) < tol) ||
              (Dist(v0, w1) < tol && Dist(v1, w0) < tol) );
  }

  bool GeometryFace :: IsMappedShape( const GeometryShape & other_, const Transformation<3> & trafo, double tol ) const
  {
      const auto other_ptr = dynamic_cast<const GeometryFace*>(&other_);
      if(!other_ptr)
          return false;
      auto & f = *other_ptr;

      if(tol < Dist(trafo(GetCenter()), f.GetCenter()))
          return false;

      // simple check: check if there is a bijective mapping of mapped edges
      auto & other_edges = f.edges;
      if(edges.Size() != other_edges.Size())
          return false;

      auto nedges = edges.Size();
      Array<bool> is_mapped(nedges);
      is_mapped = false;

      for(auto e : edges)
      {
          int found_mapping = 0;
          for(auto other_e : other_edges)
              if(e->IsMappedShape(*other_e, trafo, tol))
                  found_mapping++;
          if(found_mapping != 1)
              return false;
      }

      return true;
  }

  Vec<3> GeometryEdge :: GetSecondDerivative(double t) const
  {
    constexpr double eps = 1e-5;
    double t0 = max(0., t-eps), t1 = min(1., t+eps);
    return (1./(t1-t0)) * (GetTangent(t1) - GetTangent(t0));
  }

  double GeometryEdge :: GetCurvature(double t) const
  {
    auto d1 = GetTangent(t);
    double len = d1.Length();
    // undefined where the parametrization has no speed
    if(len <= 1e-6 * GetLength())
      return 0;
    return Cross(d1, GetSecondDerivative(t)).Length() / (len*len*len);
  }

  double GeometryEdge :: GetLength() const
  {
    // Gauss-Legendre integration of |x'(t)|
    constexpr int nsections = 32;
    constexpr double xi[] = { -0.861136311594053, -0.339981043584856,
                              0.339981043584856, 0.861136311594053 };
    constexpr double w[] = { 0.347854845137454, 0.652145154862546,
                             0.652145154862546, 0.347854845137454 };
    double length = 0;
    for(auto i : Range(nsections))
      for(auto j : Range(4))
        {
          double t = (i + 0.5*(1+xi[j])) / nsections;
          length += 0.5 * w[j] / nsections * GetTangent(t).Length();
        }
    return length;
  }

  double GeometryEdge :: CalcStep(double t, double sag) const
  {
    // arc length step resolving the radius of curvature with factor sag
    double kappa = GetCurvature(t);
    double tanlen = GetTangent(t).Length();
    if(kappa < 1e-12 || tanlen == 0)
      return 1.0;
    return min(1.0, sag / kappa / tanlen);
  }

  Box<3> GeometryEdge :: GetBoundingBox() const
  {
    Box<3> box(GetPoint(0), GetPoint(1));
    constexpr int N = 32;
    for(auto i : Range(1, N))
      box.Add(GetPoint(double(i)/N));
    return box;
  }

  void GeometryEdge :: ProjectPoint(Point<3>& p, EdgePointGeomInfo* gi) const
  {
    double t = 0, bestd = 1e99;
    constexpr int N = 100;
    for(int i = 0; i <= N; i++)
      {
        double ti = double(i)/N;
        double d = Dist2(GetPoint(ti), p);
        if(d < bestd) { bestd = d; t = ti; }
      }
    for(int it = 0; it < 20; it++)
      {
        Vec<3> r = GetPoint(t) - p;
        Vec<3> d1 = GetTangent(t), d2 = GetSecondDerivative(t);
        double f = r * d1;
        double fp = d1 * d1 + r * d2;
        if(fabs(fp) < 1e-30) break;
        double tnew = min(1., max(0., t - f/fp));
        if(fabs(tnew-t) < 1e-12) { t = tnew; break; }
        t = tnew;
      }
    if(gi)
      gi->dist = t;
    p = GetPoint(t);
  }


  namespace
  {
    bool IsSingular(const Vec<3> & du, const Vec<3> & dv)
    {
      double m = max(du.Length(), dv.Length());
      return Cross(du, dv).Length() <= 1e-8 * m * m;
    }

    // one derivative vanishes, more generous than IsSingular
    bool IsCollapsed(const Vec<3> & du, const Vec<3> & dv)
    {
      double dum = du.Length(), dvm = dv.Length();
      return min(dum, dvm) < 1e-6 * max(dum, dvm);
    }

    double Det3(const Vec<3> & a, const Vec<3> & b, const Vec<3> & c)
    {
      return a(0)*b(1)*c(2) + b(0)*c(1)*a(2) + a(1)*b(2)*c(0)
        - a(2)*b(1)*c(0) - a(1)*b(0)*c(2) - b(2)*c(1)*a(0);
    }

    double ComputeH(double kappa, const MeshingParameters & mparam)
    {
      kappa *= mparam.curvaturesafety;
      return max2(mparam.minh, (mparam.maxh*kappa < 1) ? mparam.maxh : 1/kappa);
    }
  }

  JoinedEdge :: JoinedEdge(FlatArray<Piece> apieces, GeometryVertex & start_, GeometryVertex & end_)
    : GeometryEdge(start_, end_), pieces(apieces)
  {
    params.Append(0);
    for(auto & piece : pieces)
      {
        length += piece.edge->GetLength();
        params.Append(length);
      }
    for(auto & t : params)
      t /= length;
    params.Last() = 1;
    primary = this;
    domin = pieces[0].edge->domin;
    domout = pieces[0].edge->domout;
  }

  std::pair<int, double> JoinedEdge :: Locate(double t) const
  {
    int k = 0;
    while(k+1 < pieces.Size() && t > params[k+1])
      k++;
    double s = (t-params[k]) / (params[k+1]-params[k]);
    return { k, pieces[k].reversed ? 1-s : s };
  }

  Point<3> JoinedEdge :: GetPoint(double t) const
  {
    auto [k, s] = Locate(t);
    return pieces[k].edge->GetPoint(s);
  }

  Vec<3> JoinedEdge :: GetTangent(double t) const
  {
    auto [k, s] = Locate(t);
    double ds = (pieces[k].reversed ? -1 : 1) / (params[k+1]-params[k]);
    return ds * pieces[k].edge->GetTangent(s);
  }

  double JoinedEdge :: GetCurvature(double t) const
  {
    auto [k, s] = Locate(t);
    return pieces[k].edge->GetCurvature(s);
  }

  Box<3> JoinedEdge :: GetBoundingBox() const
  {
    Box<3> box(Box<3>::EMPTY_BOX);
    for(auto & piece : pieces)
      {
        auto b = piece.edge->GetBoundingBox();
        box.Add(b.PMin());
        box.Add(b.PMax());
      }
    return box;
  }

  void JoinedEdge :: ProjectPoint(Point<3> & p, EdgePointGeomInfo * gi) const
  {
    double mindist = 1e99, t = 0;
    Point<3> pmin = p;
    for(auto k : Range(pieces))
      {
        Point<3> q = p;
        EdgePointGeomInfo gik;
        pieces[k].edge->ProjectPoint(q, &gik);
        if(double d = Dist(p, q); d < mindist)
          {
            mindist = d;
            pmin = q;
            double s = pieces[k].reversed ? 1-gik.dist : gik.dist;
            t = params[k] + s * (params[k+1]-params[k]);
          }
      }
    p = pmin;
    if(gi)
      gi->dist = t;
  }

  GeometryFace::ParameterDomain GeometryFace :: GetParameterDomain() const
  {
    throw Exception("GetParameterDomain not implemented for " + Demangle(typeid(*this).name()));
  }

  bool GeometryFace :: Evaluate(double u, double v, Point<3> & p, Vec<3> & du, Vec<3> & dv) const
  {
    return false;
  }

  bool GeometryFace :: EvaluateSecond(double u, double v, Vec<3> & duu, Vec<3> & duv, Vec<3> & dvv) const
  {
    auto dom = GetParameterDomain();
    double eps = 1e-6 * max(dom.face.PMax()[0]-dom.face.PMin()[0], dom.face.PMax()[1]-dom.face.PMin()[1]);
    Point<3> p;
    Vec<3> du0, dv0, du1, dv1, du2, dv2;
    if(!Evaluate(u-eps, v, p, du0, dv0) || !Evaluate(u+eps, v, p, du1, dv1)
       || !Evaluate(u, v+eps, p, du2, dv2))
      return false;
    duu = (0.5/eps) * (du1-du0);
    duv = (0.5/eps) * (dv1-dv0);
    if(!Evaluate(u, v-eps, p, du0, dv0))
      return false;
    dvv = (0.5/eps) * (dv2-dv0);
    return true;
  }

  bool GeometryFace :: IsSingular(const PointGeomInfo & gi) const
  {
    Point<3> p;
    Vec<3> du, dv;
    return !Evaluate(gi.u, gi.v, p, du, dv) || netgen::IsSingular(du, dv);
  }

  Point<3> GeometryFace :: GetPoint(const PointGeomInfo& gi) const
  {
    if(!HasParametrization())
      throw Exception("GetPoint not implemented for " + Demangle(typeid(*this).name()));
    Point<3> p;
    Vec<3> du, dv;
    Evaluate(gi.u, gi.v, p, du, dv);
    return p;
  }

  Array<std::array<Point<2>,3>> GeometryFace :: GetParameterTriangulation() const
  {
    auto box = GetParameterDomain().face;
    constexpr int N = 8;
    auto uv = [&] (int i, int j)
      {
        auto d = box.PMax() - box.PMin();
        return Point<2>(box.PMin()[0] + d[0]*i/N, box.PMin()[1] + d[1]*j/N);
      };
    Array<std::array<Point<2>,3>> trigs;
    for(auto i : Range(N))
      for(auto j : Range(N))
        {
          trigs.Append({uv(i,j), uv(i+1,j), uv(i+1,j+1)});
          trigs.Append({uv(i,j), uv(i+1,j+1), uv(i,j+1)});
        }
    return trigs;
  }

  Array<GeometryFace::SingularPoint> GeometryFace :: GetSingularPoints() const
  {
    if(singular_points.Size())
      return Array<SingularPoint>(singular_points);
    Array<SingularPoint> points;
    constexpr int N = 8;
    for(auto i : Range(edgeuses))
      {
        auto & edge = *edgeuses[i].edge;
        if(!edge.IsDegenerated())
          continue;
        SingularPoint sp;
        sp.p = edge.GetStartVertex().GetPoint();
        for(auto j : Range(N))
          if(auto uv = GetUV(i, (j+0.5)/N))
            sp.uv.Append(*uv);
        points.Append(std::move(sp));
      }
    return points;
  }

  bool GeometryFace :: ProjectPointGI(Point<3>& p, PointGeomInfo& gi) const
  {
    if(!HasParametrization())
      throw Exception("ProjectPointGI not implemented for " + Demangle(typeid(*this).name()));
    constexpr double tol = 1e-10;

    double u = gi.u, v = gi.v;
    Point<3> x;
    Vec<3> du, dv;
    bool regular = Evaluate(u, v, x, du, dv);
    if(Dist2(p, x) <= sqr(tol))
      {
        gi.trignum = nr+1;
        return true;
      }
    if(!regular) return false;

    auto dom = GetParameterDomain();
    auto smin = dom.surface.PMin(), smax = dom.surface.PMax();
    int count = 0;
    Point<3> xold;
    bool out = false;
    do
      {
        count++;
        // solve (x + lambda du + mu dv - p) perpendicular to du, dv
        Vec<3> n = Cross(du, dv);
        Vec<3> r = p - x;
        double det = Det3(n, du, dv);
        if(det < 1e-15) return false;
        u += Det3(n, r, dv) / det;
        v += Det3(n, du, r) / det;
        if(!std::isfinite(u) || !std::isfinite(v)) return false;

        // a non-uniform parametrisation can make a step leave the surface
        // domain: clamp once, give up if it wants out again
        double uc = dom.uperiod ? u : std::clamp(u, smin[0], smax[0]);
        double vc = dom.vperiod ? v : std::clamp(v, smin[1], smax[1]);
        if(uc != u || vc != v)
          {
            if(out) return false;
            out = true;
            u = uc; v = vc;
          }
        else
          out = false;

        xold = x;
        if(!Evaluate(u, v, x, du, dv)) return false;
      }
    while(Dist2(xold, x) > sqr(tol) && count < 50);

    if(count == 50) return false;
    // close to a pole or apex a step can jump over periods and end at a
    // stationary point that is not the closest
    if((dom.uperiod && fabs(u-gi.u) > 0.5*dom.uperiod) ||
       (dom.vperiod && fabs(v-gi.v) > 0.5*dom.vperiod))
      return false;
    p = x;
    gi.u = u;
    gi.v = v;
    gi.trignum = nr+1;
    return true;
  }

  void GeometryFace :: AlignGeomInfo(PointGeomInfo& gi1, PointGeomInfo& gi2) const
  {
    if(!HasParametrization())
      return;
    auto dom = GetParameterDomain();
    // at a singular point (pole, apex) the parameter is arbitrary
    auto singular = [&] (const PointGeomInfo & gi, bool & su, bool & sv)
      {
        Point<3> p;
        Vec<3> du, dv;
        Evaluate(gi.u, gi.v, p, du, dv);
        double dum = du.Length(), dvm = dv.Length();
        su = dum < 1e-8 * dvm;
        sv = dvm < 1e-8 * dum;
      };
    bool su1, sv1, su2, sv2;
    singular(gi1, su1, sv1);
    singular(gi2, su2, sv2);
    if(su1 && !su2) gi1.u = gi2.u;
    if(su2 && !su1) gi2.u = gi1.u;
    if(sv1 && !sv2) gi1.v = gi2.v;
    if(sv2 && !sv1) gi2.v = gi1.v;
    auto periodic = [] (double & a, double & b, double period, double pmax)
      {
        if(period == 0 || fabs(a-b) <= 0.5*period) return;
        double & lo = (a < b) ? a : b;
        double & hi = (a < b) ? b : a;
        if(lo + period <= pmax + 1e-8*period) lo += period;
        else hi -= period;
      };
    periodic(gi1.u, gi2.u, dom.uperiod, dom.face.PMax()[0]);
    periodic(gi1.v, gi2.v, dom.vperiod, dom.face.PMax()[1]);
  }

  Vec<3> GeometryFace :: GetNormal(const Point<3>& p, const PointGeomInfo* gi) const
  {
    if(!HasParametrization())
      throw Exception("GetNormal not implemented for " + Demangle(typeid(*this).name()));
    PointGeomInfo gi_;
    if(gi==nullptr)
      {
        auto p_ = p;
        gi_ = Project(p_);
        gi = &gi_;
      }
    auto unit = [&] (Vec<3> n) { return (reversed ? -1. : 1.) * n.Normalize(); };
    Point<3> x;
    Vec<3> du, dv;
    bool regular = Evaluate(gi->u, gi->v, x, du, dv);
    if(regular && !IsCollapsed(du, dv) && !netgen::IsSingular(du, dv))
      return unit(Cross(du, dv));

    auto box = GetParameterDomain().face;
    auto c = box.Center();
    if(regular && IsCollapsed(du, dv))
      {
        // the normal depends on the direction of approach, average around the
        // singular point
        bool ucollapsed = du.Length() < dv.Length();
        auto d = box.PMax() - box.PMin();
        Vec<3> sum = 0.;
        constexpr int N = 16;
        for(auto i : Range(N))
          {
            double s = (i+0.5) / N;
            double u = ucollapsed ? box.PMin()[0] + s*d[0] : gi->u + 1e-3*(c[0]-gi->u);
            double v = ucollapsed ? gi->v + 1e-3*(c[1]-gi->v) : box.PMin()[1] + s*d[1];
            if(Evaluate(u, v, x, du, dv) && !netgen::IsSingular(du, dv))
              sum += Cross(du, dv).Normalize();
          }
        if(sum.Length() > 1e-3*N)
          return unit(sum);
      }
    // the limit towards the center of the domain
    for(double f = 1e-6; f <= 0.1; f *= 10)
      if(Evaluate(gi->u + f*(c[0]-gi->u), gi->v + f*(c[1]-gi->v), x, du, dv) &&
         !netgen::IsSingular(du, dv))
        return unit(Cross(du, dv));
    return Vec<3>(0,0,0);
  }

  double GeometryFace :: GetCurvature(const PointGeomInfo& gi) const
  {
    if(!HasParametrization())
      throw Exception("GetCurvature not implemented for " + Demangle(typeid(*this).name()));
    Point<3> p;
    Vec<3> du, dv, duu, duv, dvv;
    if(!Evaluate(gi.u, gi.v, p, du, dv) || netgen::IsSingular(du, dv)
       || !EvaluateSecond(gi.u, gi.v, duu, duv, dvv))
      return 0;
    auto n = Cross(du, dv);
    n.Normalize();
    // second fundamental form in the orthonormal frame of du and
    // dv - f du, its larger absolute eigenvalue
    double E = du*du, f = (du*dv) / E, G = (dv - f*du).Length2();
    double L = duu*n, M = duv*n, N = dvv*n;
    double a = L/E, b = (M - f*L) / sqrt(E*G), c = (N - 2*f*M + f*f*L) / G;
    return 0.5*fabs(a+c) + sqrt(0.25*sqr(a-c) + b*b);
  }

  void GeometryFace :: RestrictH(Mesh& mesh, const MeshingParameters& mparam) const
  {
    if(!HasParametrization())
      throw Exception("RestrictH not implemented for " + Demangle(typeid(*this).name()));
    for(auto & trig : GetParameterTriangulation())
      {
        PointGeomInfo gi[3];
        for(auto i : Range(3))
          {
            gi[i].trignum = nr+1;
            gi[i].u = trig[i][0];
            gi[i].v = trig[i][1];
          }
        RestrictHTrig(mesh, gi[0], gi[1], gi[2], mparam);
      }
  }

  void GeometryFace :: RestrictHSingular(Mesh& mesh, const MeshingParameters& mparam) const
  {
    if(!HasParametrization())
      return;
    auto box = GetParameterDomain().face;
    auto layer = properties.layer;
    for(auto & sp : GetSingularPoints())
      {
        double h0 = mesh.GetH(sp.p, layer);
        double h = h0;
        for(auto uv : sp.uv)
          {
            Point<3> p;
            Vec<3> du, dv;
            if(!Evaluate(uv[0], uv[1], p, du, dv) || !IsCollapsed(du, dv))
              continue;
            // walk along the regular parameter into the face until |p-sp.p| = h0
            int dir = du.Length() < dv.Length() ? 1 : 0;
            double t0 = uv[dir];
            double tmin = box.PMin()[dir], tmax = box.PMax()[dir];
            double t1 = fabs(tmin-t0) > fabs(tmax-t0) ? tmin : tmax;
            PointGeomInfo gi;
            gi.trignum = nr+1;
            gi.u = uv[0];
            gi.v = uv[1];
            auto dist = [&] (double t)
              {
                (dir == 1 ? gi.v : gi.u) = t;
                return Dist(GetPoint(gi), sp.p);
              };
            if(dist(t1) > h0)
              for([[maybe_unused]] auto k : Range(40))
                {
                  double tm = 0.5*(t0+t1);
                  if(dist(tm) > h0) t1 = tm;
                  else t0 = tm;
                }
            dist(t1);
            if(!IsSingular(gi))
              h = min2(h, ComputeH(GetCurvature(gi), mparam));
          }
        mesh.RestrictLocalH(sp.p, h, layer);
      }
  }

  Array<Segment> GeometryFace :: GetBoundary(const Mesh& mesh) const
  {
    if(edgeuses.Size() == 0 && !seamless)
      throw Exception("GetBoundary not implemented for " + Demangle(typeid(*this).name()));
    auto & geom = *mesh.GetGeometry();
    auto n_edges = geom.GetNEdges();
    auto n_faces = static_cast<int>(geom.GetNFaces());

    Array<Array<int>> uses_of_edge(n_edges);
    for(auto i : Range(edgeuses))
      {
        auto & uses = uses_of_edge[edgeuses[i].edge->nr];
        // the forward use first
        if(uses.Size() && edgeuses[i].reversed == reversed)
          uses.Insert(0, i);
        else
          uses.Append(i);
        if(uses.Size() > 2)
          throw Exception("have edge more than twice in face " + ToString(nr) + " " + properties.GetName());
      }

    optional<ParameterDomain> dom;
    if(HasParametrization())
      dom = GetParameterDomain();

    Array<Segment> boundary;
    for(auto seg : mesh.LineSegments())
      {
        const auto & ed = mesh.GetEdgeDescriptor(seg.GetIndex());
        auto edgenr = ed.EdgeNr() - 1;
        if(edgenr < 0 || edgenr >= n_edges)
          continue;  // not on an edge of the geometry, handled below
        if((ed.SurfNr(0) > n_faces || ed.SurfNr(1) > n_faces) &&
           ed.SurfNr(0) != nr+1 && ed.SurfNr(1) != nr+1)
          continue;

        for(auto ui : uses_of_edge[edgenr])
          {
            Segment bseg = seg;
            double dist[2] = { seg.EPGeomInfo(0).dist, seg.EPGeomInfo(1).dist };
            // fixes normal-vector roundoff problem when endpoint is cone-tip
            double delta = dist[1]-dist[0];
            dist[0] += 1e-10*delta;
            dist[1] -= 1e-10*delta;

            for(auto i : Range(2))
              {
                PointGeomInfo gi;
                Point<3> pproject = mesh[seg[i]];
                if(auto uv = GetUV(ui, dist[i]))
                  {
                    // uv of the edge curve as start value, project for accuracy
                    gi.u = (*uv)[0];
                    gi.v = (*uv)[1];
                    ProjectPointGI(pproject, gi);
                    if(dom)
                      {
                        // points off the surface may project outside the face
                        auto pmin = dom->face.PMin(), pmax = dom->face.PMax();
                        double du = 0.01*(pmax[0]-pmin[0]), dv = 0.01*(pmax[1]-pmin[1]);
                        if(gi.u < pmin[0]-du || gi.u > pmax[0]+du ||
                           gi.v < pmin[1]-dv || gi.v > pmax[1]+dv)
                          {
                            gi.u = (*uv)[0];
                            gi.v = (*uv)[1];
                          }
                      }
                  }
                else
                  gi = Project(pproject);
                bseg.GeomInfo(i).u = gi.u;
                bseg.GeomInfo(i).v = gi.v;
              }

            bool do_swap = edgeuses[ui].reversed != reversed;
            if(bseg.EPGeomInfo(1).dist < bseg.EPGeomInfo(0).dist)
              do_swap = !do_swap;
            if(do_swap)
              {
                swap(bseg[0], bseg[1]);
                swap(bseg.EPGeomInfo(0).dist, bseg.EPGeomInfo(1).dist);
                swap(bseg.GeomInfo(0).u, bseg.GeomInfo(1).u);
                swap(bseg.GeomInfo(0).v, bseg.GeomInfo(1).v);
              }
            boundary.Append(bseg);
          }
      }

    for(auto seg : mesh.LineSegments())
      {
        const auto & ed = mesh.GetEdgeDescriptor(seg.GetIndex());
        auto edgenr = ed.EdgeNr() - 1;
        if(edgenr >= 0 && edgenr < n_edges)
          continue;
        bool forward = ed.SurfNr(0) == nr+1;
        bool backward = ed.SurfNr(1) == nr+1;
        if(forward == backward)
          continue;  // not adjacent to this face, or interior to it
        if(backward)
          {
            swap(seg[0], seg[1]);
            swap(seg.EPGeomInfo(0), seg.EPGeomInfo(1));
          }
        for(auto i : Range(2))
          {
            Point<3> p = mesh[seg[i]];
            seg.GeomInfo(i) = Project(p);
          }
        boundary.Append(seg);
      }
    return boundary;
  }

  bool GeometryFace :: IsConnectingCloseSurfaces() const
  {
    if(edges.Size() == 0)
      return false;
    std::map<const GeometryShape*, bool> verts;
    for(const auto& edge : edges)
      {
        verts[&edge->GetStartVertex()] = false;
        verts[&edge->GetEndVertex()] = false;
      }
    for(const auto& [v, is_mapped] : verts)
      {
        if(is_mapped)
          continue;
        for(const auto& v_ident : v->identifications)
          {
            const auto& other = v_ident.to == v ? v_ident.from : v_ident.to;
            if(v_ident.type == Identifications::CLOSESURFACES &&
               verts.count(other))
              {
                verts[v] = true;
                verts[other] = true;
              }
          }
      }
    for(auto& [v, is_mapped] : verts)
      if(!is_mapped)
        return false;
    return true;
  }

  void GeometryFace :: RestrictHTrig(Mesh& mesh,
                                     const PointGeomInfo& gi0,
                                     const PointGeomInfo& gi1,
                                     const PointGeomInfo& gi2,
                                     const MeshingParameters& mparam,
                                     int depth, double h) const
  {
    auto p0 = GetPoint(gi0);
    auto p1 = GetPoint(gi1);
    auto p2 = GetPoint(gi2);
    auto longest = (p0-p1).Length();
    int cutedge = 2;
    if(auto len = (p1-p2).Length(); len > longest)
      {
        longest = len;
        cutedge = 0;
      }
    if(auto len = (p0-p2).Length(); len > longest)
      {
        longest = len;
        cutedge = 1;
      }
    PointGeomInfo gi_mid;
    gi_mid.u = (gi0.u + gi1.u + gi2.u)/3;
    gi_mid.v = (gi0.v + gi1.v + gi2.v)/3;

    if(depth % 3 == 0)
      {
        double curvature = 0.;
        // curvature is undefined at singular points, see RestrictHSingular
        for(const auto & gi : { gi_mid, gi0, gi1, gi2 })
          {
            if(HasParametrization() && IsSingular(gi))
              return;
            curvature = max(curvature, GetCurvature(gi));
          }
        if(curvature < 1e-3)
          return;
        h = ComputeH(curvature + 1e-10, mparam);
        if(h < 1e-4 * longest)
          return;
      }

    if(h < longest && depth < 10)
      {
        if(cutedge == 0)
          {
            PointGeomInfo gi_m;
            gi_m.u = 0.5 * (gi1.u + gi2.u);
            gi_m.v = 0.5 * (gi1.v + gi2.v);
            RestrictHTrig(mesh, gi_m, gi2, gi0, mparam, depth+1, h);
            RestrictHTrig(mesh, gi_m, gi0, gi1, mparam, depth+1, h);
          }
        else if(cutedge == 1)
          {
            PointGeomInfo gi_m;
            gi_m.u = 0.5 * (gi0.u + gi2.u);
            gi_m.v = 0.5 * (gi0.v + gi2.v);
            RestrictHTrig(mesh, gi_m, gi1, gi2, mparam, depth+1, h);
            RestrictHTrig(mesh, gi_m, gi0, gi1, mparam, depth+1, h);
          }
        else if(cutedge == 2)
          {
            PointGeomInfo gi_m;
            gi_m.u = 0.5 * (gi0.u + gi1.u);
            gi_m.v = 0.5 * (gi0.v + gi1.v);
            RestrictHTrig(mesh, gi_m, gi1, gi2, mparam, depth+1, h);
            RestrictHTrig(mesh, gi_m, gi2, gi0, mparam, depth+1, h);
          }
      }
    else
      {
        // the parameter domain may be larger than the trimmed face
        auto box = GetBoundingBox();
        box.Increase(h);
        auto pmid = GetPoint(gi_mid);
        for(const auto& p : {pmid, p0, p1, p2})
          if(box.IsIn(p))
            mesh.RestrictLocalH(p, h, properties.layer);
      }
  }

  namespace {
    struct Line
    {
      Point<3> p0, p1;
      int layer, edgenr;
      inline double Length() const { return (p1-p0).Length(); }
      inline double Dist(const Line& other) const
      {
        Vec<3> n = p1-p0;
        Vec<3> q = other.p1-other.p0;
        double nq = n*q;
        Point<3> p = p0 + 0.5*n;
        double lambda = (p-other.p0)*n / (nq + 1e-10);
        if (lambda >= 0 && lambda <= 1)
          return (p-other.p0-lambda*q).Length();
        return 1e99;
      }
    };
  }

  void NetgenGeometry :: Clear()
  {
      vertices.SetSize0();
      edges.SetSize0();
      faces.SetSize0();
      solids.SetSize0();
      blended_edges.SetSize0();
      blended_vertices.SetSize0();
      kernel_edges.SetSize0();
      kernel_vertices.SetSize0();
  }

  void NetgenGeometry :: Identify(GeometryShape & me, GeometryShape & you, string name,
                                  Identifications::ID_TYPE type, optional<Transformation<3>> trafo)
  {
    auto center = [] (const GeometryShape & s) -> Point<3>
      {
        if(auto v = dynamic_cast<const GeometryVertex*>(&s)) return v->GetPoint();
        if(auto e = dynamic_cast<const GeometryEdge*>(&s)) return e->GetCenter();
        if(auto f = dynamic_cast<const GeometryFace*>(&s)) return f->GetCenter();
        throw Exception("Identify: only vertices, edges and faces can be identified");
      };
    if(!trafo)
      trafo = Transformation<3>(center(you) - center(me));
    if(!me.IsMappedShape(you, *trafo, 1e-6 * bounding_box.Diam()))
      throw Exception("Identify: trafo does not map shape " + ToString(me.nr) +
                      " onto shape " + ToString(you.nr));
    me.identifications.Append( { &me, &you, *trafo, type, name } );
    identifications_changed = true;
  }

  bool NetgenGeometry :: HaveIdentifications(Identifications::ID_TYPE type) const
  {
    auto have = [type] (auto & shapes)
      {
        for(auto & s : shapes)
          for(auto & ident : s->identifications)
            if(ident.type == type)
              return true;
        return false;
      };
    return have(vertices) || have(edges) || have(faces);
  }

  void NetgenGeometry :: PropagateMaxH()
  {
    for(auto & face : faces)
      for(auto dom : { face->domin, face->domout })
        if(dom >= 0 && dom < solids.Size())
          face->properties.maxh = min2(face->properties.maxh, solids[dom]->properties.maxh);
    for(auto & solid : solids)
      for(auto edge : solid->free_edges)
        edge->properties.maxh = min2(edge->properties.maxh, solid->properties.maxh);
    for(auto & face : faces)
      for(auto edge : face->edges)
        edge->properties.maxh = min2(edge->properties.maxh, face->properties.maxh);
  }

  void NetgenGeometry :: ProcessIdentifications()
  {
      // remove identifications derived by a previous call
      auto remove_derived = [] (auto & shapes)
      {
          for(auto & s : shapes)
          {
              auto & idents = s->identifications;
              Array<ShapeIdentification> keep;
              for(auto & ident : idents)
                  if(!ident.derived)
                      keep.Append(ident);
              idents = std::move(keep);
          }
      };
      remove_derived(vertices);
      remove_derived(edges);
      remove_derived(faces);

      for(auto i : Range(vertices))
          vertices[i]->nr = i;
      for(auto i : Range(edges))
          edges[i]->nr = i;
      for(auto i : Range(faces))
          faces[i]->nr = i;
      for(auto i : Range(solids))
          solids[i]->nr = i;

      auto mirror_identifications = [&] ( auto & shapes )
      {
          for(auto i : Range(shapes))
          {
              auto &s = shapes[i];
              s->nr = i;
              for(auto & ident : s->identifications)
                if(s.get() == ident.from && s.get() != ident.to)
                {
                  auto mirrored = ident;
                  mirrored.derived = true;
                  ident.to->identifications.Append(mirrored);
                }
          }
      };

      auto tol = 1e-6 * bounding_box.Diam();
      for(auto & f : faces)
        for(auto & ident: f->identifications)
          for(auto e : static_cast<GeometryFace*>(ident.from)->edges)
            for(auto e_other : static_cast<GeometryFace*>(ident.to)->edges)
              if(ident.trafo && e->IsMappedShape(*e_other, *ident.trafo, tol))
                e->identifications.Append( {e, e_other, ident.trafo, ident.type, ident.name, true} );

      for(auto & e : edges)
        for(auto & ident: e->identifications)
          {
              auto & from = static_cast<GeometryEdge&>(*ident.from);
              auto & to = static_cast<GeometryEdge&>(*ident.to);

              GeometryVertex * pfrom[] = { &from.GetStartVertex(), &from.GetEndVertex() };
              GeometryVertex * pto[] = { &to.GetStartVertex(), &to.GetEndVertex() };

              if(!ident.trafo) continue;

              // swap points of other edge if necessary
              Point<3> p_from0 = (*ident.trafo)(from.GetStartVertex().GetPoint());
              Point<3> p_from1 = (*ident.trafo)(from.GetEndVertex().GetPoint());
              Point<3> p_to0 = to.GetStartVertex().GetPoint();

              if(Dist(p_from1, p_to0) < Dist(p_from0, p_to0))
                  swap(pto[0], pto[1]);

              for(auto i : Range(2))
                  pfrom[i]->identifications.Append( {pfrom[i], pto[i], ident.trafo, ident.type, ident.name, true} );
          }

      mirror_identifications(vertices);
      mirror_identifications(edges);
      mirror_identifications(faces);


      auto find_primary = [&] (auto & shapes)
      {
          for(auto &s : shapes)
          {
              s->primary = s.get();
              s->primary_to_me = nullopt;
          }

          bool changed = true;

          while(changed) {
            changed = false;
            for(auto &s : shapes)
            {
              for(auto & ident : s->identifications)
              {
                  bool need_inverse = ident.from == s.get();
                  auto other = need_inverse ? ident.to : ident.from;
                  if(other->primary->nr < s->primary->nr)
                  {
                      s->primary = other->primary;
                      if(ident.trafo)
                      {
                        auto trafo = *ident.trafo;
                        if(need_inverse)
                            trafo = trafo.CalcInverse();
                        if(!s->primary_to_me)
                          s->primary_to_me = Transformation<3>( Vec<3>{0., 0., 0.} );
                        if(!other->primary_to_me)
                          other->primary_to_me = Transformation<3>( Vec<3>{0., 0., 0.} );
                        s->primary_to_me->Combine(trafo, *other->primary_to_me);
                        changed = true;
                    }
                  }
              }
            }
          }
      };

      find_primary(vertices);
      find_primary(edges);
      find_primary(faces);
      if(seamless)
        BlendSeams();
  }

  void NetgenGeometry :: Analyse(Mesh& mesh,
                                 const MeshingParameters& mparam) const
  {
    static Timer t1("SetLocalMeshsize"); RegionTimer regt(t1);
    mesh.SetGlobalH(mparam.maxh);
    mesh.SetMinimalH(mparam.minh);

    int maxlayer = 1;
    for(auto & s : solids)
      maxlayer = max2(maxlayer, s->properties.layer);
    for(auto & f : faces)
      maxlayer = max2(maxlayer, f->properties.layer);
    for(auto & e : edges)
      maxlayer = max2(maxlayer, e->properties.layer);

    Array<double> maxhdom(solids.Size());
    for(auto i : Range(solids))
      maxhdom[i] = min2(mparam.maxh, solids[i]->properties.maxh);
    mesh.SetMaxHDomain(maxhdom);

    Box<3> bb = bounding_box;
    bb.Increase(bb.Diam()/10);

    // with separate layers, each layer gets a mesh size tree on its own bounding box
    Array<Box<3>> layer_bb(maxlayer);
    layer_bb = bb;
    if(maxlayer > 1)
      {
        layer_bb = Box<3>(Box<3>::EMPTY_BOX);
        auto add = [&] (int layer, const Box<3> & box)
          {
            layer_bb[layer-1].Add(box.PMin());
            layer_bb[layer-1].Add(box.PMax());
          };
        for(auto & f : faces)
          add(f->properties.layer, f->GetBoundingBox());
        for(auto & e : edges)
          if(!e->IsDegenerated())
            add(e->properties.layer, e->GetBoundingBox());
        for(auto & lbb : layer_bb)
          {
            if(lbb.PMin()(0) > lbb.PMax()(0))
              lbb = bb;
            else
              lbb.Increase(lbb.Diam()/10);
          }
      }

    if(mparam.uselocalh)
      {
        const char* savetask = multithread.task;
        multithread.percent = 0;

        for(auto layer : Range(1, maxlayer+1))
          mesh.SetLocalH(layer_bb[layer-1].PMin(), layer_bb[layer-1].PMax(),
                         mparam.grading, layer);

        for(auto & v : vertices)
          if(v->properties.maxh < 1e99)
            mesh.GetLocalH(v->properties.layer)->SetH(v->GetPoint(), v->properties.maxh);

        multithread.task = "Setting local mesh size (elements per edge)";
        for(auto i : Range(edges))
          {
            if(multithread.terminate) break;
            multithread.percent = 100. * i/edges.Size();
            const auto & edge = *edges[i];
            if(edge.IsDegenerated()) continue;
            double length = edge.GetLength();
            if(length < min_edge_length) continue;

            // edges connecting close surfaces are not divided
            bool is_identified_edge = false;
            auto & v0 = edge.GetStartVertex();
            auto & v1 = edge.GetEndVertex();
            for(auto & ident : v0.identifications)
              {
                auto other = ident.from == &v0 ? ident.to : ident.from;
                if(other->nr == v1.nr && ident.type == Identifications::CLOSESURFACES)
                  is_identified_edge = true;
              }
            if(is_identified_edge)
              continue;

            double localh = min2(length/mparam.segmentsperedge, edge.properties.maxh);
            localh = max2(localh, mparam.minh);
            int npts = max2(int(ceil(length/localh))*2, 2);
            for(auto j : Range(npts+1))
              mesh.RestrictLocalH(edge.GetPoint(double(j)/npts), localh, edge.properties.layer);
          }

        multithread.task = "Setting local mesh size (edge curvature)";
        for(auto i : Range(edges))
          {
            if(multithread.terminate) break;
            multithread.percent = 100. * i/edges.Size();
            const auto & edge = *edges[i];
            if(edge.IsDegenerated()) continue;
            constexpr int nsections = 20;
            for(auto j : Range(1, nsections+1))
              {
                double t = double(j)/nsections;
                double curvature = edge.GetCurvature(t);
                if(curvature < 1e99)
                  mesh.RestrictLocalH(edge.GetPoint(t), ComputeH(curvature, mparam), edge.properties.layer);
              }
          }

        multithread.task = "Setting local mesh size (face curvature)";
        for(auto i : Range(faces))
          {
            if(multithread.terminate) break;
            multithread.percent = 100. * i/faces.Size();
            faces[i]->RestrictH(mesh, mparam);
          }
        for(auto & face : faces)
          face->RestrictHSingular(mesh, mparam);

        if(mparam.closeedgefac.has_value())
          {
            multithread.task = "Setting local mesh size (close edges)";
            constexpr int sections = 100;
            Array<Line> lines;
            lines.SetAllocSize(sections*edges.Size());
            BoxTree<3> searchtree(bb.PMin(), bb.PMax());
            for(auto & edge : edges)
              {
                if(edge->IsDegenerated())
                  continue;
                auto direction = [&] (double t)
                  {
                    auto d = edge->GetTangent(t);
                    double len = d.Length();
                    return len > 1e-290 ? (1./len) * d : d;
                  };
                double t_start = 0;
                auto d0 = direction(0);
                for(auto j : Range(1, sections+1))
                  {
                    double t = double(j)/sections;
                    auto d1 = direction(t);
                    if((j == sections) || fabs(d0*d1) < 0.98480775301220805937) // 10 degrees
                      {
                        Line line{edge->GetPoint(t_start), edge->GetPoint(t), edge->properties.layer, edge->nr};
                        Box<3> box(line.p0, line.p1);
                        searchtree.Insert(box.PMin(), box.PMax(), lines.Append(line));
                        t_start = t;
                        d0 = d1;
                      }
                  }
              }

            // identified with or connected to an identified copy
            auto is_identified = [&] (const GeometryEdge & e0, const GeometryEdge & e1)
              {
                if(e0.primary == e1.primary)
                  return true;
                for(auto v0 : { &e0.GetStartVertex(), &e0.GetEndVertex() })
                  for(auto v1 : { &e1.GetStartVertex(), &e1.GetEndVertex() })
                    if(v0->primary == v1->primary)
                      return true;
                return false;
              };

            Array<int> linenums;
            for(auto i : Range(lines))
              {
                multithread.percent = 100.*i/lines.Size();
                const auto & line = lines[i];
                Box<3> box(line.p0, line.p1);
                box.Increase(max2(mesh.GetH(box.PMin(), line.layer), mesh.GetH(box.PMax(), line.layer)));
                double mindist = 1e99;
                linenums.SetSize0();
                searchtree.GetIntersecting(box.PMin(), box.PMax(), linenums);
                for(auto num : linenums)
                  {
                    const auto & other = lines[num];
                    if(i == num || line.layer != other.layer) continue;
                    if(is_identified(*edges[line.edgenr], *edges[other.edgenr])) continue;
                    if((line.p0 - other.p0).Length2() < 1e-15 ||
                       (line.p0 - other.p1).Length2() < 1e-15 ||
                       (line.p1 - other.p0).Length2() < 1e-15 ||
                       (line.p1 - other.p1).Length2() < 1e-15)
                      continue;
                    mindist = min2(mindist, line.Dist(other));
                  }
                mindist /= *mparam.closeedgefac + 1e-10;
                if(mindist < 1e-3 * bb.Diam())
                  {
                    (*testout) << "extremely small local h: " << mindist
                               << " --> setting to " << 1e-3 * bb.Diam() << endl;
                    (*testout) << "somewhere near " << line.p0 << " - " << line.p1 << endl;
                    mindist = 1e-3 * bb.Diam();
                  }
                mesh.RestrictLocalHLine(line.p0, line.p1, mindist, line.layer);
              }
          }

        for(const auto& mspnt : mparam.meshsize_points)
          mesh.RestrictLocalH(mspnt.pnt, mspnt.h, mspnt.layer);
        multithread.task = savetask;
      }

    mesh.LoadLocalMeshSize(mparam.meshsizefilename);
  }

  void GeometryEdge :: Divide(const MeshingParameters & mparam, const Mesh & mesh, Array<Point<3>> & points, Array<double> & params)
  {
    static Timer tdivedgesections("Divide edge sections");
    static Timer tdivide("Divide Edges");
    RegionTimer rt(tdivide);
    // -------------------- DivideEdge -----------------
    if(properties.partition)
      {
        points.SetSize(properties.partition->Size());
        params.SetSize(properties.partition->Size()+2);
        params[0] = 0.0;
        params.Last() = 1.0;
        for(auto i : Range(properties.partition->Size()))
          {
            params[i+1] = (*properties.partition)[i];
            points[i] = GetPoint(params[i+1]);
          }
        return;
      }

    tdivedgesections.Start();
    auto layer = properties.layer;
    double safety = 0.5*(1.-mparam.grading);

    double lam = 0.0;
    Point<3> p = GetPoint(0.0);
    auto old_p = p;
    Array<double> hvalue, fine_params;
    hvalue.Append(.0);

    while (lam<1. && hvalue.Size() < 20000) {
      fine_params.Append(lam);
      auto h = mesh.GetH(old_p, layer);
      auto tanlen = GetTangent(lam).Length();
      auto step = tanlen > 0 ? safety * h/tanlen : 1.0-lam;
      lam = min2(lam+step, 1.0);
      p = GetPoint(lam);
      for(int cnt = 0; (p-old_p).Length() > h && lam > fine_params.Last() && cnt < 30; cnt++)
        {
          step *= 0.5;
          lam = min2(fine_params.Last()+step, 1.0);
          p = GetPoint(lam);
        }
      hvalue.Append((hvalue.Size()==0 ? 0.0 : hvalue.Last()) + 1./h * (p-old_p).Length());
      old_p = p;
    }

    fine_params.Append(1.0);

    if(hvalue.Size()==20000 && lam<1.0)
      cout << "Warning: Could not divide Edge" << endl;

    tdivedgesections.Stop();

    // auto n = hvalue.Size()-1;
    int nsubedges = max2(1, int(floor(hvalue.Last()+0.5)));
    points.SetSize(nsubedges-1);
    params.SetSize(nsubedges+1);

    int i1 = 0;
    for(auto i : Range(1,nsubedges))
    {
      auto h_target = i*hvalue.Last()/nsubedges;
      while(hvalue[i1]<h_target && i1<hvalue.Size())
        i1++;

      if(i1==hvalue.Size())
      {
        points.SetSize(i-1);
        params.SetSize(i+1);
        cout << "divide edge: local h too small" << endl;
        break;
      }

      // interpolate lam between points
      auto lam0 = fine_params[i1-1];
      auto lam1 = fine_params[i1];
      auto h0 = hvalue[i1-1];
      auto h1 = hvalue[i1];

      auto fac = (h_target-h0)/(h1-h0);
      auto lam = lam0 + fac*(lam1-lam0);
      params[i] = lam;
      points[i-1] = MeshPoint(GetPoint(params[i]));
    }

    params[0] = 0.;
    params[nsubedges] = 1.;

    if(params[nsubedges] <= params[nsubedges-1])
    {
        cout << "CORRECTED" << endl;
        points.SetSize (nsubedges-2);
        params.SetSize (nsubedges);
        params[nsubedges-1] = 1.;
    }
  }

  void NetgenGeometry :: FindEdges(Mesh& mesh,
                                   const MeshingParameters& mparam) const
  {
    static Timer t1("MeshEdges"); RegionTimer regt(t1);
    const char* savetask = multithread.task;
    multithread.task = "Mesh Edges";

    PointTree tree( bounding_box );

    auto & identifications = mesh.GetIdentifications();
    auto hpmarks = ComputeHPRefinement();

    Array<PointIndex> vert2meshpt(vertices.Size());
    vert2meshpt = PointIndex::INVALID;

    for(auto & vert : vertices)
      {
        auto pi = mesh.AddPoint(vert->GetPoint(), vert->properties.layer);
        vert2meshpt[vert->nr] = pi;
        mesh[pi].Singularity(hpmarks.vertex[vert->nr]);
        mesh[pi].SetType(FIXEDPOINT);
        
        Element0d el(pi, VertexRegionIndex::FromNr1(pi.Nr1()));
        el.name = vert->properties.GetName();
        mesh.SetCD3Name(pi.Nr1(), el.name);
        mesh.pointelements.Append (el);
      }

    for(auto & vert : vertices)
        for(auto & ident : vert->identifications)
            identifications.Add(vert2meshpt[ident.from->nr],
                                vert2meshpt[ident.to->nr],
                                ident.name,
                                ident.type);

    // size_t segnr = 0;
    auto nedges = edges.Size();
    Array<Array<PointIndex>> all_pnums(nedges);
    Array<Array<double>> all_params(nedges);

    // Build edge→face mapping: for each edge, store the first two faces that use it (1-based)
    Array<int> edge_first_face(edges.Size());
    edge_first_face = -1;
    for (int k = 0; k < (int)faces.Size(); k++)
        for (auto * edge_ptr : faces[k]->edges)
          {
            if (edge_first_face[edge_ptr->nr] < 0)
                edge_first_face[edge_ptr->nr] = k + 1;
          }

    for (auto edgenr : Range(edges))
    {
        auto edge = edges[edgenr].get();
        PointIndex startp, endp;
        // throws if points are not found
        startp = vert2meshpt[edge->GetStartVertex().nr];
        endp = vert2meshpt[edge->GetEndVertex().nr];

        // ignore collapsed edges
        if(edge->IsDegenerated())
          continue;

        // ----------- Add Points to mesh and create segments -----
        auto & pnums = all_pnums[edgenr];
        auto & params = all_params[edgenr];
        Array<Point<3>> edge_points;
        Array<double> edge_params;

        if(edge->primary == edge)
        {
            // check if start and end vertex are identified (if so, we only insert one segment and do z-refinement later)
            bool is_identified_edge = false;
            auto v0 = vertices[edge->GetStartVertex().nr].get();
            auto v1 = vertices[edge->GetEndVertex().nr].get();
            for(auto & ident : v0->identifications)
            {
                auto other = ident.from == v0 ? ident.to : ident.from;
                if(other->nr == v1->nr && ident.type == Identifications::CLOSESURFACES)
                {
                    is_identified_edge = true;
                    break;
                }
            }

            if(is_identified_edge)
            {
                params.SetSize(2);
                params[0] = 0.;
                params[1] = 1.;
            }
            else
            {
                edge->Divide(mparam, mesh, edge_points, params);
            }
        }
        else
        {
            auto nr_primary = edge->primary->nr;
            auto & pnums_primary = all_pnums[nr_primary];
            // auto & params_primary = all_params[nr_primary];
            auto trafo = edge->primary_to_me;

            auto np = pnums_primary.Size();
            edge_points.SetSize(np-2);
            edge_params.SetSize(np-2);
            for(auto i : Range(np-2))
            {
                edge_points[i] = mesh[pnums_primary[i+1]];
                if(trafo)
                  edge_points[i] = (*trafo)(edge_points[i]);
                EdgePointGeomInfo gi;
                edge->ProjectPoint(edge_points[i], &gi);
                edge_params[i] = gi.dist;
            }

            params.SetSize(edge_params.Size()+2);

            for(auto i : Range(edge_params))
                params[i+1] = edge_params[i];

            if(edge_params.Size()>1)
            {
              // Just projecting (code below) does not work for closed edges (startp == endp)
              // In this case, there are at least 2 inner points which we use to check edge orientation
              bool reversed = edge_params[1] < edge_params[0];
              if(reversed)
              {
                params[0] = 1.0;
                params.Last() = 0.0;
              }
              else
              {
                params.Last() = 1.0;
                params[0] = 0.0;
              }
            }
            else
            {
              for(size_t i : std::vector{0UL, pnums_primary.Size()-1})
              {
                auto p_mapped = mesh[pnums_primary[i]];
                if(trafo) p_mapped = (*trafo)(p_mapped);
                EdgePointGeomInfo gi;
                edge->ProjectPoint(p_mapped, &gi);
                params[i] = gi.dist;
              }
            }
        }

        pnums.SetSize(edge_points.Size() + 2);

        bool is_reversed = params.Last() < params[0];
        pnums[0] = is_reversed ? endp : startp;
        pnums.Last() = is_reversed ? startp : endp;


        for(auto i : Range(edge_points))
        {
            auto pi = mesh.AddPoint(edge_points[i], edge->properties.layer);
            if(edge->identifications.Size())
              tree.Insert(mesh[pi], pi, edge->nr);
            pnums[i+1] = pi;
        }

        // create edge descriptor for this geometric edge
        EdgeRegion ed;
        ed.SetEdgeNr(edgenr+1);
        ed.SetName(edge->properties.GetName());
        ed.SetSingEdgeLeft(hpmarks.edge_left[edgenr]);
        ed.SetSingEdgeRight(hpmarks.edge_right[edgenr]);

        // Populate surfnr/domin/domout from the faces array so that
        // RebuildFDIndices() can reconstruct the index after load.
        // (FaceDescriptors don't exist yet - they're created in MeshSurface.)
        int fdi = (edgenr < edge_first_face.Size() && edge_first_face[edgenr] > 0)
                  ? edge_first_face[edgenr] : edgenr + 1;
        ed.SetSurfNr(0, edge->domin+1);
        ed.SetSurfNr(1, edge->domout+1);
        ed.SetDomainIn(edge->domin+1);
        ed.SetDomainOut(edge->domout+1);
        ed.SetIndex(FaceRegionIndex::FromNr1(fdi));
        auto edsi = mesh.AddEdgeDescriptor(ed);

        for(auto i : Range(pnums.Size()-1))
        {
          // segnr++;
            Segment seg;
            seg[0] = pnums[i];
            seg[1] = pnums[i+1];
            seg.SetIndex(edsi);
            seg.EPGeomInfo(0).dist = params[i];
            seg.EPGeomInfo(1).dist = params[i+1];
            mesh.AddSegment(seg);
        }
        auto name = edge->properties.GetName();
        mesh.GetEdgeDescriptor(edsi).SetName(name.empty() ? "default" : name);
    }

    for (auto & edge : edges)
    {
        // identify points on edge
        for(auto & ident : edge->identifications)
          if(ident.from == edge.get())
          {
            auto & pnums = all_pnums[edge->nr];
            if(pnums.Size() < 2) continue; // degenerated edge
            // start and end vertex are already identified
            for(auto pi : pnums.Range(1, pnums.Size()-1))
            {
                Point<3> p_other = mesh[pi];
                if(ident.trafo)
                  p_other = (*ident.trafo)(mesh[pi]);
                else
                  static_cast<GeometryEdge*>(ident.to)->ProjectPoint(p_other, nullptr);
                auto pi_other = tree.Find(p_other, ident.to->nr);
                identifications.Add(pi, pi_other, ident.name, ident.type);
            }
          }
    }
    mesh.CalcSurfacesOfNode();
    multithread.task = savetask;
  }

  namespace
  {
    struct ParameterSpaceException {};

    // charts in the parameter space of a face, the local coordinates are the
    // (u,v) parameters transformed such that the first front edge is
    // mapped to the x-axis with its 3d length
    class Meshing2ParameterSpace : public Meshing2
    {
      const GeometryFace & face;
      Box<2> extended;
      Point<2> psp1;
      Mat<2,2> Amat, Amatinv;
      Point<2> pmin;
      double period[2] = { 0, 0 };  // of seamless faces

      // the copy closest to the base point
      Point<2> NearBase(Point<2> uv) const
      {
        for(int i : Range(2))
          if(period[i])
            uv[i] -= period[i] * round((uv[i]-psp1[i]) / period[i]);
        return uv;
      }

      bool IsOutside(const Point<2> & uv) const
      {
        for(int i : Range(2))
          if(!period[i] && (uv[i] < extended.PMin()[i] || uv[i] > extended.PMax()[i]))
            return true;
        return false;
      }

    public:
      Meshing2ParameterSpace(const NetgenGeometry & geo, const GeometryFace & aface,
                             const MeshingParameters & mparam, const Box<3> & bbox)
        : Meshing2(geo, mparam, bbox), face(aface)
      {
        auto dom = face.GetParameterDomain();
        auto box = dom.face;
        pmin = box.PMin();
        if(face.seamless)
          {
            period[0] = dom.uperiod;
            period[1] = dom.vperiod;
          }
        auto d = 0.01 * (box.PMax() - box.PMin());
        extended = Box<2>(box.PMin() - d, box.PMax() + d);
      }

    protected:
      void DefineTransformation(const Point<3> & p1, const Point<3> & p2,
                                const PointGeomInfo * gi1, const PointGeomInfo * gi2) override
      {
        Point<2> uv1(gi1->u, gi1->v);
        psp1 = uv1;
        Point<2> uv2 = NearBase({ gi2->u, gi2->v });
        if(IsOutside(uv1) || IsOutside(uv2))
          throw ParameterSpaceException();

        // oriented normal: the face is on the left of the front
        auto n = face.GetNormal(p1, gi1);
        Point<3> x;
        Vec<3> du, dv, du2, dv2;
        // at a singular point (apex) the limit along the front
        if(!face.Evaluate(gi1->u, gi1->v, x, du, dv))
          {
            auto uvl = uv1 + 1e-3 * (uv2-uv1);
            if(!face.Evaluate(uvl[0], uvl[1], x, du, dv))
              throw ParameterSpaceException();
            n = Cross(du, dv).Normalize();
            if(face.reversed) n *= -1;
          }
        if(!face.Evaluate(gi2->u, gi2->v, x, du2, dv2))
          {
            du2 = du;
            dv2 = dv;
          }
        if(IsCollapsed(du, dv) && IsCollapsed(du2, dv2))
          throw ParameterSpaceException();

        // A maps tangential coordinates (along p1->p2, normal x (p2-p1)) to (u,v)
        Mat<3,2> D;
        for(int i = 0; i < 3; i++)
          {
            D(i,0) = du(i);
            D(i,1) = dv(i);
          }
        Mat<2,2> DTD = Trans(D) * D;
        if(Det(DTD) == 0) throw ParameterSpaceException();
        Mat<2,2> DTDinv;
        CalcInverse(DTD, DTDinv);
        Vec<3> y1 = (p2-p1).Normalize();
        Vec<3> y2 = Cross(n, y1).Normalize();
        Mat<3,2> Y;
        for(int i = 0; i < 3; i++)
          {
            Y(i,0) = y1(i);
            Y(i,1) = y2(i);
          }
        Mat<2,2> A = DTDinv * Trans(D) * Y;
        if(Det(A) == 0) throw ParameterSpaceException();
        Mat<2,2> Ainv;
        CalcInverse(A, Ainv);

        Vec<2> t = Ainv * (uv2-uv1);
        double r = t.Length();
        Mat<2,2> R;
        R(0,0) = t(0)/r;
        R(1,0) = t(1)/r;
        R(0,1) = -R(1,0);
        R(1,1) = R(0,0);
        Amat = A * R;
        Amatinv = Trans(R) * Ainv;
      }

      void TransformToPlain(const Point<3> & locpoint, const MultiPointGeomInfo & gi,
                            Point<2> & plainpoint, double h, int & zone) override
      {
        auto & pgi = gi.GetPGI(1);
        Point<2> uv = NearBase({ pgi.u, pgi.v });
        plainpoint = Point<2>(1/h * (Amatinv * (uv-psp1)));
        // the other side of the face can be left as well as right
        zone = 0;
        for(int i : Range(2))
          if(period[i] && fabs(uv[i]-psp1[i]) > 0.4 * period[i])
            zone = -1;
      }

      // lines reaching to the far side could be drawn across the whole chart
      int IsLineVertexOnChart(const Point<3> & p1, const Point<3> & p2,
                              int endpoint, const PointGeomInfo & gi) override
      {
        return 0;
      }

      int TransformFromPlain(const Point<2> & plainpoint, Point<3> & locpoint,
                             PointGeomInfo & gi, double h) override
      {
        Point<2> uv = Point<2>(h * (Amat * Vec<2>(plainpoint)) + Vec<2>(psp1));
        for(int i : Range(2))
          if(period[i])
            uv[i] -= period[i] * floor((uv[i]-pmin[i]) / period[i]);
        gi.u = uv[0];
        gi.v = uv[1];
        gi.trignum = face.nr+1;
        locpoint = face.GetPoint(gi);
        return 0;
      }

      double CalcLocalH(const Point<3> & p, double gh) const override { return gh; }
    };

    // returns true if meshing failed
    bool MeshFaceOnChart(const NetgenGeometry & geo, Mesh & mesh, const Box<3> & bbox,
                         const MeshingParameters & mparam, int k,
                         FlatArray<int, PointIndex> glob2loc, bool parameterspace)
    {
      const auto & face = geo.GetFace(k);
      PrintMessage(2, "Face ", k+1, " / ", geo.GetNFaces(),
                   parameterspace ? " (parameter space projection)" : " (plane space projection)");

      unique_ptr<Meshing2> meshing;
      if(parameterspace)
        meshing = make_unique<Meshing2ParameterSpace>(geo, face, mparam, bbox);
      else
        meshing = make_unique<Meshing2>(geo, mparam, bbox);

      auto segments = face.GetBoundary(mesh);
      auto geominfo = [&] (const Segment & seg, int i)
        {
          PointGeomInfo gi;
          gi.trignum = k+1;
          gi.u = seg.GeomInfo(i).u;
          gi.v = seg.GeomInfo(i).v;
          return gi;
        };

      glob2loc = 0;
      if(segments.Size() == 0 && face.seamless)
        {
          // closed surface: start with a segment in both directions
          PointGeomInfo gi[2];
          auto mid = face.GetParameterDomain().face.Center();
          gi[0].trignum = gi[1].trignum = k+1;
          gi[0].u = mid[0];
          gi[0].v = mid[1];
          Point<3> p0;
          Vec<3> du, dv;
          face.Evaluate(gi[0].u, gi[0].v, p0, du, dv);
          double h = min3(mesh.GetH(p0, face.properties.layer), mparam.maxh, face.properties.maxh);
          Point<3> p1 = p0 + h * dv.Normalize();
          gi[1] = face.Project(p1);
          Front2PointIndex pi[2];
          for(int i : Range(2))
            {
              auto p = i ? p1 : p0;
              pi[i] = meshing->AddPoint(p, mesh.AddPoint(p, face.properties.layer, SURFACEPOINT));
            }
          meshing->AddBoundaryElement(pi[0], pi[1], gi[0], gi[1]);
          meshing->AddBoundaryElement(pi[1], pi[0], gi[1], gi[0]);
        }
      else if(parameterspace)
        {
          // points are identified by global number and (u,v), a seam vertex
          // has different (u,v) on both sides
          Box<2> uv_box(Box<2>::EMPTY_BOX);
          double tol = 1e99;
          for(auto & seg : segments)
            {
              Point<2> uv0(seg.GeomInfo(0).u, seg.GeomInfo(0).v), uv1(seg.GeomInfo(1).u, seg.GeomInfo(1).v);
              uv_box.Add(uv0);
              uv_box.Add(uv1);
              tol = min2(tol, Dist(uv0, uv1));
            }
          BoxTree<2> uv_tree(uv_box);
          uv_tree.SetTolerance(0.9 * tol);
          Array<Vec<2>> shifts { Vec<2>(0, 0) };
          if(face.seamless)
            {
              auto dom = face.GetParameterDomain();
              for(int i : { -1, 0, 1 })
                for(int j : { -1, 0, 1 })
                  if((i && dom.uperiod) || (j && dom.vperiod))
                    shifts.Append(Vec<2>(i*dom.uperiod, j*dom.vperiod));
            }

          Array<int> found_points;
          for(auto & seg : segments)
            {
              PointGeomInfo gi[2] = { geominfo(seg, 0), geominfo(seg, 1) };
              Front2PointIndex locpnum[2];
              for(int j = 0; j < 2; j++)
                {
                  Point<2> uv = { gi[j].u, gi[j].v };
                  bool found = false;
                  for(auto & shift : shifts)
                    {
                      uv_tree.GetIntersecting(uv+shift, uv+shift, found_points);
                      for(auto & fp : found_points)
                        if(meshing->GetGlobalIndex(Front2PointIndex::FromNr1(fp)) == seg[j])
                          {
                            locpnum[j] = Front2PointIndex::FromNr1(fp);
                            found = true;
                          }
                    }
                  if(!found)
                    {
                      locpnum[j] = meshing->AddPoint(mesh[seg[j]], seg[j]);
                      glob2loc[seg[j]] = locpnum[j].Nr1();
                      uv_tree.Insert(uv, locpnum[j].Nr1());
                    }
                }
              meshing->AddBoundaryElement(locpnum[0], locpnum[1], gi[0], gi[1]);
            }
        }
      else
        for(auto & seg : segments)
          for(auto pi : { seg[0], seg[1] })
            if(glob2loc[pi] == 0)
              glob2loc[pi] = meshing->AddPoint(mesh[pi], pi).Nr1();

      for(const auto & vert : geo.GetFaceVertices(face))
        {
          PointIndex pi = PointIndex::FromNr0(vert->nr);
          if(glob2loc[pi] == 0)
            {
              Point<3> p = mesh[pi];
              MultiPointGeomInfo mgi;
              mgi.AddPointGeomInfo(face.Project(p));
              glob2loc[pi] = meshing->AddPoint(mesh[pi], pi, &mgi).Nr1();
            }
        }

      if(!parameterspace)
        for(auto & seg : segments)
          meshing->AddBoundaryElement(seg[0], seg[1], geominfo(seg, 0), geominfo(seg, 1));

      if(auto area = face.GetArea())
        {
          if(*area < 0)
            throw Exception("Face " + ToString(k+1) + " is unbounded: its boundary runs the "
                            "wrong way (e.g. a rectangle with negative width or height)");
          meshing->SetMaxArea(2 * *area);
        }

      auto noldsurfels = mesh.GetNSE();
      // TODO: check overlap not correctly working here
      MeshingParameters mp = mparam;
      mp.checkoverlap = false;
      bool failed;
      try
        {
          static Timer t("GenerateMesh"); RegionTimer reg(t);
          failed = meshing->GenerateMesh(mesh, mp, min2(mparam.maxh, face.properties.maxh),
                                         k+1, face.properties.layer) != MESHING2_OK;
        }
      catch(ParameterSpaceException &)
        {
          failed = true;
        }

      auto newels = mesh.SurfaceElements().Range().Modify(noldsurfels, 0);

      // In parameter space a strongly distorted parametrization can fold the
      // mesh without the mesher noticing: triangles flipped against the
      // surface normal
      if(!failed && parameterspace)
        {
          size_t npos = 0, nneg = 0;
          for(SurfaceElementIndex sei : newels)
            {
              Element2d el(mesh[sei]);
              if(el.GetNP() != 3) continue;
              Point<3> p0 = mesh[el[0]], p1 = mesh[el[1]], p2 = mesh[el[2]];
              Vec<3> n = Cross(p1-p0, p2-p0);
              Vec<3> ns = face.GetNormal(Center(p0, p1, p2), &el.GeomInfo()[0]);
              // only clearly flipped triangles, not degenerate ones
              double c = n * ns / (n.Length() * ns.Length() + 1e-300);
              if(c > 0.5) npos++;
              if(c < -0.5) nneg++;
            }
          if(npos && nneg)
            {
              PrintMessage(2, "Face ", k+1, ": ", min(npos, nneg), " folded triangles in parameter space");
              failed = true;
            }
        }

      // the caller tries again in plane space
      if(failed && parameterspace)
        {
          for(SurfaceElementIndex sei : newels)
            mesh.Delete(sei);
          mesh.Compress();
          return true;
        }

      for(SurfaceElementIndex sei : newels)
        mesh[sei].SetIndex(FaceRegionIndex::FromNr0(k));
      if(!failed)
        geo.SplitBentEdges(mesh, mparam, noldsurfels);

      auto n_illegal_trigs = mesh.FindIllegalTrigs();
      PrintMessage(3, n_illegal_trigs, " illegal triangles");
      return failed;
    }
  }

  bool NetgenGeometry :: MeshFace(Mesh& mesh, const MeshingParameters& mp,
                     int k, FlatArray<int, PointIndex> glob2loc) const
  {
    multithread.percent = 100. * k/faces.Size();
    const auto& face = *faces[k];
    MeshingParameters mparam = mp;
    if(face.properties.quad_dominated)
      mparam.quad = *face.properties.quad_dominated;

    // poles are inside of seamless faces
    bool have_pole = face.seamless && face.GetSingularPoints().Size();
    if(face.HasParametrization() && !have_pole &&
       !MeshFaceOnChart(*this, mesh, bounding_box, mparam, k, glob2loc, true))
      return false;
    return MeshFaceOnChart(*this, mesh, bounding_box, mparam, k, glob2loc, false);
  }

  // Splits the triangles of the primary face of dst whose vertices all lie
  // on edges shared by both faces at their center: mapped onto dst they would
  // give a triangle with the same vertices (faces identified with the
  // identity, e.g. the two sides of a zero thickness wall).
  static bool SplitTrigsOnSharedEdges (Mesh & mesh, const GeometryFace & dst)
  {
    const auto & src = dynamic_cast<const GeometryFace&>(*dst.primary);
    Array<int, PointIndex> on_boundary(mesh.Points().Size());
    on_boundary = 0;
    for (auto & seg : src.GetBoundary(mesh))
      for (auto pi : { seg[0], seg[1] })
        on_boundary[pi] |= 1;
    for (auto & seg : dst.GetBoundary(mesh))
      for (auto pi : { seg[0], seg[1] })
        on_boundary[pi] |= 2;

    bool split = false;
    for (auto sei : Range(mesh.SurfaceElements()))
      {
        Element2d el(mesh[sei]);
        if (el.IsDeleted() || el.GetNP() != 3 || mesh.GetFaceDescriptor(el).SurfNr() != src.nr+1)
          continue;
        if (on_boundary[el[0]] != 3 || on_boundary[el[1]] != 3 || on_boundary[el[2]] != 3)
          continue;

        Point<3> p = Center (Point<3>(mesh[el[0]]), Point<3>(mesh[el[1]]), Point<3>(mesh[el[2]]));
        PointGeomInfo gi = src.Project(p);
        PointIndex pc = mesh.AddPoint (p, 1, SURFACEPOINT);
        for (int i = 0; i < 3; i++)
          {
            Element2d part(el);
            part[(i+2)%3] = pc;
            part.GeomInfo()[(i+2)%3] = gi;
            mesh.AddSurfaceElement (part);
          }
        mesh[sei].Delete();
        split = true;
      }
    if (split)
      PrintMessage (3, "split triangles with all vertices on edges shared with face ", dst.nr+1);
    return split;
  }

  void NetgenGeometry :: MeshSurface(Mesh& mesh,
                                     const MeshingParameters& mparam) const
  {
    static Timer t1("Surface Meshing"); RegionTimer regt(t1);
    const char* savetask = multithread.task;
    multithread.task = "Mesh Surface";
    mesh.ClearFaceDescriptors();

    for(auto k : Range(faces))
    {
        auto & face = *faces[k];
        FaceRegion fd(k+1, face.domin+1, face.domout+1, k+1);
        if(face.properties.col)
          fd.SetSurfColour(*face.properties.col);
        mesh.AddFaceDescriptor(fd);
        mesh.SetBCName(k, face.properties.GetName());
    }

    int max_index = mesh.GetNFD();
    for(const auto & sel : mesh.SurfaceElements())
        max_index = max2(max_index, sel.GetIndex().Nr1());
    while(mesh.GetNFD() < max_index)
    {
        FaceRegion fd(mesh.GetNFD()+1, 0, 0, -1);
        mesh.AddFaceDescriptor(fd);
    }

    size_t n_failed_faces = 0;
    Array<int, PointIndex> glob2loc(mesh.GetNP());
    for(auto k : Range(faces))
    {
        auto & face = *faces[k];
        if(face.primary == &face)
        {
            // check if this face connects two identified closesurfaces
            // auto & idents = mesh.GetIdentifications();
            std::set<int> relevant_edges;
            auto segments = face.GetBoundary(mesh);
            for(const auto &s : segments)
                relevant_edges.insert(mesh.GetEdgeDescriptor(s.GetIndex()).EdgeNr()-1);

            Array<bool, PointIndex> is_point_in_tree(mesh.Points().Size());
            is_point_in_tree = false;
            PointTree tree( bounding_box );
            for(const auto &s : segments)
                for(auto pi : s.PNums())
                    if(!is_point_in_tree[pi])
                    {
                        tree.Insert(mesh[pi], pi, -1);
                        is_point_in_tree[pi] = true;
                    }

            Array<int> mapped_edges(edges.Size());
            constexpr int UNINITIALIZED = -2;
            constexpr int NOT_MAPPED = -1;
            mapped_edges = UNINITIALIZED;

            optional<Transformation<3>> trafo;

            if(face.IsConnectingCloseSurfaces())
            {
                Array<ArrayMem<int, 2>, PointIndex> p2seg(mesh.Points().Size());
                for(int si : Range(segments))
                {
                    const auto & s = segments[si];
                    p2seg[s[0]].Append(si);
                    p2seg[s[1]].Append(si);
                }

                // the face might connect closesurfaces in more than one direction
                // (e.g. thin box identified in y and z), generate connecting quads only for one of them
                auto is_closesurface_ident = [&] (const ShapeIdentification & ident)
                {
                    return ident.type == Identifications::CLOSESURFACES &&
                        relevant_edges.count(ident.from->nr) && relevant_edges.count(ident.to->nr);
                };

                auto same_trafo = [&] (const ShapeIdentification & a, const ShapeIdentification & b)
                {
                    if(!a.trafo || !b.trafo)
                        return a.name == b.name;
                    Point<3> p0 = bounding_box.PMin();
                    double d = bounding_box.Diam();
                    for(auto p : { p0, p0 + Vec<3>(d,0,0), p0 + Vec<3>(0,d,0), p0 + Vec<3>(0,0,d) })
                        if(Dist((*a.trafo)(p), (*b.trafo)(p)) > 1e-8*d)
                            return false;
                    return true;
                };

                auto is_mapped = [&] (int edgenr, const ShapeIdentification & dir)
                {
                    for(auto & ident : edges[edgenr]->identifications)
                        if(is_closesurface_ident(ident) && same_trafo(ident, dir))
                            return true;
                    return false;
                };

                Array<int> nsegs_on_edge(edges.Size());
                nsegs_on_edge = 0;
                for(const auto & s : segments)
                    nsegs_on_edge[mesh.GetEdgeDescriptor(s.GetIndex()).EdgeNr()-1]++;

                Array<const ShapeIdentification*> candidates;
                for(auto edgenr : relevant_edges)
                    for(auto & ident : edges[edgenr]->identifications)
                        if(is_closesurface_ident(ident) && ident.from->nr == edgenr)
                            candidates.Append(&ident);

                // prefer a direction where all edges not mapped in this direction have a single segment,
                // otherwise the connecting quads are not conforming
                const ShapeIdentification * face_ident = candidates.Size() ? candidates[0] : nullptr;
                for(auto cand : candidates)
                {
                    bool conforming = true;
                    for(auto edgenr : relevant_edges)
                        if(nsegs_on_edge[edgenr] > 1 && !is_mapped(edgenr, *cand))
                            conforming = false;
                    if(conforming)
                    {
                        face_ident = cand;
                        break;
                    }
                }

                for(const auto & s : segments)
                {
                    auto edgenr = mesh.GetEdgeDescriptor(s.GetIndex()).EdgeNr()-1;
                    auto & edge = *edges[edgenr];
                    // ShapeIdentification *edge_mapping;

                    // have edgenr first time, search for closesurface identification

                    if(mapped_edges[edgenr] == UNINITIALIZED)
                    {
                        mapped_edges[edgenr] = NOT_MAPPED;
                        for(auto & edge_ident : edge.identifications)
                        {
                            if(edge_ident.type == Identifications::CLOSESURFACES &&
                                    edge_ident.from->nr == edgenr &&
                                    relevant_edges.count(edge_ident.to->nr) > 0 &&
                                    (!face_ident || same_trafo(edge_ident, *face_ident))
                              )
                            {
                                trafo = edge_ident.trafo;
                                mapped_edges[edgenr] = edge_ident.to->nr;
                                break;
                            }
                        }
                    }

                    // this edge has a closesurface mapping to another -> make connecting quad
                    if(mapped_edges[edgenr] != NOT_MAPPED)
                    {
                        Element2d sel(4);
                        sel[0] = s[0];
                        sel[1] = s[1];
                        auto gis = sel.GeomInfo();
                        for(auto i : Range(2))
                        {
                            gis[i].u = s.GeomInfo(i).u;
                            gis[i].v = s.GeomInfo(i).v;
                        }

                        Point<3> p2 = mesh[s[1]];
                        Point<3> p3 = mesh[s[0]];
                        if(trafo)
                        {
                          p2 = (*trafo)(p2);
                          p3 = (*trafo)(p3);
                        }
                        else 
                        {
                          edges[mapped_edges[edgenr]]->ProjectPoint(p2, nullptr);
                          edges[mapped_edges[edgenr]]->ProjectPoint(p3, nullptr);
                        }
                        sel[2] = tree.Find(p2, -1);
                        sel[3] = tree.Find(p3, -1);

                        // find mapped segment to set PointGeomInfo correctly
                        Segment s_other;
                        for(auto si_other : p2seg[sel[2]])
                        {
                            s_other = segments[si_other];
                            if(s_other[0] == sel[2] && s_other[1] == sel[3])
                                break;
                            if(s_other[0] == sel[3] && s_other[1] == sel[2])
                                break;
                        }
                        for(auto i : Range(2))
                        {
                            auto i_other = sel[i+2] == s_other[i] ? i : 1-i;
                            gis[i+2].u = s_other.GeomInfo(i_other).u;
                            gis[i+2].v = s_other.GeomInfo(i_other).v;
                        }

                        sel.SetIndex(FaceRegionIndex::FromNr0(face.nr));
                        mesh.AddSurfaceElement(sel);
                    }
                }
            }
            else
                if(MeshFace(mesh, mparam, k, glob2loc))
                    n_failed_faces++;
        }
    }

    if(n_failed_faces) 
    {
        cout << "WARNING! NOT ALL FACES HAVE BEEN MESHED" << endl;
        cout << "SURFACE MESHING ERROR OCCURRED IN " << n_failed_faces << " FACES:" << endl;
        return;
    }

    if (mparam.perfstepsend >= MESHCONST_OPTSURFACE)
    {
      mesh.CalcSurfacesOfNode();
      OptimizeSurface(mesh, mparam);
    }

    bool split = false;
    for(auto & face : faces)
        if(face->primary != face.get())
            split |= SplitTrigsOnSharedEdges(mesh, *face);
    if(split)
      {
        mesh.Compress();
        mesh.CalcSurfacesOfNode();
      }

    bool have_identifications = false;
    std::map<tuple<PointIndex, int>, PointIndex> mapto;
    for(auto & face : faces)
        if(face->primary != face.get())
        {
            have_identifications = true;
            MapSurfaceMesh(mesh, *face, mapto);
        }

    // identify points on faces
    if(have_identifications)
    {
        mesh.CalcSurfacesOfNode();
        BitArray is_identified_face(faces.Size());
        is_identified_face = false;
        for(auto & face : faces)
            for(auto & ident : face->identifications)
            {
                is_identified_face.SetBit(ident.from->nr);
                is_identified_face.SetBit(ident.to->nr);
            }

        PointTree tree( bounding_box );
        Array<int, PointIndex> pi_to_face(mesh.GetNP());
        pi_to_face = -1;
        Array<SurfaceElementIndex> si_of_face;
        Array<Array<PointIndex>> pi_of_face(faces.Size());
        for(auto & face : faces)
            if(is_identified_face[face->nr])
            {
                mesh.GetSurfaceElementsOfFace(face->nr+1, si_of_face);
                for(auto si : si_of_face)
                    for(auto pi : mesh[si].PNums())
                    {
                        if(mesh[pi].Type() == SURFACEPOINT && pi_to_face[pi]==-1)
                        {
                            pi_to_face[pi] = face->nr;
                            tree.Insert(mesh[pi], pi, -1);
                            pi_of_face[face->nr].Append(pi);
                        }
                    }
            }

        auto & mesh_ident = mesh.GetIdentifications();
        for(auto & face : faces)
            for(auto & ident : face->identifications)
            {
                if(ident.from == face.get())
                    for(auto pi : pi_of_face[face->nr])
                    {
                        auto pi_primary = ident.from->primary->nr == ident.from->nr ? pi : mapto[{pi, ident.to->primary->nr}];
                        auto pi_other = ident.to->primary->nr == ident.to->nr ? pi_primary : mapto[{pi_primary, ident.to->nr}];
                        mesh_ident.Add(pi, pi_other, ident.name, ident.type);
                    }
            }
    }

    mesh.CalcSurfacesOfNode();
    multithread.task = savetask;
  }

  void NetgenGeometry :: MapSurfaceMesh( Mesh & mesh, const GeometryFace & dst, std::map<tuple<PointIndex, int>, PointIndex> & mapto ) const
  {
    static Timer timer("MapSurfaceMesh");
    RegionTimer rt(timer);

    const auto & src = dynamic_cast<const GeometryFace&>(*dst.primary);
    auto trafo = dst.primary_to_me;

    PrintMessage(2, "Map face ", src.nr+1, " -> ", dst.nr+1);

    // point map from src to dst
    auto np = mesh.Points().Size();
    Array<PointIndex, PointIndex> pmap(np);
    pmap = PointIndex::INVALID;
    BitArray is_double_edge_point(np);
    is_double_edge_point.Clear();

    // first map points on edges (mapped points already in mesh, use search tree)
    Array<bool, PointIndex> is_point_in_tree(mesh.Points().Size());
    is_point_in_tree = false;
    PointTree tree( bounding_box );
    for (Segment & seg : src.GetBoundary(mesh))
        for(auto i : Range(2))
          {
            auto pi = seg[i];
            if(!is_point_in_tree[pi])
            {
              auto p = mesh[pi];
              if(trafo)
                p = (*trafo)(p);
              else
                for(auto& edge: dst.edges)
                  if (edge->primary->nr == mesh.GetEdgeDescriptor(seg.GetIndex()).EdgeNr()-1)
                    {
                      if (mesh[pi].Type() == FIXEDPOINT) {
                        if((edge->GetStartVertex().GetPoint() - p).Length2() >\
                           (edge->GetEndVertex().GetPoint() - p).Length2())
                          p = edge->GetEndVertex().GetPoint();
                        else
                          p = edge->GetStartVertex().GetPoint();
                      }
                      else
                        edge->ProjectPoint(p, nullptr);
                    }
              tree.Insert(p, pi, -1);
              is_point_in_tree[pi] = true;
            }
          }

    Array<ArrayMem<tuple<double,double>, 2>, PointIndex> uv_values(np);
    for (Segment & seg : dst.GetBoundary(mesh))
    {
        for(auto i : Range(2))
          {
            auto pi = seg[i];
            if(!pmap[pi].IsValid())
              pmap[tree.Find(mesh[pi], -1)] = pi;

            // store uv values (might be different values for same point in case of internal edges)
            double u = seg.GeomInfo(i).u;
            double v = seg.GeomInfo(i).v;
            auto & vals = uv_values[pi];
            bool found = false;
            for(const auto & [u1,v1] : vals)
                if((u-u1)*(u-u1)+(v-v1)*(v-v1) < 1e-7)
                    found = true;
            if(!found)
                vals.Append({u,v});
          }
    }

    xbool do_invert = maybe;
    if(!trafo) do_invert = true;

    // now insert mapped surface elements
    for(auto sei : mesh.SurfaceElements().Range())
      {
        auto sel = mesh[sei];
        if(mesh.GetFaceDescriptor(sel).SurfNr() != src.nr+1)
          continue;

        Element2d sel_new (sel);
        sel_new.SetIndex(FaceRegionIndex::FromNr0(dst.nr));
        for(auto i : Range(sel.PNums()))
          {
            auto pi = sel[i];
            if(!pmap[pi].IsValid())
              {
                auto p = mesh[pi];
                if(trafo)
                  p = (*trafo)(p);
                else
                  dst.Project(p);
                pmap[pi] = mesh.AddPoint(p, 1, SURFACEPOINT);
              }
              sel_new[i] = pmap[pi];
              mapto[{pi, dst.nr}] = pmap[pi];
              mapto[{pmap[pi], src.nr}] = pi;
          }
        if(do_invert.IsMaybe())
        {
            auto n_src = src.GetNormal(mesh[sel[0]]);
            auto n_dist = dst.GetNormal(mesh[sel_new[0]]);
            Mat<3> normal_matrix;
            CalcInverse(Trans(trafo->GetMatrix()), normal_matrix);
            do_invert = (normal_matrix * n_src) * n_dist < 0.0;
        }
        if(do_invert.IsTrue())
            sel_new.Invert();

        for(auto i : Range(sel.PNums()))
        {
            auto pi = sel_new[i];
            if(uv_values.Range().Next() <= pi)
            {
                // new point (inner surface point)
                PointGeomInfo gi;
                dst.CalcPointGeomInfo(mesh[sel_new[i]], gi);
                sel_new.GeomInfo()[i] = gi;
                continue;
            }

            const auto & uvs = uv_values[pi];
            if(uvs.Size() == 1)
            {
                // appears only once -> take uv values from edgepointgeominfo
                const auto & [u,v] = uvs[0];
                PointGeomInfo gi;
                gi.u = u;
                gi.v = v;
                sel_new.GeomInfo()[i] = gi;
            }
            else if(uvs.Size() > 1)
            {
                // multiple uv pairs -> project to close point and select closest uv pair
                double eps = 1e-3;
                auto p = Point<3>((1.0-eps)*Vec<3>(mesh[sel_new.PNumMod(i+1)]) +
                                      eps/2*Vec<3>(mesh[sel_new.PNumMod(i+2)]) +
                                      eps/2*Vec<3>(mesh[sel_new.PNumMod(i+3)]));
                PointGeomInfo gi_p, gi;
                dst.CalcPointGeomInfo(p, gi_p);
                gi.trignum = gi_p.trignum;
                double min_dist = numeric_limits<double>::max();
                for(const auto & [u,v] : uvs)
                {
                    double dist = (gi_p.u-u)*(gi_p.u-u) + (gi_p.v-v)*(gi_p.v-v);
                    if(dist < min_dist)
                    {
                        min_dist = dist;
                        gi.u = u;
                        gi.v = v;
                    }
                }
                sel_new.GeomInfo()[i] = gi;
            }
            else
                throw Exception(string(__FILE__) + ":"+ToString(__LINE__) + " shouldn't come here");
          }
          mesh.AddSurfaceElement(sel_new);
      }
  }

  void NetgenGeometry :: OptimizeSurface(Mesh& mesh, const MeshingParameters& mparam) const
  {
    const auto savetask = multithread.task;
    multithread.task = "Optimizing surface";

    static Timer timer_opt2d("Optimization 2D");
    RegionTimer reg(timer_opt2d);
    auto meshopt = MeshOptimize2d(mesh);
    for(auto i : Range(mparam.optsteps2d))
    for(auto fi : mesh.Regions<2>().Range())
      {
        PrintMessage(3, "Optimization step ", i);
        meshopt.SetFaceIndex(fi);
        meshopt.SetMetricWeight (mparam.elsizeweight);
        if (double maxbend = BentEdgeAngle(mparam); maxbend > 0)
          meshopt.SetMaxBend (maxbend);
        int innerstep = 0;
        for(auto optstep : mparam.optimize2d)
          {
            multithread.percent = 100. * (double(innerstep++)/mparam.optimize2d.size() + i)/mparam.optsteps2d;
            switch(optstep)
              {
              case 's':
                meshopt.EdgeSwapping(0);
                break;
              case 'S':
                meshopt.EdgeSwapping(1);
                break;
              case 'm':
                meshopt.ImproveMesh(mparam);
                break;
              case 'c':
                meshopt.CombineImprove();
                break;
              }
          }
      }
    mesh.CalcSurfacesOfNode();
    mesh.Compress();
    multithread.task = savetask;
  }

  void NetgenGeometry :: SplitBentEdges(Mesh& mesh, const MeshingParameters& mparam, int first) const
  {
    const double maxturn = BentEdgeAngle(mparam);
    if (maxturn <= 0 || faces.Size() == 0) return;
    static Timer t("SplitBentEdges"); RegionTimer reg(t);

    auto face_of = [&] (const auto & el) -> const GeometryFace *
      {
        int nr = el.GetIndex().Nr0();
        if (nr < 0 || nr >= faces.Size()) return nullptr;
        auto & f = *faces[nr];
        if (f.primary != &f || f.identifications.Size()) return nullptr;
        return &f;
      };
    using Key = tuple<int, PointIndex, PointIndex>;
    auto key = [] (int f, PointIndex a, PointIndex b) { return a < b ? Key(f,a,b) : Key(f,b,a); };
    struct Mark { PointIndex mid; PointGeomInfo gi; Point<3> p; int layer; };
    std::set<Key> straight;
    // geometry edges (incl. seams) are not changed anymore
    std::set<std::pair<PointIndex,PointIndex>> segedges;
    for (const auto & seg : mesh.LineSegments())
      segedges.insert (seg[0] < seg[1] ? std::pair(seg[0], seg[1]) : std::pair(seg[1], seg[0]));
    size_t nsplit = 0;

    for (int round = 0; round < 8; round++)
      {
        std::map<Key, ArrayMem<PointIndex,2>> opposite;
        for (SurfaceElementIndex sei : mesh.SurfaceElements().Range().Modify(first, 0))
          {
            const auto & el = mesh[sei];
            if (el.IsDeleted() || el.GetType() != TRIG || !face_of(el)) continue;
            for (int i = 0; i < 3; i++)
              opposite[key(el.GetIndex().Nr0(), el[i], el[(i+1)%3])].Append (el[(i+2)%3]);
          }

        std::map<Key, Mark> marked;
        for (SurfaceElementIndex sei : mesh.SurfaceElements().Range().Modify(first, 0))
          {
            const auto & el = mesh[sei];
            if (el.IsDeleted() || el.GetType() != TRIG) continue;
            auto gface = face_of(el);
            if (!gface) continue;
            for (int i = 0; i < 3; i++)
              {
                int j = (i+1)%3;
                auto e = key(el.GetIndex().Nr0(), el[i], el[j]);
                if (opposite[e].Size() != 2 || marked.count(e) || straight.count(e)) continue;
                if (segedges.count (std::pair(get<1>(e), get<2>(e)))) continue;
                PointGeomInfo g1 = el.GeomInfo()[i], g2 = el.GeomInfo()[j];
                // no normal at an apex, the turn does not shrink towards it
                if (gface->HasParametrization() && (gface->IsSingular (g1) || gface->IsSingular (g2)))
                  { straight.insert(e); continue; }
                gface->AlignGeomInfo (g1, g2);
                PointGeomInfo gm = g1;
                gm.u = 0.5 * (g1.u + g2.u);
                gm.v = 0.5 * (g1.v + g2.v);
                Point<3> pm = gface->GetPoint (gm);
                Vec<3> n1 = gface->GetNormal (mesh[el[i]], &g1).Normalize();
                Vec<3> n2 = gface->GetNormal (mesh[el[j]], &g2).Normalize();
                Vec<3> nm = gface->GetNormal (pm, &gm).Normalize();
                double turn = acos (max (-1.0, min (1.0, n1*nm))) + acos (max (-1.0, min (1.0, nm*n2)));
                if (!(turn >= maxturn)) { straight.insert(e); continue; }
                gm.trignum = el.GetIndex().Nr1();
                marked[e] = { PointIndex::INVALID, gm, pm, mesh[el[i]].GetLayer() };
              }
          }
        if (marked.empty()) break;

        // the midpoint on the surface must not poke through other surface elements
        Box<3> region(Box<3>::EMPTY_BOX);
        for (auto & [e, mk] : marked)
          {
            region.Add (mk.p);
            region.Add (mesh[get<1>(e)]);
            region.Add (mesh[get<2>(e)]);
            for (auto c : opposite[e]) region.Add (mesh[c]);
          }
        region.Increase (1e-3 * region.Diam());
        BoxTree<3, SurfaceElementIndex> setree(region);
        for (SurfaceElementIndex sei : mesh.SurfaceElements().Range())
          {
            const auto & el = mesh[sei];
            if (el.IsDeleted() || el.GetType() != TRIG) continue;
            Box<3> box(mesh[el[0]], mesh[el[1]]);
            box.Add (mesh[el[2]]);
            if (box.Intersect (region))
              setree.Insert (box, sei);
          }
        for (auto it = marked.begin(); it != marked.end(); )
          {
            auto & [e, mk] = *it;
            bool overlap = false;
            for (auto c : opposite[e])
              for (auto [a, b] : { std::pair(get<1>(e), c), std::pair(get<2>(e), c) })
                {
                  const Point<3> * tri1[3] = { &mk.p, &mesh[a], &mesh[b] };
                  Box<3> box(mk.p, mesh[a]);
                  box.Add (mesh[b]);
                  setree.GetFirstIntersecting (box.PMin(), box.PMax(), [&] (SurfaceElementIndex sej)
                    {
                      const auto & el2 = mesh[sej];
                      const Point<3> * tri2[3] = { &mesh[el2[0]], &mesh[el2[1]], &mesh[el2[2]] };
                      overlap = overlap || IntersectTriangleTriangle (tri1, tri2);
                      return overlap;
                    });
                }
            if (overlap)
              {
                straight.insert (e);
                it = marked.erase (it);
              }
            else
              {
                mk.mid = mesh.AddPoint (mk.p, mk.layer, SURFACEPOINT);
                ++it;
              }
          }
        if (marked.empty()) break;

        Array<SurfaceElementIndex> els;
        for (SurfaceElementIndex sei : mesh.SurfaceElements().Range().Modify(first, 0))
          els.Append (sei);
        for (auto sei : els)
          {
            Element2d el (mesh[sei]);
            if (el.IsDeleted() || el.GetType() != TRIG || !face_of(el)) continue;
            int fnr = el.GetIndex().Nr0();
            PointIndex v[3] = { el[0], el[1], el[2] };
            PointGeomInfo g[3] = { el.GeomInfo()[0], el.GeomInfo()[1], el.GeomInfo()[2] };
            // m[i]: midpoint of the edge (v[i], v[i+1])
            bool has[3]; PointIndex m[3]; PointGeomInfo gm[3]; int nm = 0;
            for (int i = 0; i < 3; i++)
              {
                auto it = marked.find (key(fnr, v[i], v[(i+1)%3]));
                has[i] = it != marked.end();
                if (has[i]) { m[i] = it->second.mid; gm[i] = it->second.gi; nm++; }
              }
            if (nm == 0) continue;

            struct Tri { PointIndex p[3]; PointGeomInfo g[3]; };
            ArrayMem<Tri,4> kids;
            auto add = [&] (PointIndex a, PointGeomInfo ga, PointIndex b, PointGeomInfo gb, PointIndex c, PointGeomInfo gc)
              { kids.Append (Tri { {a, b, c}, {ga, gb, gc} }); };
            if (nm == 3)
              {
                add (v[0], g[0], m[0], gm[0], m[2], gm[2]);
                add (v[1], g[1], m[1], gm[1], m[0], gm[0]);
                add (v[2], g[2], m[2], gm[2], m[1], gm[1]);
                add (m[0], gm[0], m[1], gm[1], m[2], gm[2]);
              }
            else if (nm == 1)
              {
                int i = has[0] ? 0 : (has[1] ? 1 : 2);
                int j = (i+1)%3, l = (i+2)%3;
                add (v[i], g[i], m[i], gm[i], v[l], g[l]);
                add (m[i], gm[i], v[j], g[j], v[l], g[l]);
              }
            else
              {
                // marked edges i and j = i+1 share the vertex v[j]
                int i = (!has[0]) ? 1 : ((!has[1]) ? 2 : 0);
                int j = (i+1)%3, l = (i+2)%3;
                add (m[i], gm[i], v[j], g[j], m[j], gm[j]);
                add (v[i], g[i], m[i], gm[i], v[l], g[l]);
                add (m[i], gm[i], m[j], gm[j], v[l], g[l]);
              }

            // the element keeps its place (and its link in the per-face
            // element list), only its corners change
            auto ref = mesh[sei];
            for (int q = 0; q < 3; q++)
              {
                ref[q] = kids[0].p[q];
                ref.GeomInfo()[q] = kids[0].g[q];
              }
            for (int t = 1; t < kids.Size(); t++)
              {
                Element2d nel(TRIG);
                nel.SetIndex (el.GetIndex());
                for (int q = 0; q < 3; q++)
                  {
                    nel[q] = kids[t].p[q];
                    nel.GeomInfo()[q] = kids[t].g[q];
                  }
                mesh.AddSurfaceElement (nel);
              }
          }
        nsplit += marked.size();
      }
    if (nsplit)
      {
        PrintMessage (3, nsplit, " bent edges split");
        mesh.CalcSurfacesOfNode();
      }
  }

  void NetgenGeometry :: FinalizeMesh(Mesh& mesh) const
  {
      for (int i = 0; i < std::min(solids.Size(), (size_t)mesh.GetNDomains()); i++)
        if (auto name = solids[i]->properties.name)
          mesh.SetMaterial (i+1, *name);

    mesh.OrderElements();
  }
  
  shared_ptr<NetgenGeometry> GeometryRegisterArray :: LoadFromMeshFile (istream & ist) const
  {
    if (!ist.good())
        return nullptr;

    string token;
    ist >> token;
    if(token == "TextOutArchive")
    {
        NetgenGeometry *geo = nullptr;
        size_t string_length;
        ist >> string_length;
        string buffer(string_length+1, '\0');
        ist.read(&buffer[0], string_length);
        auto ss = make_shared<stringstream>(buffer);
        TextInArchive in(ss);
        in & geo;

        return shared_ptr<NetgenGeometry>(geo);
    }
    for (int i = 0; i < Size(); i++)
      {
        NetgenGeometry * hgeom = (*this)[i]->LoadFromMeshFile (ist, token);
        if (hgeom)
          return shared_ptr<NetgenGeometry>(hgeom);
      }
    return nullptr;
  }



  
  int NetgenGeometry :: GenerateMesh (shared_ptr<Mesh> & mesh, MeshingParameters & mp)
  {
    multithread.percent = 0;

    PropagateMaxH();
    if(identifications_changed)
      {
        ProcessIdentifications();
        identifications_changed = false;
      }

    // copy so that we don't change them outside
    MeshingParameters mparam = mp;
    if(restricted_h.Size())
      for(const auto& [pnt, maxh] : restricted_h)
        mparam.meshsize_points.Append({pnt, maxh});

    if(mparam.perfstepsstart <= MESHCONST_ANALYSE)
      {
        if(!mesh)
          mesh = make_shared<Mesh>();
        mesh->geomtype = GetGeomType();
        Analyse(*mesh, mparam);
      }

    if(multithread.terminate || mparam.perfstepsend <= MESHCONST_ANALYSE)
      return 0;

    if(mparam.perfstepsstart <= MESHCONST_MESHEDGES)
      FindEdges(*mesh, mparam);

    if(multithread.terminate || mparam.perfstepsend <= MESHCONST_MESHEDGES)
      return 0;

    if(dimension == 1)
      {
        FinalizeMesh(*mesh);
        mesh->SetDimension(1);
        return 0;
      }

    Array<BoundaryLayer2dInfo> bl_infos;
    if (mparam.perfstepsstart <= MESHCONST_MESHSURFACE)
      {
        if(dimension == 2)
          bl_infos = InsertBoundaryLayers2d(*mesh, mparam);
        MeshSurface(*mesh, mparam);
        if(dimension == 2)
          {
            FinalizeBoundaryLayers2d(*mesh, bl_infos);
            mesh->PreviewResync();
          }
      }

    if (multithread.terminate || mparam.perfstepsend <= MESHCONST_OPTSURFACE)
      return 0;

    if(dimension == 2)
    {
        FinalizeMesh(*mesh);
        mesh->SetDimension(2);
        return 0;
    }

    if(mparam.perfstepsstart <= MESHCONST_MESHVOLUME)
      {
        multithread.task = "Volume meshing";

        MESHING3_RESULT res = MeshVolume (mparam, *mesh);

        if (res != MESHING3_OK) return 1;
        if (multithread.terminate) return 0;

        MeshQuality3d (*mesh);
      }

    if (multithread.terminate || mparam.perfstepsend <= MESHCONST_MESHVOLUME)
      return 0;


    if (mparam.perfstepsstart <= MESHCONST_OPTVOLUME)
      {
        multithread.task = "Volume optimization";

        OptimizeVolume (mparam, *mesh);
        if (multithread.terminate) return 0;
      }
    FinalizeMesh(*mesh);
    return 0;
  }

  GeometryVisualizationData NetgenGeometry :: GetVisualizationData (double deflection, double angle) const
  {
    GeometryVisualizationData vis;
    double diam = bounding_box.Diam();
    for(auto i : Range(3))
      {
        vis.min.push_back(bounding_box.PMin()[i]);
        vis.max.push_back(bounding_box.PMax()[i]);
      }
    auto add_color = [] (std::vector<float> & cols, const ShapeProperties & props, Vec<4> def)
      {
        auto c = props.col ? *props.col : def;
        for(auto i : Range(4))
          cols.push_back(c[i]);
      };
    auto add_point = [] (std::vector<float> & pts, const Point<3> & p)
      {
        for(auto i : Range(3))
          pts.push_back(p[i]);
      };

    for(auto & v : vertices)
      {
        add_point(vis.vertex_points, v->GetPoint());
        add_color(vis.vertex_colors, v->properties, {0.3, 0.3, 0.3, 1.});
      }

    // edges: steps resolving deflection and angle
    for(auto & e : edges)
      {
        add_color(vis.edge_colors, e->properties, {0., 0., 0., 1.});
        if(e->IsDegenerated())
          continue;
        double t = 0;
        auto p0 = e->GetPoint(0);
        while(t < 1)
          {
            double ds = 1e99;
            double kappa = e->GetCurvature(t);
            if(kappa > 1e-12)
              ds = min(angle/kappa, 2*sqrt(2*deflection*diam/kappa));
            double tanlen = e->GetTangent(t).Length();
            double dt = tanlen > 0 ? ds/tanlen : 1;
            t = min(1., t + std::clamp(dt, 1e-3, 1.));
            auto p1 = e->GetPoint(t);
            add_point(vis.edges, p0);
            add_point(vis.edges, p1);
            vis.edge_indices.push_back(e->nr);
            p0 = p1;
          }
      }

    for(auto & f : faces)
      add_color(vis.face_colors, f->properties, {0.7, 0.7, 0.7, 1.});

    // faces: coarse surface mesh adapted to the curvature
    if(faces.Size())
      {
        auto self = shared_ptr<NetgenGeometry>(const_cast<NetgenGeometry*>(this), [] (NetgenGeometry *) { });
        auto mesh = make_shared<Mesh>();
        mesh->SetGeometry(self);
        MeshingParameters mp;
        mp.maxh = 0.2 * diam;
        mp.curvaturesafety = max(4., 4./angle);
        mp.perfstepsend = MESHCONST_OPTSURFACE;
        auto save_importance = printmessage_importance;
        printmessage_importance = 0;
        try
          {
            self->GenerateMesh(mesh, mp);
          }
        catch(Exception & e)
          {
            printmessage_importance = save_importance;
            PrintWarning("visualization mesh failed: ", e.what());
          }
        printmessage_importance = save_importance;

        for(const auto & el : mesh->SurfaceElements())
          {
            if(el.GetNP() != 3 || !el.GetIndex().IsValid())
              continue;
            int facenr = el.GetIndex().Nr0();
            if(facenr < 0 || facenr >= faces.Size())
              continue;
            vis.indices.push_back(facenr);
            for(auto j : Range(3))
              {
                Point<3> p = (*mesh)[el[j]];
                add_point(vis.vertices, p);
                PointGeomInfo gi = el.GeomInfo()[j];
                Vec<3> n;
                try { n = faces[facenr]->GetNormal(p, &gi); }
                catch(Exception &) { n = Vec<3>(0, 0, 0); }
                for(auto k : Range(3))
                  vis.normals.push_back(n[k]);
              }
          }
      }
    return vis;
  }

  void NetgenGeometry :: Save (const filesystem::path & filename) const
  {
    throw NgException("Cannot save geometry - no geometry available");
  }

  static RegisterClassForArchive<NetgenGeometry> regnggeo;
}
