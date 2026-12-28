#include <mystdlib.h>
#include "meshing.hpp"

namespace netgen
{
  static bool IsPlain(const GeometryShape & shape)
  {
    auto & props = shape.properties;
    return (!props.name || *props.name == "" || *props.name == "default") && props.hpref == 0
      && !props.partition && shape.identifications.Size() == 0;
  }

  static bool HaveSameProperties(const GeometryEdge & e0, const GeometryEdge & e1)
  {
    auto & p0 = e0.properties;
    auto & p1 = e1.properties;
    return !p0.partition && !p1.partition && e0.identifications.Size() == 0 && e1.identifications.Size() == 0
      && p0.GetName() == p1.GetName() && p0.maxh == p1.maxh && p0.layer == p1.layer
      && p0.hpref == p1.hpref && p0.hpref_into == p1.hpref_into;
  }

  // edges used twice by the face, a period of its parameters apart
  static Array<const GeometryEdge*> FindSeams(const GeometryFace & face)
  {
    Array<const GeometryEdge*> seams;
    if(face.edgeuses.Size() == 0 || !face.HasParametrization())
      return seams;
    auto dom = face.GetParameterDomain();
    if(dom.uperiod == 0 && dom.vperiod == 0)
      return seams;

    auto is_period = [] (double d, double period)
      { return period > 0 && fabs(fabs(d)-period) < 1e-4*period; };
    auto size = dom.face.PMax() - dom.face.PMin();

    std::map<const GeometryEdge*, int> first_use;
    for(auto i : Range(face.edgeuses))
      {
        auto edge = face.edgeuses[i].edge;
        auto [it, is_first] = first_use.emplace(edge, i);
        if(is_first || edge->IsDegenerated())
          continue;
        auto uv0 = face.GetEdgeUseUV(it->second, 0.5);
        auto uv1 = face.GetEdgeUseUV(i, 0.5);
        if(!uv0 || !uv1)
          continue;
        auto d = *uv1 - *uv0;
        if((is_period(d[0], dom.uperiod) && fabs(d[1]) < 1e-4*size[1]) ||
           (is_period(d[1], dom.vperiod) && fabs(d[0]) < 1e-4*size[0]))
          seams.Append(edge);
      }
    return seams;
  }

  // a cone has a tip at the end of its seam, a sphere is smooth
  static bool HaveTip(const GeometryFace & face)
  {
    auto mid = face.GetParameterDomain().face.Center();
    for(auto & sp : face.GetSingularPoints())
      {
        optional<Vec<3>> first;
        for(auto uv : sp.uv)
          {
            PointGeomInfo gi;
            gi.trignum = face.nr+1;
            gi.u = uv[0] + 1e-3 * (mid[0]-uv[0]);
            gi.v = uv[1] + 1e-3 * (mid[1]-uv[1]);
            auto n = face.GetNormal(face.GetPoint(gi), &gi).Normalize();
            if(!first) first = n;
            if(!(*first * n > 0.9999)) return true;
          }
      }
    return false;
  }

  // A seam stays if something is set on it or on a vertex that would vanish
  // with it, or if the face needs a point there.
  void NetgenGeometry :: BlendSeams()
  {
    seamless = true;
    if(dimension != 3 || kernel_edges.Size())
      return;

    Array<ArrayMem<int, 2>> faces_of_edge(edges.Size());  // once per use
    Array<ArrayMem<int, 4>> edges_at(vertices.Size()), faces_at(vertices.Size());
    for(auto & face : faces)
      {
        for(auto & use : face->edgeuses)
          faces_of_edge[use.edge->nr].Append(face->nr);
        for(auto v : GetFaceVertices(*face))
          faces_at[v->nr].Append(face->nr);
      }
    for(auto & edge : edges)
      if(!edge->IsDegenerated())
        {
          edges_at[edge->GetStartVertex().nr].Append(edge->nr);
          edges_at[edge->GetEndVertex().nr].Append(edge->nr);
        }

    Array<Array<const GeometryEdge*>> seams_of_face(faces.Size());
    BitArray is_seam(edges.Size());
    is_seam.Clear();
    for(auto & face : faces)
      for(auto seam : FindSeams(*face))
        if(faces_of_edge[seam->nr].Size() == 2)
          {
            seams_of_face[face->nr].Append(seam);
            is_seam.SetBit(seam->nr);
          }

    auto only_seams = [&] (int v)
      {
        for(auto e : edges_at[v])
          if(!is_seam.Test(e))
            return false;
        return true;
      };

    // other shapes touching the face only at the end of a seam need the vertex in the face
    auto is_needed = [&] (const GeometryFace & face, int v)
      {
        bool on_boundary = false, elsewhere = false;
        for(auto e : edges_at[v])
          if(!seams_of_face[face.nr].Contains(edges[e].get()))
            (faces_of_edge[e].Contains(face.nr) ? on_boundary : elsewhere) = true;
        for(auto f : faces_at[v])
          if(f != face.nr)
            elsewhere = true;
        return elsewhere && !on_boundary;
      };

    BitArray blend(edges.Size());
    blend.Clear();
    for(auto & face : faces)
      {
        auto & seams = seams_of_face[face->nr];
        if(seams.Size() == 0 || face->identifications.Size() || HaveTip(*face))
          continue;
        bool drop = true;
        for(auto seam : seams)
          {
            // maxh of the face is on its edges as well
            drop = drop && IsPlain(*seam) && seam->properties.maxh >= face->properties.maxh;
            for(auto v : { &seam->GetStartVertex(), &seam->GetEndVertex() })
              {
                if(only_seams(v->nr))
                  drop = drop && IsPlain(*v) && v->properties.maxh >= 1e99;
                for(auto & ident : v->identifications)
                  drop = drop && ident.type != Identifications::CLOSESURFACES;
                drop = drop && !is_needed(*face, v->nr);
              }
          }
        face->seamless = drop;
        if(drop)
          for(auto seam : seams)
            blend.SetBit(seam->nr);
      }
    if(blend.NumSet() == 0)
      return;

    // edges continued smoothly by one other edge where a seam ended
    Array<std::array<int, 2>> joint(vertices.Size());
    joint = std::array<int, 2>{-1, -1};
    BitArray blend_vertex(vertices.Size());
    blend_vertex.Clear();
    auto direction = [&] (int e, int v)  // away from v
      {
        bool at_start = edges[e]->GetStartVertex().nr == v;
        auto t = edges[e]->GetTangent(at_start ? 0. : 1.);
        t.Normalize();
        return at_start ? t : -1. * t;
      };
    for(auto v : Range(vertices))
      {
        ArrayMem<int, 4> others;
        for(auto e : edges_at[v])
          if(!blend.Test(e))
            others.Append(e);
        if(others.Size() == edges_at[v].Size())
          continue;
        if(others.Size() == 0)
          blend_vertex.SetBit(v);
        if(others.Size() != 2 || others[0] == others[1] ||
           !IsPlain(*vertices[v]) || vertices[v]->properties.maxh < 1e99 ||
           !HaveSameProperties(*edges[others[0]], *edges[others[1]]))
          continue;
        auto & f0 = faces_of_edge[others[0]];
        auto & f1 = faces_of_edge[others[1]];
        bool same_faces = f0.Size() == f1.Size() && f0.Size() > 0;
        for(int i = 0; same_faces && i < f0.Size(); i++)
          same_faces = f0[i] == f1[i] && (i == 0 || f0[i] != f0[i-1]);
        if(same_faces && direction(others[0], v) * direction(others[1], v) < -1+1e-6)
          joint[v] = { others[0], others[1] };
      }

    Array<unique_ptr<GeometryEdge>> joined_edges;
    struct PieceOf
    {
      GeometryEdge * joined;
      int nr, npieces;
      bool reversed;
    };
    std::map<const GeometryEdge*, PieceOf> piece_of;
    auto join = [&] (int e, int v)  // follows the joints from the edge e starting at vertex v
      {
        Array<JoinedEdge::Piece> pieces;
        int first = v, enr = e;
        while(true)
          {
            auto & edge = *edges[e];
            bool reversed = edge.GetStartVertex().nr != v;
            pieces.Append({ &edge, reversed });
            blend.SetBit(e);
            v = reversed ? edge.GetStartVertex().nr : edge.GetEndVertex().nr;
            if(joint[v][0] == -1) break;
            int next = joint[v][0] == e ? joint[v][1] : joint[v][0];
            if(blend.Test(next)) break;
            blend_vertex.SetBit(v);
            e = next;
          }
        auto joined = make_unique<JoinedEdge>(pieces, *vertices[first], *vertices[v]);
        joined->properties = edges[enr]->properties;
        for(int i : Range(pieces))
          piece_of[pieces[i].edge] = { joined.get(), i, int(pieces.Size()), pieces[i].reversed };
        joined_edges.Append(std::move(joined));
      };
    // the ones with ends first, what is left are closed
    for(bool closed : { false, true })
      for(auto e : Range(edges))
        for(auto v : { edges[e]->GetStartVertex().nr, edges[e]->GetEndVertex().nr })
          {
            int other = edges[e]->GetStartVertex().nr + edges[e]->GetEndVertex().nr - v;
            if(!blend.Test(e) && !edges[e]->IsDegenerated() &&
               (closed ? joint[v][0] != -1 : joint[v][0] == -1 && joint[other][0] != -1))
              join(e, v);
          }

    // poles
    for(auto & edge : edges)
      if(edge->IsDegenerated() && blend_vertex.Test(edge->GetStartVertex().nr))
        blend.SetBit(edge->nr);

    for(auto & face : faces)
      {
        Array<GeometryEdge*> face_edges;
        for(auto edge : face->edges)
          {
            auto it = piece_of.find(edge);
            if(it != piece_of.end())
              edge = it->second.joined;
            else if(blend.Test(edge->nr))
              continue;
            if(!face_edges.Contains(edge))
              face_edges.Append(edge);
          }
        face->edges = std::move(face_edges);

        Array<GeometryFace::EdgeUse> uses;
        std::map<const GeometryEdge*, int> use_of_joined;
        for(int i : Range(face->edgeuses))
          {
            auto & use = face->edgeuses[i];
            auto it = piece_of.find(use.edge);
            if(it != piece_of.end())
              {
                auto & piece = it->second;
                auto [pos, is_new] = use_of_joined.emplace(piece.joined, uses.Size());
                if(is_new)
                  {
                    uses.Append({ piece.joined, use.reversed != piece.reversed });
                    uses.Last().kernel_uses.SetSize(piece.npieces);
                  }
                uses[pos->second].kernel_uses[piece.nr] = i;
              }
            else if(!blend.Test(use.edge->nr))
              {
                uses.Append({ use.edge, use.reversed });
                uses.Last().kernel_uses.Append(i);
              }
            else if(use.edge->IsDegenerated() && face->singular_points.Size() == 0)
              face->singular_points = face->GetSingularPoints();
          }
        face->edgeuses = std::move(uses);
      }

    auto take_out = [] (auto & shapes, const BitArray & out, auto & kernel_shapes, auto & blended)
      {
        typename std::remove_reference<decltype(shapes)>::type left;
        for(auto i : Range(shapes))
          {
            kernel_shapes.Append(shapes[i].get());
            shapes[i]->nr = out.Test(i) ? -1 : int(left.Size());
            (out.Test(i) ? blended : left).Append(std::move(shapes[i]));
          }
        shapes = std::move(left);
      };
    take_out(edges, blend, kernel_edges, blended_edges);
    take_out(vertices, blend_vertex, kernel_vertices, blended_vertices);
    for(auto & joined : joined_edges)
      {
        joined->nr = edges.Size();
        edges.Append(std::move(joined));
      }
  }
}
