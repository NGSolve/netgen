#ifndef NETGEN_IMPROVE2_HPP
#define NETGEN_IMPROVE2_HPP

#include "meshtype.hpp"

namespace netgen
{

inline void AppendEdges( const Element2dRef & elem, PointIndex pi, Array<std::tuple<PointIndex,PointIndex>> & edges )
{
  for (int j = 0; j < 3; j++)
  {
      PointIndex pi0 = elem[j];
      PointIndex pi1 = elem[(j+1)%3];
      if (pi1 < pi0) Swap(pi0, pi1);
      if(pi0==pi)
          edges.Append(std::make_tuple(pi0, pi1));
  }
}

inline void AppendEdges( const ElementRef & elem, PointIndex pi, Array<std::tuple<PointIndex,PointIndex>> & edges )
{
  static constexpr int tetedges[6][2] =
  { { 0, 1 }, { 0, 2 }, { 0, 3 },
      { 1, 2 }, { 1, 3 }, { 2, 3 } };

  if(elem.Flags().fixed)
      return;
  for (int j = 0; j < 6; j++)
  {
      PointIndex pi0 = elem[tetedges[j][0]];
      PointIndex pi1 = elem[tetedges[j][1]];
      if (pi1 < pi0) Swap(pi0, pi1);
      if(pi0==pi)
          edges.Append(std::make_tuple(pi0, pi1));
  }
}

// Edges of the elements around the given points. The points must be unique and in
// increasing order to give the same edge order as a loop over all mesh points.
template<typename T_PI2SEI, typename T_POINTS>
void BuildEdgeList( const Mesh & mesh, const T_PI2SEI & elementsonnode, Array<std::tuple<PointIndex, PointIndex>> & edges,
                    const T_POINTS & points )
{
  // static_assert(is_same_v<TINDEX, ElementIndex>||is_same_v<TINDEX,SurfaceElementIndex>, "Invalid type for TINDEX");
  static Timer tbuild_edges("Build edges"); RegionTimer reg(tbuild_edges);

  int ntasks = 4*ngcore::TaskManager::GetMaxThreads();
  Array<Array<std::tuple<PointIndex,PointIndex>>> task_edges(ntasks);

  ParallelFor(IntRange(ntasks), [&] (int ti)
    {
      auto myrange = IntRange(points.Size()).Split(ti, ntasks);
      ArrayMem<std::tuple<PointIndex,PointIndex>, 100> local_edges;
      for (auto i : myrange)
      {
        PointIndex pi = points[i];
        local_edges.SetSize(0);

        for(auto ei : elementsonnode[pi])
        {
            const auto & elem = mesh[ei];
            if (elem.IsDeleted()) continue;

            AppendEdges(elem, pi, local_edges);
        }
        QuickSort(local_edges);

        auto edge_prev = std::make_tuple<PointIndex, PointIndex>(PointIndex::INVALID, PointIndex::INVALID);

        for(auto edge : local_edges)
            if(edge != edge_prev)
            {
                task_edges[ti].Append(edge);
                edge_prev = edge;
            }
      }
    }, ntasks);

  int num_edges = 0;
  for (auto & edg : task_edges)
      num_edges += edg.Size();
  edges.SetAllocSize(num_edges);
  for (auto & edg : task_edges)
      edges.Append(edg);
}

template<typename T_PI2SEI>
void BuildEdgeList( const Mesh & mesh, const T_PI2SEI & elementsonnode, Array<std::tuple<PointIndex, PointIndex>> & edges )
{
  BuildEdgeList(mesh, elementsonnode, edges, mesh.Points().Range());
}


class Neighbour
{
  SurfaceElementIndex nr[3];
  int orient[3];

public:
  Neighbour () { ; }

  void SetNr (int side, SurfaceElementIndex anr) { nr[side] = anr; }
  SurfaceElementIndex GetNr (int side) { return nr[side]; }

  void SetOrientation (int side, int aorient) { orient[side] = aorient; }
  int GetOrientation (int side) { return orient[side]; }
};

///
struct PreviewResyncGuard
{
  Mesh & mesh;
  FaceRegionIndex fi;
  int nexcept = std::uncaught_exceptions();
  ~PreviewResyncGuard()
  {
    if (std::uncaught_exceptions() == nexcept)
      mesh.PreviewResync(fi);
  }
};

class MeshOptimize2d
{
  FaceRegionIndex faceindex = FaceRegionIndex::INVALID;   // INVALID: all faces
  int improveedges = 0;
  double metricweight = 0.;
  int writestatus = 1;
  double maxbend_cos = -2;
  Mesh& mesh;
  const NetgenGeometry& geo;
public:
  ///
  MeshOptimize2d(Mesh& amesh) : mesh(amesh), geo(*mesh.GetGeometry())
  {}
  virtual ~MeshOptimize2d() { ; }
  ///
  DLL_HEADER void ImproveMesh (const MeshingParameters & mp);
  DLL_HEADER void ImproveMeshJacobian (const MeshingParameters & mp);
  DLL_HEADER void ImproveVolumeMesh ();
  DLL_HEADER void ProjectBoundaryPoints(Array<int> & surfaceindex, 
                             const Array<Point<3>* > & from, Array<Point<3>* > & dest);

  DLL_HEADER bool EdgeSwapping (const int usemetric, Array<Neighbour, SurfaceElementIndex> &neighbors, Array<bool, SurfaceElementIndex> &swapped,
                                const SurfaceElementIndex t1, const int edge, const int t, Array<int,PointIndex> &pdef, const bool check_only=false);
  DLL_HEADER void EdgeSwapping (int usemetric);
  DLL_HEADER void CombineImprove ();
  DLL_HEADER void SplitImprove ();

  DLL_HEADER void GenericImprove ();


  void SetFaceIndex (FaceRegionIndex fi) { faceindex = fi; }
  void SetMaxBend (double angle) { maxbend_cos = cos(angle); }
  void SetImproveEdges (int ie) { improveedges = ie; }
  void SetMetricWeight (double mw) { metricweight = mw; }
  void SetWriteStatus (int ws) { writestatus = ws; }


  /// liefert zu einem 3d-Punkt die geominfo (Dreieck) und liefert 1, wenn erfolgreich, 
  /// 0, wenn nicht (Punkt ausserhalb von chart)
  ///

  void CheckMeshApproximation (Mesh & mesh);


  ///
  friend class Opti2SurfaceMinFunction;
  ///
  friend class Opti2EdgeMinFunction;
  ///
  friend double Opti2FunctionValueGrad (const Vector & x, Vector & grad);
  ///
  friend double Opti2EdgeFunctionValueGrad (const Vector & x, Vector & grad);



};


extern void CalcTriangleBadness (double x2, double x3, double y3, 
                                 double metricweight,
                                 double h, double & badness, 
                                 double & g1x, double & g1y);




extern double CalcTriangleBadness (const Point<3> & p1, 
                                   const Point<3> & p2, 
                                   const Point<3> & p3,
                                   double metricweight,
                                   double h);

extern double CalcTriangleBadness (const Point<3> & p1, 
                                   const Point<3> & p2, 
                                   const Point<3> & p3,
                                   const Vec<3> & n,
                                   double metricweight,
                                   double h);
} // namespace netgen
#endif // NETGEN_IMPROVE2_HPP
