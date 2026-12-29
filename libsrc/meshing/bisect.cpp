#include <mystdlib.h>
#include <map>
#include <core/array.hpp>

#include "meshclass.hpp" 
#include "bisect.hpp"
#include "validate.hpp"
#include "paralleltop.hpp"

// #include "meshing.hpp"  // quickfix for parallel

#define noDEBUG

namespace netgen
{
  // read a string enclosed by encl, or a plain token
  static void ReadEnclString(istream & in, string & str, const char encl)
  {
    char currchar;
    str = "";

    in.get(currchar);
    while(in && (currchar == ' ' || currchar == '\t' || currchar == '\n') )
      in.get(currchar);

    if(currchar == encl)
      {
        in.get(currchar);
        while(in && currchar != encl)
          {
            str += currchar;
            in.get(currchar);
          }
      }
    else
      {
        in.putback(currchar);
        in >> str;
      }
  }
}

namespace netgen
{
  class MarkedTet
  {
  public:
    /// pnums of tet
    PointIndex pnums[4];
    /// material number
    VolumeRegionIndex matindex;
    /// element marked for refinement
    /// marked = 1: marked by element marker, marked = 2 due to closure
    unsigned int marked:2;
    /// flag of Arnold-Mukherjee algorithm
    unsigned int flagged:1;
    /// tetedge (local coordinates 0..3)
    unsigned int tetedge1:3;
    unsigned int tetedge2:3;
    // marked edge of faces
    // face_j : face without node j,
    // mark_k : edge without node k
    
    char faceedges[4];
    // unsigned char faceedges[4];
    bool incorder;
    unsigned int order:6;
    int8_t newest_vertex;

    MarkedTet() = default;
    /*
    { 
      for (int i = 0; i < 4; i++) { faceedges[i] = 127; }
    }
    */
    MarkedTet (const MarkedTet&) = default;
    MarkedTet (MarkedTet &&) = default;
    MarkedTet & operator= (const MarkedTet&) = default;
    MarkedTet & operator= (MarkedTet&&) = default;
    
  };

  ostream & operator<< (ostream & ost, const MarkedTet & mt)
  {
    for(int i=0; i<4; i++)
      ost << mt.pnums[i] << " ";

    ost << mt.matindex << " " << int(mt.marked) << " " << int(mt.flagged) << " " << int(mt.tetedge1) << " " << int(mt.tetedge2) << " ";
    
    ost << "faceedges = ";
    for(int i=0; i<4; i++)
      ost << int(mt.faceedges[i]) << " ";

    ost << " order = ";
    ost << mt.incorder << " " << int(mt.order) << "\n";
    return ost;
  }
  istream & operator>> (istream & ost, MarkedTet & mt)
  {
    for(int i=0; i<4; i++)
      ost >> mt.pnums[i];

    ost >> mt.matindex;

    int auxint;
    ost >> auxint;
    mt.marked = auxint;
    ost >> auxint;
    mt.flagged = auxint;
    ost >> auxint;
    mt.tetedge1 = auxint;
    ost >> auxint;
    mt.tetedge2 = auxint;
    
    char auxchar;

    for(int i=0; i<4; i++)
      {
        ost >> auxchar;
        mt.faceedges[i] = auxchar;
      }

    ost >> mt.incorder;
    ost >> auxint;
    mt.order = auxint;
    return ost;
  }

  class MarkedPrism
  {
  public:
    /// 6 point numbers
    PointIndex pnums[6];
    /// material number
    VolumeRegionIndex matindex;
    /// marked for refinement
    int marked;
    /// edge without node k (0,1,2)
    int markededge;

    bool incorder;
    unsigned int order:6;
  };

  
  ostream & operator<< (ostream & ost, const MarkedPrism & mp)
  {
    for(int i=0; i<6; i++)
      ost << mp.pnums[i] << " ";

    ost << mp.matindex << " " << mp.marked << " " << mp.markededge << " " << mp.incorder << " " << int(mp.order) << "\n";
    return ost;
  }
  istream & operator>> (istream & ist, MarkedPrism & mp)
  {
    for(int i=0; i<6; i++)
      ist >> mp.pnums[i];

    ist >> mp.matindex >> mp.marked >> mp.markededge >> mp.incorder;
    int auxint;
    ist >> auxint;
    mp.order = auxint;
    return ist;
  }


  class MarkedIdentification
  {
  public:
    // number of points of one face (3 or 4) - or edge (in 2d)
    int np;
    /// 6 or 8 point numbers - or 4 in 2d
    PointIndex pnums[8];
    /// marked for refinement
    int marked;
    /// edge starting with node k (0,1,2, or 3)
    int markededge;

    bool incorder;
    unsigned int order:6;
  };
    
  
  ostream & operator<< (ostream & ost, const MarkedIdentification & mi)
  {
    ost << mi.np << " ";
    for(int i=0; i<2*mi.np; i++)
      ost << mi.pnums[i] << " ";
    ost << mi.marked << " " << mi.markededge << " " << mi.incorder << " " << int(mi.order) << "\n";
    return ost;
  }
  istream & operator>> (istream & ist, MarkedIdentification & mi)
  {
    ist >> mi.np;
    for(int i=0; i<2*mi.np; i++)
      ist >> mi.pnums[i];
    ist >> mi.marked >> mi.markededge >> mi.incorder;
    int auxint;
    ist >> auxint;
    mi.order = auxint;
    return ist;
  }
  




  class MarkedTri
  {
  public:
    MarkedTri () = default;
    MarkedTri (const MarkedTri&) = default;
    MarkedTri (MarkedTri &&) = default;
    MarkedTri & operator= (const MarkedTri&) = default;
    MarkedTri & operator= (MarkedTri&&) = default;
    
    /// three point numbers
    PointIndex pnums[3];
    /// three geominfos
    PointGeomInfo pgeominfo[3];
    /// marked for refinement
    int marked;
    /// edge without node k
    int markededge;
    /// surface id
    FaceRegionIndex surfid;

    bool incorder;
    unsigned int order:6;
    int8_t newest_vertex;
  };
  
  ostream & operator<< (ostream & ost, const MarkedTri & mt)
  {
    for(int i=0; i<3; i++)
      ost << mt.pnums[i] << " ";
    for(int i=0; i<3; i++)
      ost << mt.pgeominfo[i] << " ";
    ost << mt.marked << " " << mt.markededge << " " << mt.surfid << " " << mt.incorder << " " << int(mt.order) << "\n";
    return ost;
  } 
  istream & operator>> (istream & ist, MarkedTri & mt)
  {
    for(int i=0; i<3; i++)
      ist >> mt.pnums[i];
    for(int i=0; i<3; i++)
      ist >> mt.pgeominfo[i];
    ist >> mt.marked >> mt.markededge >> mt.surfid >> mt.incorder;
    int auxint;
    ist >> auxint;
    mt.order = auxint;
    return ist;
  }
    


  class MarkedQuad
  {
  public:
    /// point numbers
    PointIndex pnums[4];
    ///
    PointGeomInfo pgeominfo[4];
    /// marked for refinement
    int marked;
    /// marked edge: 0/2 = vertical, 1/3 = horizontal
    int markededge;
    /// surface id
    FaceRegionIndex surfid;

    bool incorder;
    unsigned int order:6;
  };

  ostream & operator<< (ostream & ost, const MarkedQuad & mt)
  {
    for(int i=0; i<4; i++)
      ost << mt.pnums[i] << " ";
    for(int i=0; i<4; i++)
      ost << mt.pgeominfo[i] << " ";
    ost << mt.marked << " " << mt.markededge << " " << mt.surfid << " " << mt.incorder << " " << int(mt.order) << "\n";
    return ost;
  } 
  istream & operator>> (istream & ist, MarkedQuad & mt)
  {
    for(int i=0; i<4; i++)
      ist >> mt.pnums[i];
    for(int i=0; i<4; i++)
      ist >> mt.pgeominfo[i];
    ist >> mt.marked >> mt.markededge >> mt.surfid >> mt.incorder;
    int auxint;
    ist >> auxint;
    mt.order = auxint;
    return ist;
  }




  void PrettyPrint(ostream & ost, const MarkedTet & mt)
  {
    int te1 = mt.tetedge1;
    int te2 = mt.tetedge2;
    int order = mt.order;

    ost << "MT: " << mt.pnums[0] << " - " << mt.pnums[1] << " - " 
        << mt.pnums[2] << " - " << mt.pnums[3] << endl
        << "marked edge: " << te1 << " - " << te2
        << ", order = " << order << endl;
    //for (int k = 0; k < 4; k++)
    //  ost << int(mt.faceedges[k]) << "  ";
    for (int k = 0; k < 4; k++)
      {
        ost << "face";
        for (int j=0; j<4; j++)
          if(j != k)
            ost << " " << mt.pnums[j];
        for(int i=0; i<3; i++)
          for(int j=i+1; j<4; j++)
            if(i != k && j != k && int(mt.faceedges[k]) == 6-k-i-j)
              ost << " marked edge " << mt.pnums[i] << " " << mt.pnums[j] << endl;
      }
    ost << endl;
  }



  template <typename HASHTABLE_EDGENUMBER>
  int BTSortEdges (const Mesh & mesh,
                   const Array<idmap_type*> & idmaps,
                   HASHTABLE_EDGENUMBER & edgenumber)
  {
    PrintMessage(4,"sorting ... ");

    //  if (mesh.PureTetMesh())
    if (true)
      {
        // new, fast version
        Array<PointIndices<2>> edges;
      
        // int i, j, k;
        int cntedges = 0;
        bool go_on;
        int ned(0);
      
        // enumerate edges:

        for (auto el : mesh.VolumeElements())
          {
            static int tetedges[6][2] =
              { { 1, 2 },
                { 1, 3 },
                { 1, 4 },
                { 2, 3 },
                { 2, 4 },
                { 3, 4 } } ;
            static int prismedges[9][2] =
              { { 1, 2 },
                { 1, 3 },
                { 2, 3 },
                { 4, 5 },
                { 4, 6 },
                { 5, 6 },
                { 1, 4 },
                { 2, 5 },
                { 3, 6 } };
            int pyramidedges[6][2] =
              { { 1, 2 },
                { 3, 4 },
                { 1, 5 },
                { 2, 5 },
                { 3, 5 },
                { 4, 5 } };
          
            int (*tip)[2] = NULL;
          
            switch (el.GetType())
              {
              case TET:
              case TET10:
                {
                  tip = tetedges;
                  ned = 6;
                  break;
                }
              case PRISM:
              case PRISM12:
                {
                  tip = prismedges;
                  ned = 6;
                  break;
                }
              case PYRAMID:
                {
                  tip = pyramidedges;
                  ned = 6;
                  break;
                }
              default:
                throw NgException("Bisect, element type not handled in switch");
              }
              
            for (int j = 0; j < ned; j++)
              {
                PointIndices<2> i2(el.PNum(tip[j][0]), el.PNum(tip[j][1]));
                i2.Sort();
                if (!edgenumber.Used(i2))
                  {
                    cntedges++;
                    edges.Append (i2);
                    edgenumber.Set(i2, cntedges);
                  }
              }
          }
      
        // additional surface edges:

        for (const Element2dRef & el : mesh.SurfaceElements())
          {
            static int trigedges[3][2] =
              { { 1, 2 },
                { 2, 3 },
                { 3, 1 } };

            static int quadedges[4][2] =
              { { 1, 2 },
                { 2, 3 },
                { 3, 4 },
                { 4, 1 } };


            int (*tip)[2] = NULL;
          
            switch (el.GetType())
              {
              case TRIG:
              case TRIG6:
                {
                  tip = trigedges;
                  ned = 3;
                  break;
                }
              case QUAD:
              case QUAD6:
                {
                  tip = quadedges;
                  ned = 4;
                  break;
                }
              default:
                {
                  cerr << "Error: Sort for Bisect, SE has " << el.GetNP() << " points" << endl;
                  ned = 0;
                }
              }
              
            for (int j = 0; j < ned; j++)
              {
                PointIndices<2> i2(el.PNum(tip[j][0]), el.PNum(tip[j][1]));
                i2.Sort();
                if (!edgenumber.Used(i2))
                  {
                    cntedges++;
                    edges.Append (i2);
                    edgenumber.Set(i2, cntedges);
                  }
              }
          }


        Array<int> eclasses(cntedges);
        for (int i = 1; i <= cntedges; i++)
          eclasses[i-1] = i;

        // identify edges in element stack
        do
          {
            go_on = false;
            for (auto ei : mesh.VolumeElements().Range())
              {
                auto el = mesh[ei];
              
                if (el.GetType() != PRISM &&
                    el.GetType() != PRISM12 &&
                    el.GetType() != PYRAMID)
                  continue;

                int prismpairs[3][4] =
                  { { 1, 2, 4, 5 },
                    { 2, 3, 5, 6 },
                    { 1, 3, 4, 6 } };
              
                int pyramidpairs[3][4] =
                  { { 1, 2, 4, 3 },
                    { 1, 5, 4, 5 },
                    { 2, 5, 3, 5 } };
                
                int (*pairs)[4] = NULL;
                switch (el.GetType())
                  {
                  case PRISM:
                  case PRISM12:
                    {
                      pairs = prismpairs;
                      break;
                    }
                  case PYRAMID:
                    {
                      pairs = pyramidpairs;
                      break;
                    }
                  default:
                    throw NgException("Bisect, element type not handled in switch, 2");
                  }

                for (int j = 0; j < 3; j++)
                  {
                    PointIndices<2> e1 (el.PNum(pairs[j][0]), 
                                        el.PNum(pairs[j][1]));
                    PointIndices<2> e2 (el.PNum(pairs[j][2]), 
                                        el.PNum(pairs[j][3]));
                    e1.Sort();
                    e2.Sort();
                      
                    int eclass1 = edgenumber.Get (e1);
                    int eclass2 = edgenumber.Get (e2);

                    //            (*testout) << "identify edges " << eclass1 << "-" << eclass2 << endl;

                    if (eclasses[eclass1-1] >
                        eclasses[eclass2-1])
                      {
                        eclasses[eclass1-1] = 
                          eclasses[eclass2-1];
                        go_on = true;
                      }
                    else if (eclasses[eclass2-1] >
                             eclasses[eclass1-1])
                      {
                        eclasses[eclass2-1] = 
                          eclasses[eclass1-1];
                        go_on = true;
                      }
                  }
              }

            for (const Element2dRef & el2d : mesh.SurfaceElements())
              {
                for(int i = 0; i < el2d.GetNP(); i++)
                  {
                    PointIndices<2> e1(el2d[i], el2d[(i+1) % el2d.GetNP()]);
                    e1.Sort();
                    PointIndices<2> e2;
                    
                    for(int k = 0; k < idmaps.Size(); k++)
                      {
                        e2[0] = (*idmaps[k])[e1[0]];
                        e2[1] = (*idmaps[k])[e1[1]];
                        
                        if(!e2[0].IsValid() || !e2[1].IsValid() ||
                           e1[0] == e2[0] || e1[1] == e2[1])
                          continue;
                        
                        e2.Sort();
                        if(!edgenumber.Used(e2))
                          continue;
                        

                        int eclass1 = edgenumber.Get (e1);
                        int eclass2 = edgenumber.Get (e2);
                        
                        if (eclasses[eclass1-1] >
                            eclasses[eclass2-1])
                          {
                            eclasses[eclass1-1] = 
                              eclasses[eclass2-1];


                            go_on = true;
                          }
                        else if (eclasses[eclass2-1] >
                                 eclasses[eclass1-1])
                          {
                            eclasses[eclass2-1] = 
                              eclasses[eclass1-1];
                            go_on = true;
                          }
                      }               
                  }
                
              }

          }
        while (go_on);

//      for (i = 1; i <= cntedges; i++)
//        {
//          (*testout) << "edge " << i << ": " 
//                     << edges.Get(i)[0] << "-" << edges.Get(i)[1]
//                     << ", class = " << eclasses.Get(i) << endl;
//        }
        
        // compute classlength:
        Array<double> edgelength(cntedges);

        /*
        for (i = 1; i <= cntedges; i++)
          edgelength.Elem(i) = 1e20;
        */

        for (int i = 0; i < cntedges; i++)
          edgelength[i] = Dist (mesh[edges[i][0]], mesh[edges[i][1]]);

        /*
          for (i = 1; i <= mesh.GetNE(); i++)
          {
          const Element & el = mesh.VolumeElement (i);
          
          if (el.GetType() == TET)
          {
          for (j = 1; j <= 3; j++)
          for (k = j+1; k <= 4; k++)
          {
          IVec<2> i2(el.PNum(j), el.PNum(k));
          i2.Sort();
                    
          int enr = edgenumber.Get(i2);
          double elen = Dist (mesh.Point (i2[0]), mesh.Point (i2[1]));
          if (elen < edgelength.Get(enr))
          edgelength.Set (enr, elen);
          }
          }
          else if (el.GetType() == PRISM)
          {
          for (j = 1; j <= 3; j++)
          {
          k = (j % 3) + 1;
                  
          IVec<2> i2(el.PNum(j), el.PNum(k));
          i2.Sort();
                  
          int enr = edgenumber.Get(i2);
          double elen = Dist (mesh.Point (i2[0]), mesh.Point (i2[1]));
          if (elen < edgelength.Get(enr))
          edgelength.Set (enr, elen);
                  
          i2 = IVec<2>(el[j+2], el[k+2]);
          i2.Sort();
                  
          enr = edgenumber.Get(i2);
          elen = Dist (mesh.Point (i2[0]), mesh.Point (i2[1]));
          if (elen < edgelength.Get(enr))
          edgelength.Set (enr, elen);
                  
          if (!edgenumber.Used(i2))
          {
          cntedges++;
          edgenumber.Set(i2, cntedges);
          }
          i2 = IVec<2>(el.PNum(j), el[j+2]);
          i2.Sort();
                  
          enr = edgenumber.Get(i2);
          elen = Dist (mesh.Point (i2[0]), mesh.Point (i2[1]));
          if (elen < edgelength.Get(enr))
          edgelength.Set (enr, elen);
          }
          }
          }
        */

      
        for (int i = 1; i <= cntedges; i++)
          {
            if (eclasses[i-1] != i)
              {
                if (edgelength[i-1] < edgelength[eclasses[i-1]-1])
                  edgelength[eclasses[i-1]-1] = edgelength[i-1];
                edgelength[i-1] = 1e20;
              }
          }


        DynamicTable<int> eclasstab(cntedges);
        for (int i = 1; i <= cntedges; i++)
          eclasstab.Add (eclasses[i-1]-1, i-1);


        // sort edges:
        Array<int> sorted(cntedges);
      
        for (int i = 0; i < cntedges; i++) sorted[i] = i;
        QuickSortI (edgelength, sorted);
      
        int cnt = 0;
        for (int i = 0; i < cntedges; i++)
          {
            for (int e : eclasstab[sorted[i]])
              edgenumber.Set (edges[e], ++cnt);
            
          }
        return cnt;
      }

    else
    
      {
        // old version
      
        // int i, j;
        int cnt = 0;
        bool found;
        double len2, maxlen2;
        PointIndices<2> ep;
      
        // sort edges by length, parallel edges (on prisms)
        // are added in blocks
      
        do
          {
            found = false;
            maxlen2 = 1e30;
          
            // for (int i = 1; i <= mesh.GetNE(); i++)
            for (auto ei : mesh.VolumeElements().Range())
              {
                auto el = mesh[ei]; // .VolumeElement (i);
                int ned;
                int tetedges[6][2] =
                  { { 1, 2 },
                    { 1, 3 },
                    { 1, 4 },
                    { 2, 3 },
                    { 2, 4 },
                    { 3, 4 } };
                int prismedges[6][2] =
                  { { 1, 2 },
                    { 1, 3 },
                    { 2, 4 },
                    { 4, 5 },
                    { 4, 6 },
                    { 5, 6 } };
                int pyramidedges[6][2] =
                  { { 1, 2 },
                    { 3, 4 },
                    { 1, 5 },
                    { 2, 5 },
                    { 3, 5 },
                    { 4, 5 } };

                int (*tip)[2];

                switch (el.GetType())
                  {
                  case TET:
                    {
                      tip = tetedges;
                      ned = 6;
                      break;
                    }
                  case PRISM:
                    {
                      tip = prismedges;
                      ned = 6;
                      break;
                    }
                  case PYRAMID:
                    {
                      tip = pyramidedges;
                      ned = 6;
                      break;
                    }
                  default:
                    throw NgException("Bisect, element type not handled in switch, 3");
                  }
              
                for (int j = 0; j < ned; j++)
                  {
                    PointIndices<2> i2(el.PNum(tip[j][0]), el.PNum(tip[j][1]));
                    i2.Sort();
                    if (!edgenumber.Used(i2))
                      {
                        len2 = Dist (mesh.Point (i2[0]),
                                     mesh.Point (i2[1]));
                        if (len2 < maxlen2)
                          {
                            maxlen2 = len2;
                            ep = i2;
                            found = true;
                          }
                      }
                  }
              }
            if (found)
              {
                cnt++;
                edgenumber.Set (ep, cnt);
              
              
                // find connected edges:
                bool go_on = false;
                do
                  {
                    go_on = false;
                    //for (int i = 1; i <= mesh.GetNE(); i++)
                    for (auto ei : mesh.VolumeElements().Range())
                      {
                        auto el = mesh[ei]; // .VolumeElement (i);         
                        if (el.GetNP() != 6) continue;

                        int prismpairs[3][4] =
                          { { 1, 2, 4, 5 },
                            { 2, 3, 5, 6 },
                            { 1, 3, 4, 6 } };

                        int pyramidpairs[3][4] =
                          { { 1, 2, 4, 3 },
                            { 1, 5, 4, 5 },
                            { 2, 5, 3, 5 } };
                      
                        int (*pairs)[4];
                        switch (el.GetType())
                          {
                          case PRISM:
                            {
                              pairs = prismpairs;
                              break;
                            }
                          case PYRAMID:
                            {
                              pairs = pyramidpairs;
                              break;
                            }
                          default:
                            throw NgException("Bisect, element type not handled in switch, 3a");
                          }

                        for (int j = 0; j < 3; j++)
                          {
                            PointIndices<2> e1 (el.PNum(pairs[j][0]), 
                                                el.PNum(pairs[j][1]));
                            PointIndices<2> e2 (el.PNum(pairs[j][2]), 
                                                el.PNum(pairs[j][3]));
                            e1.Sort();
                            e2.Sort();
                          
                            bool used1 = edgenumber.Used (e1);
                            bool used2 = edgenumber.Used (e2);
                          
                            if (used1 && !used2)
                              {
                                cnt++;
                                edgenumber.Set (e2, cnt);
                                go_on = true;
                              }
                            if (used2 && !used1)
                              {
                                cnt++;
                                edgenumber.Set (e1, cnt);
                                go_on = true;
                              }
                          }
                      }
                  }
                while (go_on);
              }
          }
        while (found);

        return cnt;
      }
  }



  template <typename T_EDGENUMBER>
  void BTDefineMarkedTet (const ElementRef & el,
                          T_EDGENUMBER & edgenumber,
                          MarkedTet & mt)
  {
    for (int i = 0; i < 4; i++)
      mt.pnums[i] = el[i];

    mt.marked = 0;
    mt.flagged = 0;

    mt.incorder = 0;
    mt.order = 1;
  
    int val = 0;
    // find marked edge of tet:
    for (int i = 0; i < 3; i++)
      for (int j = i+1; j < 4; j++)
        {
          PointIndices<2> i2(mt.pnums[i], mt.pnums[j]);
          i2.Sort();
          int hval = edgenumber.Get(i2);
          if (hval > val)
            {
              val = hval;
              mt.tetedge1 = i;
              mt.tetedge2 = j;    
            }
        }


    // find marked edges of faces:
    for (int k = 0; k < 4; k++)
      {
        val = 0;
        for (int i = 0; i < 3; i++)
          for (int j = i+1; j < 4; j++)
            if (i != k && j != k)
              {
                /*
                PointIndices<2> i2(mt.pnums[i], mt.pnums[j]);
                i2.Sort();
                int hval = edgenumber.Get(i2);
                */
                int hval = edgenumber[ { mt.pnums[i], mt.pnums[j] } ];
                if (hval > val)
                  {
                    val = hval;
                    int hi = 6 - k - i - j;
                    mt.faceedges[k] = char(hi);
                  }
              }
      }
  }



  template <typename T_EDGENUMBER>  
  void BTDefineMarkedPrism (const ElementRef & el,
                            T_EDGENUMBER & edgenumber,
                            MarkedPrism & mp)
  {
    if (el.GetType() == PRISM ||
        el.GetType() == PRISM12)
      {
        for (int i = 0; i < 6; i++)
          mp.pnums[i] = el[i];
      }
    else if (el.GetType() == PYRAMID)
      {
        static int map[6] = 
          { 1, 2, 5, 4, 3, 5 };
        for (int i = 0; i < 6; i++)
          mp.pnums[i] = el.PNum(map[i]);
      }
    else if (el.GetType() == TET ||
             el.GetType() == TET10)
      {
        static int map[6] = 
          { 1, 4, 3, 2, 4, 3 };
        for (int i = 0; i < 6; i++)
          mp.pnums[i] = el.PNum(map[i]);
      
      }
    else
      {
        PrintSysError ("Define marked prism called for non-prism and non-pyramid");
      }
  


    mp.marked = 0;

    mp.incorder = 0;
    mp.order = 1;

    int val = 0;
    for (int i = 0; i < 2; i++)
      for (int j = i+1; j < 3; j++)
        {
          PointIndices<2> i2(mp.pnums[i], mp.pnums[j]);
          i2.Sort();
          int hval = edgenumber.Get(i2);
          if (hval > val)
            {
              val = hval;
              mp.markededge = 3 - i - j;
            }
        }
  }


  template <typename T_EDGENUMBER>
  bool BTDefineMarkedId(const Element2dRef & el, 
                        T_EDGENUMBER & edgenumber, 
                        const idmap_type & idmap,
                        MarkedIdentification & mi)
  {

    bool identified = true;
    mi.np = el.GetNP();
    // int min1(0),min2(0);
    PointIndex min1(PointIndex::INVALID), min2(PointIndex::INVALID);
    for(int j = 0; identified && j < mi.np; j++)
      {
        mi.pnums[j] = el[j];
        mi.pnums[j+mi.np] = idmap[el[j]];

        if(j == 0 || el[j] < min1)
          min1 = el[j];
        if(j == 0 || mi.pnums[j+mi.np] < min2)
          min2 = mi.pnums[j+mi.np];

        identified = (mi.pnums[j+mi.np].IsValid() && mi.pnums[j+mi.np] != mi.pnums[j]);
      }

    identified = identified && (min1 < min2);

    if(identified)
      {
        mi.marked = 0;
        
        mi.incorder = 0;
        mi.order = 1;

        int val = 0;
        for (int i = 0; i < mi.np; i++)
          {
            PointIndices<2> i2(mi.pnums[i], mi.pnums[(i+1)%mi.np]);
            i2.Sort();
            int hval = edgenumber.Get(i2);
            if (hval > val)
              {
                val = hval;
                mi.markededge = i;
              }
          }
      }

    return identified;
  }

  
  template <typename T_EDGENUMBER>
  void BTDefineMarkedTri (const Element2dRef & el,
                          T_EDGENUMBER & edgenumber,
                          MarkedTri & mt)
  {
    for (int i = 0; i < 3; i++)
      {
        mt.pnums[i] = el[i];
        mt.pgeominfo[i] = el.GeomInfoPi (i+1);
      }

    mt.marked = 0;
    mt.surfid = el.GetIndex();

    mt.incorder = 0;
    mt.order = 1;

    int val = -1;
    for (int i = 0; i < 2; i++)
      for (int j = i+1; j < 3; j++)
        {
          /*
          PointIndices<2> i2(mt.pnums[i], mt.pnums[j]);
          i2.Sort();
          int hval = edgenumber.Get(i2);
          */
          int hval = edgenumber[ SortedPointIndices<2>(mt.pnums[i], mt.pnums[j]) ];
          // int hval = edgenumber[ { mt.pnums[i], mt.pnums[j] }];
          if (hval > val)
            {
              val = hval;
              mt.markededge = 3 - i - j;
            }
        }
  }
  

  
  void PrettyPrint(ostream & ost, const MarkedTri & mt)
  {
    ost << "MarkedTrig: " << endl;
    ost << "  pnums = "; for (int i=0; i<3; i++) ost << mt.pnums[i] << " "; ost << endl; 
    ost << "  marked = " << mt.marked << ", markededge=" << mt.markededge << endl;
    for(int i=0; i<2; i++)
      for(int j=i+1; j<3; j++)
        if(mt.markededge == 3-i-j)
          ost << "  marked edge pnums = " << mt.pnums[i] << " " << mt.pnums[j] << endl;
  }


  void PrettyPrint(ostream & ost, const MarkedQuad & mq)
  {
    ost << "MarkedQuad: " << endl;
    ost << "  pnums = "; for (int i=0; i<4; i++) ost << mq.pnums[i] << " "; ost << endl; 
    ost << "  marked = " << mq.marked << ", markededge=" << mq.markededge << endl;
  }




  template <typename T_EDGENUMBER>
  void BTDefineMarkedQuad (const Element2dRef & el,
                           T_EDGENUMBER & edgenumber,
                           MarkedQuad & mq)
  {
    for (int i = 0; i < 4; i++)
      {
        mq.pnums[i] = el[i];
        mq.pgeominfo[i] = el.GeomInfoPi (i+1);
      }
    Swap (mq.pnums[2], mq.pnums[3]);
    Swap (mq.pgeominfo[2], mq.pgeominfo[3]);

    mq.marked = 0;
    mq.markededge = 0;
    mq.surfid = el.GetIndex();
  }




  // mark elements due to local h
  int BTMarkTets (T_MTETS & mtets,
                  T_MPRISMS & mprisms,
                  const Mesh & mesh)
  {
    int marked = 0;

    int np = mesh.GetNP();
    Vector hv(np);
    for (PointIndex pi : mesh.Points().Range())
      hv(pi.Nr0()) = mesh.GetH (mesh[pi]);

    double hfac = 1;
  
    for (int step = 1; step <= 2; step++)
      {
        // for (int i = 1; i <= mtets.Size(); i++)
        for (ElementIndex ei : mtets.Range())
          {
            double h = 0;
          
            for (int j = 0; j < 3; j++)
              for (int k = j+1; k < 4; k++)
                {
                  const Point<3> & p1 = mesh.Point (mtets[ei].pnums[j]);
                  const Point<3> & p2 = mesh.Point (mtets[ei].pnums[k]);
                  double hh = Dist2 (p1, p2);
                  if (hh > h) h = hh;
                }
            h = sqrt (h);
          
            double hshould = 1e10;
            for (int j = 0; j < 4; j++)
              {
                double hi = hv (mtets[ei].pnums[j]-IndexBASE<PointIndex>());
                if (hi < hshould)
                  hshould = hi;
              }
          
        
            if (step == 1)
              {
                if (h / hshould > hfac)
                  hfac = h / hshould;
              }
            else
              {
                if (h > hshould * hfac)
                  {
                    mtets[ei].marked = 1;
                    marked = 1;
                  }
                else
                  mtets[ei].marked = 0;
              }
          }
        for (int i = 0; i < mprisms.Size(); i++)
          {
            double h = 0;
          
            for (int j = 0; j < 2; j++)
              for (int k = j+1; k < 3; k++)
                {
                  const Point<3> & p1 = mesh.Point (mprisms[i].pnums[j]);
                  const Point<3> & p2 = mesh.Point (mprisms[i].pnums[k]);
                  double hh = Dist2 (p1, p2);
                  if (hh > h) h = hh;
                }
            h = sqrt (h);
          
            double hshould = 1e10;
            for (int j = 0; j < 6; j++)
              {
                double hi = hv (mprisms[i].pnums[j]-IndexBASE<PointIndex>());
                if (hi < hshould)
                  hshould = hi;
              }
          
        
            if (step == 1)
              {
                if (h / hshould > hfac)
                  hfac = h / hshould;
              }
            else
              {
                if (h > hshould * hfac)
                  {
                    mprisms[i].marked = 1;
                    marked = 1;
                  }
                else
                  mprisms[i].marked = 0;
              }
          
          }



        if (step == 1)
          {
            if (hfac > 2)
              hfac /= 2;
            else
              hfac = 1;
          }

      }
    return marked;
  }














  void BTBisectTet (const MarkedTet & oldtet, PointIndex newp, 
                    MarkedTet & newtet1, MarkedTet & newtet2)
  {
#ifdef DEBUG
    *testout << "bisect tet " << oldtet << endl;
#endif    
    
  
    // points vis a vis from tet-edge
    int vis1, vis2;
    vis1 = 0;
    while (vis1 == oldtet.tetedge1 || vis1 == oldtet.tetedge2)
      vis1++;
    vis2 = 6 - vis1 - oldtet.tetedge1 - oldtet.tetedge2;


    


    // is tet of type P ?
    int istypep = 0;
    for (int i = 0; i < 4; i++)
      {
        int cnt = 0;
        for (int j = 0; j < 4; j++)
          if (oldtet.faceedges[j] == i)
            cnt++;
        if (cnt == 3)
          istypep = 1;
      }


  
    for (int i = 0; i < 4; i++)
      {
        newtet1.pnums[i] = oldtet.pnums[i];
        newtet2.pnums[i] = oldtet.pnums[i];
      }
    newtet1.flagged = istypep && !oldtet.flagged;
    newtet2.flagged = istypep && !oldtet.flagged;

    int nm = oldtet.marked - 1;
    if (nm < 0) nm = 0;
    newtet1.marked = nm;
    newtet2.marked = nm;

    newtet1.newest_vertex = oldtet.newest_vertex;

#ifdef DEBUG
    *testout << "newtet1,before = " << newtet1 << endl;
    *testout << "newtet2,before = " << newtet2 << endl;
#endif

    for (int i = 0; i < 4; i++)
      {
        if (i == oldtet.tetedge1)
          {
            newtet2.newest_vertex = i;
            newtet2.pnums[i] = newp;
            newtet2.faceedges[i] = oldtet.faceedges[i];  // inherited face
            newtet2.faceedges[vis1] = i;        // cut faces
            newtet2.faceedges[vis2] = i;

            int j = 0;
            while (j == i || j == oldtet.faceedges[i])
              j++;
            int k = 6 - i - oldtet.faceedges[i] - j;
            newtet2.tetedge1 = j;                        // tet-edge
            newtet2.tetedge2 = k;         

            // new face:
            if (istypep && oldtet.flagged)
              {
                int hi = 6 - oldtet.tetedge1 - j - k;
                newtet2.faceedges[oldtet.tetedge2] = char(hi);
              }
            else
              newtet2.faceedges[oldtet.tetedge2] = oldtet.tetedge1;
            
#ifdef DEBUG
            *testout << "i = " << i << ", j = " << j << " k = " << k 
                     << " oldtet.tetedge1 = " << oldtet.tetedge1 
                     << " oldtet.tetedge2 = " << oldtet.tetedge2
                     << "   6-oldtet.tetedge1-j-k = " <<  6 - oldtet.tetedge1 - j - k 
                     << "   6-oldtet.tetedge1-j-k = " <<  short(6 - oldtet.tetedge1 - j - k)
                     << endl;
            *testout << "vis1 = " << vis1 << ", vis2 = " << vis2 << endl;
            for (int j = 0; j < 4; j++)
              if (newtet2.faceedges[j] > 3)
                {
                  *testout << "ERROR1" << endl;
                }
#endif
          }

        if (i == oldtet.tetedge2)
          {
            newtet1.pnums[i] = newp;
            newtet1.faceedges[i] = oldtet.faceedges[i];  // inherited face
            newtet1.faceedges[vis1] = i;
            newtet1.faceedges[vis2] = i;
            int j = 0;
            while (j == i || j == oldtet.faceedges[i])
              j++;
            int k = 6 - i - oldtet.faceedges[i] - j;
            newtet1.tetedge1 = j;        
            newtet1.tetedge2 = k;

            // new face:
            if (istypep && oldtet.flagged)
              {
                int hi = 6 - oldtet.tetedge2 - j - k;
                newtet1.faceedges[oldtet.tetedge1] = char(hi);
              }
            else
              newtet1.faceedges[oldtet.tetedge1] = oldtet.tetedge2;

#ifdef DEBUG
            for (int j = 0; j < 4; j++)
              if (newtet2.faceedges[j] > 3)
                {
                  *testout << "ERROR2" << endl;
                }
#endif
          }
      }

    newtet1.matindex = oldtet.matindex;
    newtet2.matindex = oldtet.matindex;
    newtet1.incorder = 0;
    newtet1.order = oldtet.order;
    newtet2.incorder = 0;
    newtet2.order = oldtet.order;

    // *testout << "newtet1 =  " << newtet1 << endl;
    // *testout << "newtet2 =  " << newtet2 << endl;
  }


  

  void BTBisectPrism (const MarkedPrism & oldprism, PointIndex newp1, PointIndex newp2,
                      MarkedPrism & newprism1, MarkedPrism & newprism2)
  {
    for (int i = 0; i < 6; i++)
      {
        newprism1.pnums[i] = oldprism.pnums[i];
        newprism2.pnums[i] = oldprism.pnums[i];
      }  
    
    int pe1 = 0;
    if (pe1 == oldprism.markededge)
      pe1++;
    int pe2 = 3 - oldprism.markededge - pe1;

    newprism1.pnums[pe2] = newp1;
    newprism1.pnums[pe2+3] = newp2;
    newprism1.markededge = pe2;
    newprism2.pnums[pe1] = newp1;
    newprism2.pnums[pe1+3] = newp2;
    newprism2.markededge = pe1;

    newprism1.matindex = oldprism.matindex;
    newprism2.matindex = oldprism.matindex;

    int nm = oldprism.marked - 1;
    if (nm < 0) nm = 0;
    newprism1.marked = nm;
    newprism2.marked = nm;

    newprism1.incorder = 0;
    newprism1.order = oldprism.order;
    newprism2.incorder = 0;
    newprism2.order = oldprism.order;
  }


  void BTBisectIdentification (const MarkedIdentification & oldid,
                               Array<PointIndex> & newp,
                               MarkedIdentification & newid1,
                               MarkedIdentification & newid2)
  {
    for(int i=0; i<2*oldid.np; i++)
      {
        newid1.pnums[i] = oldid.pnums[i];
        newid2.pnums[i] = oldid.pnums[i];
      }
    newid1.np = newid2.np = oldid.np;

    if(oldid.np == 2)
      {
        newid1.pnums[1] = newp[0];
        newid2.pnums[0] = newp[0];
        newid1.pnums[3] = newp[1];
        newid2.pnums[2] = newp[1];
        newid1.markededge = 0;
        newid2.markededge = 0;
      }

    if(oldid.np == 3)
      {
        newid1.pnums[(oldid.markededge+1)%3] = newp[0];
        newid1.pnums[(oldid.markededge+1)%3+3] = newp[1];
        newid1.markededge = (oldid.markededge+2)%3;

        newid2.pnums[oldid.markededge] = newp[0];
        newid2.pnums[oldid.markededge+3] = newp[1];
        newid2.markededge = (oldid.markededge+1)%3;
      }
    else if(oldid.np == 4)
      {
        newid1.pnums[(oldid.markededge+1)%4] = newp[0];
        newid1.pnums[(oldid.markededge+2)%4] = newp[2];
        newid1.pnums[(oldid.markededge+1)%4+4] = newp[1];
        newid1.pnums[(oldid.markededge+2)%4+4] = newp[3];
        newid1.markededge = (oldid.markededge+3)%4;

        newid2.pnums[oldid.markededge] = newp[0];
        newid2.pnums[(oldid.markededge+3)%4] = newp[2];
        newid2.pnums[oldid.markededge+4] = newp[1];
        newid2.pnums[(oldid.markededge+3)%4+4] = newp[3];
        newid2.markededge = (oldid.markededge+1)%4;
      }

    
    int nm = oldid.marked - 1;
    if (nm < 0) nm = 0;
    newid1.marked = newid2.marked = nm;

    newid1.incorder = newid2.incorder = 0;
    newid1.order = newid2.order = oldid.order;
  }


  void BTBisectTri (const MarkedTri & oldtri, PointIndex newp, const PointGeomInfo & newpgi,
                    MarkedTri & newtri1, MarkedTri & newtri2)
  {
    for (int i = 0; i < 3; i++)
      {
        newtri1.pnums[i] = oldtri.pnums[i];
        newtri1.pgeominfo[i] = oldtri.pgeominfo[i];
        newtri2.pnums[i] = oldtri.pnums[i];
        newtri2.pgeominfo[i] = oldtri.pgeominfo[i];
      }  

    int pe1 = 0;
    if (pe1 == oldtri.markededge)
      pe1++;
    int pe2 = 3 - oldtri.markededge - pe1;

    newtri1.pnums[pe2] = newp;
    newtri1.pgeominfo[pe2] = newpgi;
    newtri1.markededge = pe2;
    newtri1.newest_vertex = oldtri.newest_vertex;

    newtri2.pnums[pe1] = newp;
    newtri2.pgeominfo[pe1] = newpgi;
    newtri2.markededge = pe1;
    newtri2.newest_vertex = pe1;

    newtri1.surfid = oldtri.surfid;
    newtri2.surfid = oldtri.surfid;

    int nm = oldtri.marked - 1;
    if (nm < 0) nm = 0;
    newtri1.marked = nm;
    newtri2.marked = nm;

    newtri1.incorder = 0;
    newtri1.order = oldtri.order;
    newtri2.incorder = 0;
    newtri2.order = oldtri.order;
  }


  void BTBisectQuad (const MarkedQuad & oldquad, 
                     PointIndex newp1, const PointGeomInfo & npgi1, 
                     PointIndex newp2, const PointGeomInfo & npgi2, 
                     MarkedQuad & newquad1, MarkedQuad & newquad2)
  {
    for (int i = 0; i < 4; i++)
      {
        newquad1.pnums[i] = oldquad.pnums[i];
        newquad1.pgeominfo[i] = oldquad.pgeominfo[i];
        newquad2.pnums[i] = oldquad.pnums[i];
        newquad2.pgeominfo[i] = oldquad.pgeominfo[i];
      }  

/*    if (oldquad.marked==1) // he/sz: 2d quads or 3d prism
    {   
      newquad1.pnums[1] = newp1;
      newquad1.pgeominfo[1] = npgi1;
      newquad1.pnums[3] = newp2;
      newquad1.pgeominfo[3] = npgi2;

      newquad2.pnums[0] = newp1;
      newquad2.pgeominfo[0] = npgi1;
      newquad2.pnums[2] = newp2;
      newquad2.pgeominfo[2] = npgi2;
    }
      
    else if (oldquad.marked==2) // he/sz: 2d quads only
    {
      newquad1.pnums[0] = newp1;
      newquad1.pnums[1] = newp2;
      newquad1.pnums[3] = oldquad.pnums[2];  
      newquad1.pnums[2] = oldquad.pnums[0]; 
      newquad1.pgeominfo[0] = npgi1;
      newquad1.pgeominfo[1] = npgi2;
      newquad1.pgeominfo[3] = oldquad.pgeominfo[2]; 
      newquad1.pgeominfo[2] = oldquad.pgeominfo[0];

      newquad2.pnums[0] = newp2;
      newquad2.pnums[1] = newp1;
      newquad2.pnums[3] = oldquad.pnums[1];  
      newquad2.pnums[2] = oldquad.pnums[3]; 
      newquad2.pgeominfo[0] = npgi2;
      newquad2.pgeominfo[1] = npgi1;
      newquad2.pgeominfo[3] = oldquad.pgeominfo[1]; 
      newquad2.pgeominfo[2] = oldquad.pgeominfo[3];
    }
      
    */
      
    if (oldquad.markededge==0 || oldquad.markededge==2)
    {
      newquad1.pnums[1] = newp1;
      newquad1.pgeominfo[1] = npgi1;
      newquad1.pnums[3] = newp2;
      newquad1.pgeominfo[3] = npgi2;

      newquad2.pnums[0] = newp1;
      newquad2.pgeominfo[0] = npgi1;
      newquad2.pnums[2] = newp2;
      newquad2.pgeominfo[2] = npgi2;
    }
    else // 1 || 3 
    {
      newquad1.pnums[2] = newp1;
      newquad1.pgeominfo[2] = npgi1;
      newquad1.pnums[3] = newp2;
      newquad1.pgeominfo[3] = npgi2;

      newquad2.pnums[0] = newp1;
      newquad2.pgeominfo[0] = npgi1;
      newquad2.pnums[1] = newp2;
      newquad2.pgeominfo[1] = npgi2;
    }
    newquad1.surfid = oldquad.surfid;
    newquad2.surfid = oldquad.surfid;

    int nm = oldquad.marked - 1;
    if (nm < 0) nm = 0;

    newquad1.marked = nm;
    newquad2.marked = nm;
    
    if (nm==1)
    {
      newquad1.markededge=1;
      newquad2.markededge=1;
    }
    else
    {
      newquad1.markededge=0;
      newquad2.markededge=0;
    }
    
  }

  template <typename HASHTABLE_CUTEDGES>
  int MarkHangingIdentifications(T_MIDS & mids, 
                                 const HASHTABLE_CUTEDGES & cutedges)
  {
    int hanging = 0;
    for (int i = 0; i < mids.Size(); i++)
      {
        if (mids[i].marked)
          {
            hanging = 1;
            continue;
          }

        const int np = mids[i].np;
        for(int j = 0; j < np; j++)
          {
            PointIndices<2> edge1(mids[i].pnums[j],
                                  mids[i].pnums[(j+1) % np]);
            PointIndices<2> edge2(mids[i].pnums[j+np],
                                  mids[i].pnums[((j+1) % np) + np]);

            edge1.Sort();
            edge2.Sort();
            if (cutedges.Used (edge1) ||
                cutedges.Used (edge2))
              {
                mids[i].marked = 1;
                hanging = 1;
              }
          }
      }

    return hanging;
  }


  /*
  void IdentifyCutEdges(Mesh & mesh,
                        INDEX_2_CLOSED_HASHTABLE<int> & cutedges)
  {
    int i,j,k;

    Array< Array<int,PointIndex::BASE>* > idmaps;
    for(i=1; i<=mesh.GetIdentifications().GetMaxNr(); i++)
      {
        idmaps.Append(new Array<int,PointIndex::BASE>);
        mesh.GetIdentifications().GetMap(i,*idmaps.Last());
      }


    
    for (const Element2dRef & el2d : mesh.SurfaceElements())
      {
        
        for(i = 0; i < el2d.GetNP(); i++)
          {
            IVec<2> e1(el2d[i], el2d[(i+1) % el2d.GetNP()]);
            e1.Sort();

            if(!cutedges.Used(e1))
              continue;

            
            for(k = 0; k < idmaps.Size(); k++)
              {
                IVec<2> e2((*idmaps[k])[e1[0]],
                           (*idmaps[k])[e1[1]]);
                
                if(!PointIndex(e2[0]).IsValid() || !PointIndex(e2[1]).IsValid() ||
                   e1[0] == e2[0] || e1[1] == e2[1])
                  continue;
                
                e2.Sort();

                if(cutedges.Used(e2))
                  continue;

                Point<3> np = Center(mesh.Point(e2[0]),
                                    mesh.Point(e2[1]));
                int newp = mesh.AddPoint(np);
                cutedges.Set(e2,newp);
                (*testout) << "DAAA" << endl;
              }
          }
      }

    
    for(i=0; i<idmaps.Size(); i++)
      delete idmaps[i];
    idmaps.DeleteAll();
  }
  */


  template <typename HASHTABLE_CUTEDGES>  
  int MarkHangingTets (T_MTETS & mtets, 
                       const HASHTABLE_CUTEDGES & cutedges)                       
  {
    static Timer timer("MarkHangingTets");    
    RegionTimer reg (timer);    
    
    int hanging = 0;
    // for (int i = 1; i <= mtets.Size(); i++)
    ngcore::ParallelForRange
      // (tm, mtets.Size(), [&] (size_t begin, size_t end)
      (mtets.Range(), [&] (auto myrange)
       {
         bool my_hanging = false;
         // for (size_t i = begin; i < end; i++)
         for (auto ei : myrange)
           {
             MarkedTet & teti = mtets[ei];
             
             if (teti.marked)
               {
                 my_hanging = true;
                 continue;
               }
             
             for (int j = 0; j < 3; j++)
               for (int k = j+1; k < 4; k++)
                 {
                   PointIndices<2> edge(teti.pnums[j],
                                        teti.pnums[k]);
                   edge.Sort();
                   if (cutedges.Used (edge))
                     {
                       teti.marked = 1;
                       my_hanging = true;
                     }
                 }
           }
         if (my_hanging) hanging = true;         
       });

    return hanging;
  }


  template <typename HASHTABLE_CUTEDGES>  
  int MarkHangingPrisms (T_MPRISMS & mprisms, 
                         const HASHTABLE_CUTEDGES & cutedges)
  {
    int hanging = 0;
    for (int i = 0; i < mprisms.Size(); i++)
      {
        if (mprisms[i].marked)
          {
            hanging = 1;
            continue;
          }

        for (int j = 0; j < 2; j++)
          for (int k = j+1; k < 3; k++)
            {
              PointIndices<2> edge1(mprisms[i].pnums[j],
                                    mprisms[i].pnums[k]);
              PointIndices<2> edge2(mprisms[i].pnums[j+3],
                                    mprisms[i].pnums[k+3]);
              edge1.Sort();
              edge2.Sort();
              if (cutedges.Used (edge1) ||
                  cutedges.Used (edge2))
                {
                  mprisms[i].marked = 1;
                  hanging = 1;
                }
            }
      }
    return hanging;
  }


  template <typename HASHTABLE_CUTEDGES>
  bool MarkHangingTris (T_MTRIS & mtris, 
                        const HASHTABLE_CUTEDGES & cutedges)
  {
    bool hanging = false;
    // for (int i = 1; i <= mtris.Size(); i++)
    // for (auto & tri : mtris)
    ParallelForRange (mtris.Range(), [&] (auto myrange)
       {
         bool my_hanging = false;
         for (auto i : myrange)
           {
             auto & tri = mtris[i];
             if (tri.marked)
               {
                 my_hanging = true;
                 continue; 
               }
             for (int j = 0; j < 2; j++)
               for (int k = j+1; k < 3; k++)
                 {
                   /*
                   PointIndices<2> edge(tri.pnums[j],
                                        tri.pnums[k]);
                   edge.Sort();
                   if (cutedges.Used (edge))
                   */
                   if (cutedges.Used( { tri.pnums[j], tri.pnums[k] } ))
                     {
                       tri.marked = 1;
                       my_hanging = true;
                     }
                 }
           }
         if (my_hanging) hanging = true;
      });
    return hanging;
  }


  template <typename HASHTABLE_CUTEDGES>
  int MarkHangingQuads (T_MQUADS & mquads, 
                        const HASHTABLE_CUTEDGES & cutedges)
  {
    int hanging = 0;
    for (int i = 0; i < mquads.Size(); i++)
      {
        if (mquads[i].marked)
          {
            hanging = 1;
            continue;
          }

        PointIndices<2> edge1(mquads[i].pnums[0],
                              mquads[i].pnums[1]);
        PointIndices<2> edge2(mquads[i].pnums[2],
                              mquads[i].pnums[3]);
        edge1.Sort();
        edge2.Sort();
        if (cutedges.Used (edge1) ||
            cutedges.Used (edge2))
          {
            mquads[i].marked = 1;
            mquads[i].markededge = 0;
            hanging = 1;
            continue;
          }
          
        // he/sz: second case: split horizontally
        PointIndices<2> edge3(mquads[i].pnums[1],
                              mquads[i].pnums[3]);
        PointIndices<2> edge4(mquads[i].pnums[2],
                              mquads[i].pnums[0]);

        edge3.Sort();
        edge4.Sort();
        if (cutedges.Used (edge3) ||
            cutedges.Used (edge4))
        {
          mquads[i].marked = 1;
          mquads[i].markededge = 1;
          hanging = 1; 
          continue; 
        }
    
      }
    return hanging;
  }


  BisectionInfo::BisectionInfo()
  {
    mtets = make_unique<T_MTETS>();
    mprisms = make_unique<T_MPRISMS>();
    mids = make_unique<T_MIDS>();
    mtris = make_unique<T_MTRIS>();
    mquads = make_unique<T_MQUADS>();
  }

  BisectionInfo::~BisectionInfo() {}

  void WriteMarkedElements(const Mesh& mesh, ostream & ost)
  {
    ost << "Marked Elements\n";
    const auto& mtets = *mesh.bisectioninfo.mtets;
    const auto& mprisms = *mesh.bisectioninfo.mprisms;
    const auto& mids = *mesh.bisectioninfo.mids;
    const auto& mtris = *mesh.bisectioninfo.mtris;
    const auto& mquads = *mesh.bisectioninfo.mquads;
    ost << mtets.Size() << "\n";
    for(auto ei : mtets.Range())
      ost << mtets[ei];

    ost << mprisms.Size() << "\n";
    for(int i=0; i<mprisms.Size(); i++)
      ost << mprisms[i];

    ost << mids.Size() << "\n";
    for(int i=0; i<mids.Size(); i++)
      ost << mids[i];

    ost << mtris.Size() << "\n";
    for(int i=0; i<mtris.Size(); i++)
      ost << mtris[i];

    ost << mquads.Size() << "\n";
    for(int i=0; i<mquads.Size(); i++)
      ost << mquads[i];
    ost << endl;
  }

  bool ReadMarkedElements(istream & ist, const Mesh & mesh)
  {
    auto& mtets = *mesh.bisectioninfo.mtets;
    auto& mprisms = *mesh.bisectioninfo.mprisms;
    auto& mids = *mesh.bisectioninfo.mids;
    auto& mtris = *mesh.bisectioninfo.mtris;
    auto& mquads = *mesh.bisectioninfo.mquads;

    string auxstring("");
    if(ist)
      ist >> auxstring;

    if(auxstring != "Marked")
      return false;

    if(ist)
      ist >> auxstring;

    if(auxstring != "Elements")
      return false;

    int size;

    ist >> size;
    mtets.SetSize(size);
    constexpr auto PI0 = IndexBASE<PointIndex>();
    // for(int i=0; i<size; i++)
    for (auto ei : ngcore::T_Range<ElementIndex>(size) )
      {
        ist >> mtets[ei];
        if(mtets[ei].pnums[0] >= PI0+mesh.GetNV() || 
           mtets[ei].pnums[1] >= PI0+mesh.GetNV() || 
           mtets[ei].pnums[2] >= PI0+mesh.GetNV() || 
           mtets[ei].pnums[3] >= PI0+mesh.GetNV())
          return false;
      }

    ist >> size;
    mprisms.SetSize(size);
    for(int i=0; i<size; i++)
      ist >> mprisms[i];

    ist >> size;
    mids.SetSize(size);
    for(int i=0; i<size; i++)
      ist >> mids[i];

    ist >> size;
    mtris.SetSize(size);
    for(int i=0; i<size; i++)
      ist >> mtris[i];

    ist >> size;
    mquads.SetSize(size);
    for(int i=0; i<size; i++)
      ist >> mquads[i];

    return true;
  }





  void BisectTetsCopyMesh (Mesh & mesh, const NetgenGeometry *,
                           BisectionOptions & opt,
                           const Array<idmap_type*> & idmaps,
                           const string & refinfofile)
  {
    auto& mtets = *mesh.bisectioninfo.mtets;
    auto& mprisms = *mesh.bisectioninfo.mprisms;
    auto& mids = *mesh.bisectioninfo.mids;
    auto& mtris = *mesh.bisectioninfo.mtris;
    auto& mquads = *mesh.bisectioninfo.mquads;
    if (mesh.GetDimension() < 2)
      throw Exception ("Mesh bisection is available in 2D and 3D");
    // mtets.SetName ("bisection, tets");
    // mprisms.SetName ("bisection, prisms");
    // mtris.SetName ("bisection, trigs");
    // nmquads.SetName ("bisection, quads");
    // mids.SetName ("bisection, identifications");

    //int np = mesh.GetNP();
    int ne = mesh.GetNE();
    int nse = mesh.GetNSE();

    /*
      if (mtets.Size() + mprisms.Size() == mesh.GetNE())
      return;
    */

    bool readok = false;

    if(refinfofile != "")
      {
        PrintMessage(3,"Reading marked-element information from \"",refinfofile,"\"");
        ifstream ist(refinfofile.c_str());

        readok = ReadMarkedElements(ist,mesh);

        ist.close();
      }

    if(!readok)
      {
        PrintMessage(3,"resetting marked-element information");
        mtets.SetSize(0);
        mprisms.SetSize(0);
        mids.SetSize(0);
        mtris.SetSize(0);
        mquads.SetSize(0);
        
        
        ClosedHashTable<SortedPointIndices<2>, int> shortedges(128);
        // for (int i = 1; i <= ne; i++)
        for (auto ei : mesh.VolumeElements().Range())
          {
            auto el = mesh[ei];
            if (el.GetType() == PRISM ||
                el.GetType() == PRISM12)
              {
                for (int j = 1; j <= 3; j++)
                  {
                    PointIndices<2> se(el.PNum(j), el[j+2]);
                    se.Sort();
                    shortedges.Set (se, 1);
                  }
              }
          }
        
        
        
        // INDEX_2_HASHTABLE<int> edgenumber(np);
        // INDEX_2_CLOSED_HASHTABLE<int> edgenumber(9*ne+4*nse);  
        // ClosedHashTable<IVec<2>, int> edgenumber(9*ne+4*nse);
        ClosedHashTable<SortedPointIndices<2>, int> edgenumber(9*ne+4*nse);
        BTSortEdges (mesh, idmaps, edgenumber);
        
        
        // for (int i = 1; i <= ne; i++)
        for (auto ei : mesh.VolumeElements().Range())
          {
            auto el = mesh[ei];
            
            switch (el.GetType())
              {
              case TET:
              case TET10:
                {
                  // if tet has short edge, it is handled as degenerated prism
                  
                  int foundse = 0;
                  for (int j = 1; j <= 3; j++)
                    for (int k = j+1; k <= 4; k++)
                      {
                        PointIndices<2> se(el.PNum(j), el.PNum(k));
                        se.Sort();
                        if (shortedges.Used (se))
                          {
                            //                cout << "tet converted to prism" << endl;
                            
                            foundse = 1;
                            int p3 = 1;
                            while (p3 == j || p3 == k)
                              p3++;
                            int p4 = 10 - j - k - p3;
                            
                            // even permutation ?
                            int pi[4];
                            pi[0] = j;
                            pi[1] = k;
                            pi[2] = p3;
                            pi[3] = p4;
                            int cnt = 0;
                            for (int l = 1; l <= 4; l++)
                              for (int m = 0; m < 3; m++)
                                if (pi[m] > pi[m+1])
                                  {
                                    Swap (pi[m], pi[m+1]);
                                    cnt++;
                                  }
                            if (cnt % 2)
                              Swap (p3, p4);
                            
                            Element hel (el);
                            hel[0] = el.PNum(j);
                            hel[1] = el.PNum(k);
                            hel[2] = el.PNum(p3);
                            hel[3] = el.PNum(p4);
                            
                            MarkedPrism mp;
                            BTDefineMarkedPrism (hel, edgenumber, mp);
                            mp.matindex = el.GetIndex();
                            mprisms.Append (mp);
                          }
                      }
                  if (!foundse)
                    {
                      MarkedTet mt;
                      BTDefineMarkedTet (el, edgenumber, mt);
                      mt.matindex = el.GetIndex();
                      mtets.Append (mt);
                    }
                  break;
                }
              case PYRAMID:
                {
                  // eventually rotate
                  MarkedPrism mp;
                  
                  PointIndices<2> se(el[0], el[1]);
                  se.Sort();
                  if (shortedges.Used (se))
                    {
                      Element hel (el);
                      hel[0] = el[1];
                      hel[1] = el[2];
                      hel[2] = el[3];
                      hel[3] = el[0];
                      BTDefineMarkedPrism (hel, edgenumber, mp);
                    }
                  else
                    {
                      BTDefineMarkedPrism (el, edgenumber, mp);
                    }
                  
                  mp.matindex = el.GetIndex();
                  mprisms.Append (mp);
                  break;
                }
              case PRISM:
              case PRISM12:
                {
                  MarkedPrism mp;
                  BTDefineMarkedPrism (el, edgenumber, mp);
                  mp.matindex = el.GetIndex();
                  mprisms.Append (mp);
                  break;
                }
              default:
                throw NgException("Bisect, element type not handled in switch, 4");
              }
          }
        
        // for (int i = 1; i <= nse; i++)
        /*
        for (SurfaceElementIndex sei : T_Range<SurfaceElementIndex>(nse))
          {
            const Element2dRef & el = mesh[sei];
        */
        for (const Element2dRef & el  : mesh.SurfaceElements())
          {
            if (el.GetType() == TRIG ||
                el.GetType() == TRIG6)
              {
                MarkedTri mt;
                BTDefineMarkedTri (el, edgenumber, mt);
                mtris.Append (mt);
              }
            else
              {
                MarkedQuad mq;
                BTDefineMarkedQuad (el, edgenumber, mq);
                mquads.Append (mq);
              }

            if(mesh.GetDimension() == 3)
              {
                MarkedIdentification mi;
                for(int j=0; j<idmaps.Size(); j++)
                  if(BTDefineMarkedId(el, edgenumber, *idmaps[j], mi))
                    mids.Append(mi);
              }
          }
        if(mesh.GetDimension() == 2)
          {
            /*
            for (SegmentIndex j=0; j<mesh.GetNSeg(); j++)
              {
                auto seg = mesh[j];
            */
            for (const Segment & seg : mesh.LineSegments())
              {
                for (auto map : idmaps)
                  {
                    if (seg[0].IsValid() && seg[1].IsValid() && (*map)[seg[0]].IsValid() && (*map)[seg[1]].IsValid())
                      {
                        MarkedIdentification mi;
                        mi.np = 2;
                        mi.pnums[0] = seg[0];
                        mi.pnums[1] = seg[1];
                        mi.pnums[2] = (*map)[seg[0]];
                        mi.pnums[3] = (*map)[seg[1]];
                        auto min1 = mi.pnums[0] < mi.pnums[1] ? mi.pnums[0] : mi.pnums[1];
                        auto min2 = mi.pnums[2] < mi.pnums[3] ? mi.pnums[2] : mi.pnums[3];
                        if (min1 > min2)
                          continue;
                        mi.marked = 0;
                        mi.markededge = 0;
                        mi.incorder = 0;
                        mids.Append(mi);
                      }
                  }
              }
          }
      }
        



    mesh.mlparentelement.SetSize(ne);
    // for (int i = 1; i <= ne; i++)
    // mesh.mlparentelement.Elem(i) = 0;
    mesh.mlparentelement = ElementIndex::INVALID;
    
    mesh.mlparentsurfaceelement.SetSize(nse);
    // for (int i = 1; i <= nse; i++)
    // mesh.mlparentsurfaceelement.Elem(i) = 0;
    mesh.mlparentsurfaceelement = SurfaceElementIndex::INVALID;    
  
    if (printmessage_importance>0)
    {
      ostringstream str1,str2;
      str1 << "copied " << mtets.Size() << " tets, " << mprisms.Size() << " prisms";
      str2 << "       " << mtris.Size() << " trigs, " << mquads.Size() << " quads";

      PrintMessage(4,str1.str());
      PrintMessage(4,str2.str());
    }
  }


  /*
  void UpdateEdgeMarks2(Mesh & mesh,
                        const Array< Array<int,PointIndex::BASE>* > & idmaps)
  {
    Array< Array<MarkedTet>*,PointIndex::BASE > mtets_old(mesh.GetNP());
    Array< Array<MarkedPrism>*,PointIndex::BASE > mprisms_old(mesh.GetNP());
    Array< Array<MarkedIdentification>*,PointIndex::BASE > mids_old(mesh.GetNP());
    Array< Array<MarkedTri>*,PointIndex::BASE > mtris_old(mesh.GetNP());
    Array< Array<MarkedQuad>*,PointIndex::BASE > mquads_old(mesh.GetNP());

    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      mtets_old[i] = new Array<MarkedTet>;
    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      mprisms_old[i] = new Array<MarkedPrism>;
    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      mids_old[i] = new Array<MarkedIdentification>;
    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      mtris_old[i] = new Array<MarkedTri>;
    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      mquads_old[i] = new Array<MarkedQuad>;

    for(int i=0; i<mtets.Size(); i++)
      mtets_old[mtets[i].pnums[0]]->Append(mtets[i]);
    for(int i=0; i<mprisms.Size(); i++)
      mprisms_old[mprisms[i].pnums[0]]->Append(mprisms[i]);
    for(int i=0; i<mids.Size(); i++)
      mids_old[mids[i].pnums[0]]->Append(mids[i]);
    for(int i=0; i<mtris.Size(); i++)
      {
        (*testout) << "i " << i << endl;
        (*testout) << "mtris[i] " << mtris[i].pnums[0] << " " << mtris[i].pnums[1] << " " << mtris[i].pnums[2] << endl; 
        mtris_old[mtris[i].pnums[0]]->Append(mtris[i]);
      }
    for(int i=0; i<mquads.Size(); i++)
      mquads_old[mquads[i].pnums[0]]->Append(mquads[i]);

   
    
    int np = mesh.GetNP();
    int ne = mesh.GetNE();
    int nse = mesh.GetNSE();
    int i, j, k, l, m;


//       if (mtets.Size() + mprisms.Size() == mesh.GetNE())
//       return;

    

    mtets.SetSize(0);
    mprisms.SetSize(0);
    mids.SetSize(0);
    mtris.SetSize(0);
    mquads.SetSize(0);


    ClosedHashTable<SortedPointIndices<2>, int> shortedges(128);
    for (i = 1; i <= ne; i++)
      {
        const Element & el = mesh.VolumeElement(i);
        if (el.GetType() == PRISM ||
            el.GetType() == PRISM12)
          {
            for (j = 1; j <= 3; j++)
              {
                IVec<2> se(el.PNum(j), el[j+2]);
                se.Sort();
                shortedges.Set (se, 1);
              }
          }
      }



    // INDEX_2_HASHTABLE<int> edgenumber(np);
    INDEX_2_CLOSED_HASHTABLE<int> edgenumber(9*ne+4*nse);  

    BTSortEdges (mesh, idmaps, edgenumber);


    for (i = 1; i <= ne; i++)
      {
        const Element & el = mesh.VolumeElement(i);
          
        switch (el.GetType())
          {
          case TET:
          case TET10:
            {
              // if tet has short edge, it is handled as degenerated prism

              int foundse = 0;
              for (j = 1; j <= 3; j++)
                for (k = j+1; k <= 4; k++)
                  {
                    IVec<2> se(el.PNum(j), el.PNum(k));
                    se.Sort();
                    if (shortedges.Used (se))
                      {
//                    cout << "tet converted to prism" << endl;

                        foundse = 1;
                        int p3 = 1;
                        while (p3 == j || p3 == k)
                          p3++;
                        int p4 = 10 - j - k - p3;

                        // even permutation ?
                        int pi[4];
                        pi[0] = j;
                        pi[1] = k;
                        pi[2] = p3;
                        pi[3] = p4;
                        int cnt = 0;
                        for (l = 1; l <= 4; l++)
                          for (m = 0; m < 3; m++)
                            if (pi[m] > pi[m+1])
                              {
                                Swap (pi[m], pi[m+1]);
                                cnt++;
                              }
                        if (cnt % 2)
                          Swap (p3, p4);

                        Element hel = el;
                        hel[0] = el.PNum(j);
                        hel[1] = el.PNum(k);
                        hel[2] = el.PNum(p3);
                        hel[3] = el.PNum(p4);

                        MarkedPrism mp;

                        BTDefineMarkedPrism (hel, edgenumber, mp);
                        mp.matindex = el.GetIndex();
                        mprisms.Append (mp);
                      }
                  }
              if (!foundse)
                {
                  MarkedTet mt;
                  
                  int oldind = -1;
                  for(l = 0; oldind < 0 && l<mtets_old[el[0]]->Size(); l++)
                    if(el[1] == (*mtets_old[el[0]])[l].pnums[1] &&
                       el[2] == (*mtets_old[el[0]])[l].pnums[2] &&
                       el[3] == (*mtets_old[el[0]])[l].pnums[3])
                      oldind = l;

                  if(oldind >= 0)
                    mtets.Append((*mtets_old[el[0]])[oldind]);
                  else
                    {
                      BTDefineMarkedTet (el, edgenumber, mt);
                      mt.matindex = el.GetIndex();
                      mtets.Append (mt);
                    }
                }
              break;
            }
          case PYRAMID:
            {
              // eventually rotate
              MarkedPrism mp;
            
              IVec<2> se(el[0], el[1]);
              se.Sort();
              if (shortedges.Used (se))
                {
                  Element hel = el;
                  hel[0] = el[1];
                  hel[1] = el[2];
                  hel[2] = el[3];
                  hel[3] = el[0];
                  BTDefineMarkedPrism (hel, edgenumber, mp);
                }
              else
                {
                  BTDefineMarkedPrism (el, edgenumber, mp);
                }

              mp.matindex = el.GetIndex();
              mprisms.Append (mp);
              break;
            }
          case PRISM:
          case PRISM12:
            {
              MarkedPrism mp;
              BTDefineMarkedPrism (el, edgenumber, mp);
              mp.matindex = el.GetIndex();
              mprisms.Append (mp);
              break;
            }
          }
      }

    for (i = 1; i <= nse; i++)
      {
        const Element2dRef & el = mesh.SurfaceElement(i);
        if (el.GetType() == TRIG ||
            el.GetType() == TRIG6)
          {
            MarkedTri mt;
            BTDefineMarkedTri (el, edgenumber, mt);
            mtris.Append (mt);
          }
        else
          {
            MarkedQuad mq;
            BTDefineMarkedQuad (el, edgenumber, mq);
            mquads.Append (mq);
          }
        
        MarkedIdentification mi;

        

        for(j=0; j<idmaps.Size(); j++)
          if(BTDefineMarkedId(el, edgenumber, *idmaps[j], mi))
            {
              mids.Append(mi);
                
              int oldind = -1;
              for(l = 0; oldind < 0 && l<mids_old[mi.pnums[0]]->Size(); l++)
                {
                  bool equal = true;
                  for(int m = 1; equal && m < mi.np; m++)
                    equal = (mi.pnums[m] == (*mids_old[el[0]])[l].pnums[m]);
                  if(equal)
                    oldind = l;
                }

              if(oldind >= 0)
                mids.Last() = (*mids_old[mi.pnums[0]])[oldind];
            }

      }



    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      delete mtets_old[i];
    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      delete mprisms_old[i];
    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      delete mids_old[i];
    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      delete mtris_old[i];
    for(int i=PointIndex::BASE; i<mesh.GetNP()+PointIndex::BASE; i++)
      delete mquads_old[i];
  }
*/

  
  void UpdateEdgeMarks (Mesh & mesh,
                        const Array< idmap_type* > & idmaps)
  //const Array < Array<Element>* > & elements_before,
  //const Array < Array<int>* > & markedelts_num,
  //            const Array < Array<Element2d>* > & surfelements_before,
  //            const Array < Array<int>* > & markedsurfelts_num)
  {
    /*
    T_MTETS mtets_old; mtets_old.Copy(mtets);
    T_MPRISMS mprisms_old; mprisms_old.Copy(mprisms);
    T_MIDS mids_old; mids_old.Copy(mids);
    T_MTRIS mtris_old; mtris_old.Copy(mtris);
    T_MQUADS mquads_old; mquads_old.Copy(mquads);
    */

    auto& mtets = *mesh.bisectioninfo.mtets;
    auto& mprisms = *mesh.bisectioninfo.mprisms;
    auto& mids = *mesh.bisectioninfo.mids;
    auto& mtris = *mesh.bisectioninfo.mtris;
    auto& mquads = *mesh.bisectioninfo.mquads;

    T_MTETS mtets_old (mtets);
    T_MPRISMS mprisms_old (mprisms);
    T_MIDS mids_old (mids);
    T_MTRIS mtris_old (mtris);
    T_MQUADS mquads_old (mquads);


    
    mtets.SetSize(0);
    mprisms.SetSize(0);
    mids.SetSize(0);
    mtris.SetSize(0);
    mquads.SetSize(0);

    //int nv = mesh.GetNV();


    // INDEX_2_CLOSED_HASHTABLE<int> edgenumber(9*mesh.GetNE()+4*mesh.GetNSE());
    ClosedHashTable<PointIndices<2>, int> edgenumber;
    
    int maxnum = BTSortEdges (mesh, idmaps, edgenumber);

    // for(int m = 0; m < mtets_old.Size(); m++)
    for (auto mi : mtets_old.Range())
      {
        MarkedTet & mt = mtets_old[mi];

        //(*testout) << "old mt " << mt;
        
        PointIndices<2> edge (mt.pnums[mt.tetedge1],mt.pnums[mt.tetedge2]);
        edge.Sort();
        if(edgenumber.Used(edge))
          {
            int val = edgenumber.Get(edge);
            //(*testout) << "set voledge " << edge << " from " << val;
            if(val <= maxnum)
              {
                val += 2*maxnum;
                edgenumber.Set(edge,val);
              }
            else if(val <= 2*maxnum)
              {
                val += maxnum;
                edgenumber.Set(edge,val);
              }
            //(*testout) << " to " << val << endl;
          }
        
        for(int k=0; k<4; k++)
          for(int i=0; i<3; i++)
            for(int j=i+1; i != k && j<4; j++)
              if(j != k && int(mt.faceedges[k]) == 6-k-i-j)
                {
                  edge[0] = mt.pnums[i];
                  edge[1] = mt.pnums[j];
                  edge.Sort();
                  if(edgenumber.Used(edge))
                    {
                      int val = edgenumber.Get(edge);
                      //(*testout) << "set faceedge " << edge << " from " << val;
                      if(val <= maxnum)
                        {
                          val += maxnum;
                          edgenumber.Set(edge,val);
                        }
                      //(*testout) << " to " << val << endl;
                    }                 
                }
      }

        
    
    /*
    for (auto ei : mesh.VolumeElements().Range())
      {
        const Element & el = mesh[ei];
    */

    for (auto el : mesh.VolumeElements())
      {
        //int pos = elements_before[el[0]]->Pos(el);
        //int elnum = (pos >= 0) ? (*markedelts_num[el[0]])[pos] : -1;
         
        switch (el.GetType())
          {
          case TET:
          case TET10:
            {
              //if(elnum >= 0)
              // {
              //   mtets.Append(mtets_old[elnum]);
              // } 
              //else
              // {
              MarkedTet mt;
              BTDefineMarkedTet (el, edgenumber, mt);
              mt.matindex = el.GetIndex();
              
              mtets.Append (mt);
            
              //(*testout) << "mtet " << mtets.Last() << endl;
              break;
            }
          case PYRAMID:
            {
              cerr << "Refinement :: UpdateEdgeMarks not yet implemented for pyramids"
                   << endl;
              break;
            }
            
          case PRISM:
          case PRISM12:
            {
              cerr << "Refinement :: UpdateEdgeMarks not yet implemented for prisms"
                   << endl;
              break;
            }
          default:
            throw NgException("Bisect, element type not handled in switch, 6");
          }
        
      }
    
    /*
    for (const Element2dRef & el : mesh.SurfaceElements())
       {
    */

    for (const Element2dRef & el : mesh.SurfaceElements())
      {
         /*
         for(int k=0; k<3; k++)
           auxind3[k] = el[k];

         auxind3.Sort();
         
         int pos = oldfaces[auxind3[0]]->Pos(auxind3);
         if(pos < 0)
           cout << "UIUIUI" << endl;
         */      
         
         switch (el.GetType())
           {
           case TRIG:
           case TRIG6:
             {
               MarkedTri mt;
               BTDefineMarkedTri (el, edgenumber, mt);
               mtris.Append (mt);
               break;
             }
             
           case QUAD:
           case QUAD6:
             {
               MarkedQuad mt;
               BTDefineMarkedQuad (el, edgenumber, mt);
               mquads.Append (mt);
               break;
             }
           default:
             throw NgException("Bisect, element type not handled in switch, 5");
           }

         
        MarkedIdentification mi;
        for(int j=0; j<idmaps.Size(); j++)
          if(BTDefineMarkedId(el, edgenumber, *idmaps[j], mi))
            mids.Append(mi);


         /*
         int pos = surfelements_before[el[0]]->Pos(el);
         int elnum = (pos >= 0) ? (*markedsurfelts_num[el[0]])[pos] : -1;
         
         
         switch (el.GetType())
           {
           case TRIG:
           case TRIG6:
             {
               if(elnum >= 0)
                 mtris.Append(mtris_old[elnum]);
               else
                 {
                   MarkedTri mt;
                   BTDefineMarkedTri (el, edgenumber, mt);
                   mtris.Append (mt);
                   (*testout) << "(new) ";
                 }
               (*testout) << "mtri " << mtris.Last();
               break;
             }
             
           case QUAD:
           case QUAD6:
             {
               if(elnum >= 0)
                 mquads.Append(mquads_old[elnum]);
               else
                 {
                   MarkedQuad mt;
                   BTDefineMarkedQuad (el, edgenumber, mt);
                   mquads.Append (mt);
                 }
               break;
             }
           }
         */
       }
     
     /*
     for(int i=0; i<oldfaces.Size(); i++)
       {
         delete oldfaces[i];
         delete oldmarkededges[i];
       }
     */
     
  }
                                      



  void Refinement :: Bisect (Mesh & mesh, 
                             BisectionOptions & opt,
                             Array<double, ElementIndex> * quality_loss) const
  {
    PrintMessage(1,"Mesh bisection");
    PushStatus("Mesh bisection");

    auto& mtets = *mesh.bisectioninfo.mtets;
    auto& mprisms = *mesh.bisectioninfo.mprisms;
    auto& mids = *mesh.bisectioninfo.mids;
    auto& mtris = *mesh.bisectioninfo.mtris;
    auto& mquads = *mesh.bisectioninfo.mquads;

    static Timer timer("Bisect");
    static Timer timer1("Bisect 1");
    static Timer timer1a("Bisect 1a");
    static Timer timer1b("Bisect 1b");
    static Timer timer2("Bisect 2");
    static Timer timer2a("Bisect 2a");
    static Timer timer2b("Bisect 2b");
    // static Timer timer2c("Bisect 2c");
    static Timer timer3("Bisect 3");
    static Timer timer3a("Bisect 3a");
    static Timer timer3b("Bisect 3b");
    static Timer timer_bisecttet("Bisect tets");
    static Timer timer_bisecttrig("Bisect trigs");
    static Timer timer_bisectsegms("Bisect segms");

    
    RegionTimer reg1 (timer);

    static Timer t_bisect("Bisect"); t_bisect.Start();
    
    timer1.Start();
    timer1a.Start();
    Timer localizetimer("localize edgepoints");
    localizetimer.Start();
    LocalizeEdgePoints(mesh);
    localizetimer.Stop();


    Array< idmap_type* > idmaps;
    for(int i=1; i<=mesh.GetIdentifications().GetMaxNr(); i++)
      {
        if(mesh.GetIdentifications().GetType(i) == Identifications::PERIODIC)
          {
            idmaps.Append(new idmap_type);
            mesh.GetIdentifications().GetMap(i,*idmaps.Last(),true);
          }
      }

    
    string refelementinfofileread = "";
    string refelementinfofilewrite = "";

    if(opt.refinementfilename)
      {
        ifstream inf(opt.refinementfilename);
        string st;
        inf >> st;
        if(st == "refinementinfo")
          {
            while(inf)
              {
                while(inf && st != "markedelementsfile")
                  inf >> st;
                
                if(inf)
                  inf >> st;
                
                if(st == "read" && inf)
                  ReadEnclString(inf,refelementinfofileread,'\"');
                else if(st == "write" && inf)
                  ReadEnclString(inf,refelementinfofilewrite,'\"');
              }
          }
        inf.close();
      }
        
    mesh.ComputeNVertices();

    // if (mesh.mglevels == 1 || idmaps.Size() > 0)
    if (mesh.level_nv.Size() == 0)  // || idmaps.Size()  ????
      {
        BisectTetsCopyMesh(mesh, NULL, opt, idmaps, refelementinfofileread);
        mesh.level_nv.Append (mesh.GetNV());
      }

    int np = mesh.GetNV();
    mesh.SetNP(np);


    mesh.UpdateParallelTopology();




    
    // int ne = mesh.GetNE();
    // int nse = mesh.GetNSE();
    // int i, j, l;

    // int initnp = np;
    //  int maxsteps = 3;

    // mesh.mglevels++;

    /*
      if (opt.refinementfilename || opt.usemarkedelements)
      maxsteps = 3;
    */


    if (opt.refine_p)   
      {
        // int ne = mesh.GetNE();
        int nse = mesh.GetNSE();
        int ox,oy,oz; 
        // for (ElementIndex ei = 0; ei < ne; ei++)
        for (auto ei : mesh.VolumeElements().Range())
          if (mesh[ei].TestRefinementFlag())
            {
              mesh.GetOrder(ei, ox,oy,oz);
              mesh.SetOrder(ei, ox+1,oy+1,oz+1);
              if (mesh[ei].TestStrongRefinementFlag())
                mesh.SetOrder(ei, ox+2,oy+2,oz+2);
            }
        for (SurfaceElementIndex sei : T_Range<SurfaceElementIndex>(nse))
          if (mesh[sei].TestRefinementFlag())
            {
              mesh.GetOrder(sei, ox,oy);
              mesh.SetOrder(sei, ox+1,oy+1);
              if (mesh[sei].TestStrongRefinementFlag())
                mesh.SetOrder(sei, ox+2,oy+2);
            }

#ifndef SABINE //Nachbarelemente mit ordx,ordy,ordz 
        
        // Array<int,PointIndex::BASE> v_order (mesh.GetNP());
          Array<int,PointIndex> v_order (mesh.GetNP());
          v_order = 0;

          // for (ElementIndex ei = 0; ei < ne; ei++)
          for (auto ei : mesh.VolumeElements().Range())
            for (int j = 0; j < mesh[ei].GetNP(); j++)
              if (mesh.GetOrder(ei) > v_order[mesh[ei][j]])
                v_order[mesh[ei][j]] = mesh.GetOrder(ei);

          for (SurfaceElementIndex sei : T_Range<SurfaceElementIndex>(nse))
            for (int j = 0; j < mesh[sei].GetNP(); j++)
              if (mesh.GetOrder(sei) > v_order[mesh[sei][j]])
                v_order[mesh[sei][j]] = mesh.GetOrder(sei);

          // for (ElementIndex ei = 0; ei < ne; ei++)
          for (auto ei : mesh.VolumeElements().Range())          
            for (int j = 0; j < mesh[ei].GetNP(); j++)
              if (mesh.GetOrder(ei) < v_order[mesh[ei][j]]-1)
                mesh.SetOrder(ei, v_order[mesh[ei][j]]-1);

          for (SurfaceElementIndex sei : T_Range<SurfaceElementIndex>(nse))
            for (int j = 0; j < mesh[sei].GetNP(); j++)
              if (mesh.GetOrder(sei) < v_order[mesh[sei][j]]-1)
                mesh.SetOrder(sei, v_order[mesh[sei][j]]-1);
          
#endif
          
          PopStatus();
          return;
      }



    // INDEX_2_HASHTABLE<int> cutedges(10 + 5 * (mtets.Size()+mprisms.Size()+mtris.Size()+mquads.Size()));
    // INDEX_2_CLOSED_HASHTABLE<PointIndex> cutedges(10 + 9 * (mtets.Size()+mprisms.Size()+mtris.Size()+mquads.Size()));
    // ClosedHashTable<IVec<2>, PointIndex> cutedges(10 + 9 * (mtets.Size()+mprisms.Size()+mtris.Size()+mquads.Size()));
    ClosedHashTable<SortedPointIndices<2>, PointIndex> cutedges(10 + 9 * (mtets.Size()+mprisms.Size()+mtris.Size()+mquads.Size()));
    PointIndex first_newp = mesh.Points().Range().Next();

    bool noprojection = false;
    timer1a.Stop();
    
    for (int l = 0; l < 1; l++)
      {
        int marked = 0;
        if (opt.refinementfilename)
          {
            ifstream inf(opt.refinementfilename);
            PrintMessage(3,"load refinementinfo from file ",opt.refinementfilename);

            string st;
            inf >> st;
            if(st == "refinementinfo")
              // new version
              {
                /*
                for(int i=1; i<=mtets.Size(); i++)
                  mtets[i-1].marked = 0;
                */
                for(auto ei : mtets.Range())
                  mtets[ei].marked = 0;
                for(int i=1; i<=mprisms.Size(); i++)
                  mprisms[i-1].marked = 0;
                for(int i=1; i<=mtris.Size(); i++)
                  mtris[i-1].marked = 0;
                for(int i=1; i<=mquads.Size(); i++)
                  mquads[i-1].marked = 0;
                for(int i=1; i<=mprisms.Size(); i++)
                  mids[i-1].marked = 0;

                inf >> st;
                while(inf)
                  {
                    if(st[0] == '#')
                      {
                        inf.ignore(10000,'\n');
                        inf >> st;
                      }
                    else if(st == "markedelementsfile")
                      {
                        inf >> st;
                        ReadEnclString(inf,st,'\"');
                        inf >> st;
                      }
                    else if(st == "noprojection")
                      {
                        noprojection = true;
                        inf >> st;
                      }
                    else if(st == "refine")
                      {
                        inf >> st;
                        if(st == "elements")
                          {
                            inf >> st;
                            bool isint = true;
                                for(string::size_type ii=0; isint && ii<st.size(); ii++)
                              isint = (isdigit(st[ii]) != 0);
                            
                            while(inf && isint)
                              {
                                // mtets[atoi(st.c_str())-1].marked = 3;
                                mtets[IndexBASE<ElementIndex>()+(atoi(st.c_str())-1)].marked = 3;
                                marked = 1;

                                inf >> st;
                                isint = true;
                                for(string::size_type ii=0; isint && ii<st.size(); ii++)
                                  isint = (isdigit(st[ii]) != 0);
                              }
                          }
                        else if(st == "orthobrick")
                          {
                            double bounds[6];
                            for(int i=0; i<6; i++)
                              inf >> bounds[i];
                            
                            int cnt = 0;

                            // for(ElementIndex ei = 0; ei < mesh.GetNE(); ei++)
                            for (auto ei : mesh.VolumeElements().Range())
                              {
                                auto el = mesh[ei];
                                
                                //
                                Point<3> center(0,0,0);
                                for(int i=0; i<el.GetNP(); i++)
                                  {
                                    const MeshPoint & point = mesh[el[i]];
                                    center(0) += point(0);
                                    center(1) += point(1);
                                    center(2) += point(2);
                                  }
                                for(int i=0; i<3; i++)
                                  center(i) *= 1./double(el.GetNP());
                                if(bounds[0] <= center(0) && center(0) <= bounds[3] &&
                                   bounds[1] <= center(1) && center(1) <= bounds[4] &&
                                   bounds[2] <= center(2) && center(2) <= bounds[5])
                                  {
                                    mtets[ei].marked = 3;
                                    cnt++;
                                  }
                                
                                  
//                              bool contained = false;
//                              for(int i=0; !contained && i<el.GetNP(); i++)
//                                {
//                                  const MeshPoint & point = mesh[el[i]];
//                                  contained = (bounds[0] <= point.X() && point.X() <= bounds[3] &&
//                                               bounds[1] <= point.Y() && point.Y() <= bounds[4] &&
//                                               bounds[2] <= point.Z() && point.Z() <= bounds[5]);
//                                }
//                              if(contained)
//                                {
//                                  mtets[ei].marked = 3;
//                                  cnt++;
//                                }
                              }


                            ostringstream strstr;
                            strstr.precision(2);
                            strstr << "marked " << float(cnt)/float(mesh.GetNE())*100. 
#ifdef WIN32
                                   << "%%"
#else
                                   << "%"
#endif
                                   <<" of the elements";
                            PrintMessage(4,strstr.str());

                            if(cnt > 0)
                              marked = 1;


                            inf >> st;
                          }
                        else
                          {
                            throw NgException("something wrong with refinementinfo file");
                          }
                      }
                  }             
              }
            else
              {
                inf.close();
                inf.open(opt.refinementfilename);

                char ch;
                // for (int i = 1; i <= mtets.Size(); i++)
                for (auto ei : mtets.Range())
                  {
                    inf >> ch;
                    if(!inf)
                      throw NgException("something wrong with refinementinfo file (old format)");
                    mtets[ei].marked = (ch == '1');
                  }
                marked = 1;
              }
            inf.close();
          }

        else if (opt.usemarkedelements)
          {
            int cntm = 0;

            // all in one !
            if (mprisms.Size())
              {
                ElementIndex cnttet = IndexBASE<ElementIndex>();
                int cntprism = 0;
                // for (int i = 1; i <= mesh.GetNE(); i++)
                for (auto ei : mesh.VolumeElements().Range())
                  {
                    if (mesh.VolumeElement(ei).GetType() == TET ||
                        mesh.VolumeElement(ei).GetType() == TET10)
                      {
                        mtets[cnttet].marked =
                          (opt.onlyonce ? 1 : 3) * mesh.VolumeElement(ei).TestRefinementFlag();
                        if (mtets[cnttet].marked)
                          cntm++;
                        cnttet++;
                      }
                    else
                      {
                        cntprism++;
                        mprisms[cntprism-1].marked =
                          (opt.onlyonce ? 1 : 2) * mesh.VolumeElement(ei).TestRefinementFlag();
                        if (mprisms[cntprism-1].marked)
                          cntm++;
                      }

                  }
              }
            else
              // for (int i = 1; i <= mtets.Size(); i++)
              for (auto ei : mtets.Range())
                {
                  mtets[ei].marked =
                    (opt.onlyonce ? 1 : 3) * mesh.VolumeElement(ei).TestRefinementFlag();
                  if (mtets[ei].marked)
                    cntm++;
                }

            // (*testout) << "mtets = " << mtets << endl;

            /*
              for (i = 1; i <= mtris.Size(); i++)
              mtris.Elem(i).marked = 0;
              for (i = 1; i <= mquads.Size(); i++)
              mquads.Elem(i).marked = 0;
            */

            if (printmessage_importance>0)
              {
                ostringstream str;
                str << "marked elements: " << cntm;
                PrintMessage(4,str.str());
              }

            int cnttrig = 0;
            int cntquad = 0;
            // for (int i = 1; i <= mesh.GetNSE(); i++)
            for (auto el : mesh.SurfaceElements())
              {
                if (el.GetType() == TRIG ||
                    el.GetType() == TRIG6)
                  {
                    cnttrig++;
                    mtris[cnttrig-1].marked =
                      el.TestRefinementFlag() ? (opt.onlyonce ? 1 : 2) : 0;
                    // mtris.Elem(cnttrig).marked = 0;
                    if (mtris[cnttrig-1].marked)
                      cntm++;
                  }
                else
                  {
                    cntquad++;
                    // 2d: marked=2, 3d prisms: marked=1
                    mquads[cntquad-1].marked =
                        el.TestRefinementFlag() ? 4-mesh.GetDimension() : 0 ;
                    // mquads.Elem(cntquad).marked = 0;
                    if (mquads[cntquad-1].marked)
                      cntm++;
                  }
              }

              if (printmessage_importance>0)
                {
                  ostringstream str;
                  str << "with surface-elements: " << cntm;
                  PrintMessage(4,str.str());
                }

            // he/sz: das wird oben schon richtig gemacht.
            // hier sind die quads vergessen!
            /*
            if (mesh.GetDimension() == 2)
              {
                cntm = 0;
                for (i = 1; i <= mtris.Size(); i++)
                  {
                    mtris.Elem(i).marked =
                      2 * mesh.SurfaceElement(i).TestRefinementFlag();
                    //            mtris.Elem(i).marked = 2;
                    if (mtris.Elem(i).marked)
                      cntm++;
                  }

                if (!cntm)
                  {
                    for (i = 1; i <= mtris.Size(); i++)
                      {
                        mtris.Elem(i).marked = 2;
                        cntm++;
                      }
                  }
                cout << "trigs: " << mtris.Size() << " ";
                cout << "marked: " << cntm << endl;
              }
            */ 
            
            marked = (cntm > 0);
          }
        else
          {
            marked = BTMarkTets (mtets, mprisms, mesh);
          }

        if (!marked) break;
        

        //(*testout) << "mtets " << mtets << endl;

        if (opt.refine_p)
          {
            PrintMessage(3,"refine p");

            for (auto ei : mtets.Range())
              mtets[ei].incorder = mtets[ei].marked ? 1 : 0;

            for (auto ei : mtets.Range())              
              if (mtets[ei].incorder)
                mtets[ei].marked = 0;


            for (int i = 1; i <= mprisms.Size(); i++)
              mprisms[i-1].incorder = mprisms[i-1].marked ? 1 : 0;

            for (int i = 1; i <= mprisms.Size(); i++)
              if (mprisms[i-1].incorder)
                mprisms[i-1].marked = 0;


            for (int i = 1; i <= mtris.Size(); i++)
              mtris[i-1].incorder = mtris[i-1].marked ? 1 : 0;

            for (int i = 1; i <= mtris.Size(); i++)
              {
                if (mtris[i-1].incorder)
                  mtris[i-1].marked = 0;
              }
          }

        if (opt.refine_hp)
          {
            PrintMessage(3,"refine hp");
            TBitArray<PointIndex> singv(np);
            singv.Clear();

            if (mesh.GetDimension() == 3)
              {
                for (auto & seg : mesh.LineSegments())
                  {
                    singv.SetBit (seg[0]);
                    singv.SetBit (seg[1]);
                  }
                /*
                  for ( i=1; i<= mesh.GetNSE(); i++)
                  {
                  const Element2dRef & sel = mesh.SurfaceElement(i);
                  for(int j=1; j<=sel.GetNP(); j++)
                  singv.Set(sel.PNum(j));
                  }
                */
              }
            else
              {
                // vertices with 2 different bnds
                Array<int,PointIndex> bndind(np);
                bndind = 0;
                for (auto & seg : mesh.LineSegments())
                  {
                    int ednr = mesh.GetEdgeDescriptor(seg.GetIndex()).EdgeNr();
                    for (int j = 0; j < 2; j++)
                      {
                        PointIndex pi = (j == 0) ? seg[0] : seg[1];
                        if (bndind[pi] == 0)
                          bndind[pi] = ednr;
                        else if (bndind[pi] != ednr)
                          singv.SetBit (pi);
                      }
                  }
              }



            // for (int i = 1; i <= mtets.Size(); i++)
            for (auto ei : mtets.Range())
              mtets[ei].incorder = 1;
            // for (int i = 1; i <= mtets.Size(); i++)
            for (auto ei : mtets.Range())              
              {
                if (!mtets[ei].marked)
                  mtets[ei].incorder = 0;
                for (int j = 0; j < 4; j++)
                  if (singv.Test (mtets[ei].pnums[j]))
                    mtets[ei].incorder = 0;
              }
            // for (int i = 1; i <= mtets.Size(); i++)
            for (auto ei : mtets.Range())
              if (mtets[ei].incorder)
                mtets[ei].marked = 0;


            for (int i = 1; i <= mprisms.Size(); i++)
              mprisms[i-1].incorder = 1;
            for (int i = 1; i <= mprisms.Size(); i++)
              {
                if (!mprisms[i-1].marked)
                  mprisms[i-1].incorder = 0;
                for (int j = 0; j < 6; j++)
                  if (singv.Test (mprisms[i-1].pnums[j]))
                    mprisms[i-1].incorder = 0;
              }
            for (int i = 1; i <= mprisms.Size(); i++)
              if (mprisms[i-1].incorder)
                mprisms[i-1].marked = 0;


            for (int i = 1; i <= mtris.Size(); i++)
              mtris[i-1].incorder = 1;
            for (int i = 1; i <= mtris.Size(); i++)
              {
                if (!mtris[i-1].marked)
                  mtris[i-1].incorder = 0;
                for (int j = 0; j < 3; j++)
                  if (singv.Test (mtris[i-1].pnums[j]))
                    mtris[i-1].incorder = 0;
              }
            for (int i = 1; i <= mtris.Size(); i++)
              {
                if (mtris[i-1].incorder)
                  mtris[i-1].marked = 0;
              }
          }



        int hangingvol, hangingsurf, hangingedge;

        //cout << "write?" << endl;
        //string yn;
        //cin >> yn;
        
    
        (*testout) << "refine volume elements" << endl;
        do
          {
            // refine volume elements
            timer_bisecttet.Start();
            static Timer t_bisecttet("bisecttet"); t_bisecttet.Start();
            size_t nel = mtets.Size();
            // for (size_t i = 0; i < nel; i++)
            for (auto ei : ngcore::T_Range<ElementIndex>(nel))
              if (mtets[ei].marked)
                {
                  MarkedTet oldtet = mtets[ei];
                  
                  SortedPointIndices<2> edge(oldtet.pnums[oldtet.tetedge1],
                                             oldtet.pnums[oldtet.tetedge2]);

                  PointIndex newp;
                  if (auto optnewp = cutedges.GetIfUsed(edge))
                    {
                      newp = *optnewp;
                    }
                  else
                    {
                      Point<3> npt = Center (mesh[edge[0]], mesh[edge[1]]);
                      newp = mesh.AddPoint (npt);
                      cutedges.Set (edge, newp);
                    }

                  MarkedTet newtet1, newtet2;
                  BTBisectTet (oldtet, newp, newtet1, newtet2);

                  mtets[ei] = newtet1;
                  mtets.Append (newtet2);
                  mesh.mlparentelement.Append (ei);
                }
            timer_bisecttet.Stop();
            t_bisecttet.Stop();            
            int npr = mprisms.Size();
            for (int i = 1; i <= npr; i++)
              if (mprisms[i-1].marked)
                {
                  MarkedPrism oldprism;
                  MarkedPrism newprism1, newprism2;
                  PointIndex newp1, newp2;

                  oldprism = mprisms[i-1];
                  int pi1 = 0;
                  if (pi1 == oldprism.markededge)
                    pi1++;
                  int pi2 = 3-pi1-oldprism.markededge;
                  
                  SortedPointIndices<2> edge1(oldprism.pnums[pi1],
                                              oldprism.pnums[pi2]);
                  SortedPointIndices<2> edge2(oldprism.pnums[pi1+3],
                                              oldprism.pnums[pi2+3]);

                  if (cutedges.Used (edge1))
                    newp1 = cutedges.Get(edge1);
                  else
                    {
                      Point<3> npt = Center (mesh[edge1[0]], mesh[edge1[1]]);
                      newp1 = mesh.AddPoint (npt);
                      cutedges.Set (edge1, newp1);
                    }
                  if (cutedges.Used (edge2))
                    newp2 = cutedges.Get(edge2);
                  else
                    {
                      Point<3> npt = Center (mesh[edge2[0]], mesh[edge2[1]]);
                      newp2 = mesh.AddPoint (npt);
                      cutedges.Set (edge2, newp2);
                    }
                

                  BTBisectPrism (oldprism, newp1, newp2, newprism1, newprism2);
                  //if(yn == "y")
                  //  (*testout) << "bisected prism " << oldprism << "and got " << newprism1 << "and " << newprism2 << endl;
                  mprisms[i-1] = newprism1;
                  mprisms.Append (newprism2);
                }

            int nid = mids.Size();
            for (int i = 1; i <= nid; i++)
              if (mids[i-1].marked)
                {
                  MarkedIdentification oldid,newid1,newid2;
                  Array<PointIndex> newp;

                  oldid = mids[i-1];
                  
                  Array<PointIndices<2>> edges;
                  edges.Append( PointIndices<2> (
                      oldid.pnums[oldid.markededge],
                      oldid.pnums[(oldid.markededge+1)%oldid.np] ) );
                  edges.Append( PointIndices<2> (
                      oldid.pnums[oldid.markededge + oldid.np],
                      oldid.pnums[(oldid.markededge+1)%oldid.np + oldid.np] ) );
                  
                  if(oldid.np == 4)
                    {
                      edges.Append( PointIndices<2> (
                          oldid.pnums[(oldid.markededge+2)%oldid.np],
                          oldid.pnums[(oldid.markededge+3)%oldid.np]) );
                      edges.Append( PointIndices<2> (
                          oldid.pnums[(oldid.markededge+2)%oldid.np + oldid.np],
                          oldid.pnums[(oldid.markededge+3)%oldid.np + oldid.np] ) );
                    }
                  for (int j = 0; j < edges.Size(); j++)
                    {
                      edges[j].Sort();

                      if(cutedges.Used(edges[j]))
                        newp.Append(cutedges.Get(edges[j]));
                      else
                        {
                          Point<3> npt = Center (mesh.Point (edges[j][0]),
                                                mesh.Point (edges[j][1]));
                          newp.Append(mesh.AddPoint(npt));
                          cutedges.Set(edges[j],newp[j]);
                        }                        
                    }
                  
                  BTBisectIdentification(oldid,newp,newid1,newid2);
                  mids[i-1] = newid1;
                  mids.Append(newid2);            
                }

            
            //IdentifyCutEdges(mesh, cutedges);
            
            static Timer t_mark_elements("mark elements"); t_mark_elements.Start();

            hangingvol = 
              MarkHangingTets (mtets, cutedges) +
              MarkHangingPrisms (mprisms, cutedges) +
              MarkHangingIdentifications (mids, cutedges);

            t_mark_elements.Stop();

            size_t nsel = mtris.Size();
            timer_bisecttrig.Start();
            static Timer t_bisect_trigs("Bisect trigs"); t_bisect_trigs.Start();            
            for (size_t i = 0; i < nsel; i++)
              if (mtris[i].marked)
                {
                  MarkedTri newtri1, newtri2;
                  PointIndex newp;
                
                  MarkedTri oldtri = mtris[i];
                  PointIndex oldpi1 = oldtri.pnums[(oldtri.markededge+1)%3];
                  PointIndex oldpi2 = oldtri.pnums[(oldtri.markededge+2)%3];
                  PointIndices<2> edge(oldpi1, oldpi2);
                  edge.Sort();

                  int si = mesh.GetFaceDescriptor (oldtri.surfid).SurfNr();
                  PointGeomInfo npgi;
                  PointGeomInfo gi1 = oldtri.pgeominfo[(oldtri.markededge+1)%3];
                  PointGeomInfo gi2 = oldtri.pgeominfo[(oldtri.markededge+2)%3];

                  if (cutedges.Used (edge))
                    {
                      newp = cutedges.Get(edge);
                      if (si > 0 && si <= geo.GetNFaces())
                        geo.GetFace(si-1).AlignGeomInfo (gi1, gi2);
                      npgi.u = 0.5*(gi1.u + gi2.u);
                      npgi.v = 0.5*(gi1.v + gi2.v);
                      geo.ProjectPointGI (si, mesh[newp], npgi);
                    }
                  else
                    {
                      Point<3> npt = Center (mesh.Point (edge[0]),
                                             mesh.Point (edge[1]));
                      newp = mesh.AddPoint (npt);
                      cutedges.Set (edge, newp);
                      geo.PointBetween (mesh.Point (oldpi1), mesh.Point (oldpi2),
                                      0.5, si, gi1, gi2, mesh.Point (newp), npgi);
                    }
                
                  BTBisectTri (oldtri, newp, npgi, newtri1, newtri2);
                
                  mtris[i] = newtri1;
                  mtris.Append (newtri2);
                  mesh.mlparentsurfaceelement.Append (SurfaceElementIndex::FromNr0(i));
                }

            timer_bisecttrig.Stop();
            t_bisect_trigs.Stop();                        
            
            int nquad = mquads.Size();
            for (int i = 1; i <= nquad; i++)
              if (mquads[i-1].marked)
                {
                  MarkedQuad oldquad;
                  MarkedQuad newquad1, newquad2;
                  PointIndex newp1, newp2;
                
                  oldquad = mquads[i-1];
                  /*
                  IVec<2> edge1(oldquad.pnums[0],
                                oldquad.pnums[1]);
                  IVec<2> edge2(oldquad.pnums[2],
                                oldquad.pnums[3]);
                  */
                  PointIndices<2> edge1, edge2;
                  PointGeomInfo pgi11, pgi12, pgi21, pgi22;
                  if (oldquad.markededge==0 || oldquad.markededge==2)
                  {
                    edge1[0] = oldquad.pnums[0]; pgi11=oldquad.pgeominfo[0];
                    edge1[1] = oldquad.pnums[1]; pgi12=oldquad.pgeominfo[1];
                    edge2[0] = oldquad.pnums[2]; pgi21=oldquad.pgeominfo[2];
                    edge2[1] = oldquad.pnums[3]; pgi22=oldquad.pgeominfo[3];
                  }
                  else // 3 || 1
                  {
                    edge1[0] = oldquad.pnums[0]; pgi11=oldquad.pgeominfo[0];
                    edge1[1] = oldquad.pnums[2]; pgi12=oldquad.pgeominfo[2];
                    edge2[0] = oldquad.pnums[1]; pgi21=oldquad.pgeominfo[1];
                    edge2[1] = oldquad.pnums[3]; pgi22=oldquad.pgeominfo[3];
                  }
                  
                  edge1.Sort();
                  edge2.Sort();

                  if (cutedges.Used (edge1))
                    {
                      newp1 = cutedges.Get(edge1);
                    }
                  else
                    {
                      Point<3> np1 = Center (mesh.Point (edge1[0]),
                                             mesh.Point (edge1[1]));
                      newp1 = mesh.AddPoint (np1);
                      cutedges.Set (edge1, newp1);
                    }

                  if (cutedges.Used (edge2))
                    {
                      newp2 = cutedges.Get(edge2);
                    }
                  else
                    {
                      Point<3> np2 = Center (mesh.Point (edge2[0]),
                                             mesh.Point (edge2[1]));
                      newp2 = mesh.AddPoint (np2);
                      cutedges.Set (edge2, newp2);
                    }

                  PointGeomInfo npgi1, npgi2;
                
                  int si = mesh.GetFaceDescriptor (oldquad.surfid).SurfNr();
                  geo.PointBetween(mesh.Point (edge1[0]), mesh.Point (edge1[1]),
                                   0.5, si,
                                   pgi11,
                                   pgi12,
                                   mesh.Point (newp1), npgi1);
                  geo.PointBetween (mesh.Point (edge2[0]), mesh.Point (edge2[1]),
                                    0.5, si,
                                    pgi21,
                                    pgi22,
                                    mesh.Point (newp2), npgi2);

                  BTBisectQuad (oldquad, newp1, npgi1, newp2, npgi2,
                                newquad1, newquad2);
                  
                  mquads[i-1] = newquad1;
                  mquads.Append (newquad2);
                }

            timer1b.Start();
            hangingsurf = 
              MarkHangingTris (mtris, cutedges) +
              MarkHangingQuads (mquads, cutedges);

            hangingedge = mesh.GetDimension() == 3 ? 0 : MarkHangingIdentifications(mids, cutedges);
            timer1b.Stop();
            timer_bisectsegms.Start();
            int nseg = mesh.GetNSeg ();
            for (SegmentIndex i : T_Range<SegmentIndex>(nseg))
              {
                Segment & seg = mesh[i];
                PointIndices<2> edge(seg[0], seg[1]);
                edge.Sort();
                if (cutedges.Used (edge))
                  {
                    hangingedge = 1;
                    Segment nseg1 = seg;
                    Segment nseg2 = seg;
                  
                    PointIndex newpi = cutedges.Get(edge);
                  
                    nseg1[1] = newpi;
                    nseg2[0] = newpi;
                  
                    EdgePointGeomInfo newepgi;
                  
                    geo.PointBetweenEdge(mesh.Point (seg[0]), mesh.Point (seg[1]),
                                         0.5,
                                         mesh.GetEdgeDescriptor(seg.GetIndex()).SurfNr(0),
                                         mesh.GetEdgeDescriptor(seg.GetIndex()).SurfNr(1),
                                         seg.EPGeomInfo(0), seg.EPGeomInfo(1),
                                         mesh.Point (newpi), newepgi, mesh.GetEdgeDescriptor(seg.GetIndex()).EdgeNr());
                    nseg1.EPGeomInfo(1) = newepgi;
                    nseg2.EPGeomInfo(0) = newepgi;
                  
                    mesh[i] = nseg1;
                    mesh.AddSegment (nseg2);
                  }
              }

            timer_bisectsegms.Stop();
          }
        while (hangingvol || hangingsurf || hangingedge);
        
        /*
        if (printmessage_importance>0)
          {
            ostringstream strstr;
            strstr << mtets.Size() << " tets" << endl
                   << mtris.Size() << " trigs" << endl;
            if (mprisms.Size())
              {
                strstr << mprisms.Size() << " prisms" << endl
                       << mquads.Size() << " quads" << endl;
              }
            strstr << mesh.GetNP() << " points";
            PrintMessage(4,strstr.str());
          }
        */
        PrintMessage (4, mtets.Size(), " tets");
        PrintMessage (4, mtris.Size(), " trigs");
        if (mprisms.Size())
          {
            PrintMessage (4, mprisms.Size(), " prisms");
            PrintMessage (4, mquads.Size(), " quads");
          }
        PrintMessage (4, mesh.GetNP(), " points");
      }

    timer1.Stop();

    // number new points which will be periodically or layer identified consecutively,
    // so a consistently periodic mesh stays consistent: new points share a class
    // iff the classes of their parents agree, parents are created first
    if (mesh.GetCommunicator().Size() == 1 && first_newp < mesh.Points().Range().Next())
      {
        Array<PointIndices<2>, PointIndex> parents(mesh.GetNP());
        for (auto [edge, newpi] : cutedges)
          parents[newpi] = edge;
        // periodic classes, and layer classes containing them
        auto classes = [&] (bool layers)
        {
          auto rep = mesh.IdentificationRepresentatives(layers);
          Array<int, PointIndex> cls(mesh.GetNP());
          for (PointIndex pi : mesh.Points().Range())
            cls[pi] = rep[pi] - IndexBASE<PointIndex>();
          std::map<std::tuple<int,int>, int> newcls;
          for (PointIndex pi = first_newp; pi < mesh.Points().Range().Next(); pi++)
            {
              int c0 = cls[parents[pi][0]], c1 = cls[parents[pi][1]];
              auto key = std::make_tuple (min(c0,c1), max(c0,c1));
              cls[pi] = newcls.emplace (key, mesh.GetNP()+newcls.size()).first->second;
            }
          return cls;
        };
        auto cls = classes(false);
        auto clsc = classes(true);
        Array<PointIndex> order;
        for (PointIndex pi = first_newp; pi < mesh.Points().Range().Next(); pi++)
          order.Append (pi);
        QuickSort (order, [&] (PointIndex a, PointIndex b)
                   {
                     return std::make_tuple (clsc[a], cls[a], a) < std::make_tuple (clsc[b], cls[b], b);
                   });

        Array<PointIndex, PointIndex> op2np(mesh.GetNP());
        for (PointIndex pi : mesh.Points().Range())
          op2np[pi] = pi;
        for (auto i : Range(order))
          op2np[order[i]] = first_newp + i;

        Array<MeshPoint> hpoints;
        for (auto pi : order)
          hpoints.Append (mesh[pi]);
        for (auto i : Range(order))
          mesh.Points()[first_newp + i] = hpoints[i];

        for (auto & tet : mtets)
          for (auto & pi : tet.pnums) pi = op2np[pi];
        for (auto & prism : mprisms)
          for (auto & pi : prism.pnums) pi = op2np[pi];
        for (auto & id : mids)
          for (int j = 0; j < 2*id.np; j++) id.pnums[j] = op2np[id.pnums[j]];
        for (auto & trig : mtris)
          for (auto & pi : trig.pnums) pi = op2np[pi];
        for (auto & quad : mquads)
          for (auto & pi : quad.pnums) pi = op2np[pi];
        for (Segment & seg : mesh.LineSegments())
          for (int j = 0; j < seg.GetNP(); j++)
            seg[j] = op2np[seg[j]];
        Array<std::tuple<SortedPointIndices<2>, PointIndex>> cut;
        for (auto [edge, newpi] : cutedges)
          cut.Append ( { edge, newpi } );
        cutedges.DeleteData();
        for (auto [edge, newpi] : cut)
          cutedges.Set (SortedPointIndices<2> (PointIndices<2> (op2np[edge[0]], op2np[edge[1]])), op2np[newpi]);
      }


    // (*testout) << "mtets = " << mtets << endl;

    if (opt.refine_hp)
      {
        //
        Array<int,PointIndex> v_order (mesh.GetNP());
        v_order = 0;
        if (mesh.GetDimension() == 3)
          {
            // for (int i = 1; i <= mtets.Size(); i++)
            for (auto ei : mtets.Range())
              if (mtets[ei].incorder)
                mtets[ei].order++;
      
            // for (int i = 0; i < mtets.Size(); i++)
            for (auto ei : mtets.Range())              
              for (int j = 0; j < 4; j++)
                if (int(mtets[ei].order) > v_order[mtets[ei].pnums[j]])
                  v_order[mtets[ei].pnums[j]] = mtets[ei].order;
            // for (int i = 0; i < mtets.Size(); i++)
            for (auto ei : mtets.Range())                            
              for (int j = 0; j < 4; j++)
                if (int(mtets[ei].order) < v_order[mtets[ei].pnums[j]]-1)
                  mtets[ei].order = v_order[mtets[ei].pnums[j]]-1;
          }
        else
          {
            for (int i = 1; i <= mtris.Size(); i++)
              if (mtris[i-1].incorder)
                {
                  mtris[i-1].order++;
                }

            for (int i = 0; i < mtris.Size(); i++)
              for (int j = 0; j < 3; j++)
                if (int(mtris[i].order) > v_order[mtris[i].pnums[j]])
                  v_order[mtris[i].pnums[j]] = mtris[i].order;
            for (int i = 0; i < mtris.Size(); i++)
              {
                for (int j = 0; j < 3; j++)
                  if (int(mtris[i].order) < v_order[mtris[i].pnums[j]]-1)
                    mtris[i].order = v_order[mtris[i].pnums[j]]-1;
              }
          }
      }

    timer2.Start();

    timer2a.Start();
    
    mtets.SetAllocSize (mtets.Size());
    mprisms.SetAllocSize (mprisms.Size());
    mids.SetAllocSize (mids.Size());
    mtris.SetAllocSize (mtris.Size());
    mquads.SetAllocSize (mquads.Size());
  
    static Timer t_copy_tets("copy tets"); t_copy_tets.Start();
    mesh.ClearVolumeElements();
    mesh.VolumeElements().SetAllocSize (mtets.Size()+mprisms.Size());
    mesh.VolumeElements().SetSize(mtets.Size());
    bool have_orders = false;
    for (auto & tet : mtets) if (tet.order != 1) { have_orders = true; break; }
    if (have_orders) mesh.AllocateHPInfo<ElementIndex>();
    /*
    for (int i = 1; i <= mtets.Size(); i++)
      {
        Element el(TET);
        el.SetIndex (mtets.Get(i).matindex);
        for (int j = 1; j <= 4; j++)
          el.PNum(j) = mtets.Get(i).pnums[j-1];
        el.SetOrder (mtets.Get(i).order);
        auto ei = mesh.AddVolumeElement (el);
        mesh.SetOrder (ei, mprisms[i].order);
      }
    */
    ngcore::ParallelForRange
      (mtets.Range(), [&] (auto myrange)
       {
         for (auto ei : myrange)
          {
            Element el(TET);
            auto & tet = mtets[ei];
            el.SetIndex (tet.matindex);
            for (int j = 0; j < 4; j++)
              el[j] = tet.pnums[j];
            el.NewestVertex() = tet.newest_vertex;
            mesh.SetVolumeElement (ei, el);
            if (have_orders) mesh.SetOrder (ei, tet.order);
          }
       });

    t_copy_tets.Stop();
    
    for (int i = 0; i < mprisms.Size(); i++)
      {
        Element el(PRISM);
        el.SetIndex (mprisms[i].matindex);
        for (int j = 1; j <= 6; j++)
          el.PNum(j) = mprisms[i].pnums[j-1];

        // degenerated prism ?
        static const int map1[] = { 3, 2, 5, 6, 1 };
        static const int map2[] = { 1, 3, 6, 4, 2 };
        static const int map3[] = { 2, 1, 4, 5, 3 };
      

        const int * map = NULL;
        int deg1 = 0, deg2 = 0, deg3 = 0;
        // int deg = 0;
        if (el[0] == el[3]) { map = map1; deg1 = 1; }
        if (el[1] == el[4]) { map = map2; deg2 = 1; }
        if (el[2] == el[5]) { map = map3; deg3 = 1; }
          
        switch (deg1+deg2+deg3)
          {
          case 1:
            {
              for (int j = 1; j <= 5; j++)
                el.PNum(j) = mprisms[i].pnums[map[j-1]-1];
            
              el.SetType (PYRAMID);
              break;
            }
          case 2:
            {
              static const int tetmap1[] = { 1, 2, 3, 4 };
              static const int tetmap2[] = { 2, 3, 1, 5 };
              static const int tetmap3[] = { 3, 1, 2, 6 };
              if (!deg1) map = tetmap1;
              if (!deg2) map = tetmap2;
              if (!deg3) map = tetmap3; 
              for (int j = 1; j <= 4; j++)
                el.PNum(j) = mprisms[i].pnums[map[j-1]-1];
              /*
                if (!deg1) el[3] = el[3];
                if (!deg2) el[3] = el[4];
                if (!deg3) el[3] = el[5];
              */
              el.SetType(TET);
              break;
            }
          default:
            ;
          }
        mesh.AddVolumeElement (el);
      }
  
    mesh.ClearSurfaceElements();
    mesh.SurfaceElements().SetAllocSize (mtris.Size()+mquads.Size());    
    timer2a.Stop();
    timer2b.Start();
    /*
    for (auto & trig : mtris)
      {
        Element2d el(TRIG);
        el.SetIndex (trig.surfid);
        el.SetOrder (trig.order);
        for (int j = 0; j < 3; j++)
          {
            el[j] = trig.pnums[j];
            el.GeomInfoPi(j+1) = trig.pgeominfo[j];
          }
        mesh.AddSurfaceElement (el);
      }
    */

    mesh.SurfaceElements().SetSize(mtris.Size());
    bool have_surf_orders = false;
    for (auto & trig : mtris) if (trig.order != 1) { have_surf_orders = true; break; }
    if (have_surf_orders) mesh.AllocateHPInfo<SurfaceElementIndex>();
    // for (size_t i = 0; i < mtris.Size(); i++)
    ParallelForRange
      (mtris.Range(), [&] (auto myrange)
       {
         for (auto i : myrange)
          {
            Element2d el(TRIG);
            auto & trig = mtris[i];
            el.SetIndex (trig.surfid);
            for (int j = 0; j < 3; j++)
              {
                el[j] = trig.pnums[j];
                el.GeomInfoPi(j+1) = trig.pgeominfo[j];
              }
            el.NewestVertex() = trig.newest_vertex;
            mesh.SetSurfaceElement (SurfaceElementIndex::FromNr0(i), el);
            if (have_surf_orders) mesh.SetOrder (SurfaceElementIndex::FromNr0(i), trig.order);
          }
       });
    mesh.RebuildSurfaceElementLists();

    // bisected points on edges might have uv off the edge, recompute uv
    for (SurfaceElementIndex sei : mesh.SurfaceElements().Range())
      {
        auto el = mesh[sei];
        auto surfnr = mesh.GetFaceDescriptor(el.GetIndex()).SurfNr();
        if (surfnr < 1 || surfnr > geo.GetNFaces()) continue;
        auto & face = geo.GetFace(surfnr-1);
        double tol = 1e-8 * face.GetBoundingBox().Diam();
        for (int j = 0; j < el.GetNP(); j++)
          if (Dist (face.GetPoint (el.GeomInfo()[j]), mesh[el[j]]) > tol)
            face.UpdateGeomInfo (mesh[el[j]], el.GeomInfo()[j]);
      }
    
    for (int i = 0; i < mquads.Size(); i++)
      {
        Element2d el(QUAD);
        el.SetIndex (mquads[i].surfid);
        for (int j = 1; j <= 4; j++)
          el.PNum(j) = mquads[i].pnums[j-1];
        Swap (el[2], el[3]);
        mesh.AddSurfaceElement (el);
      }
    timer2b.Stop();

      
    // write multilevel hierarchy to mesh:
    np = mesh.GetNP();
    mesh.mlbetweennodes.SetSize(np);
    // if (mesh.mglevels <= 2)
    if (mesh.level_nv.Size() <= 1)
      {
        PrintMessage(4,"RESETTING mlbetweennodes");
        /*
        for (int i = 1; i <= np; i++)
          {
            mesh.mlbetweennodes.Elem(i)[0] = 0;
            mesh.mlbetweennodes.Elem(i)[1] = 0;
          }
        */
        for (auto i : mesh.mlbetweennodes.Range())
          mesh.mlbetweennodes[i] = { PointIndex::INVALID, PointIndex::INVALID };
      }

    mesh.level_nv.Append (np);

    
    /*
      for (i = 1; i <= cutedges.GetNBags(); i++)
      for (j = 1; j <= cutedges.GetBagSize(i); j++)
      {
      IVec<2> edge;
      int newpi;
      cutedges.GetData (i, j, edge, newpi);
      mesh.mlbetweennodes.Elem(newpi) = edge;
      }
    */

    
    TBitArray<PointIndex> isnewpoint(np);
    isnewpoint.Clear();

    {
    static Timer t("update mlbetween"); RegionTimer reg(t);
    /*
    for (int i = 0; i < cutedges.Size(); i++)
      if (cutedges.UsedPos0(i))
        {
          IVec<2> edge;
          PointIndex newpi;
          cutedges.GetData0 (i, edge, newpi);
          isnewpoint.SetBit(newpi);
          mesh.mlbetweennodes[newpi] = edge;
        }
    */
    for (auto [edge,newpi] : cutedges)
      {
        isnewpoint.SetBit(newpi);
        mesh.mlbetweennodes[newpi] = edge;
      }
    }

    
    /*
      mesh.PrintMemInfo (cout);
      cout << "tets ";
      mtets.PrintMemInfo (cout);
      cout << "prims ";
      mprisms.PrintMemInfo (cout);
      cout << "tris ";
      mtris.PrintMemInfo (cout);
      cout << "quads ";
      mquads.PrintMemInfo (cout);
      cout << "cutedges ";
      cutedges.PrintMemInfo (cout);
    */



    //  mesh.BuildConnectedNodes();

    
    {
    static Timer t("ComputeNV"); RegionTimer reg(t);
    mesh.ComputeNVertices();
    }
    
    static Timer t_call_rebuildsurfellist("call RebuildSurfElList"); t_call_rebuildsurfellist.Start();
    mesh.RebuildSurfaceElementLists();
    t_call_rebuildsurfellist.Stop();
  
    
    // update identification tables    
    for (int i = 1; i <= mesh.GetIdentifications().GetMaxNr(); i++)
      {
        idmap_type identmap;

        mesh.GetIdentifications().GetMap (i, identmap);


        /*
          for (j = 1; j <= cutedges.GetNBags(); j++)
          for (k = 1; k <= cutedges.GetBagSize(j); k++)
          {
          IVec<2> i2;
          int newpi;
          cutedges.GetData (j, k, i2, newpi);
          IVec<2> oi2(identmap.Get(i2[0]),
          identmap.Get(i2[1]));
          oi2.Sort();
          if (cutedges.Used (oi2))
          {
          int onewpi = cutedges.Get(oi2);
          mesh.GetIdentifications().Add (newpi, onewpi, i);
          }
          }
        */


        /*
        for (int j = 0; j < cutedges.Size(); j++)
          if (cutedges.UsedPos0(j))
            {
              PointIndices<2> i2;
              PointIndex newpi;
              cutedges.GetData0 (j, i2, newpi);
              PointIndices<2> oi2(identmap[i2[0]], 
                                  identmap[i2[1]]);
              oi2.Sort();
              if (cutedges.Used (oi2))
                {
                  PointIndex onewpi = cutedges.Get(oi2);
                  mesh.GetIdentifications().Add (newpi, onewpi, i);
                }
            }
        */
        bool added = true;
        while (added)
          {
            added = false;
            for (auto [i2, newpi] : cutedges)
              {
                if (identmap[newpi].IsValid())
                  continue;
                PointIndices<2> oi2(identmap[i2[0]],
                                    identmap[i2[1]]);
                if((!oi2[0].IsValid()) || (!oi2[1].IsValid()))
                  continue;
                oi2.Sort();
                if (cutedges.Used (oi2))
                  {
                    PointIndex onewpi = cutedges.Get(oi2);
                    mesh.GetIdentifications().Add (newpi, onewpi, i);
                    identmap[newpi] = onewpi;
                    added = true;
                  }
              }
          }
      }
    
    t_bisect.Stop();

    // Repair works only for tets!
    bool do_repair = mesh.PureTetMesh ();

    do_repair = false;   // JS, March 2009: multigrid crashes

    //if(mesh.mglevels == 3)
    //  noprojection = true;

    //noprojection = true;

    if(noprojection)
      {
        do_repair = false;
        // for(int ii=1; ii<=mesh.GetNP(); ii++)
        for (auto ii : mesh.Points().Range())
          {
            if(isnewpoint.Test(ii) && mesh.mlbetweennodes[ii][0].IsValid())
              {
                mesh.Point(ii) = Center(mesh.Point(mesh.mlbetweennodes[ii][0]),
                                        mesh.Point(mesh.mlbetweennodes[ii][1]));
              }
          }
      }

    
    // Check/Repair

    static bool repaired_once;
    // if(mesh.mglevels == 1)
    if(mesh.level_nv.Size() == 1)
      repaired_once = false;

    //mesh.Save("before.vol");

    static Timer reptimer("check/repair");
    reptimer.Start();

    Array<ElementIndex> bad_elts;
    Array<double, PointIndex> pure_badness;
   
    if(do_repair || quality_loss != NULL)
      {
        GetPureBadness(mesh,pure_badness,isnewpoint);
      }


    if(do_repair)  // by Markus W
      {
        const double max_worsening = 1;
        
        const bool uselocalworsening = false;
        
        // bool repaired = false;
        
        Validate(mesh,bad_elts,pure_badness,max_worsening,uselocalworsening);
        
        if (printmessage_importance>0)
          {
            ostringstream strstr;
            for(int ii=0; ii<bad_elts.Size(); ii++)
              strstr << "bad element " << bad_elts[ii] << "\n";
            PrintMessage(1,strstr.str());
          }
        if(repaired_once || bad_elts.Size() > 0)
          {
            clock_t t1(clock());
            
            
            // update id-maps
            int j=0;
            for(int i=1; i<=mesh.GetIdentifications().GetMaxNr(); i++)
              {
                if(mesh.GetIdentifications().GetType(i) == Identifications::PERIODIC)
                  {
                    mesh.GetIdentifications().GetMap(i,*idmaps[j],true);
                    j++;
                  }
              }

    
            // do the repair
            try
              {
                RepairBisection(mesh,bad_elts,isnewpoint,*this,
                                pure_badness,
                                max_worsening,uselocalworsening,
                                idmaps);
                // repaired = true;
                repaired_once = true;
              }
            catch(NgException & ex)
              {
                PrintMessage(1,string("Problem: ") + ex.What());
              }


            if (printmessage_importance>0)
            {
              ostringstream strstr;
              strstr << "Time for Repair: " << double(clock() - t1)/double(CLOCKS_PER_SEC) << endl
                     << "bad elements after repair: " << bad_elts << endl;
              PrintMessage(1,strstr.str());
            }
            
            if(quality_loss != NULL)
              Validate(mesh,bad_elts,pure_badness,1e100,uselocalworsening,quality_loss);

            if(idmaps.Size() == 0)
              UpdateEdgeMarks(mesh,idmaps);
            
            /*
            if(1==1)
              UpdateEdgeMarks(mesh,idmaps);
            else
              mesh.mglevels = 1;
            */
            
            //mesh.ImproveMesh();
            
          }
      }
    reptimer.Stop();


    
    for(int i=0; i<idmaps.Size(); i++)
      delete idmaps[i];
    idmaps.DeleteAll();

    timer2.Stop();
    timer3.Start();

    timer3a.Start();
    static Timer t_topology_from_bisect("topology from bisect"); t_topology_from_bisect.Start();
    mesh.UpdateTopology();
    t_topology_from_bisect.Stop();
    timer3a.Stop();



    if(refelementinfofilewrite != "")
      {
        PrintMessage(3,"writing marked-elements information to \"",refelementinfofilewrite,"\"");
        ofstream ofst(refelementinfofilewrite.c_str());

        WriteMarkedElements(mesh, ofst);

        ofst.close();
      }

    timer3b.Start();
    mesh.CalcSurfacesOfNode();
    timer3b.Stop();

    PrintMessage (1, "Bisection done");

    PopStatus();
    timer3.Stop();
  }

  

  BisectionOptions :: BisectionOptions ()
  {
    outfilename = NULL;
    mlfilename = NULL;
    refinementfilename = NULL;
    femcode = NULL;
    maxlevel = 50;
    usemarkedelements = 0;
    refine_hp = 0;
    refine_p = 0;
  }
}
