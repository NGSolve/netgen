#ifdef NG_PYTHON

#include <regex>

#include <../general/ngpython.hpp>
#include <core/python_ngcore.hpp>
#include "python_mesh.hpp"

#include <mystdlib.h>
#include "meshing.hpp"
#include "boundarylayer.hpp"
// #include <csg.hpp>
// #include <geometry2d.hpp>
#include <../interface/rw_medit.hpp>
#include <../interface/writeuser.hpp>
#include <../include/nginterface.h>
#include <../general/gzstream.h>


class ClearSolutionClass
{
public:
  ClearSolutionClass() { } 
  ~ClearSolutionClass() { Ng_ClearSolutionData(); }
};



using namespace netgen;

extern const char *ngscript[];

namespace netgen
{
  extern bool netgen_executable_started;
  extern shared_ptr<NetgenGeometry> ng_geometry;
  extern void Optimize2d (Mesh & mesh, MeshingParameters & mp, FaceRegionIndex faceindex = FaceRegionIndex::INVALID);
#ifdef NG_CGNS
  extern tuple<shared_ptr<Mesh>, vector<string>, vector<Array<double>>, vector<int>> ReadCGNSFile(const filesystem::path & filename, int base);
  extern void WriteCGNSFile(shared_ptr<Mesh> mesh, const filesystem::path & filename, vector<string> fields, vector<Array<double>> values, vector<int> locations);
#endif // NG_CGNS
}


void TranslateException (const NgException & ex)
{
  string err = string("Netgen exception: ")+ex.What();
  PyErr_SetString(PyExc_RuntimeError, err.c_str());
}

static Transformation<3> global_trafo(Vec<3> (0,0,0));





DLL_HEADER void ExportNetgenMeshing(py::module_ &m) 
{
  static auto & ngexc = *new py::exception<NgException>(m, "NgException");  // leaked, see python_ngstd.hpp

  // RangeException is an NgException and an IndexError
  static PyObject * range_exc =
    PyErr_NewException ("netgen.libngpy._meshing.RangeException",
                        py::make_tuple(ngexc, py::handle(PyExc_IndexError)).ptr(), nullptr);
  m.attr("RangeException") = py::handle(range_exc);
  py::register_exception_translator([](const std::exception_ptr & p, void *)
  {
    try {
      if(p) std::rethrow_exception(p);
    } catch (const ngcore::RangeException & e) {
      PyErr_SetString (range_exc, e.what());
    }
  });

  m.attr("_netgen_executable_started") = py::cast(netgen::netgen_executable_started);
  string script;
  const char ** hcp = ngscript;
  while (*hcp)
      script += *hcp++;

  m.attr("_ngscript") = py::cast(script);

  m.def("_GetStatus", []()
        {
          std::string s; double percent;
          GetStatus(s, percent);
          return py::make_tuple(s.c_str(), percent);
        });
  m.def("_PushStatus", [](string s) { PushStatus(s); });
  m.def("_PopStatus", []() { PopStatus(); });
  m.def("_SetThreadPercentage", [](double percent) { SetThreadPercent(percent); });
  m.def("_SetTerminate", [](bool t) { multithread.terminate = t; });
  m.def("_GetTerminate", []() { return bool(multithread.terminate); });

  py::enum_<Identifications::ID_TYPE>(m,"IdentificationType", py::is_arithmetic())
    .value("UNDEFINED", Identifications::UNDEFINED)
    .value("PERIODIC", Identifications::PERIODIC)
    .value("CLOSESURFACES", Identifications::CLOSESURFACES)
    .value("CLOSEEDGES", Identifications::CLOSEEDGES)
    .value("OFFSET_POINT", Identifications::OFFSET_POINT)
    ;

  

  py::enum_<ELEMENT_TYPE>(m, "ElementType", py::is_arithmetic(), "element type, its value is the 'type' column of Elements*D().NumPy()")
    .value("SEGMENT", SEGMENT).value("SEGMENT3", SEGMENT3)
    .value("TRIG", TRIG).value("QUAD", QUAD).value("TRIG6", TRIG6).value("QUAD6", QUAD6).value("QUAD8", QUAD8)
    .value("TET", TET).value("TET10", TET10)
    .value("PYRAMID", PYRAMID).value("PYRAMID13", PYRAMID13)
    .value("PRISM", PRISM).value("PRISM12", PRISM12).value("PRISM15", PRISM15)
    .value("HEX", HEX).value("HEX20", HEX20).value("HEX7", HEX7)
    ;

  
  py::class_<NGDummyArgument>(m, "NGDummyArgument")
    .def("__bool__", []( NGDummyArgument &self ) { return false; } )
    ;

  py::class_<LocalH>(m, "LocalH")
    .def("GetH", [](LocalH& self, const Point<3>& p) { return self.GetH(p); },
         py::arg("p"), "evaluate the local mesh size field at a point")
    ;
  
  py::class_<Point<2>>(m, "Point<2>")
    .def(InitValue<Point<2>, double,double>())
    .def(py::new_( [] (std::pair<double,double> xy)
            {
                return Point<2>{xy.first, xy.second};
            }))
    .def ("__str__", &ToString<Point<2>>)
    .def(py::self-py::self)
    .def(py::self+Vec<2>())
    .def(py::self-Vec<2>())
    .def("__getitem__", [](Point<2>& self, int index)
    {
      if(index < 0 || index >= 2) throw py::index_error();
      return self[index];
    })
    .def("__len__", [](Point<2>& /*unused*/) { return 2; })
    ;

  py::implicitly_convertible<py::tuple, Point<2>>();

  py::class_<Point<3>>(m, "Point<3>")
    .def(InitValue<Point<3>, double,double,double>())
    .def(py::new_([](py::tuple p)
    {
      return Point<3> { py::cast<double>(p[0]), py::cast<double>(p[1]),
        py::cast<double>(p[2]) };
    }))
    .def ("__str__", &ToString<Point<3>>)
    .def(py::self-py::self)
    .def(py::self+Vec<3>())
    .def(py::self-Vec<3>())
    .def("__getitem__", [](Point<3>& self, int index)
    {
      if(index < 0 || index >= 3) throw py::index_error();
      return self[index];
    })
    .def("__setitem__", [](Point<3>& self, int index, double value) { self[index] = value; })
    .def("__len__", [](Point<3>& /*unused*/) { return 3; })
    ;

  py::implicitly_convertible<py::tuple, Point<3>>();

  m.def("Pnt", [](double x, double y, double z)
               { return global_trafo(Point<3>(x,y,z)); });
  m.def("Pnt", [](double x, double y) { return Point<2>(x,y); });
  m.def("Pnt", [](NumpyArray<double> np_array)
               {
                 int dim = np_array.size();
                 if(!(dim == 2 || dim == 3))
                   throw Exception("Invalid dimension of input array!");
                 if(dim == 2)
                   return py::cast(Point<2>(np_array.at(0),
                                            np_array.at(1)));
                 return py::cast(global_trafo(Point<3>(np_array.at(0),
                                                       np_array.at(1),
                                                       np_array.at(2))));
               });

  py::class_<Vec<2>>(m, "Vec<2>")
    .def(InitValue<Vec<2>, double,double>())
    .def(py::new_( [] (std::pair<double,double> xy)
            {
                return Vec<2>{xy.first, xy.second};
            }))
    .def ("__str__", &ToString<Vec<3>>)
    .def(py::self==py::self)
    .def(py::self+py::self)
    .def(py::self-py::self)
    .def(-py::self)
    .def(double()*py::self)
    .def(py::self*double())
    .def("Norm", &Vec<2>::Length)
    .def("__getitem__", [](Vec<2>& vec, int index)
    {
      if(index < 0 || index >= 2) throw py::index_error();
      return vec[index];
    })
    .def("__len__", [](Vec<2>& /*unused*/) { return 2; })
    ;

  py::implicitly_convertible<py::tuple, Vec<2>>();

  py::class_<Vec<3>>(m, "Vec<3>")
    .def(InitValue<Vec<3>, double,double,double>())
    .def(py::new_([](py::tuple v)
    {
      return Vec<3> { py::cast<double>(v[0]), py::cast<double>(v[1]),
        py::cast<double>(v[2]) };
    }))
    .def ("__str__", &ToString<Vec<3>>)
    .def(py::self==py::self)
    .def(py::self+py::self)
    .def(py::self-py::self)
    .def(-py::self)
    .def(double()*py::self)
    .def(py::self*double())
    .def("Norm", &Vec<3>::Length)
    .def("__getitem__", [](Vec<3>& vec, int index)
    {
      if(index < 0 || index >= 3) throw py::index_error();
      return vec[index];
    })
    .def("__len__", [](Vec<3>& /*unused*/) { return 3; })
    ;

  py::implicitly_convertible<py::tuple, Vec<3>>();

  py::class_<Mat<3,3>>(m, "Mat33")
    .def(py::new_([](py::tuple m)
    {
      if(m.size() != 9)
        throw std::length_error("Invalid dimension of input array!");
      Mat<3,3> mat;
      for(int i = 0; i < 3; i++)
        for(int j = 0; j < 3; j++)
          mat(i,j) = py::cast<double>(m[i*3+j]);
      return mat;
    }))
    .def("__getitem__", [](Mat<3,3>& mat, py::tuple index)
    {
      if(index.size() != 2)
        throw std::length_error("Invalid dimension of input array!");
      return mat(py::cast<int>(index[0]), py::cast<int>(index[1]));
    })
    .def("__setitem__", [](Mat<3,3>& mat, py::tuple index, double val)
    {
      if(index.size() != 2)
        throw std::length_error("Invalid dimension of input array!");
      mat(py::cast<int>(index[0]), py::cast<int>(index[1])) = val;
    })
    .def("__str__", &ToString<Mat<3,3>>)
    ;

  py::implicitly_convertible<py::tuple, Mat<3,3>>();

  m.def ("Vec", FunctionPointer
           ([] (double x, double y, double z) { return global_trafo(Vec<3>(x,y,z)); }));
  m.def("Vec", [](NumpyArray<double> np_array)
               {
                 int dim = np_array.size();
                 if(!(dim == 2 || dim == 3))
                   throw Exception("Invalid dimension of input array!");
                 if(dim == 2)
                   return py::cast(Vec<2>(np_array.at(0),
                                          np_array.at(1)));
                 return py::cast(global_trafo(Vec<3>(np_array.at(0),
                                                     np_array.at(1),
                                                     np_array.at(2))));
               });

  m.def ("Vec", FunctionPointer
           ([] (double x, double y) { return Vec<2>(x,y); }));

  py::class_<Transformation<3>>(m, "Trafo")
    .def(py::init<Vec<3>>(), "a translation")
    .def(py::init<Point<3>,Vec<3>,double>(), "a rotation given by point on axes, direction of axes, angle")
    .def("__mul__", [](Transformation<3> a, Transformation<3> b)->Transformation<3>
         { Transformation<3> res; res.Combine(a,b); return res; })
    .def("__call__", [] (Transformation<3> trafo, Point<3> p) { return trafo(p); })
    .def_prop_rw("mat", &Transformation<3>::GetMatrix,
                  [](Transformation<3>& self, const Mat<3,3>& mat)
                  {
                    self.GetMatrix() = mat;
                  })
    ;

  m.def ("GetTransformation", [] () { return global_trafo; });
  m.def ("SetTransformation", [] (Transformation<3> trafo) { global_trafo = trafo; });
  m.def ("SetTransformation", 
         [](int dir, double angle)
         {
           if (dir > 0)
             global_trafo.SetAxisRotation (dir, angle*M_PI/180);
           else
             global_trafo = Transformation<3> (Vec<3>(0,0,0));
         },
         py::arg("dir")=int(0), py::arg("angle")=int(0));
  m.def ("SetTransformation", 
         [](Point<3> p0, Vec<3> ex, Vec<3> ey, Vec<3> ez)
            {
              Point<3> pnts[4];
              pnts[0] = p0;
              pnts[1] = p0 + ex;
              pnts[2] = p0 + ey;
              pnts[3] = p0 + ez;
              global_trafo = Transformation<3> (pnts);
            },
         py::arg("p0"), py::arg("ex"), py::arg("ey"), py::arg("ez"));


  
  py::class_<PointIndex>(m, "PointId")
    .def(py::new_([](int nr) { return PointIndex::FromNr0(nr-PointIndex::BASE); }), py::arg("nr"), "from raw index (base-dependent), prefer nr0= / nr1=")
    .def(py::new_([](int nr0) { return PointIndex(PointIndex::FromNr0(nr0)); }), py::kw_only(), py::arg("nr0"), "from 0-based point number")
    .def(py::new_([](int nr1) { return PointIndex::FromNr1(nr1); }), py::kw_only(), py::arg("nr1"), "from 1-based point number")
    .def("__repr__", &ToString<PointIndex>)
    .def("__str__", &ToString<PointIndex>)
    .def_prop_ro("nr", [](PointIndex pi) { return pi.Nr0()+PointIndex::BASE; }, "raw index (base-dependent), prefer nr0 / nr1")
    .def_prop_ro("nr0", [](PointIndex pi) { return pi.Nr0(); }, "0-based point number")
    .def_prop_ro("nr1", [](PointIndex pi) { return pi.Nr1(); }, "1-based point number")
    .def_prop_ro_static("base", [](py::object) { return PointIndex::BASE; }, "raw index of the first point")
    .def("__eq__" , FunctionPointer( [](PointIndex &self, PointIndex &other)
                  { return self == other; }) )
    .def("__hash__" , FunctionPointer( [](PointIndex &self ) { return self.Nr1(); }) )
    ;

  py::class_<ElementIndex>(m, "ElementId3D")
    .def(py::new_([](int i) { return ElementIndex::FromNr0(i); }))
    .def("__repr__", &ToString<ElementIndex>)
    .def("__str__", &ToString<ElementIndex>)
    .def_prop_ro("nr", [](ElementIndex &self) { return self.Nr0(); })
    .def("__eq__" , FunctionPointer( [](ElementIndex &self, ElementIndex &other)
                  { return self==other; }) )
    .def("__hash__" , FunctionPointer( [](ElementIndex &self ) { return self.Nr0(); }) )
    ;


  py::class_<SurfaceElementIndex>(m, "ElementId2D")
    .def(py::new_([](int i) { return SurfaceElementIndex::FromNr0(i); }))
    .def("__repr__", &ToString<SurfaceElementIndex>)
    .def("__str__", &ToString<SurfaceElementIndex>)
    .def_prop_ro("nr", [](SurfaceElementIndex &self) { return self.Nr0(); })
    .def("__eq__" , FunctionPointer( [](SurfaceElementIndex &self, SurfaceElementIndex &other)
                  { return self==other; }) )
    .def("__hash__" , FunctionPointer( [](SurfaceElementIndex &self ) { return self.Nr0(); }) )
    ;

  py::class_<SegmentIndex>(m, "ElementId1D")
    .def(py::new_([](int i) { return SegmentIndex::FromNr0(i); }))
    .def("__repr__", &ToString<SegmentIndex>)
    .def("__str__", &ToString<SegmentIndex>)
    .def_prop_ro("nr", [](SegmentIndex &self) { return self.Nr0(); })
    .def("__eq__" , FunctionPointer( [](SegmentIndex &self, SegmentIndex &other)
                  { return self==other; }) )
    .def("__hash__" , FunctionPointer( [](SegmentIndex &self ) { return self.Nr0(); }) )
    ;

  py::class_<PointElementIndex>(m, "ElementId0D")
    .def(py::new_([](int i) { return PointElementIndex::FromNr0(i); }))
    .def("__repr__", &ToString<PointElementIndex>)
    .def("__str__", &ToString<PointElementIndex>)
    .def_prop_ro("nr", [](PointElementIndex &self) { return self.Nr0(); })
    .def("__eq__" , FunctionPointer( [](PointElementIndex &self, PointElementIndex &other)
                  { return self==other; }) )
    .def("__hash__" , FunctionPointer( [](PointElementIndex &self ) { return self.Nr0(); }) )
    ;



  /*  
  py::class_<Point<3>>("Point")
    .def(py::init<double,double,double>())
    ;
  */

  py::class_<MeshPoint /* ,py::bases<Point<3>> */>(m, "MeshPoint")
    .def(py::init<Point<3>>())
    .def("__str__", &ToString<MeshPoint>)
    .def("__repr__", &ToString<MeshPoint>)
    .def_prop_ro("p", [](const MeshPoint & self)
                           {
                             py::list l;
                             l.append ( py::cast(self[0]) );
                             l.append ( py::cast(self[1]) );
                             l.append ( py::cast(self[2]) );
                             return py::tuple(l);
                           })
    .def("__getitem__", [](const MeshPoint & self, int index) {
          if(index<0 || index>2)
              throw py::index_error();
          return self[index];
        })
    .def("__setitem__", [](MeshPoint & self, int index, double val) {
          if(index<0 || index>2)
              throw py::index_error();
          self(index) = val;
    })
    .def_prop_rw("singular",
                  [](const MeshPoint & pnt) { return pnt.Singularity(); },
                  [](MeshPoint & pnt, double sing) { pnt.Singularity(sing); })
    ;

  py::class_<ElementRef>(m, "Element3DRef", "handle to a volume element stored in a mesh")
    .def("__repr__", [] (const ElementRef & self) { return ToString(self); })
    .def_prop_ro("type", &ElementRef::GetType)
    .def_prop_rw("index", [](const ElementRef & self) { return self.GetIndex().Nr1(); }, [](ElementRef & self, int i) { self.SetIndex(VolumeRegionIndex::FromNr1(i)); })
    .def_prop_rw("curved", &ElementRef::IsCurved, &ElementRef::SetCurved)
    .def_prop_rw("refine", [] (const ElementRef & self) { return bool(self.TestRefinementFlag()); },
                  [] (ElementRef & self, bool refine) { self.SetRefinementFlag(refine); })
    .def_prop_ro("vertices", [] (const ElementRef & self) -> py::list
                           {
                             py::list li;
                             for (int i = 0; i < self.GetNV(); i++)
                               li.append (py::cast(self[i]));
                             return li;
                           })
    .def_prop_ro("points", [] (const ElementRef & self) -> py::list
                           {
                             py::list li;
                             for (int i = 0; i < self.GetNP(); i++)
                               li.append (py::cast(self[i]));
                             return li;
                           })
    ;

  py::class_<Element, ElementRef>(m, "Element3D")
    .def(py::new_([](int index, std::vector<PointIndex> vertices)
                  {
                    int np = vertices.size();
                    ELEMENT_TYPE et;
                    switch (np)
                      {
                      case 4: et = TET; break;
                      case 5: et = PYRAMID; break;
                      case 6: et = PRISM; break;
                      case 8: et = HEX; break;
                      case 10: et = TET10; break;
                      case 13: et = PYRAMID13; break;
                      case 15: et = PRISM15; break;
                      case 20: et = HEX20; break;
                      default:
                        throw Exception ("no Element3D with " + ToString(np) +
                                         " points");
                      }

                    auto newel = new Element(et);
                    for(int i=0; i<np; i++)
                      (*newel)[i] = vertices[i];
                    newel->SetIndex(VolumeRegionIndex::FromNr1(index));
                    return newel;
                  }),
          py::arg("index")=1,py::arg("vertices"),
         "create volume element"
         )
    .def(py::new_([] (const ElementRef & el) { return new Element(el); }), "copy of a stored element")
    ;
  py::implicitly_convertible<ElementRef, Element>();

  py::class_<T_VOLELEMENTS>(m, "VolumeElementArray", PyBufferProtocol<T_VOLELEMENTS>())
    .def ("__len__", [] (T_VOLELEMENTS & self) { return self.Size(); })
    .def ("__getitem__",
          [] (T_VOLELEMENTS & self, ElementIndex i) -> ElementRef
          {
            auto reli = i - IndexBASE<ElementIndex>();
            if (reli < 0 || reli >= self.Size())
              throw py::index_error();
            return self[i];
          }, py::keep_alive<0,1>())
    .def ("__setitem__",
          [] (T_VOLELEMENTS & self, ElementIndex i, const ElementRef & el)
          {
            auto reli = i - IndexBASE<ElementIndex>();
            if (reli < 0 || reli >= self.Size())
              throw py::index_error();
            if (size_t(el.GetNP()) > self.Width())
              self.SetWidth (el.GetNP());
            self[i] = el;
          })
    .def ("__iter__", [] (T_VOLELEMENTS & self)
          { return py::make_iterator (self.begin(), self.end()); }, py::keep_alive<0,1>())
    .def ("__str__", [] (T_VOLELEMENTS & self)
          {
            std::stringstream str;
            for (auto el : self) str << el << endl;
            return str.str();
          })
    .def(PyBufferDef([] (T_VOLELEMENTS & self)
                 {
                   return PyBuffer(self.Data(), 1, "B", 1,
                                           { std::ptrdiff_t(self.Size()*self.Stride()) }, { std::ptrdiff_t(1) });
                 }))
    .def ("NumPy", [] (py::object self)
          {
            auto & els = py::cast<T_VOLELEMENTS&>(self);
            py::list names, formats, offsets;
            auto np = py::module_::import_("numpy");
            auto add = [&] (const char * name, py::object format, std::ptrdiff_t offset)
            { names.append (name); formats.append (format); offsets.append (offset); };
            add ("nodes", np.attr("dtype")("(" + ToString(els.Width()) + ",)i4"), els.GetLayout().offset[0]);
            add ("index", np.attr("dtype")("i4"), offsetof(ElementHeader, index));
            add ("type", np.attr("dtype")("u1"), offsetof(ElementHeader, typ));
            add ("refine", np.attr("dtype")("?"), offsetof(ElementHeader, refflag));
            add ("curved", np.attr("dtype")("?"), offsetof(ElementHeader, is_curved));
            py::dict spec;
            spec["names"] = names; spec["formats"] = formats; spec["offsets"] = offsets; spec["itemsize"] = els.Stride();
            return np.attr("frombuffer")(self, np.attr("dtype")(spec));
          })
    ;

  py::class_<Element2dRef>(m, "Element2DRef", "handle to a surface element stored in a mesh")
    .def("__repr__", [] (const Element2dRef & self) { return ToString(self); })
    .def_prop_ro("type", &Element2dRef::GetType)
    .def_prop_rw("index", [](const Element2dRef & self) { return self.GetIndex().Nr1(); }, [](Element2dRef self, int i) { self.SetIndex(FaceRegionIndex::FromNr1(i)); })
    .def_prop_rw("curved", &Element2dRef::IsCurved, &Element2dRef::SetCurved)
    .def_prop_rw("refine", &Element2dRef::TestRefinementFlag, &Element2dRef::SetRefinementFlag)
    .def_prop_rw("uv",
                  [](const Element2dRef & self) {
                    std::vector<std::array<double,2>> uv(self.GetNP());
                    for (int i = 0; i < uv.size(); i++)
                      {
                        double u = self.GeomInfo()[i].u;
                        double v = self.GeomInfo()[i].v;
                        uv[i] = std::array<double,2>{u,v};
                      }
                    return uv;
                  },
                  [](Element2dRef self, const std::vector<std::array<double,2>> & uv) {
                    if (uv.size() != self.GetNP())
                      throw NgException("wrong number of uv-parameters");
                    for (int i = 0; i < uv.size(); i++)
                      {
                        PointGeomInfo gi;
                        gi.u = uv[i][0];
                        gi.v = uv[i][1];
                        self.GeomInfo()[i] = gi;
                      }
                  })
    .def_prop_ro("geominfo", [](const Element2dRef & self) -> py::list
    {
      py::list li;
      for (const auto &pgi : self.GeomInfo())
        li.append(py::make_tuple(pgi.trignum, pgi.u, pgi.v));
      return li;
    })
    .def_prop_ro("vertices",
                  FunctionPointer([](const Element2dRef & self) -> py::list
                                  {
                                    py::list li;
                                    for (int i = 0; i < self.GetNV(); i++)
                                      li.append(py::cast(self[i]));
                                    return li;
                                  }))
    .def_prop_ro("points", 
                  FunctionPointer ([](const Element2dRef & self) -> py::list
                                   {
                                     py::list li;
                                     for (int i = 0; i < self.GetNP(); i++)
                                       li.append (py::cast(self[i]));
                                     return li;
                                   }))
    ;

  py::class_<Element2d, Element2dRef>(m, "Element2D")
    .def(py::new_ ([](int index, std::vector<PointIndex> vertices,
                      std::optional<std::vector<std::array<double,2>>> uv)
                   {
                     Element2d * newel = nullptr;
                     if (vertices.size() == 3)
                       {
                         newel = new Element2d(TRIG);
                         for (int i = 0; i < 3; i++)
                           (*newel)[i] = vertices[i];
                         newel->SetIndex(FaceRegionIndex::FromNr1(index));
                       }
                     else if (vertices.size() == 4)
                       {
                         newel = new Element2d(QUAD);
                         for (int i = 0; i < 4; i++)
                           (*newel)[i] = vertices[i];
                         newel->SetIndex(FaceRegionIndex::FromNr1(index));
                       }
                     else if (vertices.size() == 6)
                       {
                         newel = new Element2d(TRIG6);
                         for(int i = 0; i<6; i++)
                           (*newel)[i] = vertices[i];
                         newel->SetIndex(FaceRegionIndex::FromNr1(index));
                       }
                     else if (vertices.size() == 8)
                       {
                         newel = new Element2d(QUAD8);
                         for(int i = 0; i<8; i++)
                           (*newel)[i] = vertices[i];
                         newel->SetIndex(FaceRegionIndex::FromNr1(index));
                       }
                     else 
                       throw NgException("Inconsistent number of vertices in Element2D");
                     if (uv.has_value())
                       {
                         auto vecuv = *uv;
                         if (vecuv.size() != vertices.size())
                           throw NgException("wrong number of uv-parameters");
                         for (int i = 0; i < vertices.size(); i++)
                           {
                             PointGeomInfo gi;
                             gi.u = vecuv[i][0];
                             gi.v = vecuv[i][1];
                             newel->GeomInfo()[i] = gi;
                           }
                       }
                     return newel;
                   }),
         py::arg("index")=1,py::arg("vertices"), py::arg("uv")=py::none(),
         "create surface element"
         )
    .def(py::new_([] (const Element2dRef & el) { return new Element2d(el); }), "copy of a stored element")
    ;
  py::implicitly_convertible<Element2dRef, Element2d>();

  py::class_<T_SURFELEMENTS>(m, "SurfaceElementArray", PyBufferProtocol<T_SURFELEMENTS>())
    .def ("__len__", [] (T_SURFELEMENTS & self) { return self.Size(); })
    .def ("__getitem__",
          [] (T_SURFELEMENTS & self, SurfaceElementIndex i) -> Element2dRef
          {
            auto reli = i - IndexBASE<SurfaceElementIndex>();
            if (reli < 0 || reli >= self.Size())
              throw py::index_error();
            return self[i];
          }, py::keep_alive<0,1>())
    .def ("__setitem__",
          [] (T_SURFELEMENTS & self, SurfaceElementIndex i, const Element2dRef & el)
          {
            auto reli = i - IndexBASE<SurfaceElementIndex>();
            if (reli < 0 || reli >= self.Size())
              throw py::index_error();
            if (size_t(el.GetNP()) > self.Width())
              self.SetWidth (el.GetNP());
            self[i] = el;
          })
    .def ("__iter__", [] (T_SURFELEMENTS & self)
          { return py::make_iterator (self.begin(), self.end()); }, py::keep_alive<0,1>())
    .def ("__str__", [] (T_SURFELEMENTS & self)
          {
            std::stringstream str;
            for (auto el : self) str << el << endl;
            return str.str();
          })
    .def(PyBufferDef([] (T_SURFELEMENTS & self)
                 {
                   return PyBuffer(self.Data(), 1, "B", 1,
                                           { std::ptrdiff_t(self.Size()*self.Stride()) }, { std::ptrdiff_t(1) });
                 }))
    .def ("NumPy", [] (py::object self)
          {
            auto & els = py::cast<T_SURFELEMENTS&>(self);
            py::list names, formats, offsets;
            auto np = py::module_::import_("numpy");
            auto add = [&] (const char * name, py::object format, std::ptrdiff_t offset)
            { names.append (name); formats.append (format); offsets.append (offset); };
            add ("nodes", np.attr("dtype")("(" + ToString(els.Width()) + ",)i4"), els.GetLayout().offset[0]);
            add ("index", np.attr("dtype")("i4"), offsetof(Element2dHeader, index));
            add ("type", np.attr("dtype")("u1"), offsetof(Element2dHeader, typ));
            add ("refine", np.attr("dtype")("?"), offsetof(Element2dHeader, refflag));
            add ("curved", np.attr("dtype")("?"), offsetof(Element2dHeader, is_curved));
            py::dict spec;
            spec["names"] = names; spec["formats"] = formats; spec["offsets"] = offsets; spec["itemsize"] = els.Stride();
            return np.attr("frombuffer")(self, np.attr("dtype")(spec));
          })
    ;

  py::class_<Segment>(m, "Element1D")
    .def(py::new_([](py::list vertices, py::list surfaces, int index, int edgenr,
                     py::list trignums)
                  {
                    Segment * newel = new Segment();
                    for (int i = 0; i < 2; i++)
                      (*newel)[i] = py::extract<PointIndex>(vertices[i])();
                    newel -> SetIndex(EdgeRegionIndex::FromNr1(index));
                    for(auto i : Range(len(trignums)))
                      newel->GeomInfo(i).trignum = py::cast<int>(trignums[i]);
                    if (len(surfaces))
                      {
                        // surfnr1/surfnr2 removed from Segment - surfaces are on EdgeRegion
                      }
                    return newel;
                  }),
          py::arg("vertices"),
           py::arg("surfaces")=py::list(),
           py::arg("index")=0,
           py::arg("edgenr")=1,
           py::arg("trignums")=py::list(), // for stl
         "create segment element"
         )
    .def("__repr__", &ToString<Segment>)
    .def_prop_ro("type", &Segment::GetType)
    .def_prop_ro("vertices", 
                  FunctionPointer ([](const Segment & self) -> py::list
                                   {
                                     py::list li;
                                     for (int i = 0; i < 2; i++)
                                       li.append (py::cast(self[i]));
                                     return li;
                                   }))
    .def_prop_ro("points", 
                  FunctionPointer ([](const Segment & self) -> py::list
                                   {
                                     py::list li;
                                     for (int i = 0; i < self.GetNP(); i++)
                                       li.append (py::cast(self[i]));
                                     return li;
                                   }))
    .def_prop_ro("surfaces", 
                  FunctionPointer ([](const Segment & self) -> py::list
                                   {
                                     throw py::attribute_error("'surfaces' removed from Segment - use mesh.EdgeDescriptor(seg.edsi).surfnr instead");
                                     return py::list();
                                   }))
    .def_prop_rw("index",
                  [](const Segment &self)
                  {
                    return self.GetIndex().Nr1();
                  },
                  [](Segment& self, int index)
                  {
                    self.SetIndex(EdgeRegionIndex::FromNr1(index));
                  })
    .def_prop_rw("edgenr",
                  [](const Segment & self) -> int
                  {
                    throw py::attribute_error("'edgenr' removed from Segment - use mesh.EdgeDescriptor(seg.index).edgenr instead");
                    return 0;
                  },
                  [](Segment& self, int edgenr)
                  {
                    throw py::attribute_error("'edgenr' removed from Segment - use mesh.EdgeDescriptor(seg.index).edgenr instead");
                  })
    .def_prop_rw("singular",
                  [](const Segment & seg) -> double {
                    // singedge_left/right now live on the EdgeRegion; access via mesh.GetEdgeDescriptor(seg.edsi)
                    throw py::attribute_error("singular is now on EdgeDescriptor, use mesh.GetEdgeDescriptor(seg.edsi).SingEdgeLeft()");
                    return 0;
                  },
                  [](Segment & seg, double sing) {
                    throw py::attribute_error("singular is now on EdgeDescriptor, use mesh.GetEdgeDescriptor(seg.edsi).SetSingEdgeLeft/Right()");
                  })
    ;

  if(ngcore_have_numpy)
  {
    // element_info tables indexed by element type, e.g. ElementNP[els.NumPy()["type"]]
    auto export_table = [&] (const char * name, const auto & table)
    {
      NumpyArray<int8_t> arr (table.size(), table.data());   // copies the constexpr table
      arr.Object().attr("setflags")(py::arg("write")=false);
      m.attr(name) = arr.Object();
    };
    export_table ("ElementNP", element_info::np);           // number of points
    export_table ("ElementNV", element_info::nv);           // number of vertices
    export_table ("ElementNEdges", element_info::nedges);
    export_table ("ElementNFaces", element_info::nfaces);

    if (ngcore_have_numpy)
      RegisterNumpyDtype<Segment>({
          { "nodes", py::module_::import_("numpy").attr("dtype")("(3,)i4"), Segment::OffsetPnums() },
          // index is 1-based (0 = invalid)
          { "index", NumpyDtype<int>(), Segment::OffsetIndex() } });
  }

  py::class_<Element0d>(m, "Element0D")
    .def(py::new_([](PointIndex vertex, int index)
                  {
                    Element0d * instance = new Element0d;
                    instance->pnum = vertex;
                    instance->SetIndex(VertexRegionIndex::FromNr1(index));
                    return instance;
                  }),
         py::arg("vertex"),
         py::arg("index")=1,
         "create point element"
         )
    .def("__repr__", &ToString<Element0d>)
    .def_prop_rw("index",
                  [](const Element0d & self) { return self.GetIndex().Nr1(); },
                  [](Element0d & self, int index) { self.SetIndex(VertexRegionIndex::FromNr1(index)); })
    .def_prop_ro("vertices", 
                  FunctionPointer ([](const Element0d & self) -> py::list
                                   {
                                     py::list li;
                                     li.append (py::cast(self.pnum));
                                     return li;
                                   }))
    ;
  
  
  


  py::class_<FaceRegion>(m, "FaceDescriptor")
    .def(py::new_([](int surfnr, int domin, int domout, int bc)
                  {
                    FaceRegion * instance = new FaceRegion();
                    instance->SetSurfNr(surfnr);
                    instance->SetDomainIn(domin);
                    instance->SetDomainOut(domout);
                    instance->SetBCProperty(bc);
                             return instance;
                  }),
         py::arg("surfnr")=1, 
         py::arg("domin")=1,
         py::arg("domout")=py::int_(0),
         py::arg("bc")=py::int_(0),
         "create facedescriptor")
    .def(InitValue<FaceRegion, const FaceRegion&>())
    
    .def("__str__", &ToString<FaceRegion>)
    .def("__repr__", &ToString<FaceRegion>)
    .def_prop_rw("surfnr", &FaceRegion::SurfNr, &FaceRegion::SetSurfNr)
    .def_prop_rw("domin", &FaceRegion::DomainIn, &FaceRegion::SetDomainIn)
    .def_prop_rw("domout", &FaceRegion::DomainOut, &FaceRegion::SetDomainOut)
    .def_prop_rw("domin_singular", &FaceRegion::DomainInSingular, &FaceRegion::SetDomainInSingular)
    .def_prop_rw("domout_singular", &FaceRegion::DomainOutSingular, &FaceRegion::SetDomainOutSingular)

    .def_prop_rw("bc", &FaceRegion::BCProperty, &FaceRegion::SetBCProperty)
    .def_prop_rw("bcname",
                  [](FaceRegion & self) -> string { return self.GetBCName(); },
                  [](FaceRegion & self, string name) { self.SetBCName(name); }
                  )
    .def_prop_rw("color",
                  [](const FaceRegion& self)
                  {
                    auto sc = self.SurfColour();
                    return py::make_tuple(sc[0], sc[1], sc[2], sc[3]);
                  },
                  [](FaceRegion& self, py::tuple col)
                  {
                    Vec<4> sc = 1;
                    sc[0] = py::cast<double>(col[0]);
                    sc[1] = py::cast<double>(col[1]);
                    sc[2] = py::cast<double>(col[2]);
                    if(py::len(col) > 3)
                      sc[3] = py::cast<double>(col[3]);
                    self.SetSurfColour(sc);
                  }
                  )
    .def_prop_rw("transparency",
                  [](const FaceRegion& self)
                  {
                    return self.SurfColour()[3];
                  },
                  [](FaceRegion& self, double val)
                  {
                    auto sc = self.SurfColour();
                    sc[3] = val;
                    self.SetSurfColour(sc);
                  })
    ;

  py::class_<EdgeRegion>(m, "EdgeDescriptor")
    .def(py::init<>())
    .def("__repr__", [](const EdgeRegion & self) {
      return string("EdgeDescriptor(edgenr=") + to_string(self.EdgeNr()) +
             ", surfnr=(" + to_string(self.SurfNr(0)) + "," + to_string(self.SurfNr(1)) +
             "), domin=" + to_string(self.DomainIn()) +
             ", domout=" + to_string(self.DomainOut()) +
             ", name=" + self.GetName() + ")";
    })
    .def_prop_rw("edgenr", &EdgeRegion::EdgeNr, &EdgeRegion::SetEdgeNr)
    .def_prop_rw("surfnr",
                  [](const EdgeRegion & self) {
                    return py::make_tuple(self.SurfNr(0), self.SurfNr(1));
                  },
                  [](EdgeRegion & self, py::tuple s) {
                    self.SetSurfNr(0, py::cast<int>(s[0]));
                    self.SetSurfNr(1, py::cast<int>(s[1]));
                  })
    .def_prop_rw("name", &EdgeRegion::GetName, &EdgeRegion::SetName)
    .def_prop_rw("singedge_left", &EdgeRegion::SingEdgeLeft, &EdgeRegion::SetSingEdgeLeft)
    .def_prop_rw("singedge_right", &EdgeRegion::SingEdgeRight, &EdgeRegion::SetSingEdgeRight)
    .def_prop_rw("tlosurf", &EdgeRegion::TLOSurface, &EdgeRegion::SetTLOSurface)
    .def_prop_rw("domin", &EdgeRegion::DomainIn, &EdgeRegion::SetDomainIn)
    .def_prop_rw("domout", &EdgeRegion::DomainOut, &EdgeRegion::SetDomainOut)
    .def_prop_rw("index", [](const EdgeRegion & self) { return self.GetIndex().Nr1(); }, [](EdgeRegion & self, int i) { self.SetIndex(FaceRegionIndex::FromNr1(i)); })
    .def_prop_rw("fdindex", [](const EdgeRegion & self) { return self.GetIndex().Nr1(); }, [](EdgeRegion & self, int i) { self.SetIndex(FaceRegionIndex::FromNr1(i)); })

    ;

  py::implicitly_convertible< int, SurfaceElementIndex>();
  if (ngcore_have_numpy) RegisterNumpyDtype<SurfaceElementIndex>({ { "i", NumpyDtype<int>(), 0 } });
  ExportArray<SurfaceElementIndex, SurfaceElementIndex>(m);
  
  py::implicitly_convertible< int, ElementIndex>();
  if (ngcore_have_numpy) RegisterNumpyDtype<ElementIndex>({ { "i", NumpyDtype<int>(), 0 } });
  ExportArray<ElementIndex, ElementIndex>(m);
  
  ExportArray<Segment,SegmentIndex>(m);
  ExportArray<Element0d, PointElementIndex>(m);
  ExportArray<MeshPoint,PointIndex>(m);
  py::class_<FaceRegionIndex>(m, "FaceDescriptorIndex")
    .def(py::new_([](int nr0) { return FaceRegionIndex::FromNr0(nr0); }), py::arg("nr0"), "from 0-based position")
    .def("__repr__", &ToString<FaceRegionIndex>)
    .def("__int__", [](FaceRegionIndex i) { return i.Nr1(); })
    .def_prop_ro("nr0", [](FaceRegionIndex i) { return i.Nr0(); })
    .def_prop_ro("nr1", [](FaceRegionIndex i) { return i.Nr1(); });
  py::implicitly_convertible<int, FaceRegionIndex>();
  py::class_<EdgeRegionIndex>(m, "EdgeDescriptorIndex")
    .def(py::new_([](int nr0) { return EdgeRegionIndex::FromNr0(nr0); }), py::arg("nr0"), "from 0-based position")
    .def("__repr__", &ToString<EdgeRegionIndex>)
    .def("__int__", [](EdgeRegionIndex i) { return i.Nr1(); })
    .def_prop_ro("nr0", [](EdgeRegionIndex i) { return i.Nr0(); })
    .def_prop_ro("nr1", [](EdgeRegionIndex i) { return i.Nr1(); });
  py::implicitly_convertible<int, EdgeRegionIndex>();
  ExportArray<FaceRegion, FaceRegionIndex>(m);
  ExportArray<EdgeRegion, EdgeRegionIndex>(m);



  string export_docu = "Export mesh to other file format. Supported formats are:\n";
  Array<string> export_formats;
  for(auto & kv : UserFormatRegister::getFormats()) {
    const auto e = kv.second;
    if(e.write) {
      string s = '\t'+e.format+"\t("+e.extensions[0];
      for(auto & ext : e.extensions.Range(1, e.extensions.Size()))
        s += ", "+ext;
      s += ")\n";
      export_formats.Append(s);
    }
  }
  QuickSort(export_formats);
  for(const auto & s : export_formats)
    export_docu += s;

  py::implicitly_convertible< int, PointIndex>();

  py::class_<PointGeomInfo>(m, "PointGeomInfo")
    .def(py::init<>())
    .def_rw("trignum", &PointGeomInfo::trignum)
    .def_rw("u", &PointGeomInfo::u)
    .def_rw("v", &PointGeomInfo::v)
  ;

  py::class_<EdgePointGeomInfo>(m, "EdgePointGeomInfo")
    .def(py::init<>())
    .def_rw("dist", &EdgePointGeomInfo::dist)
    .def_prop_rw("u", [](EdgePointGeomInfo &self) { return self.gi.u; }, [](EdgePointGeomInfo &self, double val) { self.gi.u = val; })
    .def_prop_rw("v", [](EdgePointGeomInfo &self) { return self.gi.v; }, [](EdgePointGeomInfo &self, double val) { self.gi.v = val; })
  ;

  class NetgenGeometryTrampoline : public NetgenGeometry {
    public:
      NB_TRAMPOLINE(NetgenGeometry);
      NetgenGeometryTrampoline() : NetgenGeometry() { }

      Vec<3> GetNormal (int surfind, const Point<3> &p, const PointGeomInfo *gi) const override {
        py::gil_scoped_acquire gil;
        if (auto overload = PyGetOverride(nb_trampoline, "GetNormal"))
          return py::cast<Vec<3>> (overload(surfind, p, gi));
        else
            throw Exception ("GetNormal not implemented");
      }
      PointGeomInfo ProjectPoint(int surfind, Point<3> & p) const override {
        py::gil_scoped_acquire gil;
        if (auto overload = PyGetOverride(nb_trampoline, "ProjectPoint"))
          return py::cast<PointGeomInfo> (overload(surfind, py::cast(p, py::rv_policy::reference)));
        else
            throw Exception ("ProjectPoint not implemented");
      }

      void ProjectPointEdge(int surfind, int surfind2, Point<3> & p,
                                    EdgePointGeomInfo* gi = nullptr, int edgenr = -1) const override {
        py::gil_scoped_acquire gil;
        if (auto overload = PyGetOverride(nb_trampoline, "ProjectPointEdge"))
          overload(surfind, surfind2,
              py::cast(p, py::rv_policy::reference),
              py::cast(gi, py::rv_policy::reference));
        throw Exception ("ProjectPointEdge not implemented");
      }

      bool ProjectPointGI(int surfind, Point<3> & p,
                                  PointGeomInfo & gi) const override {
        py::gil_scoped_acquire gil;
        if (auto overload = PyGetOverride(nb_trampoline, "ProjectPointGI"))
          return py::cast<bool> (overload(surfind, p, gi));
        else if (auto overload = PyGetOverride(nb_trampoline, "ProjectPoint"))
            return py::cast<bool> (overload(surfind, py::cast(p, py::rv_policy::reference)));
        else
            throw Exception ("Neither ProjectPointGI nor ProjectPoint implemented");
      }

      bool CalcPointGeomInfo(int surfind, PointGeomInfo& gi,
                                     const Point<3> & p3) const override {
        py::gil_scoped_acquire gil;
        if (auto overload = PyGetOverride(nb_trampoline, "CalcPointGeomInfo"))
          return py::cast<bool> (overload(surfind, py::cast(gi, py::rv_policy::reference), p3));
        else
            throw Exception ("CalcPointGeomInfo not implemented");
      }

      void PointBetweenEdge(const Point<3> & p1, const Point<3> & p2,
                                    double secpoint,
                                    int surfi1, int surfi2,
                                    const EdgePointGeomInfo & ap1,
                                    const EdgePointGeomInfo & ap2,
                                    Point<3> & newp,
                                    EdgePointGeomInfo & newgi,
                                    int edgenr) const override {
        py::gil_scoped_acquire gil;
        if (auto overload = PyGetOverride(nb_trampoline, "PointBetweenEdge"))
          overload(p1, p2, secpoint, surfi1, surfi2, ap1, ap2,
              py::cast(newp, py::rv_policy::reference),
              py::cast(newgi, py::rv_policy::reference));
        else
            throw Exception ("PointBetweenEdge not implemented");
      }

      void PointBetween(const Point<3> & p1, const Point<3> & p2,
                                double secpoint,
                                int surfi,
                                const PointGeomInfo & gi1,
                                const PointGeomInfo & gi2,
                                Point<3> & newp,
                                PointGeomInfo & newgi) const override {
        py::gil_scoped_acquire gil;
        if (auto overload = PyGetOverride(nb_trampoline, "PointBetween"))
          overload(p1, p2, secpoint, surfi, gi1, gi2,
              py::cast(newp, py::rv_policy::reference),
              py::cast(newgi, py::rv_policy::reference));
        else
            throw Exception ("PointBetween not implemented");
      }

      Vec<3> GetTangent(const Point<3> & p, int surfi1,
                                int surfi2,
                                const EdgePointGeomInfo & egi,
                                int edgenr = -1) const override {
        py::gil_scoped_acquire gil;
        if (auto overload = PyGetOverride(nb_trampoline, "GetTangent"))
          return py::cast<Vec<3>> (overload(p, surfi1, surfi2, egi));
        throw Exception ("GetTangent not implemented");
      }

    };

  py::class_<GeometryShape>
    (m, "GeometryShape", "Vertex, edge, face or solid of a NetgenGeometry with its meshing properties")
    .def_ro("nr", &GeometryShape::nr, "0-based number in the geometry")
    .def_prop_rw("name",
                  [] (GeometryShape & s) -> py::object
                  { return s.properties.name ? py::cast(*s.properties.name) : py::none(); },
                  [] (GeometryShape & s, optional<string> name) { s.properties.name = name; },
                  "name of the boundary, material, edge or vertex")
    .def_prop_rw("maxh",
                  [] (GeometryShape & s) { return s.properties.maxh; },
                  [] (GeometryShape & s, double maxh) { s.properties.maxh = maxh; })
    .def_prop_rw("hpref",
                  [] (GeometryShape & s) { return s.properties.hpref; },
                  [] (GeometryShape & s, double hpref) { s.properties.hpref = hpref; },
                  "number of geometric refinement levels towards this shape")
    .def_prop_rw("layer",
                  [] (GeometryShape & s) { return s.properties.layer; },
                  [] (GeometryShape & s, int layer) { s.properties.layer = layer; },
                  "mesh size layer")
    .def_prop_rw("col",
                  [] (GeometryShape & s) -> py::object
                  {
                    if(!s.properties.col) return py::none();
                    auto c = *s.properties.col;
                    return py::make_tuple(c[0], c[1], c[2], c[3]);
                  },
                  [] (GeometryShape & s, std::vector<double> c)
                  {
                    if(c.size() == 3) c.push_back(1.0);
                    if(c.size() != 4) throw Exception("col needs 3 or 4 entries");
                    s.properties.col = Vec<4>(c[0], c[1], c[2], c[3]);
                  }, "color (r,g,b[,alpha])")
    ;
  py::class_<GeometryVertex, GeometryShape>
    (m, "GeometryVertex")
    .def_prop_ro("p", [] (GeometryVertex & v) { return v.GetPoint(); })
    ;
  py::class_<GeometryEdge, GeometryShape>
    (m, "GeometryEdge")
    .def_prop_ro("start", [] (GeometryEdge & e) { return e.GetStartVertex().nr; })
    .def_prop_ro("end", [] (GeometryEdge & e) { return e.GetEndVertex().nr; })
    .def_prop_ro("length", [] (GeometryEdge & e) { return e.GetLength(); })
    .def_prop_rw("partition",
                  [] (GeometryEdge & e) -> py::object
                  {
                    if(!e.properties.partition) return py::none();
                    py::list l;
                    for(auto t : *e.properties.partition) l.append(t);
                    return l;
                  },
                  [] (GeometryEdge & e, optional<std::vector<double>> val)
                  {
                    e.properties.partition = nullopt;
                    if(!val) return;
                    Array<double> partition;
                    for(auto t : *val) partition.Append(t);
                    e.properties.partition = std::move(partition);
                  }, "edge parameters in (0,1) of the mesh points")
    .def("__call__", [] (GeometryEdge & e, double t) { return e.GetPoint(t); },
         py::arg("t"), "point at the edge parameter t in [0,1]")
    ;
  py::class_<GeometryFace, GeometryShape>
    (m, "GeometryFace")
    .def_ro("domin", &GeometryFace::domin, "0-based solid behind the face, -1 for outside")
    .def_ro("domout", &GeometryFace::domout, "0-based solid in front of the face, -1 for outside")
    .def_prop_rw("quad_dominated",
                  [] (GeometryFace & f) { return f.properties.quad_dominated; },
                  [] (GeometryFace & f, optional<bool> quad) { f.properties.quad_dominated = quad; })
    .def_prop_ro("edges", [] (GeometryFace & f)
                           {
                             py::list l;
                             for(auto e : f.edges) l.append(e->nr);
                             return l;
                           }, "numbers of the edges of the face")
    .def_prop_ro("center", [] (GeometryFace & f) { return f.GetCenter(); })
    .def("Project", [] (GeometryFace & f, Point<3> p)
         {
           auto gi = f.Project(p);
           return py::make_tuple(p, py::make_tuple(gi.u, gi.v));
         }, py::arg("p"), "closest point on the face and its (u,v) parameters")
    .def("Normal", [] (GeometryFace & f, Point<3> p)
         {
           auto gi = f.Project(p);
           return f.GetNormal(p, &gi);
         }, py::arg("p"), "unit normal at the projection of p, pointing from domin to domout")
    ;
  py::class_<GeometrySolid, GeometryShape>
    (m, "GeometrySolid")
    ;

  RegisterPyArchiveCaster<NetgenGeometry>();
  py::class_<NetgenGeometry, NetgenGeometryTrampoline>(m, "NetgenGeometry", py::dynamic_attr())
    .def(py::init<> ())
    .def("RestrictH", &NetgenGeometry::RestrictH)
    .def_prop_ro("vertices", [] (py::object self)
         {
           py::list l;
           for(auto & v : py::cast<NetgenGeometry&>(self).Vertices())
             l.append(py::cast(v.get(), py::rv_policy::reference_internal, self));
           return l;
         })
    .def_prop_ro("edges", [] (py::object self)
         {
           py::list l;
           for(auto & e : py::cast<NetgenGeometry&>(self).Edges())
             l.append(py::cast(e.get(), py::rv_policy::reference_internal, self));
           return l;
         })
    .def_prop_ro("faces", [] (py::object self)
         {
           py::list l;
           for(auto & f : py::cast<NetgenGeometry&>(self).Faces())
             l.append(py::cast(f.get(), py::rv_policy::reference_internal, self));
           return l;
         })
    .def_prop_ro("solids", [] (py::object self)
         {
           py::list l;
           for(auto & s : py::cast<NetgenGeometry&>(self).Solids())
             l.append(py::cast(s.get(), py::rv_policy::reference_internal, self));
           return l;
         })
    .def("_visualizationData", [] (NetgenGeometry & self, double deflection, double angle)
         {
           GeometryVisualizationData vis;
           {
             py::gil_scoped_release release;
             vis = self.GetVisualizationData(deflection, angle);
           }
           py::dict res;
           res["vertices"] = MoveToNumpy(vis.vertices);
           res["edges"] = MoveToNumpy(vis.edges);
           res["edge_indices"] = MoveToNumpy(vis.edge_indices);
           res["edge_colors"] = MoveToNumpy(vis.edge_colors);
           res["indices"] = MoveToNumpy(vis.indices);
           res["normals"] = MoveToNumpy(vis.normals);
           res["face_colors"] = MoveToNumpy(vis.face_colors);
           res["vertex_points"] = MoveToNumpy(vis.vertex_points);
           res["vertex_colors"] = MoveToNumpy(vis.vertex_colors);
           res["min"] = MoveToNumpy(vis.min);
           res["max"] = MoveToNumpy(vis.max);
           return res;
         }, py::arg("deflection")=0.01, py::arg("angle")=0.5,
         "triangulation of faces and polylines of edges for drawing")
    .def("Identify", [] (NetgenGeometry & self, GeometryShape & me, GeometryShape & you,
                         string name, Identifications::ID_TYPE type, optional<Transformation<3>> trafo)
         {
           self.Identify(me, you, name, type, trafo);
         }, py::arg("me"), py::arg("you"), py::arg("name"),
         py::arg("type") = Identifications::PERIODIC, py::arg("trafo") = nullopt,
         "Identify vertices, edges or faces for periodic meshing, trafo maps me onto you, "
         "default is the translation between the centers. Edges and vertices of identified "
         "faces are identified automatically.")
    .def("GenerateMesh", [](shared_ptr<NetgenGeometry> geo, MeshingParameters * pars,
                            NgMPI_Comm comm, shared_ptr<Mesh> mesh, py::kwargs kwargs)
         {
           MeshingParameters mp;
           if(pars) mp = *pars;
           CreateMPfromKwargs(mp, kwargs);
           py::gil_scoped_release gil_release;
           if(!mesh)
             mesh = make_shared<Mesh>();
           mesh->SetCommunicator(comm);
           mesh->SetGeometry(geo);
           if(comm.Rank() == 0)
             {
               SetGlobalMesh(mesh);
               if(geo->GenerateMesh(mesh, mp) != 0)
                 throw Exception("Meshing failed!");
               ng_geometry = geo;
               if(comm.Size() > 1)
                 mesh->Distribute();
             }
           else
             mesh->SendRecvMesh();
           return mesh;
         }, py::arg("mp") = nullptr, py::arg("comm") = NgMPI_Comm{}, py::arg("mesh") = nullptr,
         py::arg("kwargs"), meshingparameter_description.c_str())
             ;
  
  RegisterPyArchiveCaster<Mesh>();
  py::class_<Mesh>(m, "Mesh")
    .def(py::new_( [] (int dim, NgMPI_Comm comm)
                   {
                     auto mesh = make_shared<Mesh>();
                     mesh->SetCommunicator(comm);
                     mesh -> SetDimension(dim);
                     SetGlobalMesh(mesh);  // for visualization
                     mesh -> SetGeometry (nullptr);
                     return mesh;
                   } ),
         py::arg("dim")=3, py::arg("comm")=NgMPI_Comm{}
         )

    
    .def(NGSPickle<Mesh>())
    .def_prop_ro("comm", [](const Mesh & amesh) -> NgMPI_Comm
                           { return amesh.GetCommunicator(); },
                           "MPI-communicator the Mesh lives in")
    /*
    .def("__init__",
         [](Mesh *instance, int dim)
                           {
                             new (instance) Mesh();
                             instance->SetDimension(dim);
                           },
           py::arg("dim")=3
          )
    */
    
    .def_prop_ro("_timestamp", &Mesh::GetTimeStamp)
    .def_prop_ro("ne", [](Mesh& m) { return m.GetNE(); })
    .def_prop_ro("bounding_box", [](Mesh& m) {
          Point<3> pmin, pmax;
          m.GetBox(pmin, pmax);
          return py::make_tuple( Point<3>(pmin),Point<3>(pmax));
    })
    .def("Partition", [](shared_ptr<Mesh> self, int numproc, bool root_participates) {
        self->ParallelMetis(numproc, root_participates);
      }, py::arg("numproc"), py::arg("root_participates")=true)
    .def("OrderElements", [](shared_ptr<Mesh> self) {
        self->OrderElements();
      })
    
    .def("Distribute", [](shared_ptr<Mesh> self, NgMPI_Comm comm, bool root_participates) {
        self->SetCommunicator(comm);
        if(comm.Size()==1) return self;
        if(comm.Rank()==0) self->Distribute(root_participates);
        else self->SendRecvMesh();
        return self;
      }, py::arg("comm"), py::arg("root_participates")=true,
      "Collective: partition the mesh of rank 0 and distribute it over the communicator.\n"
      "Every rank gets a part; root_participates=False leaves rank 0 empty (legacy master layout).")
    .def_static("Receive", [](NgMPI_Comm comm) -> shared_ptr<Mesh> {
        auto mesh = make_shared<Mesh>();
        mesh->SetCommunicator(comm);
        mesh->SendRecvMesh();
        return mesh;
      }, py::arg("comm"))
    .def("Gather", [](const Mesh & self, int root) -> py::object {
        shared_ptr<Mesh> gathered;
        {
          py::gil_scoped_release release;
          gathered = self.GatherToRoot(root);
        }
        if (gathered) return py::cast(gathered);
        return py::none();
      }, py::arg("root")=0,
      "Collective over the mesh communicator: returns the whole mesh on rank root, None on the other ranks")
    .def("Load",  FunctionPointer 
         ([](shared_ptr<Mesh> self, const string & filename)
          {

            auto comm = self->GetCommunicator();
            int id = comm.Rank();
            int ntasks = comm.Size();
            auto & mesh = self;

            {
              ifstream infile(filename.c_str());
              if(!infile.good())
                throw NgException(string("Error opening file ") + filename);
            }

            if ( filename.find(".vol") == string::npos )
              {
                if(ntasks>1)
                  throw NgException("Not sure what to do with this?? Does this work with MPI??");
                mesh->SetCommunicator(comm);
                ReadFile(*mesh,filename.c_str());
                //mesh->SetGlobalH (mparam.maxh);
                //mesh->CalcLocalH();
                return;
              }

            istream * infile = nullptr;
            Array<char> buf; // for distributing geometry!
            int strs;

            if( id == 0) {
              if (filename.length() > 8 && filename.substr (filename.length()-8, 8) == ".vol.bin")
                mesh -> Load(filename);
              else if (filename.substr (filename.length()-3, 3) == ".gz")
                infile = new igzstream (filename.c_str());
              else
                infile = new ifstream (filename.c_str());

              if(infile)
                {
                  mesh -> Load(*infile);
                  // make string from rest of file (for geometry info!)
                  // (this might be empty, in which case we take the global ng_geometry)
                  stringstream geom_part;
                  geom_part << infile->rdbuf();
                  string geom_part_string = geom_part.str();
                  strs = geom_part_string.size();
                  // buf = new char[strs];
                  buf.SetSize(strs);
                  memcpy(buf.Data(), geom_part_string.c_str(), strs*sizeof(char));
                  delete infile;
                }


              if (ntasks > 1)
                {

                  char * weightsfilename = new char [filename.size()+1];
                  strcpy (weightsfilename, filename.c_str());            
                  weightsfilename[strlen (weightsfilename)-3] = 'w';
                  weightsfilename[strlen (weightsfilename)-2] = 'e';
                  weightsfilename[strlen (weightsfilename)-1] = 'i';

                  ifstream weightsfile(weightsfilename);      
                  delete [] weightsfilename;  
          
                  if (!(weightsfile.good()))
                    {
                      // cout << "regular distribute" << endl;
                      mesh -> Distribute();
                    }
                  else
                    {
                      char str[20];   
                      bool endfile = false;
                      int n, dummy;
              
                      Array<int> segment_weights;
                      Array<int> surface_weights;
                      Array<int> volume_weights;
              
                      while (weightsfile.good() && !endfile)
                        {
                          weightsfile >> str;
                  
                          if (strcmp (str, "edgeweights") == 0)
                            {
                              weightsfile >> n;
                              segment_weights.SetSize(n);
                              for (int i = 0; i < n; i++)
                                weightsfile >> dummy >> segment_weights[i];
                            }
                  
                          if (strcmp (str, "surfaceweights") == 0)
                            {
                              weightsfile >> n;
                              surface_weights.SetSize(n);
                              for (int i=0; i<n; i++)
                                weightsfile >> dummy >> surface_weights[i];
                            }
                  
                          if (strcmp (str, "volumeweights") == 0)
                            {
                              weightsfile >> n;
                              volume_weights.SetSize(n);
                              for (int i=0; i<n; i++)
                                weightsfile >> dummy >> volume_weights[i];
                            }
                  
                          if (strcmp (str, "endfile") == 0)
                            endfile = true;  
                        }     
              
                      mesh -> Distribute(volume_weights, surface_weights, segment_weights);
                    }
                } // ntasks>1 end
            } // id==0 end
            else {
              mesh->SendRecvMesh();
            }

            comm.Bcast(buf);   // geometry string, no-op on one rank

            shared_ptr<NetgenGeometry> geo;
            if(buf.Size()) { // if we had geom-info in the file, take it
              istringstream geom_infile(string((const char*)buf.Data(), buf.Size()));
              geo = GeometryRegister().LoadFromMeshFile(geom_infile);
            }
            if(geo!=nullptr) mesh->SetGeometry(geo);
            else if(ng_geometry!=nullptr) mesh->SetGeometry(ng_geometry);
          }),py::call_guard<py::gil_scoped_release>())
    .def("Save", static_cast<void(Mesh::*)(const filesystem::path & name)const>(&Mesh::Save),py::call_guard<py::gil_scoped_release>())
    .def("Export",
         [] (Mesh & self, string filename, string format)
          {
            if (WriteUserFormat (format, self, filename))
                throw Exception ("Nothing known about format"+format);
          },
         py::arg("filename"), py::arg("format"), export_docu.c_str(),
         py::call_guard<py::gil_scoped_release>())
    
    .def_prop_rw("dim", &Mesh::GetDimension, &Mesh::SetDimension)

    .def("EnablePreviewBuffer", &Mesh::EnablePreviewBuffer, py::arg("enable")=true,
         py::call_guard<py::gil_scoped_release>(),
         "Collect surface triangles during meshing for a live preview, see TakePreviewTriangles")
    .def("TakePreviewTriangles", [] (Mesh & self, bool with_edges) -> py::tuple
         {
           std::vector<float> coords;
           std::vector<int> faces, reset;
           std::vector<uint8_t> edges;
           {
             py::gil_scoped_release release;
             self.TakePreview (coords, faces, reset, edges);
           }
           Py_ssize_t n = faces.size();
           NumpyArray<float> np_coords({ n, Py_ssize_t(3), Py_ssize_t(3) });
           NumpyArray<int32_t> np_faces(n);
           NumpyArray<int32_t> np_reset(Py_ssize_t(reset.size()));
           std::copy (coords.begin(), coords.end(), np_coords.mutable_data());
           std::copy (faces.begin(), faces.end(), np_faces.mutable_data());
           std::copy (reset.begin(), reset.end(), np_reset.mutable_data());
           if (!with_edges)
             return py::make_tuple (np_coords, np_faces, np_reset);
           NumpyArray<uint8_t> np_edges(n);
           std::copy (edges.begin(), edges.end(), np_edges.mutable_data());
           return py::make_tuple (np_coords, np_faces, np_reset, np_edges);
         }, py::arg("edges")=false,
         "Returns (coords (n,3,3) float32, faces (n,) int32, reset (k,) int32) collected since the last call.\n"
         "Triangles of faces listed in reset (-1: all) delivered earlier must be dropped before appending coords.\n"
         "With edges=True additionally returns edge_mask (n,) uint8: bit k set if triangle edge (vk,v(k+1)%3)\n"
         "is an element edge, unset for diagonals of split quads/polygons.")

    .def("Elements3D",
         [] (Mesh & self) -> T_VOLELEMENTS & { return self.VolumeElements(); },
         py::rv_policy::reference_internal)

    .def("Elements2D",
         [] (Mesh & self) -> T_SURFELEMENTS & { return self.SurfaceElements(); },
         py::rv_policy::reference_internal)

    .def("Elements1D", 
         static_cast<Array<Segment, SegmentIndex>&(Mesh::*)()> (&Mesh::LineSegments),
         py::rv_policy::reference)

    .def("Elements0D", FunctionPointer([] (Mesh & self) -> Array<Element0d, PointElementIndex>&
                                       {
                                         return self.pointelements;
                                       } ),
         py::rv_policy::reference)

    .def("Points", 
         static_cast<Mesh::T_POINTS&(Mesh::*)()> (&Mesh::Points),
         py::rv_policy::reference)

    .def("Coordinates", [](py::handle self_h) {
        Mesh & self = py::cast<Mesh&>(self_h);
        // numpy view into the point coordinates, the mesh is kept alive by the array
        double * data = &self.Points()[IndexBASE<PointIndex>()](0);
        return py::ndarray<py::numpy, double, py::ndim<2>>
          (data, { self.Points().Size(), size_t(self.GetDimension()) }, self_h,
           { int64_t(sizeof(MeshPoint)/sizeof(double)), 1 }).cast();
      })
    .def_prop_ro("parentelements", [](Mesh & self) {
      return FlatArray(self.mlparentelement);
    }, py::keep_alive<0,1>())
    .def_prop_ro("parentsurfaceelements", [](Mesh & self) {
      return FlatArray(self.mlparentsurfaceelement);
    }, py::keep_alive<0,1>())
    .def_prop_ro("macromesh", [](Mesh & self) {
      auto coarsemesh = make_shared<Mesh>();
      *coarsemesh = *self.coarsemesh;
      return coarsemesh;
    }, "mesh before hp-refinement")
    .def("MacroElementNr", [](Mesh & self, int elnr, optional<int> dim) {
      // cout << "hpels = " << self.hpelements->Size() << endl;
      // return self.GetHpElnr(ElementIndex(elnr));
      if (!dim) dim = self.GetDimension();
      switch (*dim)
        {
        case 2:
          return (*self.hpelements)[self.GetHpElnr(SurfaceElementIndex::FromNr0(elnr))].coarse_elnr.Nr0();
        case 3:
          return (*self.hpelements)[self.GetHpElnr(ElementIndex::FromNr0(elnr))].coarse_elnr.Nr0();
        }
      throw Exception ("MacroElementNr not implemented for dim");
    }, py::arg("elnr"), py::arg("dim")=py::none(), "number of macro element of element number elnr")
    .def("FaceDescriptor", [](Mesh & self, int i) -> FaceRegion & { return self.GetFaceDescriptor(FaceRegionIndex::FromNr1(i)); },
         py::rv_policy::reference)
    .def("GetNFaceDescriptors", &Mesh::GetNFD)

    .def("RestrictLocalH", [](Mesh& self, const Point<3>& pnt, double maxh,
                              int layer)
    {
      self.RestrictLocalH(pnt, maxh, layer);
    }, py::arg("p"), py::arg("h"), py::arg("layer")=1)
    .def("FaceDescriptors", 
         // static_cast<Array<Element>&(Mesh::*)()> (&Mesh::FaceDescriptors),
         &Mesh::FaceDescriptors,         
         py::rv_policy::reference)
    .def("EdgeDescriptor", [](Mesh & self, int i) -> EdgeRegion& {
           return self.GetEdgeDescriptor(i);
         }, py::arg("i"), py::rv_policy::reference)
    .def("EdgeDescriptors",
         static_cast<Array<EdgeRegion, EdgeRegionIndex>&(Mesh::*)()>(&Mesh::EdgeDescriptors),
         py::rv_policy::reference)
    
    
    .def("GetNDomains", &Mesh::GetNDomains)
    .def("RegionIncidence", [](Mesh & self, int d1, int d2)
         {
           if (d1 < 0 || d1 > 3 || d2 < 0 || d2 > 3 || d1 == d2)
             throw Exception ("RegionIncidence: needs two different dimensions in 0..3, got "
                              + ToString(d1) + ", " + ToString(d2));
           if (self.GetDimension() >= 2 && self.GetTopology().NeedsUpdate())
             self.UpdateTopology();
           auto inc = self.GetRegionIncidence();
           const auto & tab = inc[d1][d2];
           py::list res;
           for (auto row : tab)
             {
               py::list r;
               for (int o : row) r.append(o);
               res.append(r);
             }
           return res;
         }, py::arg("d1"), py::arg("d2"),
         "for each region (0-based) of entity dimension d1, the regions of entity dimension d2 it touches, computed from the current elements")

    .def("GetVolumeNeighboursOfSurfaceElement", [](Mesh & self, size_t sel)
                                                {
                                                  ElementIndex elnr1, elnr2;
                                                  self.GetTopology().GetSurface2VolumeElement(SurfaceElementIndex::FromNr0(sel), elnr1, elnr2);
                                                  return py::make_tuple(elnr1.Nr1(), elnr2.Nr1());
                                                }, "Returns element nrs of volume element connected to surface element, -1 if no volume element")

    .def("GetNCD2Names", [](Mesh & self) { return self.GetNRegions(self.GetDimension()-2); })
    .def("GetNED", &Mesh::GetNED)
    

    .def("__getitem__", [](Mesh & self, PointIndex id) -> MeshPoint & { return self[id]; },
         py::rv_policy::reference_internal)
    .def("__getitem__", [](const Mesh & self, ElementIndex id) { return self[id]; })
    .def("__getitem__", [](const Mesh & self, SurfaceElementIndex id) { return self[id]; })
    .def("__getitem__", [](Mesh & self, SegmentIndex id) -> Segment & { return self[id]; },
         py::rv_policy::reference_internal)

    .def("__setitem__", [](Mesh & self, PointIndex id, const MeshPoint & mp) { return self[id] = mp; })
    
    .def ("Add", [](Mesh & self, MeshPoint p)
          {
            return self.AddPoint (Point<3>(p));
          })
          
    .def ("Add", [](Mesh & self, const ElementRef & el)
          {
            return self.AddVolumeElement (el);
          })
          
    .def ("Add", [](Mesh & self, const Element2dRef & el)
          {
            return self.AddSurfaceElement (el);
          })

    .def ("Add", [](Mesh & self, const Segment & el, bool project_geominfo)
          {
            if (project_geominfo)
              {
                auto &p1 = self[el[0]];
                auto &p2 = self[el[1]];
                auto geo = self.GetGeometry();
                geo->ProjectPointEdge
                  (0,0,p1,
                   const_cast<EdgePointGeomInfo*>(&el.EPGeomInfo(0)));
                geo->ProjectPointEdge
                  (0,0,p2,
                   const_cast<EdgePointGeomInfo*>(&el.EPGeomInfo(1)));
              }
            return self.AddSegment (el);
          }, py::arg("el"), py::arg("project_geominfo")=false)
          
    .def ("Add", [](Mesh & self, const Element0d & el)
          {
            return self.pointelements.Append (el);
          })

    .def ("Add", [](Mesh & self, const FaceRegion & fd)
          {
            return self.AddFaceDescriptor (fd).Nr1();
          })

    .def ("Add", [](Mesh & self, const EdgeRegion & ed)
          {
            return self.AddEdgeDescriptor (ed).Nr1();
          })

    .def ("AddSingularity", [](Mesh & self, PointIndex pi, double factor)
         {
           self[pi].Singularity(factor);
         })

    .def ("AddPoints", [](Mesh & self, NumpyArray<double> b)
          {
            static Timer timer("Mesh::AddPoints");
            RegionTimer reg(timer);

            if (b.ndim() != 2)
              throw std::runtime_error("AddPoints needs buffer of dimension 2");
            double * ptr = b.data();
            size_t np = b.shape(0), dim = b.shape(1);

            self.Points().SetAllocSize(self.Points().Size()+np);
            if (dim==2)
              for ([[maybe_unused]] auto i : Range(np))
                {
                  self.AddPoint (Point<3>(ptr[0], ptr[1], 0));
                  ptr += 2;
                }
            if (dim==3)
              for ([[maybe_unused]] auto i : Range(np))
                {
                  self.AddPoint (Point<3>(ptr[0], ptr[1], ptr[2]));
                  ptr += 3;
                }
          })
    .def ("AddElements", [](Mesh & self, int dim, int index, NumpyArray<int> b, int base,
                            bool project_geometry)
          {
            static Timer timer("Mesh::AddElements");
            RegionTimer reg(timer);

            if (b.ndim() != 2)
              throw std::runtime_error("AddElements needs buffer of dimension 2");
            struct { Py_ssize_t shape[2]; } info { { Py_ssize_t(b.shape(0)), Py_ssize_t(b.shape(1)) } };
            int * ptr = b.data();
            if (dim == 1)
              {
                // ELEMENT_TYPE type;
                int np = info.shape[1];
                self.LineSegments().SetAllocSize(self.LineSegments().Size()+info.shape[0]);                
                for ([[maybe_unused]] auto i : Range(info.shape[0]))
                  {
                    Segment el;
                    for (int j = 0; j < np; j++)
                      el[j] = PointIndex::FromNr0(ptr[j]-base);
                    el.SetIndex(EdgeRegionIndex::FromNr1(index));

                    if(project_geometry)
                      {
                        // find some point in the mid of trig/quad for
                        // quick + stable uv-projection of all points
                        // auto startp = Center(self[el[0]], self[el[1]]);
                        int edgenr = self.GetEdgeDescriptor(index).EdgeNr();
                        for(auto i : Range(np))
                          self.GetGeometry()->ProjectPointEdge(0, 0, self[el[i]],
                                                               (i<2)?&el.EPGeomInfo(i):nullptr, edgenr);
                      }
                    
                    self.AddSegment(el);
                    ptr += info.shape[1];
                  }
              }
            if (dim == 2)
              {
                ELEMENT_TYPE type;
                int np = info.shape[1];
                switch (np)
                  {
                  case 3: type = TRIG; break;
                  case 4: type = QUAD; break;
                  case 6: type = TRIG6; break;
                  case 8: type = QUAD8; break;
                  default:
                    throw Exception("unsupported 2D element with "+ToString(np)+" points");
                  }
                self.SurfaceElements().SetAllocSize(self.SurfaceElements().Size()+info.shape[0]);                
                for ([[maybe_unused]] auto i : Range(info.shape[0]))
                  {
                    Element2d el(type);
                    for (int j = 0; j < np; j++)
                      el[j] = PointIndex::FromNr0(ptr[j]-base);
                    el.SetIndex(FaceRegionIndex::FromNr1(index));
                    if(project_geometry)
                      {
                        // find some point in the mid of trig/quad for
                        // quick + stable uv-projection of all points
                        auto startp = Center(self[el[0]], self[el[1]], self[el[2]]);
                        int surfnr = self.GetFaceDescriptor(FaceRegionIndex::FromNr1(index)).SurfNr();
                        PointGeomInfo gi = self.GetGeometry()->ProjectPoint(surfnr,
                                                                            startp);
                        for(auto i : Range(np))
                          {
                            el.GeomInfo()[i] = gi;
                            self.GetGeometry()->ProjectPointGI(surfnr,
                                                               self[el[i]],
                                                               el.GeomInfo()[i]);
                          }
                      }
                    self.AddSurfaceElement (el);
                    ptr += info.shape[1];
                  }
              }
            if (dim == 3)
              {
                ELEMENT_TYPE type;
                int np = info.shape[1];
                switch (np)
                  {
                  case 4: type = TET; break;
                  case 5: type = PYRAMID; break;                    
                  case 6: type = PRISM; break;
                  case 8: type = HEX; break;
                  case 10: type = TET10; break;
                  default:
                    throw Exception("unsupported 3D element with "+ToString(np)+" points");
                  }
                self.VolumeElements().SetAllocSize(self.VolumeElements().Size()+info.shape[0]);
                for ([[maybe_unused]] auto i : Range(info.shape[0]))
                  {
                    Element el(type);
                    for (int j = 0; j < np;j ++)
                      el[j] = PointIndex::FromNr0(ptr[j]-base);
                    el.SetIndex(VolumeRegionIndex::FromNr1(index));
                    self.AddVolumeElement (el);
                    ptr += info.shape[1];
                  }
              }
            
          }, py::arg("dim"), py::arg("index"), py::arg("data"), py::arg("base")=0,
          py::arg("project_geometry")=false)
    
    .def ("DeleteSurfaceElement",
          [](Mesh & self, SurfaceElementIndex i)
          {
            return self.Delete(i);
          })
          
    .def ("Compress", [](Mesh & self)
          {
            return self.Compress ();
          } ,py::call_guard<py::gil_scoped_release>())
          
    .def ("ConsistentIdentificationOrdering", &Mesh::ConsistentIdentificationOrdering,
          py::call_guard<py::gil_scoped_release>(),
          "Renumber points such that periodically, close surface/edge and boundary layer offset "
          "identified points are numbered consecutively, then identified elements have consistent "
          "vertex orientations. Call before curving, refinement keeps the consistency")
    .def ("AddRegion", [] (Mesh & self, string name, int dim) -> int
         {
           switch (dim)
             {
             case 3:
               return self.AddRegion(VolumeRegion(name)).Nr1();
             case 2:
               {
                 FaceRegion fd;
                 fd.SetBCName(name);
                 fd.SetBCProperty(self.GetNFD()+1);
                 return self.AddFaceDescriptor(fd).Nr1();
               }
             case 1:
               {
                 EdgeRegion ed;
                 ed.SetName(name);
                 return self.AddEdgeDescriptor(ed).Nr1();
               }
             default:
               return self.AddRegion(VertexRegion(name)).Nr1();
             }
         }, py::arg("name"), py::arg("dim"))

    .def ("GetRegionNames", [] (Mesh & self, optional<int> optdim, optional<int> optcodim)
          {
            int codim;
            if (optdim)
              codim = self.GetDimension() - *optdim;
            else if (optcodim)
              codim = *optcodim;
            else
              throw Exception("either 'dim' or 'codim' must be specified");
            
            int dim = self.GetDimension() - codim;
            std::vector<string> names;
            if (dim == 3 || dim == 0)
              {
                // arrays: unset entries are reported as ""
                for (const auto & name : (dim == 0 ? self.RegionNames<0>() : self.RegionNames<3>()))
                  names.push_back(name ? *name : "");
              }
            else
              for (size_t i = 0; i < self.GetNRegions(dim); i++)
                names.push_back(string(self.GetRegionName(dim, i+1)));
            return names;               
          }, py::arg("dim")=py::none(), py::arg("codim")=py::none())
    
    .def ("SetBCName", &Mesh::SetBCName)
    .def ("GetBCName", FunctionPointer([](Mesh & self, int bc)->string 
                                       { return self.GetBCName(bc); }))
    .def ("SetMaterial", &Mesh::SetMaterial)
    .def ("GetMaterial", FunctionPointer([](Mesh & self, int domnr)
                                         { return string(self.GetMaterial(domnr)); }))

    // codim-2 names: edge descriptors in 3D, vertex names in 2D
    .def ("GetCD2Name", [](Mesh & self, int nr) { return string(self.GetRegionName(self.GetDimension()-2, nr+1)); })
    .def ("SetCD2Name", [](Mesh & self, int nr, const string & name)
          {
            if (self.GetDimension() == 3)
              self.EnsureEdgeDescriptor(nr).SetName((name != "default" && !name.empty()) ? name : "default");
            else
              self.SetCD2Name(nr, name);
          })

    .def ("GetCD3Name", &Mesh::GetCD3Name)
    .def ("SetCD3Name", &Mesh::SetCD3Name)
    .def ("SplitFacesByAdjacentDomains", &Mesh::SplitFacesByAdjacentDomains)
    .def ("GetSubMesh", &Mesh::GetSubMesh, py::arg("domains")="", py::arg("faces")="")
    .def("GetIdentifications", [](Mesh & self) -> py::list
         {
           py::list points;
           for(const auto& pair : self.GetIdentifications().GetIdentifiedPoints())
             {
               auto [pts, nr] = pair.first;
               py::tuple pnts = py::make_tuple(pts[0], pts[1], nr);
               points.append(pnts);
             }
           return points;
         })
    .def ("AddPointIdentification", [](Mesh & self, py::object pindex1, py::object pindex2, int identnr, Identifications::ID_TYPE type)
                           {
                             if(py::extract<PointIndex>(pindex1).check() && py::extract<PointIndex>(pindex2).check())
                               {
                                 self.GetIdentifications().Add (py::extract<PointIndex>(pindex1)(), py::extract<PointIndex>(pindex2)(), identnr);
                                 self.GetIdentifications().SetType(identnr, type); // type = 2 ... periodic
                               }
                           },
          //py::default_call_policies(),
          py::arg("pid1"),
           py::arg("pid2"),
           py::arg("identnr"),
           py::arg("type")=Identifications::PERIODIC)
    .def("IdentifyPeriodicBoundaries", &Mesh::IdentifyPeriodicBoundaries,
         py::arg("identification_name"), py::arg("face1"), py::arg("mapping"),
py::arg("point_tolerance") = -1.)
    .def("GetCurveOrder", [] (Mesh & self)
          {
            return self.GetCurvedElements().GetOrder();
          })
    .def("ExtendCurving", [] (Mesh & self, double quality, double eps, int max_depth,
                                    int max_sweeps, bool reduce, int max_release_passes,
                                    double straighten_tol, int bezier_depth, double beta,
                                    bool move_vertices, int vertex_layers)
          {
            ExtendCurvingParameters params;
            params.quality = quality;
            params.eps = eps;
            params.max_depth = max_depth;
            params.max_sweeps = max_sweeps;
            params.reduce = reduce;
            params.max_release_passes = max_release_passes;
            params.straighten_tol = straighten_tol;
            params.bezier_depth = bezier_depth;
            params.beta = beta;
            params.move_vertices = move_vertices;
            params.vertex_layers = vertex_layers;
            ExtendCurvingInfo info;
            {
              py::gil_scoped_release release;
              info = self.ExtendCurving (params);
            }
            py::dict res;
            res["nbad"] = info.nbad;
            res["ncurved_before"] = info.ncurved_before;
            res["ncurved_after"] = info.ncurved_after;
            res["nreleased"] = info.nreleased;
            res["nremaining"] = info.nremaining;
            res["nundecided"] = info.nundecided;
            res["geometry_error"] = info.geometry_error;
            res["nmoved"] = info.nmoved;
            res["max_vertex_move"] = info.max_vertex_move;
            py::dict causes;
            const char * names[] = { "folded_boundary_face", "all_vertices_on_boundary",
                                     "inner_vertex_behind_curved_face", "corner_with_fixed_edges", "other" };
            for (int i = 0; i < info.causes.Size(); i++) causes[names[i]] = info.causes[i];
            res["causes"] = causes;
            py::list hist;
            for (auto h : info.depth_histogram) hist.append (h);
            res["depth_histogram"] = hist;
            return res;
          },
         py::arg("quality") = 0.2, py::arg("eps") = 0.05, py::arg("max_depth") = 4,
         py::arg("max_sweeps") = 20, py::arg("reduce") = true, py::arg("max_release_passes") = 4,
         py::arg("straighten_tol") = 0., py::arg("bezier_depth") = 3, py::arg("beta") = 5.,
         py::arg("move_vertices") = false, py::arg("vertex_layers") = 1,
         R"doc(Extend the curving of the boundary into the interior to prevent folded elements, reduce the boundary curving where that is not enough)doc")
    .def("CurvedElementQuality", [] (Mesh & self, int bezier_depth)
          {
            Array<double, ElementIndex> lower, upper;
            {
              py::gil_scoped_release release;
              CurvedElementQuality (self, lower, upper, bezier_depth);
            }
            NumpyArray<double> lo(lower.Size()), up(upper.Size());
            auto wl = lo.mutable_unchecked<1>(), wu = up.mutable_unchecked<1>();
            for (auto ei : lower.Range())
              { wl(ei.Nr0()) = lower[ei]; wu(ei.Nr0()) = upper[ei]; }
            return py::make_tuple (lo, up);
          }, py::arg("bezier_depth") = 6,
         "bounds of min det J_curved / det J_straight per volume element")
    .def("GetNrIdentifications", [](Mesh& self)
                                 {
                                   return self.GetIdentifications().GetMaxNr();
                                 })
    .def("GetIdentificationType", [](Mesh& self, int identnr)
                                 {
                                   return self.GetIdentifications().GetType(identnr);
                                 }, py::arg("identnr"))
    .def ("CalcLocalH", &Mesh::CalcLocalH)
    .def ("SetMaxHDomain", [] (Mesh& self, py::list maxhlist)
          {
            Array<double> maxh;
            for(auto el : maxhlist)
              maxh.Append(py::cast<double>(el));
            self.SetMaxHDomain(maxh);
          })
    .def ("GenerateVolumeMesh", 
          [](Mesh & self, MeshingParameters* pars,
             py::kwargs kwargs)
           {
             MeshingParameters mp;
             if(pars) mp = *pars;
             CreateMPfromKwargs(mp, kwargs);
             py::gil_scoped_release gil_release;
             MeshVolume (mp, self);
             OptimizeVolume (mp, self);
           }, py::arg("mp")=nullptr, py::arg("kwargs"),
          meshingparameter_description.c_str())

    .def ("OptimizeVolumeMesh", [](Mesh & self, MeshingParameters* pars)
          {
            MeshingParameters mp;
            if(pars) mp = *pars;
            else mp.optsteps3d = 5;
            OptimizeVolume (mp, self);
          }, py::arg("mp"), py::call_guard<py::gil_scoped_release>())
    .def("SetLocalH",[](Mesh& self, shared_ptr<LocalH> localh, int layer)
         {
           self.SetLocalH(localh, layer);
         }, py::arg("localh"), py::arg("layer")=1)
    .def("GetLocalH", &Mesh::GetLocalH)
    .def ("OptimizeMesh2d", [](Mesh & self, MeshingParameters* pars, int faceindex)
          {
            self.CalcLocalH(0.5);
            MeshingParameters mp;
            if(pars) mp = *pars;
            else mp.optsteps2d = 5;
            if(!self.GetGeometry())
              throw Exception("Cannot optimize surface mesh without geometry!");
            Optimize2d (self, mp, FaceRegionIndex::FromNr1(faceindex));
          }, py::arg("mp")=nullptr, py::arg("faceindex")=0, py::call_guard<py::gil_scoped_release>())
    
    .def ("Refine", FunctionPointer
          ([](Mesh & self, bool adaptive)
           {
             if (!adaptive)
               {
                 self.GetGeometry()->GetRefinement().Refine(self);
                 self.UpdateTopology();
               }
             else
               {
                 BisectionOptions biopt;
                 biopt.usemarkedelements = 1;
                 biopt.refine_p = 0;
                 biopt.refine_hp = 0;
                 /*
                   biopt.onlyonce = onlyonce;
                   if (reftype == NG_REFINE_P)
                   biopt.refine_p = 1;
                   if (reftype == NG_REFINE_HP)
                   biopt.refine_hp = 1;
                 */
                 self.GetGeometry()->GetRefinement().Bisect (self, biopt);
                 self.UpdateTopology();
                 self.GetCurvedElements().SetIsHighOrder (false);
               }
           }), py::arg("adaptive")=false, py::call_guard<py::gil_scoped_release>())
    
    .def("ZRefine", &Mesh::ZRefine)
    .def("Split2Tets", &Mesh::Split2Tets)
    .def ("SplitAlfeld", FunctionPointer
          ([](Mesh & self)
           {
            std::lock_guard<std::mutex> meshlock (self.MajorMutex());
            Refinement & ref = const_cast<Refinement&> (self.GetGeometry()->GetRefinement());
            ::netgen::HPRefinement (self, &ref, SPLIT_ALFELD, 1, 0.5, true, true);
           }
           ), py::call_guard<py::gil_scoped_release>())
    .def ("SplitPowellSabin", FunctionPointer
          ([](Mesh & self)
           {
            std::lock_guard<std::mutex> meshlock (self.MajorMutex());
            Refinement & ref = const_cast<Refinement&> (self.GetGeometry()->GetRefinement());
            ::netgen::HPRefinement (self, &ref, SPLIT_POWELL, 1, 0.5, true, true);
           }
           ), py::call_guard<py::gil_scoped_release>())
    .def ("SecondOrder", [](Mesh & self)
          {
            self.GetGeometry()->GetRefinement().MakeSecondOrder(self);
          })
    
    .def ("Curve", [](Mesh & self, int order)
          {
            self.BuildCurvedElements(order);
          })
    .def ("CalcElementMapping", [](Mesh & self, NumpyArray<double> refpts, NumpyArray<double> physpts)
          {
            double * ref_ptr = refpts.data();
            double * phys_ptr = physpts.data();

            if (refpts.ndim() != 2)
              throw std::runtime_error("Reference points need buffer of dimension 2");
            if (physpts.ndim() != 3)
              throw std::runtime_error("Physical points need buffer of dimension 3");
            struct { size_t shape[2]; size_t strides[1]; } ref_info { { refpts.shape(0), refpts.shape(1) }, { refpts.shape(1)*sizeof(double) } };
            struct { size_t shape[3]; size_t strides[2]; } phys_info { { physpts.shape(0), physpts.shape(1), physpts.shape(2) },
                                                                        { physpts.shape(1)*physpts.shape(2)*sizeof(double), physpts.shape(2)*sizeof(double) } };

            /*
            cout << "ref_info.stride = " << FlatArray(2, &ref_info.strides[0]) << endl;
            cout << "phys_info.stride = " << FlatArray(3, &phys_info.strides[0]) << endl;
            */
            
            size_t npts = ref_info.shape[0];
            size_t dim = ref_info.shape[1];
            // size_t nel = phys_info.shape[0];
            size_t dim_phys = phys_info.shape[2];            

            size_t stride_refpts = ref_info.strides[0]/sizeof(double);
            size_t stride_physels = phys_info.strides[0]/sizeof(double);
            size_t stride_physpts = phys_info.strides[1]/sizeof(double);
            
            auto & curved = self.GetCurvedElements();

            if (dim == 2)  // mapping of 2D elements
              {
                for (SurfaceElementIndex i : self.SurfaceElements().Range())
                  for (size_t j = 0; j < npts; j++)
                    {
                      Point<2> xref;
                      Point<3> xphys;
                      for (size_t k = 0; k < 2; k++)
                        xref(k) = ref_ptr[j*stride_refpts+k];
                      curved.CalcSurfaceTransformation(xref, i, xphys);
                      for (size_t k = 0; k < dim_phys; k++)
                        phys_ptr[i.Nr0()*stride_physels+j*stride_physpts+k] = xphys(k);
                    }
              }
            
            if (dim == 3)  // mapping of 3D elements
              {
                for (ElementIndex i : self.VolumeElements().Range())
                  for (size_t j = 0; j < npts; j++)
                    {
                      Point<3> xref;
                      Point<3> xphys;
                      for (size_t k = 0; k < 3; k++)
                        xref(k) = ref_ptr[j*stride_refpts+k];
                      curved.CalcElementTransformation(xref, i, xphys);
                      for (size_t k = 0; k < 3; k++)
                        phys_ptr[i.Nr0()*stride_physels+j*stride_physpts+k] = xphys(k);
                    }
              }
          })
    
    .def ("GetGeometry", [](Mesh & self) { return self.GetGeometry(); })
    .def ("SetGeometry", [](Mesh & self, shared_ptr<NetgenGeometry> geo)
           {
             self.SetGeometry(geo);
           })

    /*
    .def ("SetGeometry", FunctionPointer
          ([](Mesh & self, shared_ptr<CSGeometry> geo)
           {
             self.SetGeometry(geo);
           }))
    */
    
    .def ("BuildSearchTree", &Mesh::BuildElementSearchTree,py::call_guard<py::gil_scoped_release>(),
          py::arg("dim")=3)

    .def ("BoundaryLayer2", [](Mesh & self, int domain, const Array<double> & thicknesses,
                               bool make_new_domain, const Array<int> & boundaries)
           {
             throw Exception("Call syntax has changed! 2d boundary layers are now generated together with the mesh, pass a list of BoundaryLayerParameters to the GenerateMesh call instead: \ngeo.GenerateMesh(..., boundary_layers=[BoundaryLayerParameters(...), BoundaryLayerParameters(...), ...])");
           }, py::arg("domain"), py::arg("thicknesses"), py::arg("make_new_domain")=true, py::arg("boundaries")=Array<int>{})
    .def ("BoundaryLayer", [](Mesh & self, variant<string, int, std::vector<int>> boundary,
                              variant<double, std::vector<double>> thickness,
                              optional<variant<string, map<string, string>>> material,
                              variant<string, int, std::vector<int>> domain, bool outside,
                              optional<variant<string, std::vector<int>>> project_boundaries,
                              bool grow_edges, bool limit_growth_vectors,
                              bool sides_keep_surfaceindex,
                              bool disable_curving)
           {
             throw Exception("Call syntax has changed! Pass a list of BoundaryLayerParameters to the GenerateMesh call instead: \ngeo.GenerateMesh(..., boundary_layers=[BoundaryLayerParameters(...), BoundaryLayerParameters(...), ...])");
             BoundaryLayerParameters blp;
             blp.boundary = boundary;
             blp.thickness = thickness;
             blp.new_material = material;
             blp.domain = domain;
             blp.outside = outside;
             blp.project_boundaries = project_boundaries;
             blp.grow_edges = grow_edges;
             blp.limit_growth_vectors = limit_growth_vectors;
             blp.sides_keep_surfaceindex = sides_keep_surfaceindex;
             blp.disable_curving = disable_curving;
             GenerateBoundaryLayer (self, blp);
             self.UpdateTopology();
           }, py::arg("boundary"), py::arg("thickness"), py::arg("material")=py::none(),
          py::arg("domains") = ".*", py::arg("outside") = false,
          py::arg("project_boundaries")=py::none(), py::arg("grow_edges")=true, py::arg("limit_growth_vectors") = false, py::arg("sides_keep_surfaceindex")=false,
          py::arg("disable_curving")=true, "Add boundary layer to mesh. see help(BoundaryLayerParameters) for details.")

    .def_static ("EnableTableClass", [] (string name, bool set)
          {
            MeshTopology::EnableTableStatic(name, set);
          },
          py::arg("name"), py::arg("set")=true)
    .def ("EnableTable", [] (Mesh & self, string name, bool set)
          {
            const_cast<MeshTopology&>(self.GetTopology()).EnableTable(name, set);
          },
          py::arg("name"), py::arg("set")=true)
    
    .def ("Scale", [](Mesh & self, double factor)
          {
            for(auto & pnt : self.Points())
              pnt.Scale(factor);
          })
    .def ("Copy", [](Mesh & self)
          {
            auto m2 = make_shared<Mesh> ();
            *m2 = self;
            return m2;
          })
    .def ("CalcMinMaxAngle", [](Mesh & self, double badel_limit)
          {
            double values[4];
            self.CalcMinMaxAngle (badel_limit, values);
            py::dict res;
            res["trig"] = py::make_tuple( values[0], values[1] );
            res["tet"] = py::make_tuple( values[2], values[3] );
            return res;
          }, py::arg("badelement_limit")=175.0)
    .def ("Update", [](Mesh & self)
          {
            self.SetNextTimeStamp();
          })
    .def ("UpdateTopology", [](Mesh & self) {
      self.CalcSurfacesOfNode();
      self.RebuildSurfaceElementLists();
      self.UpdateTopology();
    })
    .def ("CalcTotalBadness", &Mesh::CalcTotalBad)
    .def ("GetQualityHistogram", &Mesh::GetQualityHistogram)
    .def("Mirror", &Mesh::Mirror)
    .def("_getVertices", [](Mesh & self)
          {
            // std::vector<float> verts(3*self.GetNV());
            Array<float> verts(3*self.GetNV());
            ParallelForRange( self.GetNV(), [&](auto myrange) {
                const auto & points = self.Points();
                for(auto i : myrange)
                {
                    auto p = points[PointIndex::FromNr0(i)];
                    auto * v = &verts[3*i];
                    for(auto k : Range(3))
                        v[k] = p[k];
                } });
            return verts;
          })
    .def("_getSegments", [](Mesh & self)
          {
            // std::vector<int> output;
            // output.resize(2*self.GetNSeg());
            Array<int> output(2*self.GetNSeg());
            ParallelForRange( self.GetNSeg(), [&](auto myrange) {
                const auto & segs = self.LineSegments();
                for(auto i : myrange)
                {
                    const auto & seg = segs[SegmentIndex::FromNr0(i)];
                    for(auto k : Range(2))
                      output[2*i+k] = seg[k].Nr0();
                } });
            return output;
          })
    .def("_getWireframe", [](Mesh & self)
          {
            const auto & topo = self.GetTopology();
            size_t n = topo.GetNEdges();
            /*
            std::vector<int> output;
            output.resize(2*n);
            */
            Array<int> output(2*n);
            ParallelForRange( n, [&](auto myrange) {
                for(auto i : myrange)
                {
                  // PointIndex p0,p1;
                  // topo.GetEdgeVertices(i+1, p0, p1);
                  auto [p0,p1] = topo.GetEdgeVertices(EdgeIndex::FromNr0(i));
                    output[2*i] = p0.Nr0();
                    output[2*i+1] = p1.Nr0();
                } });
            return output;
          })
    .def("_get2dElementsAsTriangles", [](Mesh & self)
          {
            /*
            std::vector<int> trigs;
            trigs.resize(3*self.GetNSE());
            */
            Array<int> trigs(3*self.GetNSE());
            ParallelForRange( self.GetNSE(), [&](auto myrange) {
                const auto & surfels = self.SurfaceElements();
                for(auto i : myrange)
                {
                    const auto & sel = surfels[SurfaceElementIndex::FromNr0(i)];
                    auto * trig = &trigs[3*i];
                    for(auto k : Range(3))
                        trig[k] = sel[k].Nr0();
                        // todo: quads (store the second trig in thread-local extra array, merge them at the end (mutex)
                } });
            return trigs;
          })
    .def("_get3dElementsAsTets", [](Mesh & self)
        {
          // std::vector<int> tets;
          // tets.resize(4*self.GetNE());

            Array<int> tets(4*self.GetNE());
            ParallelForRange( self.GetNE(), [&](auto myrange) {
                const auto & els = self.VolumeElements();
                for(auto i : myrange)
                {
                    const auto & el = els[ElementIndex::FromNr0(i)];
                    auto * trig = &tets[4*i];
                    for(auto k : Range(4))
                        trig[k] = el[k].Nr0();
                        // todo: prisms etc (store the extra tets in thread-local extra array, merge them at the end (mutex)
                } });
            return tets;
        })
    ;

  string import_docu = "Import mesh from other file format. Leaving format parameter empty guesses based on file extension.\nSupported formats are:\n";
  UserFormatRegister::IterateFormats([&](auto & e) {
      string s = '\t'+e.format+"\t("+e.extensions[0];
      for(auto & ext : e.extensions.Range(1, e.extensions.Size()))
        s += ", "+ext;
      s += ")\n";
      import_docu += s;
  }, true);

  m.def("ReadMedit", [](const string& filename) {
          map<tuple<int, int>, int> index_map;
          auto mesh = make_shared<Mesh>();
          ReadMeditFormat(*mesh, filename, index_map);
          return py::make_tuple(mesh, index_map);
  });
  m.def("WriteMedit", [](const Mesh& mesh, const string& filename) {
          map<tuple<int,int>, int> index_map;
          WriteMeditFormat(mesh, filename, index_map);
          return index_map;
  });
  m.def("ImportMesh", [](const string& filename, const string & format)
                      {
                        auto mesh = make_shared<Mesh>();
                        ReadUserFormat(*mesh, filename, format);
                        return mesh;
                      }, py::arg("filename"), py::arg("format")="", import_docu.c_str());
  py::enum_<MESHING_STEP>(m,"MeshingStep", py::is_arithmetic())
    .value("ANALYSE", MESHCONST_ANALYSE)
    .value("MESHEDGES", MESHCONST_MESHEDGES)
    .value("MESHSURFACE", MESHCONST_OPTSURFACE)
    .value("MESHVOLUME", MESHCONST_OPTVOLUME)
    ;
         
  typedef MeshingParameters MP;
  auto mp = py::class_<MP>(m, "MeshingParameters")
    
            .def(py::new_([](MeshingParameters* other, py::kwargs kwargs)
                  {
                    MeshingParameters mp;
                    if(other) mp = *other;
                    CreateMPfromKwargs(mp, kwargs, false);
                    return mp;
                  }), py::arg("mp")=nullptr, py::arg("kwargs"), meshingparameter_description.c_str())
    .def("__str__", &ToString<MP>)
    .def("RestrictH", [](MP & mp, double x, double y, double z, double h, int layer)
          {
            mp.meshsize_points.Append ( MeshingParameters::MeshSizePoint(Point<3> (x,y,z), h, layer));
          }, py::arg("x"), py::arg("y"), py::arg("z"), py::arg("h"), py::arg("layer")=1
         )
    .def("RestrictH", [](MP & mp, const Point<3>& p, double h, int layer)
    {
      mp.meshsize_points.Append ({p, h, layer});
    }, py::arg("p"), py::arg("h"), py::arg("layer")=1)
    .def("RestrictHLine", [](MP& mp, const Point<3>& p1, const Point<3>& p2,
                             double maxh, int layer)
    {
      int steps = int(Dist(p1, p2) / maxh) + 2;
      auto v = p2 - p1;
      for (int i = 0; i <= steps; i++)
        {
          mp.meshsize_points.Append({p1 + double(i)/steps * v, maxh, layer});
        }
    }, py::arg("p1"), py::arg("p2"), py::arg("maxh"), py::arg("layer")=1)
    ;

  m.def("SetTestoutFile", FunctionPointer ([] (const string & filename)
                                             {
                                               delete testout;
                                               testout = new ofstream (filename);
                                             }));

  m.def("SetMessageImportance", FunctionPointer ([] (int importance)
                                                   {
                                                     int old = printmessage_importance;
                                                     printmessage_importance = importance;
                                                     return old;
                                                   }));

  py::class_<DebugParameters>(m, "_DebugParameters")
      .def_rw("debugoutput", &DebugParameters::debugoutput)
      .def_rw("slowchecks", &DebugParameters::slowchecks)
      .def_rw("haltsuccess", &DebugParameters::haltsuccess)
      .def_rw("haltnosuccess", &DebugParameters::haltnosuccess)
      .def_rw("haltlargequalclass", &DebugParameters::haltlargequalclass)
      .def_rw("haltsegment", &DebugParameters::haltsegment)
      .def_rw("haltnode", &DebugParameters::haltnode)
      .def_rw("haltsegmentp1", &DebugParameters::haltsegmentp1)
      .def_rw("haltsegmentp2", &DebugParameters::haltsegmentp2)
      .def_rw("haltexistingline", &DebugParameters::haltexistingline)
      .def_rw("haltoverlap", &DebugParameters::haltoverlap)
      .def_rw("haltface", &DebugParameters::haltface)
      .def_rw("haltfacenr", &DebugParameters::haltfacenr)
      .def_rw("write_mesh_on_error", &DebugParameters::write_mesh_on_error)
      ;

  m.attr("debugparam") = py::cast(&debugparam);

  py::class_<BoundaryLayerParameters>(m, "BoundaryLayerParameters")
    .def(py::new_([]( 
        std::variant<string, int, std::vector<int>> boundary,
        std::variant<double, std::vector<double>> thickness,
        std::optional<std::variant<string, std::map<string, string>>> new_material,
        std::variant<string, int, std::vector<int>> domain,
        bool outside,
        std::optional<std::variant<string, std::vector<int>>> project_boundaries,
        bool grow_edges,
        bool limit_growth_vectors,
        std::optional<bool> sides_keep_surfaceindex,
        bool disable_curving)
        {
          BoundaryLayerParameters blp;
          blp.boundary = boundary;
          blp.thickness = thickness;
          blp.new_material = new_material;
          blp.domain = domain;
          blp.outside = outside;
          blp.project_boundaries = project_boundaries;
          blp.grow_edges = grow_edges;
          blp.limit_growth_vectors = limit_growth_vectors;
          blp.sides_keep_surfaceindex = sides_keep_surfaceindex;
          blp.disable_curving = disable_curving;
          return blp;
        }),
           py::arg("boundary"), py::arg("thickness"), py::arg("new_material")=py::none(),
           py::arg("domain") = ".*", py::arg("outside") = false,
           py::arg("project_boundaries")=py::none(), py::arg("grow_edges")=true,
           py::arg("limit_growth_vectors") = false, py::arg("sides_keep_surfaceindex")=py::none(),
           py::arg("disable_curving")=true,
           R"delimiter(
Add boundary layer to mesh.

Parameters
----------

boundary : string or int
  Boundary name or number.

thickness : float or List[float]
  Thickness of boundary layer(s).

material : str or List[str]
  Material name of boundary layer(s).

domain : str or int
  Regexp for domain boundarylayer is going into.

outside : bool = False
  If true add the layer on the outside

grow_edges : bool = False
  Grow boundary layer over edges.

project_boundaries : Optional[str] = None
  Project boundarylayer to these boundaries if they meet them. Set
  to boundaries that meet boundarylayer at a non-orthogonal edge and
  layer-ending should be projected to that boundary.

)delimiter")
    .def(py::new_([]( const py::dict & d ) {
      try {
        // Call other constructor with named arguments by unpacking the dictionary
        py::object cls = py::borrow(py::type<BoundaryLayerParameters>());
        return py::cast<BoundaryLayerParameters>(cls(**d));
      }
      catch (py::python_error & e) {
        cerr << "Error creating BoundaryLayerParameters from dict:" << endl;
        cerr << e.what() << endl;
        throw;
      }
    }))
    .def_rw("boundary", &BoundaryLayerParameters::boundary)
    .def_rw("thickness", &BoundaryLayerParameters::thickness)
    .def_rw("new_material", &BoundaryLayerParameters::new_material)
    .def_rw("domain", &BoundaryLayerParameters::domain)
    .def_rw("outside", &BoundaryLayerParameters::outside)
    .def_rw("project_boundaries", &BoundaryLayerParameters::project_boundaries)
    .def_rw("grow_edges", &BoundaryLayerParameters::grow_edges)
    .def_rw("limit_growth_vectors", &BoundaryLayerParameters::limit_growth_vectors)
    .def_rw("sides_keep_surfaceindex", &BoundaryLayerParameters::sides_keep_surfaceindex)
    .def_rw("disable_curving", &BoundaryLayerParameters::disable_curving)
    ;
  py::implicitly_convertible<py::dict, BoundaryLayerParameters>();

#ifdef NG_CGNS
  m.def("ReadCGNSFile", &ReadCGNSFile, py::arg("filename"), py::arg("base")=1, "Read mesh and solution vectors from CGNS file");
  m.def("WriteCGNSFile", &WriteCGNSFile, py::arg("mesh"), py::arg("filename"), py::arg("names"), py::arg("values"), py::arg("locations"),
      R"(Write mesh and solution vectors to CGNS file, possible values for locations:
      Vertex     = 0
      EdgeCenter = 1
      FaceCenter = 2
      CellCenter = 3
      )");
#endif // NG_CGNS

    py::class_<SurfaceGeometry, NetgenGeometry>(m, "SurfaceGeometry")
    .def(InitShared<SurfaceGeometry>())
    .def(py::new_([](py::object pyfunc)
                  {
                    std::function<Vec<3> (Point<2>)> func = [pyfunc](Point<2> p)
                                                    {
                                                      py::gil_scoped_acquire aq;
                                                      py::tuple pyres = py::extract<py::tuple>(pyfunc(p[0],p[1],0.0)) ();
                                                      return Vec<3>(py::extract<double>(pyres[0])(),py::extract<double>(pyres[1])(),py::extract<double>(pyres[2])());
                                                    };
                    auto geo = make_shared<SurfaceGeometry>(func);
                    return geo;
                  }), py::arg("mapping"))
    .def(NGSPickle<SurfaceGeometry>())
    .def("GenerateMesh", [](shared_ptr<SurfaceGeometry> geo,
                            bool quads, int nx, int ny, bool flip_triangles, py::list py_bbbpts, py::list py_bbbnames, py::list py_hppnts, py::dict/*list*/ py_hpbnd, py::dict py_layers)
           {
             if (py::len(py_bbbpts) != py::len(py_bbbnames))
               throw Exception("In SurfaceGeometry::GenerateMesh bbbpts and bbbnames do not have same lengths.");
             Array<Point<3>> bbbpts(py::len(py_bbbpts));
             Array<string> bbbname(py::len(py_bbbpts));
             Array<Point<3>> hppnts(py::len(py_hppnts));
             Array<float> hppntsfac(py::len(py_hppnts));
             Array<string> hpbnd(py::len(py_hpbnd));
             Array<float> hpbndfac(py::len(py_hpbnd));
             for(int i = 0; i<py::len(py_bbbpts);i++)
                 {
                   py::tuple pnt = py::extract<py::tuple>(py_bbbpts[i])();
                   bbbpts[i] = Point<3>(py::extract<double>(pnt[0])(),py::extract<double>(pnt[1])(),py::extract<double>(pnt[2])());
                   bbbname[i] = py::extract<string>(py_bbbnames[i])();
                 }
             for(int i = 0; i<py::len(py_hppnts);i++)
                 {
                   py::tuple pnt = py::extract<py::tuple>(py_hppnts[i])();
                   hppnts[i] = Point<3>(py::extract<double>(pnt[0])(),py::extract<double>(pnt[1])(),py::extract<double>(pnt[2])());
                   hppntsfac[i] = py::extract<double>(pnt[3])();
                 }

             int ii=0;
             for(auto val : py_hpbnd)
               {
                 hpbnd[ii] = py::cast<string>(val.first);
                 hpbndfac[ii] = py::cast<float>(val.second);
                 ii++;
               }

             
             Array<double> layer_thickness[4];
             bool layer_quad = false;

             for(auto val : py_layers)
               {
                 int index = -1;
                 if (py::cast<string>(val.first) == "left") index = 0;
                 else if (py::cast<string>(val.first) == "top") index = 3;
                 else if (py::cast<string>(val.first) == "right") index = 2;
                 else if (py::cast<string>(val.first) == "bottom") index = 1;
                 else if (py::cast<string>(val.first) == "quads") layer_quad = py::cast<bool>(val.second);
                 else throw Exception("Unknown parameter " + string(py::cast<string>(val.first)));
                 if (index < 0) continue;

                 auto list = py::list(val.second);
                 layer_thickness[index] = Array<double>(py::len(list));
                 for (size_t i = 0; i < py::len(list); i++)
                   layer_thickness[index][i] = py::cast<double>(list[i]);
               }
                   
             auto mesh = make_shared<Mesh>();
             SetGlobalMesh (mesh);
             mesh->SetGeometry(geo);
             ng_geometry = geo;
             auto result = geo->GenerateStructuredMesh (mesh, quads, nx, ny, flip_triangles, bbbpts, bbbname, hppnts, hppntsfac, hpbnd, hpbndfac, layer_thickness, layer_quad);
             if(result != 0)
               throw Exception("SurfaceGeometry: Meshing failed!");
             return mesh;
           }, py::arg("quads")=true, py::arg("nx")=10, py::arg("ny")=10, py::arg("flip_triangles")=false, py::arg("bbbpts")=py::list(), py::arg("bbbnames")=py::list(), py::arg("hppnts")=py::list(), py::arg("hpbnd")=py::dict(), py::arg("boundarylayer")=py::dict());/*, R"raw_string(
      Generate a structured 2D surface mesh

    Parameters:
    
    quads : bool
      If True, a quadrilateral mesh is generated. If False, the quads are split to triangles.

    nx : int
      Number of cells in x-direction.

    ny : int
      Number of cells in y-direction.

    flip_triangles : bool
      If set to True together with quads=False the quads are cut the other way round

    bbbpts : list
      List of points which should be handled as BBBND and are named with bbbnames. The mesh must be constructed in such a way that the bbbpts coincide with generated points.

    bbbnames : list
      List of bbbnd names as strings. Size must coincide with size of bbbpts.

    hppnts : list
      If not None it expects a list of the form [ (px1,py1,pz1, hpref1), (px2,py2,pz2, hpref2), ... ] where px,py,pz are the point coordinates which have to be resolved in the mesh and hpref the refinement factor.

    hpbnd : dict
      If not None it expects a dictionary of the form {"boundaryname" : hpref } where boundaryname in [left, right, top, bottom] and hpref the refinement factor.

    boundarylayer : dict
      If not None it expects a dictionary of the form { "boundaryname" : [t1,...,tn], "quads" : False } where ti denote the thickness of layer i. The number of layers are included in nx/ny. After the layers are placed the remaining number of cells are used to divide the remaining grid uniformly. If quads are set to True quadrilaterals are used inside the boundarylayer. If set False the value of "quads" of the function call is used.
      )raw_string");*/
    ;

    py::class_<ClearSolutionClass>(m, "ClearSolutionClass")
      .def(py::init<>())
      ;
    m.def("SetParallelPickling", [](bool par) {
        if (par)
          PyErr_WarnEx(PyExc_DeprecationWarning,
                       "collective parallel pickling is deprecated: pickling will become local, use Mesh.Gather() for the whole mesh", 1);
        parallel_pickling = par;
      }, py::arg("par"), "par=False: every rank pickles its local mesh; True (deprecated default): collective, rank 0 pickles the whole mesh");
    m.def ("_Redraw",
        ([](bool blocking, double fr)
          {
            static auto last_time = std::chrono::system_clock::now()-std::chrono::seconds(10);
            auto now = std::chrono::system_clock::now();
            double elapsed = std::chrono::duration<double>(now-last_time).count();
            if (blocking || elapsed * fr > 1)
              {
                Ng_Redraw(blocking);
                last_time = std::chrono::system_clock::now();
                return true;
              }
            return false;
          }),
        py::arg("blocking")=false, py::arg("fr") = 25, R"raw_string(
  Redraw all

  Parameters:

  blocking : bool
    input blocking

  fr : double
    input framerate

  )raw_string");
}

NB_MODULE(libmesh, m) {
  ExportNetgenMeshing(m);
}
#endif




