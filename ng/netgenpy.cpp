// a wrapper to load netgen-dll into python

#include <iostream>
#include <../general/ngpython.hpp>
#include <core/ngcore_api.hpp>

void NGCORE_API_IMPORT ExportNetgenMeshing(py::module_ &m);
void NGCORE_API_IMPORT ExportCSG(py::module_ &m);
void NGCORE_API_IMPORT ExportGeom2d(py::module_ &m);
void NGCORE_API_IMPORT ExportSTL(py::module_ &m);
#ifdef OCCGEOMETRY
void NGCORE_API_IMPORT ExportNgOCC(py::module_ &m);
#endif // OCCGEOMETRY

NB_MODULE(libngpy, ngpy)
{
  py::module_::import_("pyngcore");
    py::module_ meshing = ngpy.def_submodule("_meshing", "pybind meshing module");
    ExportNetgenMeshing(meshing);
    py::module_ csg = ngpy.def_submodule("_csg", "pybind csg module");
    ExportCSG(csg);
    py::module_ geom2d = ngpy.def_submodule("_geom2d", "pybind geom2d module");
    ExportGeom2d(geom2d);
    py::module_ stl = ngpy.def_submodule("_stl", "pybind stl module");
    ExportSTL(stl);
#ifdef OCCGEOMETRY
    py::module_ NgOCC = ngpy.def_submodule("_NgOCC", "pybind NgOCC module");
    ExportNgOCC(NgOCC);
#endif // OCCGEOMETRY
}
