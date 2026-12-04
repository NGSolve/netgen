#include <iostream>
#include <../general/ngpython.hpp>
#include <core/ngcore_api.hpp>

void NGCORE_API_IMPORT ExportMeshVis(py::module_ &m);
void NGCORE_API_IMPORT ExportCSGVis(py::module_ &m);
void NGCORE_API_IMPORT ExportSTLVis(py::module_ &m);
namespace netgen
{
  std::vector<unsigned char> NGCORE_API_IMPORT Snapshot( int w, int h );
}

NB_MODULE(libngguipy, ngpy)
{
    py::module_::import_("pyngcore");
    py::module_ meshvis = ngpy.def_submodule("meshvis", "pybind meshvis module");
    ExportMeshVis(meshvis);
    py::module_ csgvis = ngpy.def_submodule("csgvis", "pybind csgvis module");
    ExportCSGVis(csgvis);
    py::module_ stlvis = ngpy.def_submodule("stlvis", "pybind stlvis module");
    ExportSTLVis(stlvis);
    ngpy.def("Snapshot", netgen::Snapshot);
}
