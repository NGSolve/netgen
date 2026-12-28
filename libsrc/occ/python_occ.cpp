#ifdef NG_PYTHON
#ifdef OCCGEOMETRY


#include <memory>

#include <general/ngpython.hpp>
#include <core/python_ngcore.hpp>
#include <meshing/python_mesh.hpp>
#include <meshing.hpp>

#include "occgeom.hpp"

#include <BOPAlgo_Builder.hxx>
#include <BRepLProp_SLProps.hxx>
#include <Message.hxx>
#include <Standard_GUID.hxx>
#include <Standard_Version.hxx>
#include <TDF_Attribute.hxx>
#include <XCAFApp_Application.hxx>
#include <XCAFDoc_DocumentTool.hxx>
#include <XCAFDoc_MaterialTool.hxx>
#include <XCAFDoc_ShapeTool.hxx>
#include <TopoDS_Edge.hxx>
#include <BRepAdaptor_Curve.hxx>
#include <GCPnts_TangentialDeflection.hxx>

using namespace netgen;

namespace netgen
{
  extern std::shared_ptr<NetgenGeometry> ng_geometry;
  extern std::shared_ptr<Mesh> mesh;
}

static string occparameter_description = R"delimiter(
OCC Specific Meshing Parameters
-------------------------------

closeedgefac: Optional[float] = 2.
  Factor for meshing close edges, if None it is disabled.

minedgelen: Optional[float] = 0.001
  Minimum edge length to be used for dividing edges to mesh points. If
  None this is disabled.

)delimiter";

void CreateOCCParametersFromKwargs(OCCParameters& occparam, py::dict kwargs)
{
  if(kwargs.contains("minedgelen"))
    {
      auto val = kwargs.attr("pop")("minedgelen");
      if(val.is_none())
        occparam.resthminedgelenenable = false;
      else
        {
          occparam.resthminedgelen = py::cast<double>(val);
          occparam.resthminedgelenenable = true;
        }
    }
}

extern py::object CastShape(const TopoDS_Shape & s);

static std::string OccExceptionString(const Standard_Failure& e)
{
#if NETGEN_OCC_VERSION_AT_LEAST(8, 0)
  return std::string(e.ExceptionType()) + ": " + e.what();
#else
  return std::string(e.DynamicType()->Name()) + ": " + e.GetMessageString();
#endif
}

DLL_HEADER void ExportNgOCCBasic(py::module_ &m);
DLL_HEADER void ExportNgOCCShapes(py::module_ &m);



DLL_HEADER void ExportNgOCC(py::module_ &m) 
{
  m.attr("occ_version") = OCC_VERSION_COMPLETE;

  // release OCC shapes before static destruction, OCCT singletons (e.g. the thread pool)
  // are destroyed before the netgen globals
  py::module_::import_("atexit").attr("register")(py::cpp_function([] ()
    {
      if (dynamic_pointer_cast<OCCGeometry>(ng_geometry))
        ng_geometry = nullptr;
      // kept by GenerateMesh if meshing failed
      if (netgen::mesh && dynamic_pointer_cast<OCCGeometry>(netgen::mesh->GetGeometry()))
        netgen::mesh = nullptr;
      std::lock_guard<std::mutex> guard(OCCGeometry::global_shape_mutex);
      OCCGeometry::global_shape_properties.clear();
      OCCGeometry::global_identifications.clear();
    }));

  // suppress info messages from occ (like statistics on Transfer)
  Message_Gravity aGravity = Message_Alarm;
#if NETGEN_OCC_VERSION_AT_LEAST(8, 0)
  for (auto& aPrinter : Message::DefaultMessenger()->Printers())
    aPrinter->SetTraceLevel(aGravity);
#else
  for (Message_SequenceOfPrinters::Iterator aPrinterIter (Message::DefaultMessenger()->Printers());
       aPrinterIter.More(); aPrinterIter.Next())
  {
    aPrinterIter.Value()->SetTraceLevel (aGravity);
  }
#endif

  ExportNgOCCBasic(m);
  ExportNgOCCShapes(m);

  // type only: older OCC Standard_Failure has no what(), translated to RuntimeError below
  string exc_name = py::cast<string>(m.attr("__name__")) + ".OCCException";
  m.attr("OCCException") = py::steal(PyErr_NewException(exc_name.c_str(), PyExc_Exception, nullptr));
  py::register_exception_translator([](const std::exception_ptr & p, void *)
  {
    try {
      if(p) std::rethrow_exception(p);
    } catch (const Standard_Failure& e) {
      PyErr_SetString(PyExc_RuntimeError, OccExceptionString(e).c_str());
    }
  });
  
  py::class_<OCCAssemblyNode>(m, "OCCAssemblyNode", "A node of the STEP/IGES product structure: a named sub-assembly (with "
     "children) or a leaf part (with a `shape` placed in global coordinates).")
    .def_ro("name", &OCCAssemblyNode::name)
    .def_ro("is_assembly", &OCCAssemblyNode::is_assembly)
    .def_prop_ro("shape", [](shared_ptr<OCCAssemblyNode> n) -> py::object
                           {
                             if(n->shape.IsNull()) return py::none();
                             return py::cast(n->shape);
                           })
    .def_prop_ro("children", [](shared_ptr<OCCAssemblyNode> n)
                           {
                             py::list out;
                             for(auto & c : n->children) out.append(c);
                             return out;
                           })
    ;

  static const string seamless_description = R"raw_string(

seamless: bool = False
  Take the seam edges of periodic faces (cylinders, spheres, ...) out of the
  geometry and join edges split only by a seam. A seam stays if a name, maxh,
  hpref, partition or identification is set on it. Changes the edge numbers.
)raw_string";

  py::class_<OCCGeometry, NetgenGeometry>(m, "OCCGeometry", R"raw_string(Use LoadOCCGeometry to load the geometry from a *.step file.)raw_string")
    /*
    .def(InitShared<OCCGeometry, const TopoDS_Shape&>(), py::arg("shape"),
         "Create Netgen OCCGeometry from existing TopoDS_Shape")
    */
    .def(py::new_([] (const TopoDS_Shape& shape, int occdim, bool copy, bool seamless)
                  {
                    auto geo = make_shared<OCCGeometry> (shape, occdim, copy);
                    if(seamless)
                      geo->BlendSeams();
                    // ng_geometry = geo;
                    
                    // geo->BuildFMap();
                    // geo->CalcBoundingBox();
                    return geo;
                  }), py::arg("shape"), py::arg("dim")=3, py::arg("copy")=false, py::arg("seamless")=false,
         ("Create Netgen OCCGeometry from existing TopoDS_Shape" + seamless_description).c_str())
    
    .def(py::new_([] (const std::vector<TopoDS_Shape> shapes, bool seamless)
                  {
                    BOPAlgo_Builder builder;
                    for (auto & s : shapes)
                      builder.AddArgument(s);                    
                    builder.Perform();
                    for(auto& s : shapes)
                      PropagateProperties(builder, s);
                    auto geo = make_shared<OCCGeometry> (builder.Shape());
                    if(seamless)
                      geo->BlendSeams();
                    ng_geometry = geo;
                    // geo->BuildFMap();
                    // geo->CalcBoundingBox();
                    return geo;
                  }), py::arg("shape"), py::arg("seamless")=false,
         ("Create Netgen OCCGeometry from existing TopoDS_Shape" + seamless_description).c_str())
    
    .def(py::new_([] (const string& filename, int dim, bool seamless)
                  {
                    shared_ptr<OCCGeometry> geo;
                    if(EndsWith(filename, ".step") || EndsWith(filename, ".stp"))
                      geo.reset(LoadOCC_STEP(filename));
                    else if(EndsWith(filename, ".brep"))
                      geo.reset(LoadOCC_BREP(filename));
                    else if(EndsWith(filename, ".iges"))
                      geo.reset(LoadOCC_IGES(filename));
                    else
                      throw Exception("Cannot load file " + filename + "\nValid formats are: step, stp, brep, iges");
                    if(dim<3)
                      geo->SetDimension(dim);
                    if(seamless)
                      geo->BlendSeams();
                    ng_geometry = geo;
                    return geo;
                  }), py::arg("filename"), py::arg("dim")=3, py::arg("seamless")=false,
        ("Load OCC geometry from step, brep or iges file" + seamless_description).c_str(),
        py::call_guard<py::gil_scoped_release>())
    .def(NGSPickle<OCCGeometry>())
    .def("Glue", &OCCGeometry::GlueGeometry)
    .def("Heal",[](OCCGeometry & self, double tolerance, bool fixsmalledges, bool fixspotstripfaces, bool sewfaces, bool makesolids, bool splitpartitions)
         {
           self.tolerance = tolerance;
           self.fixsmalledges = fixsmalledges;
           self.fixspotstripfaces = fixspotstripfaces;
           self.sewfaces = sewfaces;
           self.makesolids = makesolids;
           self.splitpartitions = splitpartitions;

           self.HealGeometry();
           self.BuildFMap();
         },py::arg("tolerance")=1e-3, py::arg("fixsmalledges")=true, py::arg("fixspotstripfaces")=true, py::arg("sewfaces")=true, py::arg("makesolids")=true, py::arg("splitpartitions")=false,R"raw_string(Heal the OCCGeometry.)raw_string",py::call_guard<py::gil_scoped_release>())
    .def("SetFaceMeshsize", [](OCCGeometry& self, size_t fnr, double meshsize)
                            {
                              self.SetFaceMaxH(fnr, meshsize);
                            }, "Set maximum meshsize for face fnr. Face numbers are 0 based.")
    .def("Draw", [](shared_ptr<OCCGeometry> geo)
    {
      ng_geometry = geo;
    })
    .def_prop_ro("solids", [](shared_ptr<OCCGeometry> geo)
         {
           ListOfShapes solids;
           for (int i = 1; i <= geo->somap.Extent(); i++)
             solids.push_back(geo->somap(i));
           return solids;
         }, "Get solids in order that they will be in the mesh")
    .def_prop_ro("faces", [](shared_ptr<OCCGeometry> geo)
         {
           ListOfShapes faces;
           for (int i = 1; i <= geo->fmap.Extent(); i++)
             faces.push_back(geo->fmap(i));
           return faces;
         }, "Get faces in order that they will be in the mesh")
    .def_prop_ro("edges", [](shared_ptr<OCCGeometry> geo)
         {
           ListOfShapes edges;
           for (int i = 1; i <= geo->emap.Extent(); i++)
             edges.push_back(geo->emap(i));
           return edges;
         }, "Get edges in order that they will be in the mesh")
    .def_prop_ro("vertices", [](shared_ptr<OCCGeometry> geo)
         {
           ListOfShapes vertices;
           for (int i = 1; i <= geo->vmap.Extent(); i++)
             vertices.push_back(geo->vmap(i));
           return vertices;
         }, "Get vertices in order that they will be in the mesh")
    .def("GenerateMesh", [](shared_ptr<OCCGeometry> geo,
                            MeshingParameters* pars, NgMPI_Comm comm,
                            shared_ptr<Mesh> mesh, py::kwargs kwargs)
                         {
                           MeshingParameters mp;
                           OCCParameters occparam;
                           if(pars)
                             {
                               auto mp_kwargs = CreateDictFromFlags(pars->geometrySpecificParameters);
                               CreateOCCParametersFromKwargs(occparam, mp_kwargs);
                               mp = *pars;
                             }
                           CreateOCCParametersFromKwargs(occparam, kwargs);
                           CreateMPfromKwargs(mp, kwargs);
                           py::gil_scoped_release gil_release;
                           geo->SetOCCParameters(occparam);
                           if(!mesh)
                             mesh = make_shared<Mesh>();
                           mesh->SetCommunicator(comm);
                           mesh->SetGeometry(geo);

                           if (comm.Rank()==0)
                             {
                               SetGlobalMesh(mesh);
                               auto result = geo->GenerateMesh(mesh, mp);
                               if(result != 0)
                                 {
                                   netgen::mesh = mesh;   // keep mesh for debugging
                                   throw Exception("Meshing failed!");
                                 }
                               ng_geometry = geo;
                               if (comm.Size() > 1)
                                 mesh->Distribute();
                             }
                           else
                             {
                               mesh->SendRecvMesh();
                             }
                           return mesh;
                         }, py::arg("mp") = nullptr, py::arg("comm")=NgMPI_Comm{},
         py::arg("mesh")=nullptr, py::arg("kwargs"),
         (meshingparameter_description + occparameter_description).c_str())
    .def_prop_ro("shape", [](const OCCGeometry & self) { return self.GetShape(); })
    .def("GetAssemblyTree", [](shared_ptr<OCCGeometry> geo) -> py::object
         {
           if(!geo->assembly_tree) return py::none();
           return py::cast(geo->assembly_tree);
         }, "Product/assembly structure read from the file (STEP/IGES), or None.")
    ;

  
  
  m.def("LoadOCCGeometry",[] (filesystem::path filename)
        {
          cout << "WARNING: LoadOCCGeometry is deprecated! Just use the OCCGeometry(filename) constructor. It is able to read brep and iges files as well!" << endl;
          ifstream ist(filename);
          OCCGeometry * instance = new OCCGeometry();
          instance = LoadOCC_STEP(filename.c_str());
          ng_geometry = shared_ptr<OCCGeometry>(instance, NOOP_Deleter);
          return ng_geometry;
        },py::call_guard<py::gil_scoped_release>());


  m.def("TestXCAF", [] (TopoDS_Shape shape) {

      /*static*/ Handle(XCAFApp_Application) app = XCAFApp_Application::GetApplication();
      cout << endl << endl << endl;
      cout << "app = " << *reinterpret_cast<void**>(&app) << endl;
      Handle(TDocStd_Document) doc;
      cout << "nbdocs = " << app->NbDocuments() << endl;
      if(app->NbDocuments() > 0)
      {
         app->GetDocument(1,doc);
         // app->Close(doc);
      }
      else
        app->NewDocument ("STEP-XCAF",doc);
      Handle(XCAFDoc_ShapeTool) shape_tool = XCAFDoc_DocumentTool::ShapeTool(doc->Main());
      Handle(XCAFDoc_MaterialTool) material_tool = XCAFDoc_DocumentTool::MaterialTool(doc->Main());
      // Handle(XCAFDoc_VisMaterialTool) vismaterial_tool = XCAFDoc_DocumentTool::VisMaterialTool(doc->Main());

      // TDF_LabelSequence doc_shapes;
      // shape_tool->GetShapes(doc_shapes);
      // cout << "shape tool nbentities: " << doc_shapes.Size() << endl;
      TDF_Label label = shape_tool -> FindShape(shape);
      cout << "shape label = " << endl << label << endl;
      if (label.IsNull()) return;
      cout << "nbattr = " << label.NbAttributes() << endl;
                                                     
                                                     
      if (!label.IsNull())
        {
          Handle(TDF_Attribute) attribute;
          cout << "create guid" << endl;
          // Standard_GUID guid("c4ef4200-568f-11d1-8940-080009dc3333");
          Standard_GUID guid("2a96b608-ec8b-11d0-bee7-080009dc3333");      
          cout << "have guid" << endl;
          cout << "find attrib " << label.FindAttribute(guid, attribute) << endl;
          cout << "attrib = " << attribute << endl;
          cout << "tag = " << label.Tag() << endl;
          cout << "father.tag = " << label.Father().Tag() << endl;
          cout << "Data = " << label.Data() << endl;
          
          cout << "nbchild = " << label.NbChildren() << endl;
          for (auto i : Range(label.NbChildren()))
            {
              TDF_Label child = label.FindChild(i+1);
              cout << "child[" << i << "] = " << child << endl;
              cout << "find attrib " << child.FindAttribute(guid, attribute) << endl;
              cout << "attrib = " << attribute << endl;
            }
          
          // cout << "findshape = " << shape_tool -> FindShape(shape) << endl;
          cout << "IsMaterial = " << material_tool->IsMaterial(label) << endl;
          // cout << "IsVisMaterial = " << vismaterial_tool->IsMaterial(label) << endl;
        }
    }, py::arg("shape")=TopoDS_Shape());
        
}

NB_MODULE(libNgOCC, m) {
  ExportNgOCC(m);
}

#endif // OCCGEOMETRY
#endif // NG_PYTHON
