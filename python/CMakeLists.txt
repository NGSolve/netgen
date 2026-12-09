get_target_property(ngcore_compile_definitions ngcore INTERFACE_COMPILE_DEFINITIONS)
get_property(have_options TARGET ngcore PROPERTY INTERFACE_COMPILE_OPTIONS SET)
if(have_options)
    get_target_property(ngcore_compile_options ngcore INTERFACE_COMPILE_OPTIONS)
endif(have_options)

configure_file(config/config_template.py ${CMAKE_CURRENT_BINARY_DIR}/config.py @ONLY)
configure_file(version_template.py ${CMAKE_CURRENT_BINARY_DIR}/version.py @ONLY)

install(FILES
        config/__init__.py
        config/__main__.py
        ${CMAKE_CURRENT_BINARY_DIR}/config.py
        DESTINATION ${NG_INSTALL_DIR_PYTHON}/${NG_INSTALL_SUFFIX}/config/
        COMPONENT netgen
        )

install(FILES
        ${CMAKE_CURRENT_BINARY_DIR}/version.py
        __main__.py __init__.py
        meshing.py csg.py geom2d.py stl.py gui.py NgOCC.py occ.py
        read_gmsh.py read_meshio.py
        webgui.py
        DESTINATION ${NG_INSTALL_DIR_PYTHON}/${NG_INSTALL_SUFFIX}
        COMPONENT netgen
        )

install(FILES
        pyngcore/__init__.py
        DESTINATION ${NG_INSTALL_DIR_PYTHON}/pyngcore
        COMPONENT netgen
        )

# build stub files for the nanobind modules
# (nanobind's stubgen writes a package into the -O directory itself, skips
# underscore submodules and modules the package does not import)
if(BUILD_STUB_FILES)
  # import netgen first, on Windows it adds the directory of the dlls pyngcore needs
  set(stubgen "\"${Python3_EXECUTABLE}\" -c \"__import__('netgen') and __import__('runpy').run_path(r'${NB_STUBGEN}', run_name='__main__')\" -q")
  set(pydir ${CMAKE_INSTALL_PREFIX}/${NG_INSTALL_DIR_PYTHON})
  set(py_modules meshing)
  set(ext_modules _meshing)
  if(USE_GEOM2D)
    list(APPEND py_modules geom2d)
    list(APPEND ext_modules _geom2d)
  endif()
  if(USE_CSG)
    list(APPEND py_modules csg)
    list(APPEND ext_modules _csg)
  endif()
  if(USE_STLGEOM)
    list(APPEND py_modules stl)
    list(APPEND ext_modules _stl)
  endif()
  if(USE_OCC)
    list(APPEND py_modules occ)
    list(APPEND ext_modules _NgOCC)
  endif()
  set(stub_code "set(ENV{PYTHONPATH} ${pydir})\n")
  string(APPEND stub_code "execute_process(COMMAND ${stubgen} -r -m pyngcore -O ${pydir}/pyngcore)\n")
  string(APPEND stub_code "execute_process(COMMAND ${stubgen} -r -m netgen -O ${pydir}/netgen)\n")
  foreach(m ${py_modules})
    string(APPEND stub_code "execute_process(COMMAND ${stubgen} -m netgen.${m} -O ${pydir}/netgen)\n")
  endforeach()
  foreach(m ${ext_modules})
    string(APPEND stub_code "execute_process(COMMAND ${stubgen} -m netgen.libngpy.${m} -o ${pydir}/netgen/libngpy/${m}.pyi)\n")
  endforeach()
  install(CODE "${stub_code}")
endif(BUILD_STUB_FILES)
