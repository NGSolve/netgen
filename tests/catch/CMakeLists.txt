
if(ENABLE_UNIT_TESTS)
add_custom_target(unit_tests)

# Build catch_main test object
find_package(Catch2 REQUIRED)
include_directories(${CATCH_INCLUDE_DIR} ${CMAKE_CURRENT_SOURCE_DIR}/../../libsrc/include ${SPDLOG_INCLUDE_DIR})
add_library(catch_main STATIC main.cpp)
set_target_properties(catch_main PROPERTIES CXX_STANDARD 17)
add_dependencies(unit_tests catch_main)
add_dependencies(catch_main project_catch)

if (Catch2_VERSION VERSION_GREATER_EQUAL 3)
  target_compile_options(catch_main PUBLIC -DCATCH2_v3)
  target_link_libraries(catch_main Catch2::Catch2WithMain)
endif()

# ensure the test targets are built before testing
add_test(NAME unit_tests_built COMMAND ${CMAKE_COMMAND} --build . --target unit_tests --config ${CMAKE_BUILD_TYPE} WORKING_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}/../.. )

macro(add_unit_test name sources)
  add_executable(test_${name} ${sources} )
  target_link_libraries(test_${name} ngcore catch_main nglib)
  if(USE_PYTHON AND PYTHON_STABLE_ABI)
    # the libraries leave the python symbols to the interpreter, executables need libpython
    target_link_libraries(test_${name} ${Python3_LIBRARIES})
    if(UNIX AND NOT APPLE)
      # libpython is only referenced by libnanobind, which comes later on the link line
      target_link_options(test_${name} PRIVATE "LINKER:--no-as-needed")
    endif()
  endif()

  add_dependencies(unit_tests test_${name})
  add_test(NAME unit_${name} COMMAND test_${name})
  set_tests_properties(unit_${name} PROPERTIES DEPENDS unit_tests_built)

  if(ENABLE_CPP_CORE_GUIDELINES_CHECK)
    set_target_properties(test_${name} PROPERTIES CXX_CLANG_TIDY "${DO_CLANG_TIDY}")
  endif(ENABLE_CPP_CORE_GUIDELINES_CHECK)
endmacro()

add_unit_test(archive archive.cpp)
# RegisterForArchive needs Python.h if built with Python
target_link_libraries(test_archive netgen_python)
add_unit_test(array array.cpp)
add_unit_test(dynstridearray dynstridearray.cpp)
add_unit_test(element element.cpp)
add_unit_test(libm libm.cpp)
if(NOT MSVC)
  target_compile_options(test_libm PRIVATE -ffp-contract=off)
endif()
add_unit_test(ranges ranges.cpp)
add_unit_test(simd_math simd_math.cpp)
if(NOT MSVC)
  target_compile_options(test_simd_math PRIVATE -ffp-contract=off)
endif()
add_unit_test(symboltable symboltable.cpp)
add_unit_test(utils utils.cpp)
add_unit_test(version version.cpp)

endif(ENABLE_UNIT_TESTS)
