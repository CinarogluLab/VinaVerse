cmake_minimum_required(VERSION 3.16)
if(POLICY CMP0144)
  cmake_policy(SET CMP0144 NEW)
endif()
if(POLICY CMP0167)
  cmake_policy(SET CMP0167 NEW)
endif()
project(vinaverse_core CXX)

# VinaVerse core: unified AutoDock Vina engine with selectable --search and --scoring methods.
# One-command build from the repository root: make core (outputs build/core/bin/vv_core)

set(CMAKE_CXX_STANDARD 14)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()
option(VINA_ACO_NATIVE "Compile with -march=native" OFF)
option(VV_ENABLE_LTO "Enable Link-Time Optimization (-flto)" OFF)
if(VV_ENABLE_LTO)
  include(CheckIPOSupported)
  check_ipo_supported(RESULT _vv_ipo_ok)
  if(_vv_ipo_ok)
    set(CMAKE_INTERPROCEDURAL_OPTIMIZATION ON)
  endif()
endif()

set(Boost_NO_WARN_NEW_VERSIONS ON)
find_package(Boost 1.60 REQUIRED COMPONENTS program_options filesystem system thread serialization)
find_package(Threads REQUIRED)

set(VINA_SRC ${CMAKE_CURRENT_SOURCE_DIR}/src)
file(GLOB VINA_LIB_SOURCES ${VINA_SRC}/lib/*.cpp)

add_library(vina_aco_lib STATIC ${VINA_LIB_SOURCES})
target_compile_options(vina_aco_lib PUBLIC
  $<$<CONFIG:Release>:-O3>
  $<$<BOOL:${VINA_ACO_NATIVE}>:-march=native>)
target_compile_definitions(vina_aco_lib PUBLIC $<$<CONFIG:Release>:NDEBUG>)
target_include_directories(vina_aco_lib PUBLIC ${VINA_SRC}/lib)
target_include_directories(vina_aco_lib SYSTEM PUBLIC ${Boost_INCLUDE_DIRS})
# vinaverse: Eigen for --search empso (EMPSOVina's quaternion averaging). Use the oracle's Eigen 3.3 so the float
# eigensolver behaves the same (recipes/core/build.sh selects the include dir; see README, Build).
set(VV_EIGEN_DIR "" CACHE PATH "Eigen 3.3 include directory (contains Eigen/Dense)")
if(NOT EXISTS "${VV_EIGEN_DIR}/Eigen/Dense")
  message(FATAL_ERROR "VV_EIGEN_DIR must point at an Eigen 3.3 include directory (got '${VV_EIGEN_DIR}')")
endif()
target_include_directories(vina_aco_lib SYSTEM PUBLIC ${VV_EIGEN_DIR})
target_compile_definitions(vina_aco_lib PUBLIC VERSION="v1.2.7-vv")
target_link_libraries(vina_aco_lib PUBLIC Boost::program_options Boost::filesystem Boost::system
                      Boost::thread Boost::serialization Threads::Threads)

add_executable(vv_core ${VINA_SRC}/main/main.cpp)
target_link_libraries(vv_core PRIVATE vina_aco_lib)
set(VINA_ACO_BIN_DIR "${CMAKE_BINARY_DIR}/bin" CACHE PATH "Where the vina_aco executable is written")
set_target_properties(vv_core PROPERTIES
  RUNTIME_OUTPUT_DIRECTORY ${VINA_ACO_BIN_DIR}
  BUILD_RPATH "${Boost_LIBRARY_DIRS}"
  INSTALL_RPATH "${Boost_LIBRARY_DIRS}")
install(TARGETS vv_core RUNTIME DESTINATION bin)

include(CTest)

# Optional upstream ACO math test, built only if its source is present under core/tests/.
# This release does not include that source; assertions stay on if it is supplied.
option(VINA_ACO_TESTS "Build the ACO math test" ON)
if(BUILD_TESTING AND VINA_ACO_TESTS AND EXISTS ${CMAKE_CURRENT_SOURCE_DIR}/tests/test_aco_math.cpp)
  add_executable(test_aco_math tests/test_aco_math.cpp)
  target_compile_options(test_aco_math PRIVATE -UNDEBUG)
  target_link_libraries(test_aco_math PRIVATE vina_aco_lib)
  set_target_properties(test_aco_math PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_CURRENT_BINARY_DIR}
                        BUILD_RPATH "${Boost_LIBRARY_DIRS}")
  add_test(NAME aco_math COMMAND test_aco_math)
endif()

# vinaverse: C++ scoring test binaries (also invoked by pytest)
add_executable(test_xbsh tests/test_xbsh.cpp)
target_link_libraries(test_xbsh PRIVATE vina_aco_lib)
set_target_properties(test_xbsh PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin BUILD_RPATH "${Boost_LIBRARY_DIRS}")
add_executable(test_linf9 tests/test_linf9.cpp)
target_link_libraries(test_linf9 PRIVATE vina_aco_lib)
set_target_properties(test_linf9 PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin BUILD_RPATH "${Boost_LIBRARY_DIRS}")
add_executable(test_vinacarb tests/test_vinacarb.cpp)
target_link_libraries(test_vinacarb PRIVATE vina_aco_lib)
set_target_properties(test_vinacarb PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin BUILD_RPATH "${Boost_LIBRARY_DIRS}")
add_executable(test_dkoes tests/test_dkoes.cpp)
target_link_libraries(test_dkoes PRIVATE vina_aco_lib)
set_target_properties(test_dkoes PROPERTIES RUNTIME_OUTPUT_DIRECTORY ${CMAKE_BINARY_DIR}/bin BUILD_RPATH "${Boost_LIBRARY_DIRS}")
if(BUILD_TESTING AND EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/../tests/fixtures/1iep/receptor.pdbqt")
  set(_vv_1iep "${CMAKE_CURRENT_SOURCE_DIR}/../tests/fixtures/1iep")
  add_test(NAME dkoes COMMAND test_dkoes "${_vv_1iep}/receptor.pdbqt" "${_vv_1iep}/ligand.pdbqt" 15.190 53.903 16.917 20.0 20.0 20.0)
  add_test(NAME linf9 COMMAND test_linf9 "${_vv_1iep}/receptor.pdbqt" "${_vv_1iep}/ligand.pdbqt" 15.190 53.903 16.917 20.0 20.0 20.0)
endif()
