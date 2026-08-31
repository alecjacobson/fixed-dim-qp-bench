cmake_minimum_required(VERSION 3.16)
project(fixed_dim_qp_bench LANGUAGES CXX)

set(CMAKE_CXX_STANDARD 17)
set(CMAKE_CXX_STANDARD_REQUIRED ON)
set(CMAKE_EXPORT_COMPILE_COMMANDS ON)
if(NOT CMAKE_BUILD_TYPE)
  set(CMAKE_BUILD_TYPE Release)
endif()

include(FetchContent)

# --- fixed-dim-qp: the solver under test -----------------------------------
FetchContent_Declare(
  fixed_dim_qp
  GIT_REPOSITORY https://github.com/alecjacobson/fixed-dim-qp.git
  GIT_TAG main
  GIT_SHALLOW TRUE)
set(FIXED_DIM_QP_BUILD_TESTS OFF CACHE BOOL "" FORCE)
FetchContent_MakeAvailable(fixed_dim_qp)

# --- libigl: reference solvers (quadprog, linprog) + mesh/decimation tools -
set(LIBIGL_BUILD_TESTS OFF CACHE BOOL "" FORCE)
set(LIBIGL_BUILD_TUTORIALS OFF CACHE BOOL "" FORCE)
set(LIBIGL_INSTALL OFF CACHE BOOL "" FORCE)
set(LIBIGL_COPYLEFT_CORE ON CACHE BOOL "" FORCE)
set(LIBIGL_COPYLEFT_CGAL OFF CACHE BOOL "" FORCE)
set(LIBIGL_COPYLEFT_COMISO OFF CACHE BOOL "" FORCE)
set(LIBIGL_COPYLEFT_TETGEN OFF CACHE BOOL "" FORCE)
set(LIBIGL_RESTRICTED_MATLAB OFF CACHE BOOL "" FORCE)
set(LIBIGL_RESTRICTED_MOSEK OFF CACHE BOOL "" FORCE)
set(LIBIGL_RESTRICTED_TRIANGLE OFF CACHE BOOL "" FORCE)
set(LIBIGL_CYCODEBASE OFF CACHE BOOL "" FORCE)
set(LIBIGL_EMBREE OFF CACHE BOOL "" FORCE)
set(LIBIGL_GLFW OFF CACHE BOOL "" FORCE)
set(LIBIGL_IMGUI OFF CACHE BOOL "" FORCE)
set(LIBIGL_OPENGL OFF CACHE BOOL "" FORCE)
set(LIBIGL_STB OFF CACHE BOOL "" FORCE)
set(LIBIGL_PREDICATES OFF CACHE BOOL "" FORCE)
set(LIBIGL_SPECTRA OFF CACHE BOOL "" FORCE)
set(LIBIGL_XML OFF CACHE BOOL "" FORCE)

FetchContent_Declare(
  libigl
  GIT_REPOSITORY https://github.com/libigl/libigl.git
  GIT_TAG e33eadbf85ed7475f023d22b337f5129c70c7fc6
  GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(libigl)

# --- mesh corpus for fixture mining and mesh-level regression --------------
FetchContent_Declare(
  libigl_tests_data
  GIT_REPOSITORY https://github.com/libigl/libigl-tests-data
  GIT_TAG 19cedf96d70702d8b3a83eb27934780c542356fe
  GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(libigl_tests_data)
set(FIXED_DIM_QP_BENCH_MESH_DIR "${libigl_tests_data_SOURCE_DIR}" CACHE PATH "" FORCE)

# --- Catch2: for the accuracy-comparison unit/differential tests -----------
FetchContent_Declare(
  catch2
  GIT_REPOSITORY https://github.com/catchorg/Catch2.git
  GIT_TAG v3.5.4
  GIT_SHALLOW TRUE)
FetchContent_MakeAvailable(catch2)
list(APPEND CMAKE_MODULE_PATH "${catch2_SOURCE_DIR}/extras")

enable_testing()
add_subdirectory(src)
add_subdirectory(tests)
