file(GLOB_RECURSE FIXED_DIM_QP_BENCH_TEST_SOURCES CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/*.cpp")

add_executable(fixed_dim_qp_bench_tests ${FIXED_DIM_QP_BENCH_TEST_SOURCES})
target_link_libraries(fixed_dim_qp_bench_tests PRIVATE
  fixed_dim_qp
  igl::core
  igl_copyleft::core
  Catch2::Catch2WithMain)
target_include_directories(fixed_dim_qp_bench_tests PRIVATE ${CMAKE_CURRENT_SOURCE_DIR})
target_compile_definitions(fixed_dim_qp_bench_tests PRIVATE
  FIXED_DIM_QP_BENCH_FIXTURE_DIR="${CMAKE_SOURCE_DIR}/fixtures"
  FIXED_DIM_QP_BENCH_TEST_DATA_DIR="${FIXED_DIM_QP_BENCH_MESH_DIR}")

include(CTest)
include(Catch)
catch_discover_tests(fixed_dim_qp_bench_tests)
