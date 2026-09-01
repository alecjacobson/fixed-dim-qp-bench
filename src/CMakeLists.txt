add_executable(mine_fixtures mine_fixtures.cpp)
target_link_libraries(mine_fixtures PRIVATE fixed_dim_qp igl::core igl_copyleft::core)

add_executable(bench_performance bench_performance.cpp)
target_link_libraries(bench_performance PRIVATE fixed_dim_qp igl::core igl_copyleft::core)

add_executable(mesh_regression mesh_regression.cpp)
target_link_libraries(mesh_regression PRIVATE fixed_dim_qp igl::core igl_copyleft::core)
