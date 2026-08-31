add_executable(mine_fixtures mine_fixtures.cpp)
target_link_libraries(mine_fixtures PRIVATE fixed_dim_qp igl::core igl_copyleft::core)
