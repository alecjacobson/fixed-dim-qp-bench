// Sanity check that the solver handles every mined real-mesh fixture without
// NUMERICAL_FAILURE/CAPACITY_EXCEEDED (INFEASIBLE is fine -- some collapses
// legitimately have no valid outward placement).
#include <catch2/catch_test_macros.hpp>
#include <igl/project_to_halfspace_intersection.h>
#include <igl/halfspace_projection_fixture.h>
#include <filesystem>
#include <fstream>

namespace fs = std::filesystem;

TEST_CASE("mined fixtures: solver never numerically fails on real mesh data", "[mined]")
{
  const fs::path dir = fs::path(FIXED_DIM_QP_BENCH_FIXTURE_DIR) / "mined";
  if(!fs::exists(dir))
  {
    WARN("no mined fixtures at " << dir.string() << "; run mine_fixtures first");
    return;
  }

  int n_files = 0, n_success = 0, n_infeasible = 0;
  for(const auto & entry : fs::directory_iterator(dir))
  {
    if(entry.path().extension() != ".fixture") continue;
    n_files++;

    std::ifstream in(entry.path());
    igl::HalfspaceProblem<double,3> problem;
    INFO("fixture: " << entry.path().string());
    REQUIRE(igl::read_halfspace_projection_fixture(in, problem));

    igl::HalfspaceProjectionResult<double,3> result;
    const auto status = igl::project_to_halfspace_intersection<double,3>(
      problem.q, problem.A, problem.b, problem.options, result);

    REQUIRE(status != igl::HalfspaceProjectionStatus::NUMERICAL_FAILURE);
    REQUIRE(status != igl::HalfspaceProjectionStatus::CAPACITY_EXCEEDED);
    if(status == igl::HalfspaceProjectionStatus::SUCCESS) n_success++;
    else if(status == igl::HalfspaceProjectionStatus::INFEASIBLE) n_infeasible++;
  }

  REQUIRE(n_files > 0);
  INFO("n_files=" << n_files << " n_success=" << n_success << " n_infeasible=" << n_infeasible);
  REQUIRE(n_success > 0);
}
