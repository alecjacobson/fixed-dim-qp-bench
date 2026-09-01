// Fast CI guard for the whole-mesh decimation comparison: small meshes only
// (the full multi-mesh sweep is src/mesh_regression, run on demand). See
// progressive_hulls_fixed_dim_qp_design.md, section D.
#include <catch2/catch_test_macros.hpp>
#include "../src/progressive_hulls_variant.h"
#include <igl/read_triangle_mesh.h>
#include <igl/decimate.h>
#include <igl/decimate_trivial_callbacks.h>
#include <igl/max_faces_stopping_condition.h>
#include <filesystem>

namespace fs = std::filesystem;
using fixed_dim_qp_bench::PlacementSolver;
using fixed_dim_qp_bench::PlacementStats;
using fixed_dim_qp_bench::progressive_hulls_cost_and_placement_variant;

namespace
{
  struct Run
  {
    bool ok;
    int final_faces;
    PlacementStats stats;
    Eigen::MatrixXd U;
    Eigen::MatrixXi G;
  };

  Run run(const Eigen::MatrixXd & V0, const Eigen::MatrixXi & F0, int target_m, PlacementSolver solver)
  {
    Run r;
    igl::decimate_pre_collapse_callback pre_collapse;
    igl::decimate_post_collapse_callback post_collapse;
    igl::decimate_trivial_callbacks(pre_collapse, post_collapse);
    igl::decimate_cost_and_placement_callback cost_and_placement =
      [&](const int e, const Eigen::MatrixXd & V, const Eigen::MatrixXi & F,
          const Eigen::MatrixXi & E, const Eigen::VectorXi & EMAP,
          const Eigen::MatrixXi & EF, const Eigen::MatrixXi & EI,
          double & cost, Eigen::RowVectorXd & p)
    {
      progressive_hulls_cost_and_placement_variant(solver, r.stats, e, V, F, E, EMAP, EF, EI, cost, p);
    };
    int m = static_cast<int>(F0.rows());
    Eigen::VectorXi J, I;
    r.ok = igl::decimate(
      V0, F0, cost_and_placement,
      igl::max_faces_stopping_condition(m, m, target_m),
      pre_collapse, post_collapse, r.U, r.G, J, I);
    r.final_faces = static_cast<int>(r.G.rows());
    return r;
  }
}

TEST_CASE("mesh regression: fixed-dim-qp matches quadprog on cube.off", "[mesh][regression]")
{
  const fs::path mesh_path = fs::path(FIXED_DIM_QP_BENCH_TEST_DATA_DIR) / "cube.off";
  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  REQUIRE(igl::read_triangle_mesh(mesh_path.string(), V, F));

  const int target_m = std::max(4, static_cast<int>(F.rows() * 0.5));
  const Run qp = run(V, F, target_m, PlacementSolver::QuadProg);
  const Run ours = run(V, F, target_m, PlacementSolver::FixedDimQP);

  // cube.off's collapses are largely infeasible (a convex box has little
  // slack for the outward-halfspace constraints), so decimate may not reach
  // the target face count -- that's expected, not a bug; what matters is
  // that both solvers agree on the outcome.
  REQUIRE(qp.ok == ours.ok);
  REQUIRE(qp.final_faces == ours.final_faces);
  REQUIRE(qp.stats.n_calls == ours.stats.n_calls);
  REQUIRE(qp.stats.n_infeasible == ours.stats.n_infeasible);
  REQUIRE(ours.U.allFinite());
  REQUIRE(ours.U.isApprox(qp.U, 1e-6));
}
