// Whole-mesh decimation comparison: run igl::decimate to a target face
// fraction using the upstream quadprog-based placement solve vs.
// fixed-dim-qp's, and compare accepted-collapse count, volume change, timing,
// and fallback rate. See progressive_hulls_fixed_dim_qp_design.md, section D
// ("Mesh-level regression tests").
#include "progressive_hulls_variant.h"
#include <igl/read_triangle_mesh.h>
#include <igl/decimate.h>
#include <igl/decimate_trivial_callbacks.h>
#include <igl/max_faces_stopping_condition.h>
#include <Eigen/Core>
#include <iostream>
#include <iomanip>
#include <chrono>
#include <cmath>

using fixed_dim_qp_bench::PlacementSolver;
using fixed_dim_qp_bench::PlacementStats;
using fixed_dim_qp_bench::progressive_hulls_cost_and_placement_variant;

namespace
{
  // Signed volume of a closed triangle mesh (sum of signed tetrahedron
  // volumes w.r.t. the origin); used only as a scalar sanity metric.
  double mesh_volume(const Eigen::MatrixXd & V, const Eigen::MatrixXi & F)
  {
    double vol = 0;
    for(Eigen::Index f = 0;f < F.rows();f++)
    {
      const Eigen::Vector3d a = V.row(F(f,0));
      const Eigen::Vector3d b = V.row(F(f,1));
      const Eigen::Vector3d c = V.row(F(f,2));
      vol += a.dot(b.cross(c)) / 6.0;
    }
    return vol;
  }

  struct RunResult
  {
    bool decimate_ok = false;
    int final_faces = 0;
    double volume_before = 0, volume_after = 0;
    double wall_seconds = 0;
    PlacementStats stats;
    bool any_nan = false;
  };

  RunResult run(const Eigen::MatrixXd & V0, const Eigen::MatrixXi & F0, int target_m, PlacementSolver solver)
  {
    RunResult r;
    r.volume_before = mesh_volume(V0, F0);

    igl::decimate_pre_collapse_callback pre_collapse;
    igl::decimate_post_collapse_callback post_collapse;
    igl::decimate_trivial_callbacks(pre_collapse, post_collapse);

    igl::decimate_cost_and_placement_callback cost_and_placement =
      [&](
        const int e,
        const Eigen::MatrixXd & V,
        const Eigen::MatrixXi & F,
        const Eigen::MatrixXi & E,
        const Eigen::VectorXi & EMAP,
        const Eigen::MatrixXi & EF,
        const Eigen::MatrixXi & EI,
        double & cost,
        Eigen::RowVectorXd & p)
    {
      progressive_hulls_cost_and_placement_variant(solver, r.stats, e, V, F, E, EMAP, EF, EI, cost, p);
    };

    int m = static_cast<int>(F0.rows());
    Eigen::MatrixXd U;
    Eigen::MatrixXi G;
    Eigen::VectorXi J, I;

    const auto t0 = std::chrono::steady_clock::now();
    r.decimate_ok = igl::decimate(
      V0, F0,
      cost_and_placement,
      igl::max_faces_stopping_condition(m, m, target_m),
      pre_collapse, post_collapse,
      U, G, J, I);
    const auto t1 = std::chrono::steady_clock::now();
    r.wall_seconds = std::chrono::duration<double>(t1 - t0).count();

    r.final_faces = static_cast<int>(G.rows());
    r.any_nan = !U.allFinite();
    r.volume_after = r.any_nan ? std::nan("") : mesh_volume(U, G);
    return r;
  }
}

int main(int argc, char ** argv)
{
  if(argc < 2)
  {
    std::cerr << "usage: mesh_regression <mesh1> [mesh2 ...]\n";
    return 1;
  }

  std::cout << std::fixed << std::setprecision(6);
  for(int a = 1;a < argc;a++)
  {
    const std::string path = argv[a];
    Eigen::MatrixXd V;
    Eigen::MatrixXi F;
    if(!igl::read_triangle_mesh(path, V, F))
    {
      std::cerr << "failed to read " << path << "\n";
      continue;
    }
    const int target_m = std::max(4, static_cast<int>(F.rows() * 0.2));

    const RunResult qp = run(V, F, target_m, PlacementSolver::QuadProg);
    const RunResult ours = run(V, F, target_m, PlacementSolver::FixedDimQP);

    std::cout << "== " << path << " (F0=" << F.rows() << ", target=" << target_m << ") ==\n";
    std::cout << "  quadprog:     faces=" << qp.final_faces
               << " calls=" << qp.stats.n_calls
               << " infeasible=" << qp.stats.n_infeasible
               << " solve_s=" << qp.stats.total_solve_seconds
               << " wall_s=" << qp.wall_seconds
               << " vol0=" << qp.volume_before << " vol1=" << qp.volume_after
               << " any_nan=" << qp.any_nan << "\n";
    std::cout << "  fixed-dim-qp: faces=" << ours.final_faces
               << " calls=" << ours.stats.n_calls
               << " infeasible=" << ours.stats.n_infeasible
               << " solve_s=" << ours.stats.total_solve_seconds
               << " wall_s=" << ours.wall_seconds
               << " vol0=" << ours.volume_before << " vol1=" << ours.volume_after
               << " any_nan=" << ours.any_nan << "\n";
    const double vol_rel_diff = std::abs(qp.volume_after - ours.volume_after) /
      std::max(1e-12, std::abs(qp.volume_after));
    std::cout << "  volume relative difference: " << vol_rel_diff
               << " speedup(solve-time only): "
               << (ours.stats.total_solve_seconds > 0 ? qp.stats.total_solve_seconds / ours.stats.total_solve_seconds : 0.0)
               << "\n\n";
  }
  return 0;
}
