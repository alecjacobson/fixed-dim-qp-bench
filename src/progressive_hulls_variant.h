// A copy of igl::copyleft::progressive_hulls_cost_and_placement with the
// placement solve behind a runtime switch between the upstream
// igl::copyleft::quadprog and igl::project_to_halfspace_intersection, so a
// whole mesh can be decimated with either and the trajectories compared.
// Mirrors upstream exactly except for the switch itself -- see
// include/igl/copyleft/progressive_hulls_cost_and_placement.cpp in libigl.
#ifndef FIXED_DIM_QP_BENCH_PROGRESSIVE_HULLS_VARIANT_H
#define FIXED_DIM_QP_BENCH_PROGRESSIVE_HULLS_VARIANT_H

#include <igl/project_to_halfspace_intersection.h>
#include <igl/copyleft/quadprog.h>
#include <igl/circulation.h>
#include <igl/unique.h>
#include <Eigen/Core>
#include <vector>
#include <limits>
#include <chrono>
#include <cmath>

namespace fixed_dim_qp_bench
{
  enum class PlacementSolver { QuadProg, FixedDimQP };

  struct PlacementStats
  {
    long n_calls = 0;
    long n_infeasible = 0; // cost set to infinity (solver couldn't place)
    double total_solve_seconds = 0;
  };

  inline void progressive_hulls_cost_and_placement_variant(
    const PlacementSolver solver,
    PlacementStats & stats,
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
    const double w = 0.1;

    std::vector<int> Nall = igl::circulation(e, true, EMAP, EF, EI);
    std::vector<int> Nother = igl::circulation(e, false, EMAP, EF, EI);
    Nall.insert(Nall.end(), Nother.begin(), Nother.end());
    std::vector<int> N;
    igl::unique(Nall, N);

    Eigen::MatrixXd A(N.size(), 3);
    Eigen::VectorXd D(N.size());
    Eigen::VectorXd B(N.size());
    for(size_t i = 0;i < N.size();i++)
    {
      const int f = N[i];
      const Eigen::RowVector3d v01 = V.row(F(f,1)) - V.row(F(f,0));
      const Eigen::RowVector3d v20 = V.row(F(f,2)) - V.row(F(f,0));
      A.row(i) = v01.cross(v20);
      B(i) = V.row(F(f,0)).dot(A.row(i));
      D(i) = (Eigen::Matrix3d() << V.row(F(f,0)), V.row(F(f,1)), V.row(F(f,2))).finished().determinant();
    }

    const Eigen::RowVector3d mid = 0.5 * (V.row(E(e,0)) + V.row(E(e,1)));
    const Eigen::Vector3d f = A.colwise().sum().transpose();

    stats.n_calls++;
    const auto t0 = std::chrono::steady_clock::now();

    bool success = false;
    Eigen::VectorXd x;
    if(solver == PlacementSolver::QuadProg)
    {
      const Eigen::MatrixXd G = w * Eigen::Matrix3d::Identity();
      const Eigen::VectorXd g0 = (1.0 - w) * f - w * mid.transpose();
      success = igl::copyleft::quadprog(
        G, g0, Eigen::MatrixXd(3,0), Eigen::VectorXd(0,1), A.transpose(), -B, x);
    }
    else
    {
      // Local normalization frame (design spec, "Coordinate and scaling
      // policy"): origin at the edge midpoint, scale from the edge length,
      // unit-normalized plane normals. Solving directly in raw mesh-frame
      // coordinates (as first tried here) produced a 63.8% INFEASIBLE-
      // fallback rate on bunny_small vs. quadprog's 0.2% -- the same
      // spurious-failure mode already found and fixed once in
      // mine_fixtures.cpp's fixture miner, reproduced here because this
      // solve path hadn't picked up that fix.
      const Eigen::Vector3d g0 = (1.0 - w) * f - w * mid.transpose();
      const Eigen::Vector3d q_world = -g0 / w;

      const double edge_len = (V.row(E(e,0)) - V.row(E(e,1))).norm();
      const double s = std::max(edge_len, 1e-9);
      const Eigen::Vector3d c = mid.transpose();

      Eigen::MatrixXd A_local(N.size(), 3);
      Eigen::VectorXd B_local(N.size());
      for(Eigen::Index i = 0;i < A.rows();i++)
      {
        const double norm_a = A.row(i).norm();
        if(norm_a < 1e-12) { A_local.row(i).setZero(); B_local(i) = B(i) - A.row(i).dot(c); continue; }
        A_local.row(i) = A.row(i) / norm_a;
        B_local(i) = (B(i) - A.row(i).dot(c)) / (s * norm_a);
      }
      const Eigen::Vector3d q_local = (q_world - c) / s;

      igl::HalfspaceProjectionOptions<double> options;
      options.eps_rank = 1e-9;
      options.eps_feasible = 1e-8;
      options.eps_kkt = 1e-7;
      options.seed = 1;
      igl::HalfspaceProjectionResult<double,3> result;
      const auto status = igl::project_to_halfspace_intersection<double,3>(q_local, A_local, B_local, options, result);
      success = (status == igl::HalfspaceProjectionStatus::SUCCESS);
      if(success) x = c + s * result.p;
    }

    const auto t1 = std::chrono::steady_clock::now();
    stats.total_solve_seconds += std::chrono::duration<double>(t1 - t0).count();

    if(x.size() == 3)
    {
      cost = (1.0 - w) * (1.0 / 6.0) * (x.dot(f) - D.sum()) +
        w * (x.transpose() - mid).squaredNorm() +
        w * (V.row(E(e,0)) - V.row(E(e,1))).norm();
    }

    success = success && x.size() == 3 && ((A * x - B).minCoeff() > -1e-10);
    if(success)
    {
      p = x.transpose();
    }
    else
    {
      stats.n_infeasible++;
      cost = std::numeric_limits<double>::infinity();
      p = Eigen::RowVectorXd::Constant(1, 3, std::nan("inf-cost"));
    }
  }
}

#endif
