// Accuracy comparison: fixed-dim-qp's project_to_halfspace_intersection vs.
// igl::copyleft::quadprog (general dense active-set QP) and igl::linprog (as
// an independent feasibility witness), on the corpus mined from real mesh
// collapses. See progressive_hulls_fixed_dim_qp_design.md, section D
// ("compare simplification trajectory... against the prior implementation")
// adapted to a per-fixture accuracy comparison.
#include <catch2/catch_test_macros.hpp>
#include <igl/project_to_halfspace_intersection.h>
#include <igl/halfspace_projection_fixture.h>
#include <igl/copyleft/quadprog.h>
#include <igl/linprog.h>
#include <filesystem>
#include <fstream>
#include <iostream>

namespace fs = std::filesystem;

namespace
{
  // min 0.5||p-q||^2 s.t. Ap>=b, reformulated as igl::copyleft::quadprog's
  // min 0.5 x'Gx + g0'x s.t. CI'x+ci0>=0 (dropping the constant 0.5 q'q term).
  bool solve_with_quadprog(
    const Eigen::Vector3d & q,
    const Eigen::MatrixXd & A,
    const Eigen::VectorXd & b,
    Eigen::VectorXd & x)
  {
    const Eigen::Matrix3d G = Eigen::Matrix3d::Identity();
    const Eigen::Vector3d g0 = -q;
    const Eigen::MatrixXd CE(3,0);
    const Eigen::VectorXd ce0(0);
    const Eigen::MatrixXd CI = A.transpose();
    const Eigen::VectorXd ci0 = -b;
    return igl::copyleft::quadprog(G, g0, CE, ce0, CI, ci0, x);
  }

  // Independent feasibility witness: does *any* p satisfy Ap>=b? Per
  // igl::linprog's own docs it does not reliably detect infeasibility, so a
  // `false`/infeasible-looking return proves nothing; a verified feasible
  // witness is still useful signal if our solver claims INFEASIBLE.
  bool linprog_finds_feasible_witness(
    const Eigen::MatrixXd & A,
    const Eigen::VectorXd & b)
  {
    const Eigen::VectorXd f = Eigen::VectorXd::Zero(3);
    const Eigen::MatrixXd A_le = -A; // Ap>=b  <=>  (-A)p<=(-b)
    const Eigen::VectorXd b_le = -b;
    const Eigen::MatrixXd B(0,3);
    const Eigen::VectorXd c(0);
    Eigen::VectorXd x;
    if(!igl::linprog(f, A_le, b_le, B, c, x)) return false;
    if(x.size() != 3) return false;
    return ((A * x).array() >= (b.array() - 1e-6)).all();
  }
}

TEST_CASE("accuracy: solver matches igl::copyleft::quadprog on mined fixtures", "[accuracy][mined]")
{
  const fs::path dir = fs::path(FIXED_DIM_QP_BENCH_FIXTURE_DIR) / "mined";
  if(!fs::exists(dir)) { WARN("no mined fixtures; run mine_fixtures first"); return; }

  int n_files = 0;
  int n_both_success = 0, n_both_infeasible = 0;
  int n_ours_success_quadprog_not = 0, n_quadprog_success_ours_not = 0;
  int n_p_mismatch = 0, n_obj_mismatch = 0;
  int n_linprog_feasibility_disagreement = 0;
  double max_p_error = 0, max_obj_error = 0;

  for(const auto & entry : fs::directory_iterator(dir))
  {
    if(entry.path().extension() != ".fixture") continue;
    n_files++;

    std::ifstream in(entry.path());
    igl::HalfspaceProblem<double,3> problem;
    INFO("fixture: " << entry.path().string());
    REQUIRE(igl::read_halfspace_projection_fixture(in, problem));

    igl::HalfspaceProjectionResult<double,3> ours;
    const auto ours_status = igl::project_to_halfspace_intersection<double,3>(
      problem.q, problem.A, problem.b, problem.options, ours);
    REQUIRE(ours_status != igl::HalfspaceProjectionStatus::NUMERICAL_FAILURE);
    REQUIRE(ours_status != igl::HalfspaceProjectionStatus::CAPACITY_EXCEEDED);
    const bool ours_success = (ours_status == igl::HalfspaceProjectionStatus::SUCCESS);

    Eigen::VectorXd qp_x;
    const bool qp_success_raw = solve_with_quadprog(problem.q, problem.A, problem.b, qp_x);
    // Sanity: a quadprog "success" that actually violates constraints isn't
    // a real success (uQuadProg++-derived solvers can do this on
    // ill-conditioned inputs); treat that the same as failure here.
    const bool qp_success = qp_success_raw && qp_x.size() == 3 &&
      ((problem.A * qp_x).array() >= (problem.b.array() - 1e-5)).all();

    if(ours_success && qp_success)
    {
      n_both_success++;
      // Mined fixtures span many orders of magnitude in q (a near-degenerate
      // edge can locally normalize to a huge coordinate), so comparisons
      // must be scale-relative, not absolute.
      const double p_error = (ours.p - qp_x).norm();
      const double p_scale = std::max(1.0, std::max(ours.p.norm(), qp_x.norm()));
      const double p_error_rel = p_error / p_scale;
      const double ours_obj = (ours.p - problem.q).squaredNorm();
      const double qp_obj = (qp_x - problem.q).squaredNorm();
      const double obj_error_rel = std::abs(ours_obj - qp_obj) / std::max(1.0, ours_obj);
      max_p_error = std::max(max_p_error, p_error_rel);
      max_obj_error = std::max(max_obj_error, obj_error_rel);
      if(p_error_rel > 1e-4) n_p_mismatch++;
      if(obj_error_rel > 1e-4) n_obj_mismatch++;
    }
    else if(!ours_success && !qp_success)
    {
      n_both_infeasible++;
    }
    else if(ours_success && !qp_success)
    {
      n_ours_success_quadprog_not++;
    }
    else
    {
      n_quadprog_success_ours_not++;
    }

    if(!ours_success)
    {
      if(linprog_finds_feasible_witness(problem.A, problem.b))
      {
        n_linprog_feasibility_disagreement++;
        WARN("linprog found a feasible witness but our solver said INFEASIBLE: "
          << entry.path().string());
      }
    }
  }

  std::cout << "accuracy vs quadprog over " << n_files << " mined fixtures:\n"
            << "  both success:                " << n_both_success << "\n"
            << "  both infeasible:             " << n_both_infeasible << "\n"
            << "  ours success, quadprog not:  " << n_ours_success_quadprog_not << "\n"
            << "  quadprog success, ours not:  " << n_quadprog_success_ours_not << "\n"
            << "  p mismatches (rel>1e-4):     " << n_p_mismatch << " (max rel " << max_p_error << ")\n"
            << "  objective mismatches (rel):  " << n_obj_mismatch << " (max rel " << max_obj_error << ")\n"
            << "  linprog feasibility disagreements: " << n_linprog_feasibility_disagreement << "\n";

  REQUIRE(n_files > 0);
  REQUIRE(n_both_success > 0);
  REQUIRE(n_p_mismatch == 0);
  REQUIRE(n_obj_mismatch == 0);
  REQUIRE(n_linprog_feasibility_disagreement == 0);
  // quadprog succeeding where our solver reports infeasible would be a real
  // bug; the converse (our solver more permissive) is not expected either
  // since both solve the same feasible region, but is logged rather than
  // hard-failed in case it's explainable by quadprog's own known fragility.
  REQUIRE(n_quadprog_success_ours_not == 0);
}
