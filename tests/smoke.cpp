#include <catch2/catch_test_macros.hpp>
#include <igl/project_to_halfspace_intersection.h>
#include <igl/copyleft/quadprog.h>
#include <igl/linprog.h>

TEST_CASE("smoke: fixed-dim-qp links against libigl", "[smoke]")
{
  Eigen::Vector3d q(-5,-5,-5);
  Eigen::Matrix<double,Eigen::Dynamic,3> A(3,3);
  A << 1,0,0, 0,1,0, 0,0,1;
  Eigen::VectorXd b(3); b << 1,1,1;
  igl::HalfspaceProjectionOptions<double> options;
  igl::HalfspaceProjectionResult<double,3> result;
  const auto status = igl::project_to_halfspace_intersection<double,3>(q, A, b, options, result);
  REQUIRE(status == igl::HalfspaceProjectionStatus::SUCCESS);
  REQUIRE(result.p.isApprox(Eigen::Vector3d(1,1,1)));
}

TEST_CASE("smoke: igl::copyleft::quadprog is reachable", "[smoke]")
{
  // min 0.5||x||^2  s.t.  x >= (1,1,1)  ->  x = (1,1,1)
  Eigen::MatrixXd G = Eigen::Matrix3d::Identity();
  Eigen::VectorXd g0 = Eigen::Vector3d::Zero();
  Eigen::MatrixXd CE(3,0);
  Eigen::VectorXd ce0(0);
  Eigen::MatrixXd CI = Eigen::Matrix3d::Identity();
  Eigen::VectorXd ci0 = -Eigen::Vector3d(1,1,1);
  Eigen::VectorXd x;
  REQUIRE(igl::copyleft::quadprog(G, g0, CE, ce0, CI, ci0, x));
  REQUIRE(x.isApprox(Eigen::Vector3d(1,1,1), 1e-6));
}
