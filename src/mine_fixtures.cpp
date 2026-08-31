// Mines (q, A, b) halfspace-projection fixtures from real progressive-hulls
// edge collapses, for the fixed-dim-qp differential/accuracy corpus.
//
// The plane-gathering block below intentionally mirrors
// igl::copyleft::progressive_hulls_cost_and_placement (mesh normals scaled
// by area, per-face offset) so mined fixtures reflect exactly the halfspace
// sets libigl's placement solve actually sees. Real cost/placement is still
// computed by calling igl::copyleft::progressive_hulls_cost_and_placement
// itself, so the decimation trajectory this tool drives is bit-identical to
// upstream libigl's default progressive_hulls behavior.
#include <igl/read_triangle_mesh.h>
#include <igl/decimate.h>
#include <igl/decimate_trivial_callbacks.h>
#include <igl/max_faces_stopping_condition.h>
#include <igl/copyleft/progressive_hulls_cost_and_placement.h>
#include <igl/circulation.h>
#include <igl/unique.h>
#include <igl/halfspace_projection_fixture.h>
#include <Eigen/Core>
#include <fstream>
#include <iostream>
#include <filesystem>
#include <string>
#include <vector>
#include <random>
#include <atomic>

namespace fs = std::filesystem;

namespace
{
  // Recomputes the same (A,B,f,mid,w) that
  // igl::copyleft::progressive_hulls_cost_and_placement uses internally, and
  // derives this solver's q = -g0/w from them. See
  // include/igl/copyleft/progressive_hulls_cost_and_placement.cpp upstream.
  bool gather_fixture(
    const int e,
    const Eigen::MatrixXd & V,
    const Eigen::MatrixXi & F,
    const Eigen::MatrixXi & E,
    const Eigen::VectorXi & EMAP,
    const Eigen::MatrixXi & EF,
    const Eigen::MatrixXi & EI,
    igl::HalfspaceProblem<double,3> & problem)
  {
    const double w = 0.1;
    std::vector<int> Nall = igl::circulation(e, true, EMAP, EF, EI);
    std::vector<int> Nother = igl::circulation(e, false, EMAP, EF, EI);
    Nall.insert(Nall.end(), Nother.begin(), Nother.end());
    std::vector<int> N;
    igl::unique(Nall, N);
    if(N.empty()) return false;

    Eigen::MatrixXd A(N.size(), 3);
    Eigen::VectorXd B(N.size());
    for(size_t i = 0;i < N.size();i++)
    {
      const int f = N[i];
      const Eigen::RowVector3d v01 = V.row(F(f,1)) - V.row(F(f,0));
      const Eigen::RowVector3d v20 = V.row(F(f,2)) - V.row(F(f,0));
      A.row(i) = v01.cross(v20);
      B(i) = V.row(F(f,0)).dot(A.row(i));
    }
    const Eigen::RowVector3d mid = 0.5 * (V.row(E(e,0)) + V.row(E(e,1)));
    const Eigen::Vector3d f = A.colwise().sum().transpose();
    const Eigen::Vector3d g0 = (1.0 - w) * f - w * mid.transpose();
    const Eigen::Vector3d q = -g0 / w;

    // Local normalization frame (design spec, "Coordinate and scaling
    // policy"): origin at the edge midpoint, scale from the edge length,
    // each plane normal unit-length. Un-normalized mesh-frame planes (raw
    // area-scaled cross products, offsets in world units) triggered
    // spurious NUMERICAL_FAILUREs here in practice -- exactly the failure
    // mode the spec's normalization step exists to avoid.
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
    const Eigen::Vector3d q_local = (q - c) / s;

    problem.q = q_local;
    problem.A = A_local;
    problem.b = B_local;
    problem.options.eps_rank = 1e-9;
    problem.options.eps_feasible = 1e-8;
    problem.options.eps_kkt = 1e-7;
    problem.options.eps_outward = 0;
    problem.options.seed = 1;
    return true;
  }
}

int main(int argc, char ** argv)
{
  if(argc < 4)
  {
    std::cerr << "usage: mine_fixtures <mesh.obj/.off> <output_dir> <max_fixtures> [decimate_fraction]\n";
    return 1;
  }
  const std::string mesh_path = argv[1];
  const std::string out_dir = argv[2];
  const int max_fixtures = std::stoi(argv[3]);
  const double decimate_fraction = argc > 4 ? std::stod(argv[4]) : 0.1;

  Eigen::MatrixXd V;
  Eigen::MatrixXi F;
  if(!igl::read_triangle_mesh(mesh_path, V, F))
  {
    std::cerr << "failed to read " << mesh_path << "\n";
    return 1;
  }

  fs::create_directories(out_dir);
  const std::string stem = fs::path(mesh_path).stem().string();

  // igl::decimate calls cost_and_placement concurrently (via
  // igl::parallel_for) for the initial pass over all edges, so the counters
  // and filenames below must be race-free.
  std::atomic<long> edge_calls{0};
  std::atomic<int> fixture_slot{0};
  std::atomic<int> fixtures_written{0};

  igl::decimate_cost_and_placement_callback wrapped =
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
    const long id = edge_calls.fetch_add(1) + 1;
    const int slot = fixture_slot.fetch_add(1);
    if(slot < max_fixtures)
    {
      igl::HalfspaceProblem<double,3> problem;
      if(gather_fixture(e, V, F, E, EMAP, EF, EI, problem))
      {
        const std::string path = out_dir + "/" + stem + "_e" +
          std::to_string(id) + ".fixture";
        std::ofstream out(path);
        if(igl::write_halfspace_projection_fixture(out, problem))
        {
          fixtures_written++;
        }
      }
    }
    // Real cost/placement, identical to upstream igl::copyleft::progressive_hulls.
    igl::copyleft::progressive_hulls_cost_and_placement(e, V, F, E, EMAP, EF, EI, cost, p);
  };

  std::vector<igl::decimate_pre_post_collapse_callbacks_decorator> decorators;
  igl::decimate_pre_collapse_callback pre_collapse;
  igl::decimate_post_collapse_callback post_collapse;
  igl::decimate_trivial_callbacks(pre_collapse, post_collapse);

  int m = static_cast<int>(F.rows());
  const int target_m = std::max(4, static_cast<int>(m * decimate_fraction));

  Eigen::MatrixXd U;
  Eigen::MatrixXi G;
  Eigen::VectorXi J, I;
  igl::decimate(
    V, F,
    wrapped,
    igl::max_faces_stopping_condition(m, m, target_m),
    pre_collapse,
    post_collapse,
    U, G, J, I);

  std::cout << mesh_path << ": " << edge_calls.load() << " cost_and_placement calls, "
            << fixtures_written.load() << " fixtures written to " << out_dir << "\n";
  return 0;
}
