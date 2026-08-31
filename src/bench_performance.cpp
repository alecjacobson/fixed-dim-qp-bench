// Wall-clock comparison of igl::project_to_halfspace_intersection vs
// igl::copyleft::quadprog on the mined fixture corpus, bucketed by plane
// count. See progressive_hulls_fixed_dim_qp_design.md, "Optional production
// accelerator" / benchmark step of the suggested development sequence.
#include <igl/project_to_halfspace_intersection.h>
#include <igl/halfspace_projection_fixture.h>
#include <igl/copyleft/quadprog.h>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <iomanip>
#include <vector>
#include <map>
#include <chrono>
#include <algorithm>
#include <numeric>

namespace fs = std::filesystem;
using Clock = std::chrono::steady_clock;

namespace
{
  int bucket_of(int m)
  {
    if(m <= 3) return 0;
    if(m <= 6) return 1;
    if(m <= 10) return 2;
    if(m <= 15) return 3;
    return 4;
  }
  const char * bucket_label(int b)
  {
    switch(b)
    {
      case 0: return "1-3";
      case 1: return "4-6";
      case 2: return "7-10";
      case 3: return "11-15";
      default: return "16+";
    }
  }

  double median(std::vector<double> v)
  {
    if(v.empty()) return 0;
    std::sort(v.begin(), v.end());
    return v[v.size()/2];
  }
}

int main(int argc, char ** argv)
{
  const std::string fixture_dir = argc > 1 ? argv[1] : "fixtures/mined";
  const int repeats = argc > 2 ? std::stoi(argv[2]) : 200;

  struct Loaded { igl::HalfspaceProblem<double,3> problem; };
  std::vector<Loaded> fixtures;
  for(const auto & entry : fs::directory_iterator(fixture_dir))
  {
    if(entry.path().extension() != ".fixture") continue;
    std::ifstream in(entry.path());
    Loaded l;
    if(igl::read_halfspace_projection_fixture(in, l.problem)) fixtures.push_back(std::move(l));
  }
  std::cout << "loaded " << fixtures.size() << " fixtures from " << fixture_dir << "\n";

  // bucket -> per-call times (ns), one sample per fixture per repeat
  std::map<int, std::vector<double>> ours_ns, quadprog_ns;
  std::map<int, int> bucket_fixture_count;
  std::map<int, double> bucket_plane_sum;

  for(const auto & l : fixtures)
  {
    const auto & p = l.problem;
    const int m = static_cast<int>(p.A.rows());
    const int b = bucket_of(m);
    bucket_fixture_count[b]++;
    bucket_plane_sum[b] += m;

    // warm-up
    {
      igl::HalfspaceProjectionResult<double,3> r;
      igl::project_to_halfspace_intersection<double,3>(p.q, p.A, p.b, p.options, r);
      Eigen::Matrix3d G = Eigen::Matrix3d::Identity();
      Eigen::Vector3d g0 = -p.q;
      Eigen::MatrixXd CE(3,0); Eigen::VectorXd ce0(0);
      Eigen::MatrixXd CI = p.A.transpose(); Eigen::VectorXd ci0 = -p.b;
      Eigen::VectorXd x;
      igl::copyleft::quadprog(G,g0,CE,ce0,CI,ci0,x);
    }

    {
      const auto t0 = Clock::now();
      for(int r = 0;r < repeats;r++)
      {
        igl::HalfspaceProjectionResult<double,3> result;
        igl::project_to_halfspace_intersection<double,3>(p.q, p.A, p.b, p.options, result);
      }
      const auto t1 = Clock::now();
      const double ns_per_call =
        std::chrono::duration<double,std::nano>(t1 - t0).count() / repeats;
      ours_ns[b].push_back(ns_per_call);
    }

    {
      const Eigen::Matrix3d G = Eigen::Matrix3d::Identity();
      const Eigen::Vector3d g0 = -p.q;
      const Eigen::MatrixXd CE(3,0);
      const Eigen::VectorXd ce0(0);
      const Eigen::MatrixXd CI = p.A.transpose();
      const Eigen::VectorXd ci0 = -p.b;
      const auto t0 = Clock::now();
      for(int r = 0;r < repeats;r++)
      {
        Eigen::VectorXd x;
        igl::copyleft::quadprog(G,g0,CE,ce0,CI,ci0,x);
      }
      const auto t1 = Clock::now();
      const double ns_per_call =
        std::chrono::duration<double,std::nano>(t1 - t0).count() / repeats;
      quadprog_ns[b].push_back(ns_per_call);
    }
  }

  std::cout << std::fixed << std::setprecision(1);
  std::cout << "\nbucket,n_fixtures,avg_planes,ours_median_ns,quadprog_median_ns,speedup\n";
  for(int b = 0;b <= 4;b++)
  {
    if(bucket_fixture_count[b] == 0) continue;
    const double avg_planes = bucket_plane_sum[b] / bucket_fixture_count[b];
    const double ours_med = median(ours_ns[b]);
    const double qp_med = median(quadprog_ns[b]);
    std::cout << bucket_label(b) << "," << bucket_fixture_count[b] << ","
               << avg_planes << "," << ours_med << "," << qp_med << ","
               << (ours_med > 0 ? qp_med / ours_med : 0.0) << "\n";
  }
  return 0;
}
