# fixed-dim-qp-bench

Battle-testing ground for [`fixed-dim-qp`](https://github.com/alecjacobson/fixed-dim-qp)'s
`igl::project_to_halfspace_intersection` solver: accuracy and performance
comparisons against libigl's existing small QP/LP solvers
(`igl::copyleft::quadprog`, `igl::linprog`), using real progressive-hulls
mesh-collapse sequences as the primary source of test cases, plus stress and
mesh-level regression testing.

This repo intentionally depends on a full libigl checkout (via CMake
`FetchContent`); `fixed-dim-qp` itself does not, so it can be evaluated/merged
upstream independently of this harness.

## Status

Scaffolding. See the design spec (`fixed-dim-qp`'s
`progressive_hulls_fixed_dim_qp_design.md`) sections D and E for the mesh-level
regression and stress/robustness test plans this repo implements.

## Build

```sh
cmake -S . -B build
cmake --build build -j8
ctest --test-dir build --output-on-failure
```

## License

MPL-2.0, matching libigl and fixed-dim-qp.
