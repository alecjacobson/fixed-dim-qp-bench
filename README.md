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

## Tools

- `mine_fixtures <mesh> <out_dir> <max_fixtures> [decimate_fraction]` -- drives
  `igl::decimate` with a wrapped `igl::copyleft::progressive_hulls_cost_and_placement`
  callback (real placement decisions stay bit-identical to upstream), dumping
  every visited edge's halfspace set through `fixed-dim-qp`'s fixture format.
  `fixtures/mined/` holds a 768-fixture corpus mined from six meshes (cube,
  TinyTorus, decimated-knight, bunny_small, fertility, cheburashka).
- `mesh_regression <mesh...>` -- decimates each mesh to 20% face count once
  with `igl::copyleft::quadprog` and once with `fixed-dim-qp`, comparing
  accepted-collapse count, infeasible-fallback rate, final volume, and
  solve-time.
- `bench_performance <fixture_dir> [repeats]` -- wall-clock comparison vs
  `igl::copyleft::quadprog`, bucketed by plane count.

## Results

**Accuracy** (`accuracy_vs_quadprog_test`, 768 mined fixtures): 667/768 both
solvers succeed with placement/objective agreeing to ~1e-9 relative error;
99/768 both correctly agree the collapse is infeasible; on 2 fixtures
`fixed-dim-qp` succeeds where `quadprog` fails to converge; zero cases of the
reverse; zero `igl::linprog` feasibility-witness disagreements.

**Performance** (`bench_performance`, same corpus, bucketed by plane count):
after eliminating avoidable heap allocation and PRNG overhead in
`fixed-dim-qp` (fully compile-time-sized recursion, closed-form D=1/2/3
orthonormal-complement formulas instead of generic Householder QR,
splitmix64 instead of `std::mt19937_64`, stack-buffered plane ids), the
solver went from ~4-5x *slower* than `quadprog` to consistently faster:

| planes | fixtures | fixed-dim-qp | quadprog | speedup |
|---|---|---|---|---|
| 4-6   | 6   | 302ns  | 1113ns | 3.7x |
| 7-10  | 469 | 610ns  | 1247ns | 2.0x |
| 11-15 | 290 | 652ns  | 1402ns | 2.2x |
| 16+   | 3   | 1245ns | 1530ns | 1.2x |

**Mesh-level regression** (`mesh_regression`): on cube.off, TinyTorus.obj,
decimated-knight.obj, and bunny_small.off decimated to 20% face count,
`fixed-dim-qp` and `quadprog` agree exactly on accepted-collapse count,
infeasible-fallback count, and final mesh volume, with the placement solve
itself 1.6-4.6x faster.

Two real bugs were found and fixed by this battle-testing, not by
inspection: (1) `igl::decimate` calls `cost_and_placement` concurrently
during its initial edge pass, which silently corrupted a plain-`int`-counter
fixture miner; (2) solving in raw, un-normalized mesh-frame coordinates
(skipping the design spec's local-normalization step) caused spurious
`INFEASIBLE`/`NUMERICAL_FAILURE` results -- caught first as fixture-mining
crashes, then reproduced independently in the mesh-integration path before
being fixed there too.

## Build

```sh
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j8
ctest --test-dir build --output-on-failure
```

CI runs the fast test suite on every push. The full mesh sweep and
performance benchmark run only on manual `workflow_dispatch` (see
`.github/workflows/ci.yml`), since they're slower and their output is meant
to be read, not just pass/fail.

## License

MPL-2.0, matching libigl and fixed-dim-qp.
