# Spring-analogy-based mesh deformation method

A hybrid potential adaptive stiffness spring analogy-based mesh deformation method for achieving continuous boundary motion in two-dimensional rigid body meshes.

This repository now hosts the reproducibility package of the revised manuscript
*"An area-barrier spring-analogy mesh deformation method for two-dimensional moving-boundary problems"*.

---

# Reproduction package 鈥?An area-barrier spring-analogy mesh deformation method for two-dimensional moving-boundary problems

This repository contains everything needed to reproduce the numerical results of the manuscript:

* `src/` 鈥?implementation of the mesh deformation method (edge-length, angle and area-barrier energies; Newton iteration; substep subdivision).
* `examples/` 鈥?one entry script per example of the paper (`case0_benchmark.jl`, `case1_naca0012.jl`, `case3_particle.jl`).
* `scripts/linear/comper.jl` 鈥?linear algebra helpers used by the benchmark example.
* `model/NACA0012/` 鈥?NACA0012 mesh used in Example 1 (15 623 nodes, 30 851 elements).
* `data/` 鈥?boundary/element definitions and the prescribed particle trajectory used in Example 2.
* `expected/` 鈥?reference numbers produced by the runs reported in the paper.

## Requirements

* Julia 1.11 (tested with 1.11.1)
* Packages:

```julia
import Pkg
Pkg.add(["Gmsh", "Pardiso", "MeshIO", "FileIO", "JLD2", "ProgressMeter",
         "StatsBase", "DelimitedFiles", "WriteVTK", "BenchmarkTools", "Clustering"])
```

Plotting (optional, only when `BARRIER_PLOT=1`) additionally needs `PyCall` + `PyPlot`.

`Pardiso.jl` ships with the MKL/Panua binaries through Julia artifacts; the first run may take a few minutes to precompile. All timings reported in the paper were obtained on a single machine (Windows 11, Julia 1.11.1) and are therefore machine dependent.

## Commands

All commands are run from the repository root.

```bash
# Example 1 (NACA0012, single-step rotation, 1.6 rad)
julia --startup-file=no examples/case1_naca0012.jl 1.6

# Example 1, angle sweep
julia --startup-file=no examples/case1_naca0012.jl sweep 1.6,2.0,2.2

# Example 3 in the paper (benchmark model, five displacement cases)
julia --startup-file=no examples/case0_benchmark.jl

# Example 2 (particle translation; threshold = 0.15, plot switch = 0)
julia --startup-file=no examples/case3_particle.jl 0.15 0
```

Results are written under `result/` (created on the fly).

## Expected results

| Run | Quantity | Expected |
|---|---|---|
| `case0_benchmark.jl` | minimum area ratio, five cases (present method) | 0.404, 1.278, 0.189, 0.648, 0.181 |
| `case0_benchmark.jl` | minimum area ratio, five cases (torsional springs) | 0.154, 1.379, 鈭?.340, 0.557, 鈭?.340 |
| `case1_naca0012.jl 1.6` | substeps / Newton iterations | 25 / 423 |
| `case1_naca0012.jl 1.6` | final minimum area ratio / inverted elements | 0.128 / 0 |
| `case3_particle.jl 0.15 0` | steps / travelled distance / remeshing | 46 / 49.5 mm / 12 |
| `case3_particle.jl 0.15 0` | final minimum mesh quality | 0.221 |

Exact files: `expected/bench_summary.csv`, `expected/naca0012_theta1.6_summary.txt`, `expected/particle_summary.txt`.

## Notes on reproducibility

* The adaptive substep schedule depends on floating-point round-off and on the linear solver, so the number of substeps in a re-run of `case1_naca0012.jl 1.6` can differ by one or two (24鈥?6) while the final minimum area ratio stays at 0.128 within 0.5 %. This is stated in the manuscript as well.
* Remeshing in `case3_particle.jl` is triggered by a quality threshold (0.15 by default, the first command-line argument). Changing that threshold changes the number of remeshing operations (8 at 0.05, 11 at 0.10, 12 at 0.15).
* The COMSOL comparison in the paper was carried out with COMSOL Multiphysics 6.3 (Deformed Geometry, ALE smoothing: Laplace, Winslow, Hyperelastic, Yeoh) on the same machine; the corresponding model files and the exported time series are available from the corresponding author.

## Licence

Code is released under the MIT licence (see `LICENSE`); the manuscript text and figures are not covered by it.
