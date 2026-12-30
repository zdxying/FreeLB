# Scaling results

Three sets, kept apart because they are not comparable: a different machine or a
different compiler moves the numbers by more than the effects being measured
(`docs/PERF.md` §0).

| set | machine | toolchain | what it holds |
| --- | --- | --- | --- |
| `*.csv` in this directory | WSL2, Intel i7-11800H, 8 cores | host GCC, OpenMPI 4.1.2 | one node, 1-8 ranks; `full_*` are the full loop, `hidden_edge*` the hidden step (`docs/PERF.md` §0-§2) |
| `cancon_2026-11_gcc9.3/` | cancon, Hygon C86 7185 | GCC 9.3.0 + OpenMPI 4.1.5 | 1/2/4 nodes: strong N=256/512, weak; its `README.md` |
| `cancon_2026-11_gcc13.3/` | cancon, Hygon C86 7185 | GCC 13.3.0 + OpenMPI 4.1.5 | 1/2/4 nodes: precision x compiler matrix, weak repeats, hidden vs full; its `README.md` |

New one-node CSVs carry `scalar=` (`sizeof(FLOAT)`), `cc=`, `profile=` and `engine=`
in their header (`schedule=` mirrors `engine=`); the 2026-12-29 pre-unification CSVs
carry `scalar=`/`cc=` and omit `profile=` (`profile=1` for the `hidden_edge*` phase
runs, `profile=0` for the `full_*` runs). `ENGINE=full` and `ENGINE=hidden`
both run `benchmarks/scaling/3d/scaling_bench3d.exe`. For hidden runs `PROFILE=1`
populates the exchange phase columns from `_HIDDEN_PROFILE`; `PROFILE=0` leaves
them `-`. `cells_owned_per_rank` and `mlups_owned_agg` use the global non-void
owned cell count from the binary's `[metric]` line, so non-uniform geometries use
active cells rather than the AABB.

Cluster CSV headers also name `ucx_dev=` (fabric device). Do not plot points from
two sets together: the two cancon directories differ in compiler (GCC 9.3.0 vs
13.3.0) and hidden-engine optimisation flags (`-O3` in the GCC 13.3.0 campaign);
the compiler-alone delta is +8.9–11.1% in double from the precision/compiler
matrix in the GCC 13.3.0 `README.md`.

`run_scaling.sbatch`/`run_weak.sbatch` write `cancon_3d_*.csv` into this directory
unless given a campaign directory via `RES` or a file path via `OUT`;
`run_matrix.sbatch` writes `matrix_N512_*_j<job>.csv` into
`cancon_2026-11_gcc13.3/`. Set `RES`/`OUT` for a campaign so the sets do not mix
here. `scaling.sh` defaults to
`results/scaling_3d_<engine>_<timestamp>.csv`.
