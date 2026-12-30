# cancon campaign, 2026-11: GCC 13.3.0

The second cancon campaign. It differs from `cancon_2026-11_gcc9.3/` in two ways: GCC 13.3.0 (the
workstation version) and the hidden engine built at `-O3` like the full engine. The earlier
directory stays as the GCC 9.3.0 baseline; the two are not comparable point for point.

## Hardware and toolchain

- `cancon.hpccube.com`, Slurm 22.05.8, partition `kshctest`; Hygon C86 7185, 32 cores per node,
  SMT off, 126,500 MB. Login nodes are the same model, so `-march=native` from a login build is
  valid on compute nodes. InfiniBand `mlx5_0`, forced with `UCX_NET_DEVICES=mlx5_0:1`.
- Every job ran on 4 nodes x 32 ranks (`--exclusive`); 32/64/128 ranks are 1/2/4 nodes.
- Modules: `mpi/openmpi/gcc-9.3.0/4.1.5` before `compiler/gcc/13.3.0` (OpenMPI is the cluster's
  GCC 9.3.0 build; `mpicxx` calls whatever `g++` is in PATH, so only our code is 13.3.0).
- Both engines: `-O3 -march=native -mtune=native -DFLOAT_TYPE=double -DMPI_ENABLED -std=c++17 -flto`,
  one thread per rank. Each CSV header records `scalar=<sizeof(FLOAT)>` and `cc=<compiler>` from
  the binary itself (`--describe`); `scalar=8` is double, `4` is float, `-` marks the pre-unification
  hidden benchmark, which had no `--describe`.

Jobs (script names at submission time): `128765410` (`run_weak_soak.sbatch`, three weak
sweeps + soak; current equivalent `run_weak.sbatch` with `SWEEPS=3 SOAK_STEPS=1000`),
`128765601` (`run_hidden.sbatch`; current equivalent `run_scaling.sbatch` with
`ENGINE=both`), `129211043` (`run_matrix.sbatch`).

## Weak scaling: three sweeps, ~1M cells/rank

RCB, N=317/400/504, 10 steps per point, three independent sweeps in one allocation.

| ranks | N | MLUPS (s1 / s2 / s3) | mean | mean per rank | weak eff (s1 / s2 / s3) |
|---|---|---|---|---|---|
| 32 | 317 | 178.56 / 175.77 / 176.85 | 177.06 | 5.533 | 100 / 100 / 100 |
| 64 | 400 | 343.61 / 342.98 / 340.72 | 342.43 | 5.351 | 96.2 / 97.6 / 96.3 |
| 128 | 504 | 672.25 / 678.42 / 679.82 | 676.83 | 5.288 | 94.1 / 96.5 / 96.1 |

- The 64-rank dip recorded at GCC 9.3.0 (92.9%) does not reproduce: three sweeps give
  96.2/97.6/96.3. The 128-rank point is now the low one.
- Per-rank throughput is 5–13% above the GCC 9.3.0 curve (5.11 / 4.75 / 4.98 MLUPS per rank
  become 5.53 / 5.35 / 5.29). The matrix below measures the compiler alone at +8.9 to +11.1%, which
  accounts for most of that range; the rest is session noise.

## full vs hidden, matched build flags

N=512, RCB, both engines built from clean in one allocation.

| ranks | full MLUPS | hidden MLUPS | hidden vs full | full comm % | hidden comm % |
|---|---|---|---|---|---|
| 32 | 196.35 | 199.21 | +1.45% | 9.1 | 9.4 |
| 64 | 358.53 | 360.50 | +0.55% | 16.2 | 17.2 |
| 128 | 689.07 | 701.83 | +1.85% | 21.4 | 19.9 |

With both at `-O3` the schedule is slightly faster at every rank count, including the one-node
point. At 128 ranks its comm share is 19.9% against 21.4%, split into send 4.8, waitall 10.3 and
set 4.8: the exchange is overlapped with the collision rather than removed.

## Precision and compiler, one allocation

N=512, RCB, 10 steps, all four combinations built from clean and run inside one 4-node
allocation. Each header records `ucx_dev=mlx5_0:1`.

| ranks | double 9.3.0 | float 9.3.0 | double 13.3.0 | float 13.3.0 | float / double (13.3.0) |
|---|---|---|---|---|---|
| 32 | 173.72 | 238.32 | 191.08 | 249.22 | 1.304 |
| 64 | 327.77 | 400.94 | 356.90 | 459.96 | 1.289 |
| 128 | 609.50 | 862.53 | 677.08 | 878.62 | 1.298 |

- GCC 13.3.0 is 8.9–11.1% faster than 9.3.0 in double at all three rank counts; in float the
  pair reads 1.9–14.7%, so the compiler effect is quoted from the double column.
- `float` buys 28.9–30.4% at every rank count with unchanged parallel efficiency (88.6% double
  against 88.1% float at 128 ranks). Halving the per-cell footprint buys throughput, not scaling.
- The 30% is present on one node as well, where no byte crosses the fabric, so it is per-cell
  memory traffic. At 1M cells/rank the working set is about 160 MB in double, far above any LLC,
  so the gain is DRAM bandwidth rather than cache residency.
- Session spread on the same point: 677.08 here, 689.07 in the hidden job and 633.13 at GCC 9.3.0
  for 128 ranks in double, 2–4% between sessions. That is the error bar on the compiler delta.

## Fabric soak

128 ranks, N=512, 1000 steps, three internal repetitions: best 201.28 s, 666.82 MLUPS, 10.5
minutes, no transport error. The committed jobs had run at most 3:48, and this fabric drops a UD
endpoint under sustained load when UCX is left with its four-device default, so this is the
evidence that pinning `mlx5_0:1` holds.

## Files and reproduce

Drivers: `benchmarks/scaling/scaling.sh` (3D only, `ENGINE=full|hidden` share
`benchmarks/scaling/3d/scaling_bench3d.exe`), and `benchmarks/scaling/slurm/` scripts
`env.sh`, `run_scaling.sbatch` (strong scaling, merging the old `run_scaling.sbatch`,
`run_multinode.sbatch`, `run_hidden.sbatch` and `run_portal.sh`), `run_weak.sbatch`
(single sweep by default, absorbing `run_weak_soak.sbatch`), `run_matrix.sbatch`.

Submit on cancon (all must run inside a Slurm allocation; `sbatch` or pasted as the web
portal's job command):

```bash
cd ~/FreeLB
# weak: three sweeps + 1000-step soak in one allocation
SWEEPS=3 SOAK_STEPS=1000 sbatch benchmarks/scaling/slurm/run_weak.sbatch
# single weak sweep only: omit SWEEPS/SOAK_STEPS (defaults SWEEPS=1 SOAK_STEPS=0)

# full + hidden in one allocation on 32/64/128 ranks
ENGINE=both DECOMP=rcb N=512 B=8 STEPS=10 REPS=1 START_RANK=32 \
  sbatch -N 4 --ntasks-per-node=32 -t 00:45:00 benchmarks/scaling/slurm/run_scaling.sbatch

# multi-node strong scaling 32/64/128 ranks (START_RANK
# defaults to 1 for single-core np=1, so pass START_RANK=$PPN=32 to start at one node)
DECOMP=both N=256 B=8 STEPS=20 REPS=2 START_RANK=32 \
  sbatch -N 4 --ntasks-per-node=32 benchmarks/scaling/slurm/run_scaling.sbatch

# precision x compiler matrix
sbatch benchmarks/scaling/slurm/run_matrix.sbatch
```

`run_weak.sbatch` and `run_matrix.sbatch` pin `-N 4`; `run_scaling.sbatch` pins `-N 1` and
takes `sbatch -N 4` overrides. On a web portal, where the form already allocates the nodes,
run the script directly instead of `sbatch`, e.g.
`START_RANK=32 DECOMP=both bash /public/home/hpcuser/FreeLB/benchmarks/scaling/slurm/run_scaling.sbatch`.
