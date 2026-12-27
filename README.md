# FreeLB: Freely Coupled Lattice Boltzmann Code

This code(FreeLB) aims to facilitate the free dissemination and advancement of knowledge regarding the lattice Boltzmann (LB) coupled with other methods/models(cellular automata (CA), free surface, non-newtonian fluid...). It should be helpful for beginners who know the basics of LBM but have not started to implement it yet, especially those who want to build their own LBM program.

The following pictures show the developing feature of adaptive mesh refinement(AMR) and the capability of FreeLB to couple with CA method to simulate the solidification process of a dendrite with block structure.

![Streamline](https://github.com/zdxying/FreeLB/blob/main/Streamline_of_Lid_Driven_Cavity_with_Refined_Block_Structure.png "Streamline of Lid-Driven Cavity with Refined Block Structure.png")

![PartofConcentrationField](https://github.com/zdxying/FreeLB/blob/main/Part_of_Concentration_Field_of_a_Solidifying_Dendrite_with_AMR_Block_Structure.png "Part of Concentration Field of a Solidifying Dendrite with adaptive refined mesh Structure")

The author is inspired by OpenLB, but provides a more concise and clear code structure and a relatively direct data access pattern, which is more suitable for beginners to understand and modify the code. Parts are derived from [OpenLB](https://www.openlb.net/) (`src/data_struct/octree.*`, `src/data_struct/Vector.h`, `src/io/base64.h`, `src/io/stlreader.*`, `src/parallel/mpi_manager.*`, `src/lbm/freeSurface.h`) and [Palabos](https://www.palabos.unige.ch/) (`src/offLattice/triangleSet.h`, `src/offLattice/marchingCube.*`).

The code is C++17: classes live under `./src`, declarations in `.h` and implementations in
`.hh`. A case is an `.ini` file plus a `.cpp`/`.cu` that calls the methods and defines the
initial and boundary conditions; see `./examples`. `iniReader` accepts `;`, `#` and `//`
comments, matches names case-insensitively, and fails at `file:line` on a duplicate or
unparseable key. `config/common.h` is the physics-free block; `config/flow.h` and the model
blocks are optional, and each block owns its `tol`. A non-box domain also needs a `.geo` recipe
compiled to `.flbgeo`, which supplies the grid.

`freelb.h` and `freelb.hh` wrap all active modules (core LBM, free surface, STL, voxel geometry,
BlockLattice CA, checkpoint, writers, checksum); a simulation normally needs only these two
includes. The legacy PopLattice path is frozen and not wrapped. OpenMP and MPI are enabled
through the code. The CUDA path supports one block per process through the legacy entry points;
`BlockLatticeManager::CuDevMultiBlockStep` adds same-rank multi-block (tested at 2/4 blocks;
3-D block-count curve up to 8 blocks) with a fused
halo. Multi-rank and multi-GPU block exchange are not supported.

If you have any suggestions, please contact the author by email: ymmanyuan@outlook.com

## Dependencies

C++17 compiler and GNU Make. Optional for parallel runs: OpenMP, MPI, CUDA toolkit.

## Build

Fetch the submodule first if needed (the full build uses it; Quick Start works without it):

```bash
git submodule update --init third_party/cse
cd ./examples/cavity2d && make
```

The executable is generated in the same directory with an `.exe` extension (so `.gitignore`
recognizes it; the author did NOT test on Windows, but WSL is OK). For optimal performance,
build the optional pieces from the root first:

```bash
make              # builds xcore pool allocator + csegen tool
cd ./examples/cavity2d && make
```

- **xcore** (`src/xcore/`): pool allocator; if absent, the build falls back to `std::allocator`
  with a warning.
- **csegen** (`tools/cse/`): with `-D_UNROLLFOR` the generated `.ur.h` specializations in
  `generated/lbm/` are used; without the flag the plain loop-based schemes compile. A missing
  csegen with the flag set falls back with a warning. `src/ur_fallback/lbm/` is a comparison
  reference only.

`make lib` and `make tools` build the two pieces separately.

| Target | Description |
|--------|-------------|
| `make` | Build xcore + csegen (from root) |
| `make lib` / `make tools` | Build xcore / csegen only |
| `make libclean` / `make tools-clean` | Clean the corresponding artifacts |
| `make test` | Build + run `tests/` (CUDA skipped if no `nvcc`) |
| `make test-cpu` | Same, CPU + MPI only |

## Test

`tests/` holds self-contained targets grouped by area (`block/`, `cuda/`, `feature/`, `io/`,
`regression/`):

```bash
make test          # everything available (skips CUDA when nvcc is missing)
make test-cpu      # CPU + MPI only
tests/run_tests.sh --no-cuda --no-mpi   # finer control
```

`run_tests.sh` checks each target's exit status, so a test must `return flbtest::summary(...)`
(see `tests/test_util.h`) or otherwise exit non-zero. `tests/regression/cavity2d` pins the
distribution-function checksum; changing the LBM scheme, equilibrium or boundary treatment will
intentionally fail it.

## Checkpoint / Restart

Three optional keys in `[Simulation_Settings]` enable it; absent keys mean off, so older `.ini`
files keep working:

```ini
Restart = 0            ; 0 = fresh run, 1 = resume from the newest checkpoint
CheckpointStep = 0     ; > 0: write a checkpoint every N steps (and at normal exit)
RestartDir = ./ckpt    ; checkpoint directory
```

A checkpoint stores every field and the step counter. Format v2 also stores the geometry
identity (grid, origin, per-cell entity, patches, digest) and validates it on restart; boundary
and task definitions are re-created by the example's setup, so a restart assumes the same
parameters and block set. The rank count may differ when the block set does not depend on it:
blocks are matched by global `blockid`; use `GeoHelper.CreateBlocks(bx, by[, bz])` +
`LoadBalancing(np)` rather than `AdaptiveOptimization(mpi().getSize())` or
`RankFirstDecomposition` (its block table depends on the resolved rank count).

Checkpoints are atomic: `latest` marks the newest complete step, and old `step_<s>` directories
are not deleted automatically. A resumed run reproduces an uninterrupted one bit-exactly
(`tests/feature/checkpoint`, `tests/cuda/checkpoint`, `tests/cuda/checkpoint_multi`, the GPU
tests also with `make FP16=1`). A
snapshot with a different geometry, block set or POP storage precision is rejected, not silently
mismatched. CA and runtime-AMR examples are not wired.

## Complex geometry / voxel geometry

3-D cases can take the domain/solid mask from a voxel record instead of flag boxes painted per
region. `flbgeo::VoxelGeometry` (`src/geometry/voxel_geometry.h`) is an immutable, domain-sized
record of role, entity, material, patches and a narrow surface band. `VoxelGeometryBuilder`
rasterises STL meshes and box/sphere primitives, and `writeVoxelFlags` copies the mask into a
block flag field (it overwrites the whole field, so call it after any `[region]` paint).

A `.geo` file is the tracked source: one `[geometry]` block, ordered `[source.<name>]` blocks
(`shape = box|sphere|stl`, `entity`, `material`, `role`, plus shape-specific keys), and optional
`[patch.<name>]` blocks (`entity`, `kind = wall|inlet|outlet|symmetry`, `box`). Source order is
semantic: a later solid can overwrite an earlier domain cell; patches are applied after every
source.

```bash
make -C tools/geometry_build
tools/geometry_build/geometry_build.exe tests/feature/casegen_geo_box3d/geo_box3d.geo -o geo_box3d.flbgeo
```

`FLBGEO` is a build product (`*.flbgeo` is in `.gitignore`): magic/version, scalar tag,
role/entity/material arrays, patches, band, recipe and an FNV-1a digest. A mismatch in magic,
version, scalar tag or digest is a hard error. It is native-endian and scalar-tagged, so rebuild
it from the `.geo` rather than moving it across architectures. `tools/casegen` can emit the
`.geo` recipe for generated 3-D cases and add the Makefile rule that rebuilds the `.flbgeo`.

Limits: `src/boundary/patch_binding.h` maps a patch kind to a task flag; `casegen` emits
`[geometry.patch.<name>]` as a `.geo` `[patch.<name>]` and binds it to one boundary flag. There
is no `.vti` export and no minimum wall-thickness validation; casegen records STL paths in the
`.geo` recipe and does not parse STL/CSG itself; the 2-D path is unchanged, the CUDA mirror is
not done, and only `examples/cavity3d` and `examples/couette3d` consume a geometry file.

## 2D cylinder channel / WASM demo

`examples/cylinder2d` is a single-block D2Q9 channel with a circular obstacle and a reusable
`flbdemo::Cylinder2DSim` (`cylinder2d_sim.h/.hh`); `tests/feature/cylinder2d_core` pins its
checksum, reset and cylinder hot-start behaviour. See `docs/cylinder-wake-demo-plan.md` for the
stable envelope and boundary choices; `wasm_api.cpp` defines the C ABI.

```bash
cd examples/cylinder2d && make && ./cylinder2d.exe
./build_wasm.sh && node bench_wasm.mjs   # optional (Emscripten)
python3 -m http.server 8000               # open http://localhost:8000/browser_test.html
```

## Field snapshots / output

`src/data_struct/snapshot.h` provides host-side, quiescent-point field snapshots
(`Snapshotter`, `FieldView`, `PackedSink`, `FlatOutputSink`); `POP` stays behind a provider and
views are valid only during a sink callback. `Cylinder2DSim::updateOutput()` uses this path.

## MPI communication

Halo exchanges coalesce all links to one peer into one message per peer rank per exchange, so the
message count follows the peers a rank talks to, not the number of blocks. Plans are rebuilt for
every depth whenever blocks or fields are rebuilt, own their buffers and persistent MPI requests,
and check their links at build time (hash across ranks plus a unique order key per peer), so a
mismatch aborts instead of hanging.

**Experimental partial exchange.** `NormalCommunicate()` refreshes only the populations selected
by `flbexperimental::getCommPopDir()`; no proper subset is closed under collision, and `Stream()`
carries the unrefreshed slots around the ring. `NormalFullCommunicate()` is the reference;
`Communicate()`/`Communicate(count)` use the full exchange, and partial is explicit-only
experimental with lazy direction tables. 3-D has no consistency evidence and AMR is not supported.
Main examples use `Full`/`All` (`cazsAref2d`: `AllCommunicate`, `openboundary2d`: `FullCommunicate`,
`cavity2d`/`cavity3d` default to `CommMode::Full`); legacy `cavblock3dmpi` example remains partial.

## Benchmark

Lid-driven cavity (`benchmarks/cavity3d`, `benchmarks/cavity3d_cu`): D3Q19,
100×100×100, FP32, million lattice updates per second (MLUPs). Entries date from 2024-08 –
2025-05 and were measured on the device shown; compare only on the same machine.

| Device | Platform | FP32 MLUPs |
| :----- | :---- | :---- |
| i9-14900K       | Ubuntu 22.04      | 651 |
| Ryzen 9 9950X (Thanks to Wu Kai) | Ubuntu 24.04 WSL2 | 645 |
| E5-2699v4       | Ubuntu 20.04 WSL2 | 553 |
| i7-11800H       | Ubuntu 22.04 WSL2 | 173 |
| i7-8750H        | Ubuntu 22.04 WSL2 | 124 |
| RTX 4080        | Ubuntu 22.04      | 2939 |
| RTX 3060 Laptop | Ubuntu 22.04 WSL2 | 1581 |

CPU: `cd benchmarks/cavity3d && make && ./cavity3d.exe`; GPU: the same under
`benchmarks/cavity3d_cu`. The CPU rows use `-O3 -march=native -mtune=native -D_UNROLLFOR
-DSingleBlock_OMP`; the thread count was not recorded (the default build keeps the `.ini` value
but has no OpenMP, and `make omp` uses `omp_get_max_threads()`). These single-block numbers are
not comparable to the MPI curves:

```bash
make -C benchmarks/scaling/3d
cd benchmarks/scaling && N=128 B=2 STEPS=50 RANKS="1 2 4 8" ./scaling.sh 3d
```

`benchmarks/scaling` measures the whole step over 1-8 ranks with two decompositions; its tables
live under `benchmarks/scaling/results/`.

## License

FreeLB is licensed under the GNU GPL v3 license.

## Acknowledgement

The author would like to thank OpenLB project for the inspiration of this code and thank Prof.
Jing Tao for his support in the development of this code.
