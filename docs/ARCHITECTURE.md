# FreeLB architecture and module map

Status: current (factual; no implementation phase) | Updated: 2026-12-27 | Target: let a change find its place before any code is written

> This file records the present: where things are, which way dependencies point, how data is
> organised. It records no open work; a defect or todo belongs to the topic that owns it.
> Exit condition: a `src/` change that makes §1 or §3 disagree with the code. The code wins;
> fix this file in the same commit.

## 0. How to read

- Which layer a change belongs to: §1.
- Where a file lives: §3.
- Changing data structures or adding a field: §2.
- Examples, build, CUDA: §4–§6.
- Where a defect or a todo goes: §7.

## 1. Layering and dependency direction

The intended order, bottom to top:

```
shared vocabulary (leaves) -> data_struct -> geometry / boundary / lbm
                           -> parallel glue -> io / config -> examples / tests
```

**Shared vocabulary** means the headers almost anything may include and that depend on no
business module: `src/head.h` (std/OpenMP/thrust), `utils/mpi_macros.h`, `utils/alias.h`,
`utils/tmp.h`, `data_struct/Vector.h`, `data_struct/pop_policy.h`, `parallel/comm_plan.h`.
`data_struct/cell.h` sits here too: its file header states that data_struct must not depend on
lbm.

**The code is not a strict DAG.** `src/` contains historical cross-layer includes:

- `data_struct` -> `lbm`/`parallel`: `block_lattice.h` -> `lbm/unit_converter.h`,
  `parallel/comm_plan.h`; `block_lattice.hh` -> `lbm/equilibrium.h`,
  `parallel/comm_plan.h`, `parallel/plan_runner.h`;
  `field_struct.h`/`field_struct.hh`/`field_transfer.hh`/`cuda_field_struct.h` ->
  `parallel/communicator.h`, `parallel/comm_plan.h`, `parallel/plan_runner.h`,
  `parallel/mpi_manager.h`.
- `geometry` -> `io`/`parallel`/`lbm`: `block_geometry2d/3d.h` -> `io/block_reader.h`,
  `io/stlreader.h`; `geometry2d/3d.h` -> `lbm/lattice_set.h`; `block_geometry*.hh` ->
  `parallel/comm_plan.h`; `basic_geometry.hh` -> `parallel/mpi_manager.h`; `geometry.hh` ->
  `io/stlreader.hh`.
- `offLattice/triangleSet.h` -> `parallel/mpi_manager.h`; `utils/alias.h` ->
  `xcore/src/memory/poolAllocator.h`; `parallel/communicator.h` ->
  `xcore/src/util/assert.h`; the frozen PopLattice path (`data_struct/lattice.*`) has
  its own legacy edges.

These are historical shape, not precedent. **New code must not add another reverse
dependency.**

The tooling guarantees one thing for `src/` `.h` headers: **each compiles on its own**.
`tools/check_headers.sh` sweeps them with g++ and `mpic++ -DMPI_ENABLED`; `.hh` headers are not
swept. Every FreeLB-owned header in `src/` carries `#pragma once`; the vendored
`src/xcore/` headers use `#ifndef` include guards. Its exit semantics are "do not add a
failure". The single baseline header (`utils/cuda_device.h`) needs `nvcc`; fix it and delete its
baseline line, never add a line to silence a failure.

**Header organisation**: `.h` declares, `.hh` implements; `src/freelb.h` + `src/freelb.hh`
are the umbrella (active modules only, not the PopLattice path). Includes are always spelled
from `src/` (`#include "lbm/moment.h"`).

**Case parameters are a model, not a file format.** `config/common.h` is the physics-free block
(grid, threads, run length, checkpoint, workdir); a physics block is composed beside it
(`config/flow.h` or a case-defined struct), and `tol` belongs to the field it measures.
`CommonConfig<T>` is a member of a case's config, never a base class. `readCommon` is templated
on a small Source concept and does not include `io/`; `config/` does not include `io/`, `lbm/`,
`geometry/` or `boundary/`. Config headers are not part of `freelb.h`. The model is deliberately
not one mega-config or JSON: a case must not carry fields it never reads, and unit/provenance
comments and ordered sections matter.

**Geometry record and its readers.** `geometry/voxel_geometry.h` is a domain-sized record
(role, entity, material, patches, band) depending only on `data_struct/Vector.h` and
`geometry/basic_geometry.h`: no IO, no block notion. Rasterising it
(`io/voxel_geometry_builder.h`) and persisting it (`io/geometry_file.h`) belong to IO.
`writeVoxelFlags` sits beside the record but takes the field manager as a template parameter, so
geometry reaches the field layer by instantiation, not by an include. `tools/geometry_build` is a
tool, not a `src/` module.

## 2. Data model

Blocks and cells are two layers:

```
BlockGeometry (2D/3D, owns Blocks: AABB + shapes + material/flag)
  └─ BlockLatticeManager<T, LatSet, TypePack>
       ├─ BlockLats[]          one BlockLattice per block
       │    └─ Cell<T, LatSet, FIELDS>   a per-cell view, no storage
       └─ communication plans (below)
```

`Cell` is a **view**: `get<FieldType>()` returns a reference into that block's field slot.
`FIELDS` is a `TypePack` and decides which fields a cell can see; the flag byte decides which
dynamics applies. `BlockLatticeManager::addField()` wires a `BlockFieldManager` into every
block.

Fields are organised as "one type across blocks, one instance per block":

```
BlockFieldManager<FieldType>   owns one field type across all blocks
  └─ BlockField[]              one per block, with independent storage
```

`BlockFieldManager`'s rebuild paths (`Init`, `InitAndComm`, `NonFieldInit`, `InitCopy`, the
`BlockGeometryHelper` overloads) reset the comm plans before clearing or after the swap,
depending on the overload (`field_struct.hh`). Both `BlockLatticeManager::Init()` overloads
clear `_dirPlans`/`_fullPlans`/`_allPlans`/`_averPlans`/`_intpPlans`. **Any path that rebuilds
blocks or fields must invalidate the plans** for every depth; a plan built against an older
geometry is rejected when used (see Plan stamps).

The basic-block pointer table and rank assignment are the same kind of derived state: every block
replacement must be followed by a call that rebuilds both (`LoadBalancing`, or
`RankFirstDecomposition`/`ApplyPartitionPlan`) before `BlockGeometry3D` is constructed.
`LoadBalancing(np)` is greedy by cell count; `LoadBalancing(np, true)` assigns existing blocks by
RCB spatial bisection; `RankFirstDecomposition`/`ApplyPartitionPlan` install rank-first boxes and
the matching rank assignment, block pointers and MPI neighbour table together. A rebuild never
assumes old blocks are local or in the new order: old fields are read in the old full-block frame
(base plus overlap) and remote old blocks are gathered before the swap.

**Field snapshots** (`data_struct/snapshot.h`: `Snapshotter`, `FieldView`, `PackedSink`,
`FlatOutputSink`) are host-side, quiescent-point read-only views of owned fields for output
consumers. Capture never communicates or enters the step loop; views are non-owning and valid
only during a sink callback. `POP` is not a raw view (use a provider or refreshed macro fields).

**Voxel geometry** is an input to the flag field, sized by the domain rather than by the block
decomposition:

```
VoxelGeometry --writeVoxelFlags--> BlockFieldManager --InitVoxelMap--> active map
```

The record has no block or rank notion; `writeVoxelFlags` maps it onto blocks and halos, and
`InitVoxelMap` derives the owned/active counts. Nothing writes the record back.

**Owned cells and ghost cells.** Owned cells are the base box, or the owned active slots of
`VoxelMap`; the overlap region stored around it is the ghost region. Loops that must not touch
ghosts use `flbgeo::forEachOwnedCell` (`data_struct/owned_cells.h`) with the owned, owned-edge and
owned-interior phases. Full-block traversal stays explicit for communication, periodic boundary
writes, checkpoints, and ghosts an exchange does not refresh.

For the decomposition the record can also fill a `GeometryFlagField` directly
(`GeometryFlagField::Init(VoxelGeometry)`), which is the input of both
`BlockGeometryHelper3D::FillAwareDecomposition` and the active-cell mask used by the planner
(`BlockGeometryHelper3D::BuildActiveMask`; the 2-D helper has no flag field and treats every base
cell as active). `writeVoxelFlags` remains the field-layer path.
The split is a helper method, not a storage policy: `FillAwareDecomposition` accepts a cut only
when the whole split subtree lowers the dense footprint (base box plus overlap halo), so its
block table is derived from the geometry and is the same for every rank count. The rank-first
planner (`flbgeo::PlanPartition`, helper `PlanPartition`/`RankFirstDecomposition`) is opt-in: it
cuts active-cell boxes across ranks and then per-rank blocks (`Threads`), using active weight,
trimmed-box halo/volume estimates, exact cut-plane faces, a rank-load soft cap and a search-only
cache-axis preference (retried without it above the 1.05 ceiling). Helper `PlanPartition` is
offline (`Ranks < 1` resolves to `mpi().getSize()`) and does not mutate the helper; installing a
plan requires one `RankBlocks` row per process and rebuilds pointers and MPI neighbours.
`Metrics.Cost`/`MeasurePartition` use canonical `ComputePartitionCost`; `MeasurePartitionLayout`
rejects incomplete or overlapping tables and `ValidateActiveCoverage()` enforces one owner per
active cell. `AdaptiveOptimization`/`LoadBalancing`, `RCBOptimization` and `FillAwareDecomposition`
remain the default decomposition paths.

**POP storage and policy**: `POP<T,q>` wraps `FREELB_POP_ARRAY<PopStorage<T>>`, where
`PopStorage` is `__half` under FP16. The policies are `DirectPop` (recompute the address from
the offset), `RegPop` (resolve the q addresses once in the constructor), and `LazyRegPop` (the
same register cache as `RegPop`, loaded only after the task selector matches a cell, so
void/unmatched cells do no POP traffic). The policy is a template parameter, never a runtime
branch.

**Communication plans** belong to the managers and are built per `(CommMode, depth)`:
`Partial` (experimental, dir-filtered, same level), `Full`, `All`, each split by refinement
depth. `Full`/`All` are the supported ghost contract; `Communicate()` uses the full exchange, and
Partial's direction tables (`flbexperimental::getCommPopDir()`) are built lazily only when
requested. Full/Partial refresh the first halo layer, All every overlap layer; field exchanges
copy whole values. The population plans live in `BlockLatticeManager`; `BlockFieldManager` keeps
a second stack for scalar/vector fields with its own tag range. A plan owns its buffers **and** its
persistent requests: both are created together (`MPI_Send_init`/`MPI_Recv_init`) and only started
per step, so an exchange allocates nothing and a rebuild must recreate both — a buffer outliving
its request, or the reverse, is silent corruption. A plan also checks its links at build time
(hash + world XOR, and the order key must be unique per peer), so a mismatch aborts instead of
hanging; an equal key set is one packing order (`buildGroups`, `tests/block/plan_layout`).
`BlockFieldManager` also has a ghost-to-owner additive exchange
(`NormalScatterAddCommunicate`): it adds a block's halo into the neighbour's owned cell and
clears the halo, so repeated calls are no-ops; `CA::EXCESSC` uses it (`tests/block/field_scatter`).

**Plan stamps**: the generation a plan was built against lives on `flbcomm::CommPlan`, not on the
manager, so one depth's build cannot vouch for another. It advances on block-set creation/rebuild
and on `InitVoxelMap`; every exchange checks its own plan. Runtime free-surface reclassification
is not a geometry rebuild and does not advance it.

**Boundary contract**: `boundary_spec.h`/`boundary_adapters.h` describe existing boundaries;
`boundary_pipeline.h` validates schedule and backend capability at setup without adding
per-cell dispatch. Derived tables (surface links, periodic pairs) carry a `BoundaryTableStamp`
checked against `BlockGeometry::getGeometryGeneration()`; repainting flags does not advance that
generation, so the table must be explicitly invalidated and rebuilt. `bindPatches` accepts the
legacy `PatchFlagMap` or a `PatchBinding` rule table and reports overlapping cells and flag
conflicts.

**One message per peer, receives first.** A plan merges every link to one peer rank into one
message, so the message count is `O(peer rank)`, not `O(block x neighbour)`. Receives are posted
before packing and sending, and pack/unpack run per group under OpenMP when `Thread_Num > 1`
and the plan has enough groups and elements; small plans stay serial and unpack on arrival.
Every MPI call stays outside the parallel region. The hidden step shares its local ghost
refresh and level filter across MPI and non-MPI: with MPI, phase 1 collides the owned edge
before packing and phase 2 the owned interior; refined blocks add ghost cells a same-level
exchange does not refresh, and
`Partial` keeps the full remaining set including ghosts. Without MPI, single-level blocks collide
owned cells in one pass and refined blocks the full set. The local copy and receive unpack refresh
the ghost while sends complete; `Full` overwrites receive ghosts before the next `Stream`.

**Tags**: seven constant slots (`DirTag/FullTag/AllTag/AverTag/IntpTag/AllAverTag/AllIntpTag` in
`parallel/comm_plan.h`) plus a per-field-manager base above `FieldTagBase = 1 << 14`. Order
inside a coalesced message is `flbcomm::LinkKey{Receiver, Sender, Kind, Index}`
(`parallel/link_key.h`), which both sides derive from geometry alone. Every rank must construct
the same field-manager set in the same order; violating that hangs or errors.

**MPI thread level and the hybrid build.** `MpiManager::init()` calls
`MPI_Init_thread(..., MPI_THREAD_FUNNELED, &provided)` and aborts unless the returned level is at
least `MPI_THREAD_FUNNELED` (`parallel/mpi_manager.hh`). Every MPI call is made by the thread that
enters the step; OpenMP wraps only the pack/unpack bodies, which contain no MPI calls. `make
hybrid` in `make.mk` is the first-class `mpic++ + -DMPI_ENABLED + -fopenmp` target; `make mpi` and
`make omp` remain the single-mode builds.

**Unit conversion** is in `lbm/unit_converter.h`: `BaseConverter` (mechanical quantities),
`TempConverter` (thermal), `ConcConverter` (concentration), and the phase-diagram converters
`ZSConverter`/`GandinConverter` built on both; every physical/lattice conversion uses one.

## 3. Module map

Paths are relative to `src/`.

| Concern | Files |
| --- | --- |
| std/OpenMP/thrust umbrella | `head.h` |
| lattice sets (`c`/`w`/`opp`), `LatSet` | `lbm/lattice_set.h` |
| moments, equilibrium, force terms | `lbm/moment.h`, `lbm/equilibrium.h`, `lbm/force.h` |
| collision schemes (BGK/MRT/LES/force) | `lbm/collision.h`, `lbm/collisionMRT.h`, `lbm/collisionLES.h` |
| boundary conditions, contract/pipeline and derived tables | `boundary/*.h` |
| free surface, non-Newtonian | `lbm/freeSurface.h`, `lbm/nonNewtonian.h` |
| units <-> lattice | `lbm/unit_converter.h` |
| Cell, fields, POP policy | `data_struct/cell.h`, `data_struct/field.h`, `data_struct/interpolation.h`, `data_struct/pop_policy.h` |
| field snapshots (`Snapshotter`, sinks) | `data_struct/snapshot.h` |
| 2D/3D finite difference helpers | `data_struct/fdm_solver.h` |
| block manager, field manager, comm plan | `data_struct/block_lattice.h`, `data_struct/field_struct.h`, `parallel/comm_plan.h` |
| owned-cell traversal, voxel ownership map | `data_struct/owned_cells.h`, `data_struct/voxel_map.h` |
| field aliases (`RHO`/`VELOCITY`/`FLAG`/`POP`...) | `utils/alias.h` |
| blocks, AABB, shapes, decomposition (`RCB`, `FillAwareDecomposition`, `RankFirstDecomposition`), partition types/planner, active mask (`InitVoxelMap`) | `geometry/block_geometry2d.h`, `geometry/block_geometry3d.h` (impl fragments `block_geometry{2,3}d_{comm,decomp,helper}.hh`), `geometry/partition_types.h`, `geometry/partition_planner.hh`, `geometry/basic_shape2d.h`, `geometry/basic_shape3d.h` |
| voxel geometry record (role/entity/material, patches, band) -> flag mask | `geometry/voxel_geometry.h`, `geometry/voxel_geometry.hh` |
| STL/primitive -> `VoxelGeometry` | `io/voxel_geometry_builder.h`, `io/voxel_geometry_builder.hh` |
| `.flbgeo` geometry file and its build recipe | `io/geometry_file.h`, `io/geometry_file.hh` |
| MPI runtime, `mpi()` | `parallel/mpi_manager.h`, `parallel/communicator.h` |
| case parameter model (base + optional flow/model blocks) | `config/common.h`, `config/flow.h`, `config/free_surface.h`, `config/power_law.h`, `config/les.h` |
| `.ini` reader, diagnostics, unused-key audit | `io/ini_reader.h` |
| `.ini` writer family, checkpoint | `io/vtkWriter.h`, `io/vti_writer.h`, `io/vtm_writer.h`, `io/vtu_writer.h`, `io/plot_writer.h`, `io/checkpoint.h` |
| CA solidification | `ca/zhu_stefanescu2d.h`, `ca/cazs.h` |
| STL -> field | `offLattice/marchingCube.h` |
| metaprogramming (`TypePack`, `TaskSelector`) | `utils/tmp.h` |

Outside `src/`:

| Directory | Contents |
| --- | --- |
| `examples/<name>/` | one case = `main.cpp/.cu` + `Makefile` + `.ini`; reference for assembly and loop |
| `tests/<category>/<name>/` | self-contained test targets, built and run by `tests/run_tests.sh`; generated `tests/casegen/*` goldens belong to `make test-casegen` |
| `benchmarks/<name>/` | performance benchmarks: `cavity3d`/`cavity3d_cu` single-block CPU/GPU pair; `scaling` full/hidden loop engine, rank-sweep driver and `triad`; `plain_comm` plan-vs-legacy exchange A/B (`2d/`/`3d/`); `geo_storage` geometry storage probe; `partition_planner` offline serial surrogate, no MLUPS |
| `generated/lbm/` | csegen output, never edited by hand |
| `third_party/cse/` | the CSE code generator (optional) |
| `tools/cse/` | csegen integration and the numerical verification contract |
| `tools/geometry_build/` | `.geo` recipe -> `.flbgeo`; its own `Makefile`, no library target |
| `tools/casegen/` | `.case` -> case scaffold, incl. `[geometry]`/`[geometry.source.*]`/`[geometry.patch.*]` |

The geometry path is pinned by `tests/io/geometry_file`, `feature/voxel_geometry`,
`casegen/geo_box3d`, `casegen/geo_patch3d`, `block/compact_mpi`, and
`block/partition_planner`; the Python generator has no C++ target and is run by
`make test-casegen`.

## 4. Assembly shape

Every example has this shape; the reference implementation is `examples/cavity2d`. The listing
is schematic — signatures are elided and it is not a compilable unit:

```cpp
using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
using CELL   = Cell<T, LatSet, FIELDS>;
using BulkTask = tmp::Key_TypePair<AABBFlag, collision::BGK<...>>;   // flag -> dynamics
using NSTask   = tmp::TaskSelector<tmp::TupleWrapper<...>, std::uint8_t, CELL>;
NSLattice.ApplyCellDynamics<NSTask>(FlagFM);                         // per-cell dispatch
```

Three things are separate:

- `FIELDS` decides the fields a cell can see; `CELL` is only its view type.
- `BulkTask` maps a geometry flag to dynamics; `TaskSelector` dispatches per cell on the flag byte.
- **The schedule is not part of the shape.** The *hidden step* (collision split in two around
  a non-blocking exchange, so the MPI latency hides behind the interior collision;
  `BlockLatticeManager::ApplyCellDynamicsWithHiddenComm`) runs after `Stream()` in `cavity2d`;
  `couette2d` runs `ApplyCellDynamics`/`Stream`/`NormalFullCommunicate`. They are not
  interchangeable: the experimental partial path depends on loop order.

A `BoundaryPipeline` may assemble boundary descriptors and phase callbacks
(`examples/couette3d`); `validate()` runs once at setup, and callbacks call the existing
templated task/manager entry points.

## 5. Build system

There is no top-level library build. Each target's `Makefile` ends with
`include $(ROOT)/make.mk`; `benchmarks/plain_comm` is a dispatch Makefile that
recurses into `2d/`/`3d/`, and `src/xcore/` builds its own library.

A target needs `ROOT`, and `TARGET = name.exe` on its own literal line; the test runner parses
that line without expanding variables. Silent-failure traps:

- `-D_UNROLLFOR` is probed with `findstring` in `FLAGS` only; in `CXXFLAGS` the codegen silently disappears.
- `make mpi` sets both `CXXC := mpic++` and `-DMPI_ENABLED`; never set one alone.
- CUDA arch uses `-arch=native`, or a cross-build that keeps PTX; `-rdc=true` is wrong and an
  unchecked launch surfaces late. The `-gencode` form is at the top of
  `examples/cavity2d_cu/Makefile`.

- Any directory a target writes goes in `OUTPUT += <dir>`, so `make clean` removes it.
- `-D_UNROLLFOR` is the cse switch: csegen uses `generated/lbm/*.ur.h`; without it the plain
  loop compiles. When `csegen` is missing, `make.mk` drops the flag with a warning
  (`src/ur_fallback/` is comparison-only, `make.mk:60-79`).
- xcore is optional: no target may require `libxcore.a` to exist; without it the build falls
  back to `std::allocator` with a warning.
- `make omp` / `make mpi` / `make info` / `make time` exist. Compiler flags are not tracked
  as dependencies, so switching between them needs `make clean` first.
- A new example copies the closest `Makefile`, ships its own `.ini`, and defaults to
  `Restart = 0`, `CheckpointStep = 0`.

## 6. CUDA mirror

Every host class has a `cudev::` twin: `dev_*` raw pointers plus one `dev_<Type>*` handle.
`InitDeviceData()` does malloc + `copyToDevice()` + `constructInDevice()`; kernels use the
mirror returned by `get_devObj()`, never the host object.

The mirror is `__device__`-only except for host-facing constructors, which are `__any__`
(e.g. `FieldPtrCollection`, `BlockLatticeBase`, `BlockLattice` in `cuda_block_lattice.h`,
and the same pattern in `cuda_field.h`/`cuda_field_struct.h`); it holds pointers only.

`BlockLatticeManager::CuDevMultiBlockStep` is the same-rank multi-block path: every local block
collides, then one launch rotates all of them and one fused `CuDevCopyHaloPairKernel` launch
refreshes every same-rank link. `CuDevMultiBlockApplyCellDynamics` runs an output pass (such as
rho/U) over every local block without streaming. The block-handle and link tables are built together and stamped
with the geometry generation, so a rebuild that invalidates one invalidates both. The legacy
`CuDevStream` / `CuDevApplyCellDynamics` entry points still advance `BlockLats[0]` only; switching
them is the remaining step. `CuDevHostStagedStep` remains the host-staged reference.

`copyToDevice()` **does not push container rotation state**: after `normalize()` (checkpoint
load, swap, remap) call `refreshDeviceObject()`; the stale `start[]` cached in
`cudev::CyclicArray` is why.

`check_cuda_status()` covers memcpy/malloc, **not kernel launches**: a launch that fails
surfaces at the next `check_cuda_status()` or at the timed loop's `cudaDeviceSynchronize()` +
check, which every CUDA example and benchmark has after its main loop.

**Not mirrored**: `flbgeo::VoxelGeometry`, `VoxelGeometryBuilder` and `GeometryFile` are
host-only. They have no `cudev::` twin and no device copy, so a CUDA case builds its flag field on
the host and must not assume the record reaches a kernel. Boundary descriptors/pipeline are host
setup metadata; only local collision tasks have a device path.

FP16 changes only the POP element type; `RegPop` is required for the useful gain, while
`DirectPop` FP16 needs the CSE path. Verification and manual FP16 test runs are recorded in
`FP16_RECORD.md`.

## 7. Defects and todos

There is no global TODO. A defect or todo belongs to the topic that owns it, and a new defect
goes into that topic's record or opens one. This file records no open work.
