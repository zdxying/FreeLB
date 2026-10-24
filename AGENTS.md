# AGENTS.md — working on FreeLB

FreeLB is a C++17 LBM solver (single-phase, free surface, CA solidification,
runtime AMR; CPU/OpenMP/MPI and single-GPU CUDA). One author, personal project.
Code written before 2026 is hand-written and is the reference for *structure and
terminology*; since 2026 the author sets direction and agents design and
implement, so this file is the reference for *process*. Do not modernize old code
unless that is the task.

Read this before touching `src/`. If this file and the code disagree, the code
wins for local style; report the mismatch instead of choosing silently.

## 1. Working agreement

- Author: what to build, the acceptance criterion, the trade-offs. The agent
  contributes plan, code and evidence — state and audit the plan before editing
  anything non-trivial, and quote real command output in the report.
- Change what the task needs and nothing else: no drive-by refactors, no
  reformatting, no renaming spree. When the problem genuinely needs a new
  abstraction, adding one is fine — justify it in the plan.
- Say what you could not verify. "Not tested" is fine; "should work" is not.
- Code, comments, docs and commit messages in English; discuss in the author's
  language.
- Done means: exercised by a real run (not just compiled), the §10 row run, new
  behaviour covered by a test or checksum, and stale comments/docs updated.

## 2. Where things are

**Simulation assembly** — every example follows this shape; `examples/cavity2d`
is the reference:

```cpp
using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
using CELL   = Cell<T, LatSet, FIELDS>;
using BulkTask = tmp::Key_TypePair<AABBFlag, collision::BGK<...>>;   // flag -> dynamics
using NSTask   = tmp::TaskSelector<tmp::TupleWrapper<...>, std::uint8_t, CELL>;
NSLattice.ApplyCellDynamics<NSTask>(FlagFM);                         // dispatch per cell
```

`BlockLatticeManager` owns the blocks, `BlockFieldManager` owns one field type
across all blocks, `BlockLattice` is one block, `Cell` is one cell view.

| Concern | File |
| --- | --- |
| lattice sets, `c`/`w`/`opp` | `lbm/lattice_set.h` |
| moments, equilibrium, force terms | `lbm/moment.h`, `equilibrium.h`, `force.h` |
| collision schemes (BGK, MRT, LES, force, bounce-back) | `lbm/collision*.h` |
| free surface, non-Newtonian | `lbm/freeSurface*.h`, `nonNewtonian.h` |
| units ↔ lattice, `BaseConverter` | `lbm/unit_converter.h` |
| cell / field types, POP containers, policies | `data_struct/cell.h`, `field.h`, `pop_policy.h` |
| block managers, comm plans | `data_struct/block_lattice.h`, `field_struct.h` |
| field aliases (`RHO`, `VELOCITY`, `FLAG`, `POP`) | `utils/alias.h` |
| blocks, AABB/shapes, decomposition | `geometry/block_geometry*.h`, `basic_shape*.h` |
| halo exchange, `mpi()` | `parallel/comm_plan.h`, `communicator.h`, `mpi_manager.h` |
| `.ini`, writer families, checkpoint | `io/` |
| CA solidification | `ca/zhu_stefanescu2d.h`, `cazs.h` |
| STL → field | `offLattice/marchingCube.h` |
| metaprogramming (`TypePack`, `TaskSelector`) | `utils/tmp.h` |

**Layering** is one-way: `head.h` and the `utils` leaves, then `data_struct`,
then `geometry`/`boundary`/`lbm`, then the `parallel` glue, then `io`.
`parallel/comm_plan.h` is itself a leaf. No edge points back up: a utility that
only logs on rank 0 includes `utils/mpi_macros.h`, not `parallel/mpi_manager.h`.

**Include what you use.** A header should be compilable on its own, so that the
order another file happens to include things in cannot change whether it builds.
The point is to make a dependency visible at the point of use. It is not a
thinness rule: a self-contained header may still pull in a lot, and that is a
separate concern — do not move definitions into a `.h` to satisfy this.

Two kinds of header are exempt: pure include lists, which have no declarations of
their own and exist to define order (`freelb.h`, `geometry/geometry.h`,
`lbm/lbm.h`), and files that only exist under `__CUDACC__`
(`utils/cuda_device.h`), where g++ is not the judge.

`tools/check_headers.sh` runs the sweep and fails only on failures *beyond* the
recorded baseline (`cuda_device.h` needs `nvcc`; `mpi_manager.h` misses
`<cstdint>`). A change must not add one. It also scans untracked headers, so a new
file is checked before you commit it. When you fix a baseline entry the script
names it; delete that line — never add one to silence a failure.

## 3. Style

`.clang-format` is Google with `ColumnLimit: 90`. It is not enforced, so match the
file you edit.

| Kind | Form | Example |
| --- | --- | --- |
| type, class, struct | `PascalCase` | `BlockLatticeManager` |
| method | `camelCase` | `getField`, `forEach` |
| manager-level driver | `PascalCase` verb | `ApplyCellDynamics`, `NormalCommunicate` |
| private member | `_camelCase` | `_Fields`, `_Omega` |
| device handle / pointer | `dev_` prefix | `dev_BlockField` |
| macro, config constant | `ALL_CAPS` | `MPI_RANK` |
| file | `snake_case` | `block_lattice.hh` |

- New code follows the table. Do not mass-rename names that predate it.
- `.h` declares, `.hh` defines; header-only is fine for small templates. A new
  file gets the license block, a `// filename` line, `#pragma once`, then
  includes spelled from `src/`. Two-space indent, no tabs.
- Policy template parameter over a runtime `if` in a cell loop, and over a new
  virtual class. Kernel-callable code is `__any__`: no allocation, no
  `std::vector`, no per-cell branch on `Thread_Num`. `LatSet::q/d/cs2` are
  compile-time.
- Comments explain *why*. Design narrative lives in `docs/*_PLAN.md`; link it.
- Errors: `std::cerr` with a `[Module]` prefix + `exit(1)` for configuration and
  user errors, `ENSURE` / `ERROR_MESSAGE` otherwise (`ASSERT` compiles away
  without `-DDEBUG`). A mismatch is never silent.
- Free functions and policy structs live in a concern namespace (`collision`,
  `moment`, `equilibrium`, `latset`, `bounceback`, `flbcomm`, `flbckpt`, `cudev`,
  `vtmo`, …). Simulation vocabulary (`Cell`, `Block`, `Vector`, `TypePack`,
  `RHO`, `POP`) stays global. A new module gets its own namespace.

## 4. Build

There is no top-level library build: each directory is a target whose `Makefile`
ends in `include $(ROOT)/make.mk`.

- Required: plain `TARGET = name.exe` (`run_tests.sh` greps that line) and
  `ROOT`. Options go in `FLAGS`; `_UNROLLFOR` is detected with `findstring` in
  `FLAGS` only, so putting it in `CXXFLAGS` silently disables codegen.
- `OUTPUT += <dir>` for anything a target writes, so `make clean` removes it.
- `make omp`, `make mpi`, `make info` and `make time` exist. `make mpi` sets both
  `CXXC` and `-DMPI_ENABLED`; use it rather than hand-writing one of the two.
- CUDA arch. Correct: `-arch=native`, or a cross-build that keeps PTX,
  `-gencode arch=compute_$(ARCH),code=[sm_$(ARCH),compute_$(ARCH)]`. Wrong: a
  `code=sm_XX`-only image, which fails on other devices with "no kernel image
  available for execution on the device". Wrong: `-rdc=true` — nothing here needs
  relocatable device code, and it changes only how an arch mismatch is reported.
  When a launch fails with "named symbol not found", check `ARCH`/`-gencode`
  before suspecting `-lcudadevrt`; `nvcc` links that library itself.
- xcore is optional: a missing `libxcore.a` must still build on the
  `std::allocator` fallback behind `-DXCORE_ENABLED`. Never require it.
- A new example copies the closest existing `Makefile` and ships its own `.ini`.

## 5. Numerics

- `tests/regression/cavity2d` pins a POP checksum. An intentional numeric change
  says so, updates the baseline in the same commit, and justifies it.
- Iteration order and floating-point association are part of the result;
  reordering a sum in a hot loop is a numeric change, not a cleanup.
- Unit conversion stays in `lbm/unit_converter.h`. Never compare a `double`
  against a `float`-typed `T`.
- Scheme arithmetic changes need a per-configuration checksum against the
  pre-change tree, not one aggregate.
- Performance claims need the machine, the command and MLUPS before/after.
  Neutral is a valid result — say neutral.

## 6. MPI

- `MPI_ENABLED` is the only switch and must pair with `mpic++`, not `g++`. Guard
  every MPI-typed member and signature. `mpi()` exists in both builds.
  `MPI_RANK(x)` expands to an early `return` (void functions only); use
  `IF_MPI_RANK` in `main`.
- Halo exchange is one message per peer rank via `flbcomm::CommPlan`. Both sides
  derive the order from geometry; the group tag is the smallest tag in it. Dir
  orders by the `InitComm()` counter tag, full/all by `(receiver block, sender
  block)`, field shifts by `TagBase = 1 << 14` (safe below 16384 blocks — state
  the condition, not a guarantee).
- A plan dies when what it indexes is rebuilt: every `BlockLatticeManager::Init`
  overload and every `BlockFieldManager` rebuild/assignment must reset it. A
  missed site reads stale block indices — silent corruption, not a crash.
- The level-filtered `(count)` overloads are not coalesced.
- Send buffers must outlive `MPI_Waitall`; the plan owns them for this reason.
- No bare `MPI_Barrier` "to be safe": it synchronises ranks without taking part in
  matching. If a call needs one, say why.

## 7. CUDA

- Host class mirrors to a `cudev::` twin: `dev_*` pointers plus a `dev_<Type>*`
  handle; `InitDeviceData()` does malloc + `copyToDevice()` +
  `constructInDevice()`; `get_devObj()` is what kernels use. The mirror is
  `__device__`-only with one `__any__` constructor for the host temporary, and
  holds pointers only.
- `copyToDevice()` does not push container rotation state.
  `cudev::CyclicArray` keeps `start[]` inside the mirror object, so after
  `normalize()` (checkpoint load, swap, remap) call `refreshDeviceObject()`.
- `check_cuda_status()` covers memcpy/malloc, not launches. Call
  `cudaGetLastError()` (and `cudaDeviceSynchronize()` when timing) at the end of
  a path.
- FP16 changes only the POP element type (`PopStorage<T>`); RHO/VELOCITY/flag stay
  `float` and arithmetic stays FP32. `RegPop` + FP16 is the tested path
  (`tests/cuda/checkpoint` with `FP16=1`). `DirectPop` + FP16 builds only on the
  CSE path (`-D_UNROLLFOR`), because the loop form of `moment.h` computes
  `latset::c * cell[i]` and there is no `Vector * PopRef`. `run_tests.sh` never
  builds FP16, so it always needs a manual run and a stated result.
- New GPU work needs a CPU or `--base` reference proving the answer did not
  change. "It runs" is not a verification.

## 8. IO and checkpoint

- Parameters come from the example's `.ini` via `iniReader`, with the file name
  hard-coded per example (run it from its own directory). `;` starts a comment;
  inline comments are *not* stripped.
- A new key must use `getValueOr(section, key, default)`. `getValue` exits when
  the key is absent, so never use it for a key old `.ini` files may lack.
- Writers: `vtmo` / `vtino` for structured grids (`vtkoutput/`,
  `vtkoutput/vtidata/`), `vtuSurface` for surfaces, `FLBplot` for a `.dat` series.
- `flbckpt` serializes fields plus the step counter only; geometry, BCs and tasks
  are replayed by the example. A restart therefore needs the same parameters and
  the same block set (the rank count may differ). Write only at a quiescent point
  (comms finished, before the next `Stream()`). An incompatible geometry, block
  set or precision is a hard error, never a silent load.
- New examples ship `Restart = 0` and `CheckpointStep = 0`.

## 9. Legacy

The PopLattice path is frozen: `data_struct/lattice.h(hh)`, `lbm/buoyancy.h`,
`lbm/legacy_collision.h`, `ca/zhu_stefanescu2d_legacy.h(hh)`,
`ca/zhu_stefanescu3d_legacy.h(hh)` and `examples/legacy/*`. It is not wrapped by
`freelb.h`. `lbm/cell_dynamics.h` has no consumer. Do not extend it, do not fix
it for a new feature, and do not let an active header include it.

## 10. Tests and gates

`tests/<category>/<name>/` (categories `block`, `cuda`, `feature`, `io`,
`regression`) is run by `tests/run_tests.sh`. Contract: `TARGET = name.exe`,
`ROOT`, `include make.mk`, and a real exit code —
`return flbtest::summary(...)`. A test that only prints is not a test. MPI targets
set `CXXC := mpic++` and `-DMPI_ENABLED`; a multi-rank test spawns its own child
with `MPI_Comm_spawn` (NULL-terminated `argv`) and needs a launcher entry in
`run_tests.sh`. CUDA targets set `CXXC := nvcc` and are skipped without it.

| Change | Required |
| --- | --- |
| `docs/`, `README.md` | commands and links in the text resolve |
| one example, test, or local fix | that target builds and runs |
| `src/` (not CUDA/MPI/IO) | `make test-cpu` (17 PASS / 2 SKIP) or `make test` (19 PASS) |
| `src/parallel`, MPI paths | above + `block/plain_comm_mpi`, `block/refblock`, `block/amr_comm`, `block/comm_index`, `block/checkpoint_decomp`, `feature/hidden_comm` |
| numerics, boundaries, equilibrium | above + `regression/cavity2d`, checksum change explained |
| CUDA, FP16, containers | `make test` 19/19, plus a manual `make FP16=1` run of `tests/cuda/checkpoint` |
| checkpoint / restart | `feature/checkpoint`, `block/checkpoint_decomp`, `cuda/checkpoint` |
| headers, includes | `tools/check_headers.sh` |
| `make.mk`, xcore, `tools/cse` | root `make`, then an example with and without xcore |

Missing tool? Run what you can and say which row was not met. Never downgrade a
gate silently.

## 11. Docs

- Decisions live in `docs/<TOPIC>_PLAN.md`: status/date/target on line 3, the
  decision and its evidence, measured tables, an explicit rejected-and-why
  section. Update the status line when the state changes.
- Component design docs sit next to the component (`tools/cse/DESIGN.md`).
- `README.md` is user-facing, not a changelog; fix a claim your change invalidates
  in the same commit. Two claims were wrong and still echo in old branches:
  "`DirectPop` fully supports FP16" (CSE path only) and the missing-`-lcudadevrt`
  explanation of "named symbol not found" (it was an arch/PTX mismatch).
- No new `*.md` for a one-off task; the commit message carries the prose.

## 12. Commits

```
[type] area: imperative summary, lowercase, no trailing period

- why (the bug, the measured cost)
- what changed structurally
- what did not change / what remains open

Verified: <command> (<counts>)
```

`type` is one of `feat`, `fix`, `perf`, `refactor`, `test`, `bench`, `docs`,
`build`, `tools`. `area` is the module or feature; a `P1`/`P2` phase suffix is
fine. English, no AI trailer. Keep the subject near 76 characters and the body
short; when the reasoning genuinely needs more room, put it in a
`docs/<TOPIC>_PLAN.md` and link that instead.

## 13. Ask the author first

1. A new dependency, submodule or vendored code.
2. Deleting or renaming a public header, an example or a test.
3. Any `git commit` / `push` / branch / history operation.
4. Changing a default or a numerical result.
5. An on-disk format change that breaks existing files.
6. Weakening a test or skipping a gate row.

Otherwise proceed and report. Two defensible designs that differ in performance
or public API: present the trade-off with measurements, do not pick silently.
