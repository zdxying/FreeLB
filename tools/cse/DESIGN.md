# CSE code generator integration

Status: current; the engine lives in the `third_party/cse` submodule | Updated: 2026-12-11 | Target: record how FreeLB consumes the generator

The old in-tree interpreter/optimiser has been replaced by the generic DAG-CSE engine in the
`cse` submodule (`main` branch). This directory only connects the engine to the FreeLB build and
provides the `csegen <in.h> <out.h>` driver plus the numerical verification scripts. Engine
internals, the pipeline and the port status live in the submodule's own documentation.

## Contract

`src/lbm/{moment,equilibrium,force}.h` mark template structs with `// @cse`. For each lattice set,
`csegen` emits a fully unrolled, common-subexpression-eliminated specialization into `.ur.h`.
The result is numerically identical to the hand-written headers (`make verify`), and under
`-D_UNROLLFOR` it replaces them through a shadow include directory.

Six lattice sets are supported: D2Q5, D2Q9, D3Q7, D3Q15, D3Q19, D3Q27 (`cs2 = 1/3`).

## Build wiring

- `make.mk`: when the compiler flags contain `-D_UNROLLFOR`, it generates the bases listed in
  `UR_CSE_BASES` (default `lbm/moment lbm/equilibrium lbm/force`) into `generated/` and puts
  `generated/` on the include path as a shadow directory. Headers not listed there still use their
  `src/lbm/` version.
- Without `-D_UNROLLFOR`, or when `csegen` is missing, the plain loop versions compile and no
  `.ur.h` is touched (the fallback is silent, so check the dry-run flags when it matters).
- `src/ur_fallback/lbm/` is a hand-written reference for validation only; it is not on the include
  path.

## Targets

| Target | Effect |
|---|---|
| `make` | build the engine and copy `csegen` |
| `make gen` | generate `out/*.ur.h` from `src/lbm/*.h` |
| `make verify` | compare generated output with `reference/*.ur.h` (three headers × six lattice sets) |
| `make gen-refs` | refresh the reference snapshots from the current `src/lbm/*.ur.h` |
| `make install` | overwrite `src/lbm/*.ur.h` after `verify` passes |

`reference/` pins hand-written snapshots so `verify` stays meaningful after `install`.
`verify_*.py` is the numerical contract: it parses the generated code and compares it with the
reference; do not weaken it.

## Update

```bash
git submodule update --remote third_party/cse
make -C tools/cse verify
make -C tools/cse gen
make -C examples/cavity3d       # FLAGS must contain -D_UNROLLFOR
```

Engine architecture and region extraction: `third_party/cse/docs/architecture.md`.
FreeLB port status and remaining engine gaps: `third_party/cse/docs/freelb_port_status.md`.
