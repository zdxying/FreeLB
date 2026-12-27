# CSE code generator integration

Status: current; the engine lives in the `third_party/cse` submodule | Updated: 2026-12-27 | Target: record how FreeLB consumes the generator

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

- `make.mk`: when `FLAGS` contain `-D_UNROLLFOR` and `csegen` exists, it generates the bases
  listed in `UR_CSE_BASES` (default `lbm/moment lbm/equilibrium lbm/force`) into `generated/`
  and puts `generated/` on the include path as a shadow directory. Headers not listed there
  still use their `src/lbm/` version.
- Without `-D_UNROLLFOR`, the plain loop versions compile and no `.ur.h` is touched. When
  `csegen` is missing, `make.mk` drops the flag with a warning and falls back to the loop
  versions; the dry-run flags show whether the generated path is active.
- `src/ur_fallback/lbm/` is a hand-written reference for validation only; it is not on the include
  path.

## Targets

| Target | Effect |
|---|---|
| `make` | build the engine and copy `csegen` |
| `make gen` | generate `../../generated/lbm/*.ur.h` from `../../src/lbm/*.h` |
| `make verify` | compare generated output with `reference/*.ur.h` (three headers × six lattice sets) |
| `make gen-refs` | refresh `reference/*.ur.h` from `../../src/ur_fallback/lbm/*.ur.h` |

`reference/` pins the hand-written snapshots independently of generated output;
`src/ur_fallback/lbm/` is the frozen fallback source.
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
