# casegen: generate a FreeLB case from a spec

`casegen` assembles a buildable FreeLB case from a `.case` file (mesh, flags, geometry, fields,
tasks, schedule, checksums) and optional `.op` files (a per-cell collision operator in a small
DSL). The output is a **one-shot scaffold**: `<name>.cpp` (or `.cu`), `<name>.ini`, `Makefile`,
and one header per custom operator. The generated files belong to you; `casegen` only rewrites
them when asked. It never edits `src/`, `make.mk` or `tests/run_tests.sh`, and it is a pure
Python 3 tool with no third-party dependencies. Design decisions and rejected alternatives are in
[`DESIGN.md`](DESIGN.md).

## Status

Supported: 2D `D2Q9`, 3D `D3Q19`/`D3Q27`; schedules `hidden` and `plain` (the latter with
optional `periodic = x|y|z` and MPI without periodic); catalogue operators `bgk`, `bgk_force`, `mrt` (D2Q9 only), `les`; boundaries
`normal`, `movingwall`; fields `RHO`, `VELOCITY`, `POP`, `FORCE`, `SMAGORINSKY`; writers `rho`,
`velocity`, `flag`, checkpoint/restart and checksum assertions; custom `.op` operators shared by
host and CUDA; MPI output (`mpi = 1`) with `decompose = auto`; CUDA output (`cuda = 1`) for
hidden cases with single or auto decomposition, and `fp16 = 1`; an optional 3D voxel-geometry file (`[geometry]`, `.flbgeo`) with a
prebuilt file or a `[geometry.source.*]` recipe, and optional `[geometry.patch.*]` boundary
overlays bound to a task flag.

Not supported: `open`/`anti_pressure`, CA solidification, free surface, AMR. casegen does not
parse STL/CSG itself: an STL source is copied into a `.geo` recipe that `tools/geometry_build`
turns into the `.flbgeo` mask.

## Invocation

```sh
# generate into a new directory (ROOT is computed from the depth)
python3 tools/casegen/casegen.py tools/casegen/cases/cavity2d.case -o examples/cavity2d_casegen

# compare a golden directory with its spec, exit 2 on drift
python3 tools/casegen/casegen.py tools/casegen/cases/cavity2d.case -o tests/feature/casegen --check --selftest

# overwrite files whose content differs
python3 tools/casegen/casegen.py ... -o DIR --force

# emit a `regen: --check` rule into the Makefile (used by the golden tests)
python3 tools/casegen/casegen.py ... -o DIR --selftest

# print the catalogue
python3 tools/casegen/casegen.py --list
```

Exit codes: `0` success, `1` spec error or refused overwrite, `2` `--check` found a missing or
different file. `--check` renders in memory using the target directory's `ROOT`, so it never
writes a temporary tree. `ROOT` is `../..` for `examples/<name>` and `../../..` for
`tests/<category>/<name>`. `TARGET` is always a literal `<name>.exe` line: the test runner parses
it without expanding variables.

Run the generated binary from its own directory: `<name>.ini`, `vtkoutput/` and `ckpt/` are
resolved against the current working directory. `[operators]` paths are relative to the spec
file, not to the output directory.

## `.case` format

Ordered INI dialect: `[section]` and `[section.name]`; region sections execute in file order;
`key = value` with comma-separated lists; a leading `#` or `;` starts a comment (inline comments
are rejected); unknown/duplicate sections and keys are errors, so a typo never becomes a silently
ignored option.

Minimal 2D example:

```ini
[case]
name = cavity2d
dim = 2
float = double
latset = D2Q9

[fields]
list = RHO, VELOCITY, POP

[flags]
void = 1
bulk = 2
wall = 4
moving_wall = 8

[grid]
n = 32, 32
cell_len = 1
block_cell_len = 10
thread_num = 1
decompose = single

[physics]
converter = simplified
char_u = 0.1
rt = 0.56
init_u = 0, 0

[region.cavity]
shape = aabb
box = 0, 0, 32, 32
action = paint
flag = bulk

[region.walls]
shape = aabb
box = 0, 0, 32, 32
action = boundary
flag = wall

[region.lid]
shape = aabb
box = 1, 31, 31, 32
action = paint
flag = moving_wall
only_if = wall

[region.lid_velocity]
shape = aabb
box = 1, 31, 31, 32
action = set_velocity
flag = moving_wall
value = 0.1, 0

[tasks]
bulk = bgk
wall = normal
moving_wall = movingwall

[schedule]
type = hidden
steps = 1000
output_step = 1000
tol = 0

[output]
writers = rho, velocity

[checksum]
enable = 1
expect_pop = 7728.702031
expect_rho = 1155.971535
tol = 1e-6
```

### `[case]`

| Key | Required | Value |
| --- | --- | --- |
| `name` | yes | `[A-Za-z_][A-Za-z0-9_]*`; file stem and `TARGET` |
| `dim` | yes | `2` or `3`; must match `latset` |
| `float` | yes | `double` or `float` |
| `latset` | yes | `D2Q9`, `D3Q19`, `D3Q27` |
| `cuda` | no | emit `<name>.cu` and an nvcc Makefile |
| `fp16` | no | GPU POP storage `__half`; requires `cuda = 1` and `float = float` |
| `mpi` | no | emit an mpic++ Makefile and `-DMPI_ENABLED`; needs `decompose = auto`, cannot combine with `cuda` |
| `selftest` | no | same as `--selftest` |

### `[fields]`, `[flags]`, `[grid]`

`[fields] list` is a non-empty, duplicate-free subset of `RHO`, `VELOCITY`, `POP`, `FORCE`,
`SMAGORINSKY`; FLAG is implicit. `[flags]` maps names to distinct powers of two in `1..128`;
`void` is mandatory and is the initial value of every cell. `[grid]`: `n = Ni, Nj[, Nk]`,
`cell_len`, `block_cell_len`, `thread_num`, `decompose = single | auto`. `thread_num` must be
`1`: the OpenMP per-cell paths are not wired, so a larger value is rejected. `auto` uses
`BlockGeometryHelper2D/3D` with a rank-independent `CreateBlocks` plus `LoadBalancing`; `mpi = 1`
requires `auto`; CUDA accepts `single` or `auto`.

### `[physics]`

`converter = simplified` uses `char_u`, `rt`, `rho_init` (default 1), `init_u`. `converter = full`
uses `cell_len` (mm), `rho_ref`, `kine_visc`, `u_max`, `rt`. Optional `force = fx, fy[, fz]` fills
the `FORCE` field; `smagorinsky = value` fills `SMAGORINSKY`; the field list must contain the
corresponding field.

### `[geometry]` (optional, 3D only)

There are two modes: **prebuilt** (only `[geometry]`; `file` is used verbatim and must already
exist in the run directory) and **recipe** (one or more `[geometry.source.<name>]` sections;
casegen writes `<case>.geo`, and the generated Makefile rebuilds `<file>` with
`tools/geometry_build` before linking). The `.flbgeo` is a build product: `make clean` removes it
through `OUTPUT`, and `--check` compares the tracked `.geo` text.

```ini
[geometry]
file = geo_box3d.flbgeo
domain_flag = bulk
void_flag = void
band_width = 1.5          # optional
origin = 0, 0, 0          # optional

[geometry.source.domain]
shape = box
entity = 1
material = 1
role = domain
box = 0, 0, 0, 16, 16, 16
```

| Key | Required | Value |
| --- | --- | --- |
| `file` | yes | `.flbgeo` path, used verbatim in the generated code |
| `domain_flag` | yes | flag assigned to domain cells; must be defined in `[flags]` |
| `void_flag` | no | flag assigned to solid/outside cells; defaults to `void` |
| `band_width` | no | narrow-band width; defaults to `1.5` |
| `origin` | no | physical lower corner `x, y, z`; defaults to `0, 0, 0` |

`[geometry.source.<name>]` executes in file order: `shape` (`box`/`sphere`/`stl`), `entity`,
`material`, `role` (`domain`/`solid`), plus `box` (`x0, y0, z0, x1, y1, z1`, `lo < hi` per axis),
`center` + `radius` (sphere), or `path` + `closed` (STL). A key belonging to another shape is
rejected. Source coordinates are written verbatim in the domain frame; STL paths are rebased to
the output directory. In both modes the generated code reads the record with
`flbgeo::readGeometryFile<T>` and applies it with `flbgeo::writeVoxelFlags`, which overwrites the
whole flag field and therefore runs after the `[region]` paints.

`[geometry.patch.<name>]` adds one `[patch.<name>]` block to the `.geo` recipe and binds it to a
task flag in the generated code:

```ini
[geometry.patch.obstacle]
entity = 2
kind = wall
flag = wall
box = 5.5, 5.5, 5.5, 10.5, 10.5, 10.5
```

| Key | Required | Value |
| --- | --- | --- |
| `entity` | yes | entity id of an existing `[geometry.source.*]` (when sources are present) |
| `kind` | yes | `wall`, `inlet`, `outlet` or `symmetry` |
| `flag` | yes | flag in `[flags]`; not the domain/void flag |
| `box` | yes | patch selection box `x0,y0,z0,x1,y1,z1`, `lo < hi` per axis |

The flag needs a standalone boundary task, for example `wall = normal` in `[tasks]`. The current
boundary catalogue has `normal` and `movingwall`; an `inlet`, `outlet` or `symmetry` patch kind
needs a matching boundary task, which casegen does not provide yet. The generated code calls
`flbbc::bindPatches` with an entity override, so two patches of the same kind can drive different
tasks; it prints the bound cell count per kind. Patch cells replace the domain flag, so the
generated geometry self-check only requires the remaining domain count to be at most the record's
domain count.

Each boundary catalogue entry records its locality, hidden collision-task spelling and supported
schedules; the generator rejects a boundary task whose schedule is not supported instead of
emitting an invalid case.

### Geometry: `[region.<name>]`

Only `shape = aabb`. `box` is an **AABB endpoint** list in cell units (`x0,y0,x1,y1`, or
`x0,y0,z0,x1,y1,z1`), not a closed index range: cell `i` has its centre at `(i+0.5)*cell_len`, so
`0,0,32,32` covers indices `0..31`.

Actions execute in section order:

- `paint`: set every cell in the box to `flag`; optional `only_if = <flag>` repaints only cells
  already carrying that flag.
- `boundary`: `SetupBoundary<LatSet>(box, flag)` paints every cell with a neighbour outside the
  box, without checking that the cell itself is inside. `box` must be the full domain and a
  `paint` must precede it; the generator rejects anything else.
- `set_velocity`: write `VELOCITY` on cells carrying `flag`; `value` is physical and is converted
  with `BaseConv.getLatticeU`.

The standard cavity order is `paint` bulk → `boundary` walls → `paint(only_if)` the lid.

### `[tasks]`, `[schedule]`

`[tasks]` maps `<flag or flag|flag> = <operator>`; a composite key is tested before its parts.
Each flag belongs to exactly one task. For `hidden`, every painted flag except `void` needs a
task, otherwise `TaskSelector` silently skips it.

| `[schedule]` key | Value |
| --- | --- |
| `type` | `hidden` or `plain` |
| `steps`, `output_step`, `tol` | required / required / optional (default 0) |
| `checkpoint_step`, `restart`, `restart_dir` | optional |
| `periodic` | optional `x`, `y` or `z`; `plain` only, serial, single block |

`hidden` runs `Stream(); ApplyCellDynamicsWithHiddenComm<NSTask>(FlagFM);`. `plain` runs
`RhoU → collision → (periodic) → Stream → BM.Apply(step) → FullCommunicate`. `periodic` requires a
flag named `periodic`, a multi-cell strip, and is rejected with MPI/CUDA.

### `[output]`, `[checksum]`

`writers = rho, velocity, flag`; `flag_writer = 0|1`. `[checksum]` asserts on `POP` and/or `RHO`
sumsq after the run and returns 1 on mismatch. With `mpi = 1` the checksum reads inner cells and
reduces across ranks; pin `expect_pop_mpi`/`expect_rho_mpi`. POP is permutation-invariant, so its
sum is stable across the CPU/CUDA rotation, but accumulation order differs by a few ulps; pin
`expect_rho` for cross-backend comparisons.

## `.op` operator DSL

```ini
[operators]
my_bgk = ../operators/my_bgk.op   # key must equal `operator NAME` in the file

[tasks]
bulk = my_bgk
```

```text
operator my_bgk {
  var rho: scalar
  var u: vector
  var feq: array
  body {
    rho = moment0(f)
    u = moment1(f, rho)
    for i in q {
      feq[i] = feq2(rho, u, i)
      f[i] = omega * feq[i] + (1 - omega) * f[i]
    }
  }
}
```

Statements: `var NAME: scalar|vector|array`, assignment, `NAME[i] = expr`, `for i in q { ... }`,
leading `#` comments. Expressions: numbers, `+ - * /`, parentheses, unary minus, indexing, calls.
Variables are zero-initialised. `sqrt`, `abs`, `min`, `max`, `clamp(x, lo, hi)` emit the
corresponding standard functions. A vector can be read by an integer literal component
(`u[0]`, read-only). `field(RHO|VELOCITY|FORCE|SMAGORINSKY)` reads the cell field and adds it to
the operator's field closure; `force()` is an alias for `field(FORCE)`.

Builtins expand to the same arithmetic as `src/lbm`: `moment0(f)`, `moment1(f, rho)`,
`moment1_force(f, F)`, `feq2(rho, u, i)`, `w(i)`, `c(i)`, `dot(a,b)`, `norm2(a)`, `omega`,
`fomega`, `force_term(u, F)`, and the scalar functions above. The emitted header is
`template <typename CELL> struct PascalName { __any__ static void apply(CELL&); }`, so the same
source compiles for host and device. Errors carry `path:line`; `my_bgk` becomes `MyBgk`.

## Tests

```sh
python3 -m unittest discover -s tools/casegen/tests   # parser, CLI, DSL
make test-casegen                                    # unit tests + every golden
make test-cpu                                        # the repository suite
```

`make test-casegen` runs `tools/casegen/check.sh`: it discovers every `tests/feature/casegen*`
directory, requires a `--check --selftest` regen rule, builds and runs each golden, and asserts its
checksum. CUDA directories are skipped when nvcc or a visible GPU is missing; MPI directories run
under `mpirun -np 2` and are skipped when `mpic++` or `mpirun` is missing. A spec change not
mirrored in the committed output fails the build; the pinned values are in the golden specs and
`tests/feature/casegen*`.

## Limits

- No CA solidification, free surface, AMR, or STL/CSG import; `[geometry]` accepts a prebuilt
  `.flbgeo` or emits a `.geo` recipe for `tools/geometry_build`.
- No `open`/`anti_pressure`; `periodic` is serial, single-block, one axis.
- `[grid] thread_num` must be 1; `mpi = 1` requires `decompose = auto` and cannot combine with
  `cuda`; CUDA is `hidden` only, accepts `single` or `auto` decomposition, and cannot carry
  `SMAGORINSKY`; `fp16` requires `cuda = 1` and `float = float`.
- `[region]` geometry is AABB only; `boundary` boxes must cover the full domain. Initial density
  is 1, and initial velocity is uniform per case plus `set_velocity` wall values.
- Vector components and array indices are checked against the case's `dim`/`q` when the operator
  is attached.
- `--check` does not report extra files left in the output directory.
- The CUDA loop is collide→stream (matching `examples/cavity2d_cu`), while the CPU hidden loop is
  stream→collide, so the boundary phase differs by a few ulps in `maxabs`.
