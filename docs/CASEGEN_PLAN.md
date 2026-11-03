# 算例生成器与算子 DSL（tools/casegen）

状态：Phase 1–3 全部通过 `tests/feature/casegen*` 后转为“已落地”说明；本文件只记录决策、边界与被否决的方案｜日期：2026-11-03｜目标：用户用 `.case` + `.op` 生成一个可直接 `make` 的单相 cavityXd 风格算例，不含 CA、自由表面、AMR

> 退出条件：Phase 3 的验收命令通过。之后只保留“输入格式、生成物边界、被否决方案”三节，
> 实现细节以 `tools/casegen/README.md` 与代码为准。

## 1. 一句话结论

生成器只负责**装配**：字段集合、几何涂色、边界、算子选择、主循环骨架、`.ini` 与 `Makefile`。
物理内核来自内置算子目录或 `.op` 写成的逐格算子。产物是一次性脚手架，用户拥有并可以继续
手改；`src/` 不改，`make.mk` 不改，`tests/run_tests.sh` 不改。

## 2. 输入

### 2.1 `.case`（有序 INI 方言）

`tools/casegen/flbcase/spec.py` 手写解析，不复用 `io/ini_reader.h`：后者平铺、无列表、
无有序 section，出错直接 `exit(1)`。规则四条：

- `[section]` / `[section.name]`；section 出现顺序即几何动作的执行顺序。
- `key = value`；值为字符串、整数、浮点、布尔，或逗号分隔列表。
- 行首 `#` / `;` 是注释；行内注释不支持（与仓库 `.ini` 既有约定一致）。
- 重复 section、未知 key、重复 key 一律报错（拼写错误的静默成本太高）。

```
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
rho_init = 1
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
checkpoint_step = 0
restart = 0
restart_dir = ./ckpt

[output]
writers = rho, velocity
flag_writer = 0

[checksum]
enable = 1
expect_pop = 7728.702031
expect_rho = 1155.971535
tol = 1e-6
```

`[physics]` 的 `converter` 二选一：`simplified` 用 `char_u/rt`；`full` 用
`cell_len(mm)/rho_ref/kine_visc/u_max/rt`，特征长度取 `Ni*cell_len`。两组的 key 互斥校验。
`float` 与 `-DFLOAT_TYPE` 双源，生成器只写 `-DFLOAT_TYPE`，`[case] float` 必须与之一致。

### 2.2 几何语义（按审计修正）

- `box` 是 **AABB 端点**（物理坐标除以 `cell_len` 后的格单位），不是格号闭区间。
  格 `i` 的格心是 `(i+0.5)*cell_len`；`AABB::isInside` 是闭区间 + eps
  （`src/geometry/basic_geometry.hh:41-49`）。因此 `0,0,32,32` 覆盖格号 `0..31`，
  与 `cavity2d` 的 `AABB{0, Ni*Cell_Len}` 完全一致。生成器同时做合法性检查：
  `box` 端点必须落在 `[0, n]`，且格心集合非空。
- `boundary` 只允许 `box == 全域`。`SetupBoundary` 的判据是“任一邻居在 box 外就涂”，
  且不检查格子自身（`src/geometry/block_geometry2d.hh:55-76`）；非全域会涂到 box 外，
  属于静默错误，生成期直接拒绝。
- `paint`：区域内所有格写 `flag`；可选 `only_if = <flag>` 做掩码重涂。
  `paint` 必须先于 `boundary`；`only_if` 只能引用已出现的 flag。
- `set_velocity`：对区域内 `flag` 匹配的格写 `VELOCITY`；`value` 是**物理速度**，
  生成代码用 `BaseConv.getLatticeU` 转换。要求 `VELOCITY` 在 `[fields]`，且该 flag 的
  任务是读速度的边界算子。
- 动作按 section 顺序执行；`paint` → `boundary` → `paint(only_if)` 是 cavity 的标准写法。

### 2.3 `.op`（算子 DSL）

语法由 Python 直接发射 C++，不走 `third_party/cse`。理由：算子体是逐格算术，C++ 编译器
已能做常量折叠与展开；先保证语义与诊断，CSE 留作后续优化。

```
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

语句：`var NAME: scalar|vector|array`、赋值、`NAME[i] = expr`、`for i in q { ... }`、
行首 `#` 注释。表达式：整数/浮点字面量、`+ - * /`、括号、一元负号、下标、函数调用。
`var` 一律零初始化（`{}`），与 `src/lbm` 的局部变量一致。

内建（逐算式对齐 `src/lbm`，不做近似）：

| 内建 | 展开 | 依赖 |
| --- | --- | --- |
| `moment0(f)` | `sum_i cell[i]` | POP |
| `moment1(f, rho)` | `sum_i cell[i]*c_i; u /= rho`（先累加后除） | POP |
| `moment1_force(f, F)` | `sum_i cell[i]*c_i; u += F*0.5; u /= rho` | POP, FORCE |
| `feq2(rho, u, i)` | `Equilibrium::Order2` 的同一算式，`u2` 只算一次 | POP |
| `w(i)` / `c(i)` | `latset::w<LatSet>(i)` / `latset::c<LatSet>(i)` | — |
| `dot(a,b)` / `norm2(a)` | `a * b` / `a.getnorm2()` | — |
| `omega` / `fomega` | `cell.getOmega()` / `cell.getfOmega()` | — |
| `force()` | `cell.get<FORCE<T, LatSet::d>>()` | FORCE |
| `force_term(u, F)` | 填整个 `std::array<T,q>`：`force::Force<CELL>::apply(u, F, fi)` | FORCE |

`f` 是 `cell[i]` 的别名；`q` 是 `LatSet::q`。生成的 `apply` 是
`template <typename CELL> __any__ static void apply(CELL&)`，host/device 同源。

类型规则照抄 C++ 语义，不留隐式截断：

- `scalar op scalar`、`vector op scalar`、`scalar op vector`；`vector op vector` 仅允许
  `+ -`，乘除必须写成 `dot`/`norm2`。
- 数组只能逐元素读写，不能整体赋值；下标必须是循环变量 `i` 或整数字面量。
- `w/c` 的下标必须是循环变量或整数字面量；`f[i]` 同理。
- `(1 - omega)` 发射为 `(T{1} - omega)`，避免 float 双舍入；`fomega` 是内建，不让用户手写。

BGK+力项的写法（与 `collision.h:61-91` 同式）：

```
operator my_bgk_force {
  var rho: scalar
  var u: vector
  var F: vector
  var feq: array
  var fi: array
  body {
    F = force()
    rho = moment0(f)
    u = moment1_force(f, F)
    fi = force_term(u, F)          # 唯一允许的数组整体赋值：内建填充
    for i in q {
      feq[i] = feq2(rho, u, i)
      f[i] = omega * feq[i] + fomega * f[i] + fomega * fi[i]
    }
  }
}
```

## 3. 生成物

`casegen.py <spec.case> -o <dir>` 生成：

```
<dir>/
  <name>.cpp          # 固定骨架 + spec 代入
  <name>.ini          # 运行期参数
  Makefile            # TARGET 字面量；ROOT 由输出目录深度计算
  operators/<op>.hh   # 仅自定义算子
```

- 产物带 `// generated by casegen from <spec> -- do not edit` 与 spec 的内容哈希。
- 默认拒绝覆盖内容不同的已有文件；`--force` 重写。
- `--check` 不写临时目录：按 `-o <dir>` 计算 ROOT 并在内存中渲染，逐文件比较；
  这样 ROOT 不会因为临时目录深度不同而误报。
- 不改 `src/`、`make.mk`、`tests/run_tests.sh`。`examples/<name>` → `ROOT := ../..`；
  `tests/<cat>/<name>` → `ROOT := ../../..`。

## 4. 生成期校验（写文件之前）

1. `LatSet` 与 `dim` 一致（D2Q9→2，D3Q19/D3Q27→3）；flag 唯一、2 的幂、`uint8_t` 范围。
2. 每个 `paint` 的 flag 必须有任务，除非它等于 `void`；`boundary` 的 flag 必须有边界任务。
   `TaskSelector` 无匹配项时静默不碰撞（`src/utils/tmp.h:238-249`），所以这是错误不是警告。
3. `bgk_force` 需要 `FORCE` 与 `forcerhoU` 类 momenta；`les` 需要 `RHO`；`set_velocity`
   需要 `VELOCITY` 与读速度的边界算子；`mrt` 只允许 D2Q9（矩阵表只有 2D）。
4. `hidden` 要求边界写成 collision task；`plain` 才允许 `BlockBoundaryManager`；
   `periodic` 不支持 MPI（`src/boundary/periodic_boundary.h:198`）。
5. 复合 flag key（如 `bulk|periodic`）按位或发射，且 `TaskSelector` 的顺序必须让更具体的
   键在前；生成器按“位多者优先”排序并检查没有两个键互相覆盖。
6. `.op` 的字段依赖（`force()` → FORCE）必须被 `[fields]` 满足；未满足直接报 `.op:line`。

运行期再加一次轻量自检：每个 flag 的格子计数打印；非 `void` 且计数为 0 时返回 1。
它防的是“spec 合法但几何写错”。

## 5. 分阶段

### Phase 1：2D 装配脚手架（catalog BGK，hidden）

- 工具：spec 解析、校验、case 发射、`.ini`/`Makefile` 发射、`--check/--force`。
- 支持：2D、D2Q9、`RHO/VELOCITY/POP`、`bgk`、`normal/movingwall`、AABB 动作、**hidden**、
  rho/velocity writer、checkpoint/restart。
- 验收：**单块** `decompose=single`、32×32、1000 步、`tol=0`、`simplified(0.1, 0.56)`，
  分布函数校验和 `7728.702031`（相对 1e-6），并另加 RHO 指纹（回归顺序实测
  `1155.971535`，相对 1e-6）——POP 的 sum/sumsq 对置换不变，单靠它无法锁住循环相位。

### Phase 2：算子 DSL

- 工具：`.op` 词法/语法/类型检查、C++ 发射、错误行号、与 case 的字段闭包校验。
- 支持：BGK 与 BGK+力项；`operators/bgk.op`、`operators/bgk_force.op`。
- 验收：`.op` 重写的 BGK 算例与 Phase 1 catalog 算例的 POP/RHO 校验和**逐位一致**；
  `tools/casegen/tests/` 覆盖语法错误、未知字段、向量误用三类诊断。

### Phase 3：3D、目录、plain/periodic、CUDA（已落地）

- 3D：D3Q19/D3Q27、`n = Ni,Nj,Nk`、`BlockGeometryHelper3D`；2D 产物逐字节不变。
- 目录：`bgk_force`（`FORCE` + Guo）、`mrt`（仅 D2Q9）、`les`（SMAGORINSKY + RHO）。
- 调度/边界：`plain`（`BdManager`）+ `periodic`（串行、单块、单轴，要求 `periodic` flag）。
  `open`/`anti_pressure` **未实现**：生成期给出明确错误，`--list` 不列出。
- CUDA：`cuda = 1` 生成 `.cu`，按 `examples/cavity2d_cu` 的 `cudev::Cell` +
  `ExtractCudevFieldPack` + `FlagFM.copyToDevice()` + H2D/`copyToHost` +
  `cudaGetLastError()`/`cudaDeviceSynchronize()`。生成的任务表直接以 `cudev::Cell`
  为 CELL，因此不需要 `ReplaceCell`。
- 验收：3D 16³ D3Q19 固定常量基线 `POP=1327.451851`、`RHO=5831.917013`；CUDA 2D
  32×32、200 步用 `RHO=1155.991855`（float，相对 1e-5）。CPU hidden 是 stream→collide、
  CUDA 是 collide→stream（与 `cavity2d_cu` 一致），边界相位差使 `maxabs` 差约 `4.9e-4`，
  但聚合量只差 `1.5e-7`，所以跨后端只钉 RHO sumsq。
- 附带修复：`FixedPeriodicBoundaryManager::Init()` 给 comm 容器预留槽位，避免 `Setup`
  的 `emplace_back` 重分配使 `BasicComm&` 悬垂。这是本阶段唯一 `src/` 改动，门禁为
  `make test-cpu` + `tests/regression/cavity2d`。

## 6. 测试与门禁

- `tests/feature/casegen/`：catalog BGK。Makefile 在 `include` **之前**写 `all: regen`，
  这样 `--check` 先于编译：

  ```make
  TARGET = casegen.exe
  ROOT := ../../..
  FLAGS += -O2 -DFLOAT_TYPE=double
  all: regen
  include $(ROOT)/make.mk
  CG   := ../../../tools/casegen/casegen.py
  SPEC := ../../../tools/casegen/cases/cavity2d.case
  .PHONY: regen
  regen:
      @command -v python3 >/dev/null || { echo "casegen: python3 required" >&2; exit 1; }
      python3 $(CG) $(SPEC) -o . --check
  ```
- 提交 8 个 golden 目录：`casegen/`、`casegen_dsl/`、`casegen_3d/`、`casegen_cu/`、
  `casegen_force/`、`casegen_mrt/`、`casegen_les/`、`casegen_plain/`。
  组合矩阵由 `tools/casegen/tests/` 的 spec 级测试覆盖，不建目录。
- 生成的 `main` 必须对 `[checksum]` 做断言并 `return 1`；`run_tests.sh` 只看退出码。
- CUDA 目录首列写 `CXXC := nvcc`（`--no-cuda` 依赖这个字面量），`TARGET` 写字面量。
- 现有 CI 不运行 `tests/run_tests.sh`；本改动的门禁是手动 `make test-cpu` 加摘要行，
  不声称 CI 覆盖。
- `tools/casegen/tests/` 的 Python 单测挂在 `tests/feature/casegen/` 的 `regen` 前置步骤。

## 7. 被否决的方案

- **一个文件同时写结构与内核**：两种语法；`third_party/cse` 前端只有 7 种语句，顶层未建模
  token 会被原样放过（`src/frontend/parser.h:33-42`），一个 `[section]` 就能让整段静默跳过。
- **运行期解释器**：逐格分派要求内联、`__any__`、无分配，CUDA kernel 要求同源。
- **配置即源、每次重新生成**：用户手改一次就分叉；改为一次性脚手架，产物归用户。
- **复用 `csegen` 作为算子后端**：输入 basename 硬编码为 `moment.h/equilibrium.h/force.h`
  （`plugins/freelb/ur_emit.cpp:116-127`），先泛化它会把 submodule 的 CI 与行号契约拖进来。
- **固定 driver + 生成头**：cavity2d/3d 的 diff 只有约 40 行，为它引入 hook 体系不划算。

## 8. 风险

- **组合爆炸**：字段 × 算子 × 边界 × 调度。白名单 + 生成期校验；每个组合要么有测试，
  要么在一次手工运行中验证过，否则不进目录。
- **数值等价**：`feq2`、`force_term`、`moment1*` 必须逐算式对齐；任何重排都是数值改动。
  Phase 2 用逐位比较，Phase 1 用相对 1e-6。
- **诊断质量**：能生成期拒绝的绝不留给编译器；`.op` 错误必须带行号。
- **CUDA 不可静默降级**：`CXXC := nvcc` 字面量；生成代码必须带 launch 后错误检查。
- **未验证即未完成**：没有跑过的组合在最终报告里明确列出。

## 9. 提交拆分

1. `[docs] casegen: plan the case generator and operator DSL`（已提交 `98b91a8`）
   `Verified: none (docs only)`
2. `[fix] boundary: keep periodic comm objects stable across setup`
   `Verified: make test-cpu (PASS 24 / FAIL 0 / SKIP 3), tests/regression/cavity2d`
3. `[feat] casegen: generate 2D/3D cases and per-cell operators from a spec`
   `Verified: 8 golden dirs, python3 -m unittest (123), make test-cpu`
4. `[docs] casegen: record the delivered Phase 3 scope`
   `Verified: none (docs only)`

Phase 1/2/3 的代码在同一分支落地，按“src 修复 / 工具与测试 / 文档”拆成三个提交；
`src/` 与 `docs/` 不混在 feature 提交里。
