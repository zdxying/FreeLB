# 算例生成器与算子 DSL（tools/casegen）的决策记录

状态：已落地（Phase 1–3）；本文件只记录决策、被否决方案与延迟范围，用法与字段表见 `tools/casegen/README.md`｜日期：2026-11-03｜目标：回答“为什么是现在这个形状”，不重复用户手册

> 退出条件：`tools/casegen/README.md` 与代码能独立解释用法和实现时，本文件只剩“为什么”。
> 改实现不需要改本文件；改变下面某个决策才需要。

## 1. 边界

生成器只负责装配：字段集合、几何涂色、边界、算子选择、主循环骨架、`.ini` 与 `Makefile`。
物理内核来自内置目录或 `.op` 算子。产物是一次性脚手架，用户拥有并可以继续手改。
不改 `src/`、`make.mk`、`tests/run_tests.sh`；不做 CA、自由表面、AMR。

这是有意的窄口：结构是编译期类型装配，运行期参数已经在 `.ini`；把两者都搬进一门新语言，
收益是省几百行誊写，代价是重新实现类型检查、诊断和一层永久维护面。

## 2. 关键决策与证据

- **Python 直接发射 C++，不复用 csegen。** `csegen` 的输入 basename 硬编码为
  `moment.h/equilibrium.h/force.h`（`plugins/freelb/ur_emit.cpp:116-127`），先泛化它会把
  submodule 的 CI 与行号契约一起拖进来。算子体是逐格算术，C++ 编译器已经能做常量折叠与
  循环展开；DSL 先保证语义与 `file:line` 诊断，CSE 留作后续优化。
- **两套语法，按名字链接，不合成一个文件。** 结构 deck 是类型/列表/顺序，内核是表达式；
  `third_party/cse` 前端只有 7 种语句，顶层未建模 token 会被原样放过
  （`src/frontend/parser.h:33-42`），一个 `[section]` 就能让整段静默跳过。`.case` 只写
  `[operators] name = path`，`.op` 独立解析、独立报错。
- **`box` 是 AABB 端点，不是格号闭区间。** 格心在 `(i+0.5)*cell_len`，
  `AABB::isInside` 是闭区间 + eps（`src/geometry/basic_geometry.hh:41-49`）。`0,0,32,32`
  覆盖格号 `0..31`，与 `cavity2d` 的 `AABB{0, Ni*Cell_Len}` 一致；按格号闭区间实现会多涂
  一排，1000 步基线必然失败。
- **`boundary` 只允许全域。** `SetupBoundary` 的判据是“任一邻居在 box 外就涂”，且不检查
  格子自身（`src/geometry/block_geometry2d.hh:55-76`）；非全域会静默涂到 box 外。
- **一次性脚手架，不做“配置即源、每次重生成”。** 用户手改一次就分叉，还会把生成代码与
  `src/` API 的漂移带进构建。产物归用户；`--check` 只用于 golden 目录防漂移。
- **校验和要锁循环相位，不只锁聚合量。** POP 的 sum/sumsq 对置换不变，单靠它不能区分
  `Stream→collide` 与 `collide→Stream`；Phase 1 因此同时钉 RHO sumsq。CUDA 沿用
  `cavity2d_cu` 的 `collide→Stream`，与 CPU 的 `Stream→collide` 相比边界相位差使
  `maxabs` 差约 `4.9e-4`，但 RHO sumsq 只差 `1.5e-7`，所以跨后端只钉 RHO。
- **周期边界的 `BasicComm&` 必须稳定。** `FixedPeriodicBoundaryManager::Init()` 存放
  `BasicComm&`，`Setup` 的 `emplace_back` 重分配会使其悬垂；在 `Init()` 预留槽位是本阶段
  唯一的 `src/` 改动。

## 3. 被否决的方案

- **一个文件同时写结构与内核**：两套语法、行号与静默跳过，见 §2。
- **运行期解释器**：逐格分派要求内联、`__any__`、无分配，CUDA kernel 要求同源。
- **配置即源、每次重新生成**：用户手改即分叉；见 §2。
- **复用 `csegen` 作为算子后端**：basename 硬编码，submodule 契约；见 §2。
- **固定 driver + 生成头**：cavity2d/3d 的 diff 只有约 40 行，为它引入 hook 体系不划算。

## 4. 延迟与未实现

- `open` / `anti_pressure`：生成期明确报错，`--list` 不列出。退出条件：有真实开边界用例
  与固定基线后再接入。
- 3D CUDA：只做过编译 + 短跑冒烟，没有 CPU 等价基线。退出条件：3D GPU 校验和与 CPU
  对齐并写入 golden。
- `plain` + MPI、`periodic` 多层/多轴：未验证。退出条件：各自有 `mpirun` 测试。
- FP16：未验证。按 `AGENTS.md` §3 的 CUDA/FP16 行手工跑过后再声明。

## 5. 验收基线

- `python3 -m unittest discover -s tools/casegen/tests`：145 项。
- 11 个 golden 目录：
  `tests/feature/casegen{,_op,_dsl,_dsl_math,_3d,_3d_cu,_cu,_force,_mrt,_les,_plain}`，
  每个 `make` 前跑 `--check --selftest`。
- `make test-casegen`：单测 + 全部 golden；无 nvcc/GPU 时跳过两个 CUDA 目录。
- `make test-cpu`：PASS 26 / FAIL 0 / SKIP 4；`tests/regression/cavity2d` 仍为
  `7728.702031`。
- 固定值表在 `tools/casegen/README.md` 的 “Exact checksums”；实现细节以代码为准。

## 6. 维护

- 改实现（加一个算子、改一段发射）：只改代码、README 与测试，不改本文件。
- 改决策（例如真的引入运行期解释器、把 DSL 合进 `.case`）：改本文件，并写明新的证据。
- 新目录算子必须有 golden 或一次手工验证记录，否则不进 `--list`。

## 7. 后续方向

优先级按“收益 / 维护成本”排；任何新功能必须有 golden 或一次手工验证记录，否则不进 `--list`。

| 方向 | 价值 | 代价 | 判断 |
| --- | --- | --- | --- |
| CI 接入 + `make test-casegen` | 高：golden 是唯一防漂移手段 | 0.5–1 天 | 已做（本轮） |
| DSL 数学函数 / 向量分量 / 白名单字段 | 高：解锁真实自定义算子 | 1–1.5 周 | 已做（本轮） |
| 3D CUDA 等价基线、plain+MPI 取舍 | 中：补两个验证洞 | 1–2 天 | 已做（本轮） |
| `open` / `anti_pressure` | 中高：最大的缺失边界族 | 1–2 周 | 有真实开边界用例再做 |
| 区域初值 `set_value` | 中：AABB 之外最实用的缺口 | 3–5 天 | 先于形状几何 |
| 目录扩展（力变体 / 非牛顿 / 热） | 中：每个 1–2 天 + 一个 golden | 需求驱动 | 按用例加 |
| 生成 Makefile 的 `-O3 -march=native` 选项 | 低中：避免生成算例比手写慢 | 0.5 天 | 顺手做 |
| CA / 自由面 / AMR / 运行期解释器 | — | 数月 | 不做 |

### 本轮已执行（1–3）

1. **CI + `make test-casegen`**：`tools/casegen/check.sh` 先跑 137 个单测，再对 10 个
   golden 逐个 clean→build→run；根 Makefile 与 `.github/workflows/ci.yml` 都接入了。
   CUDA 目录按 nvcc/GPU 自动跳过。
2. **DSL 表达力**：`sqrt/abs/min/max/clamp`、`u[0..2]`、`field(RHO/VELOCITY/FORCE/
   SMAGORINSKY)`；`force()` 保留为 `field(FORCE)` 别名。验收算例
   `tests/feature/casegen_dsl_math`：POP `586.5034095`、RHO `1155.987548`。
3. **验证洞**：3D CUDA 基线 CPU(float) RHO `5831.932013`，GPU 实测 `5831.9294`
   （相对 `4.5e-7`，容差 `1e-5`）；`plain` 生成代码在 `mpi().getSize() > 1` 时明确
   报错，`mpirun -np 2` 已实测 exit 1，`-np 1` 校验和不变。

### 本轮 P0 修复（审计后）

- 自定义 `.op` 算子进入 rho/U pass：`casegen_op`（独占 `my_bgk`）与目录 BGK 的
  POP/RHO 校验和逐位一致；`bulk = bgk` + `obstacle = my_op` 的混用任务也有单测。
- DSL 按 `q/dim` 检查字面量下标：`f[9]`（D2Q9）、`w(9)`、2D 的 `u[2]` 在生成期报
  `file:line`，不再生成越界访问。
- `cuda = 1` 且字段含 `SMAGORINSKY` 在生成期拒绝：设备字段集没有该镜像，
  `les`/`field(SMAGORINSKY)` 无法在 CUDA 下编译。

### 暂缓

- `open`/`anti_pressure`：需要进/出口区域、压力边界和另一套主循环；没有真实用例时
  只增加组合矩阵。
- 形状几何（Circle/Cylinder/STL）：仓库 examples 里 0 引用；先做 `set_value` 更实用。
- 目录扩展：每个条目都要一个 golden，没有对应算例时维护成本大于收益。
- CA / 自由面 / AMR：另一套骨架，不是 casegen 的增量。
