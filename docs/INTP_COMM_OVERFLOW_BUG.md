# 通信的已知缺陷（Intp 越界、MPI 收发布局、cazsAref2d 启动、同层 partial 漏刷）

状态：Intp 本地越界**已修**（§1）；MPI 的 Intp 收发布局**已修**（§16，
`intp::BuildStencil`）；本地 Aver 收发长度**已修**（§17，
`aver::BuildAverStencil`）；`cazsAref2d` MPI 输出步后的 `MPI_ERR_TRUNCATE`
**未修**（§17.4）；同层 partial 只刷流入方向**未修**（§18），用它的适用条件见
`docs/PARTIAL_COMM_PLAN.md`（2D 同层已定，3D 未测，AMR 禁止）；`cazsAref2d` 运行时
细化的两个既存缺陷**未修**，且不在任何测试里（§17.7）｜更新：2026-10-29

> 本文是三次修复的唯一记录：Intp 手写枚举越界、MPI Intp 收发布局、Aver
> 收发布局。修完的缺陷只留根因一句话和"当初为什么这么改"；复现步骤、ASan
> 栈、逐帧打印和已完成的阶段表已删除。原 §4–§13 是早期缺陷的复现细节与已完成
> 的过程表，整段删掉，所以 §3 之后直接跳到 §14（编号保留，源码注释里有
> `§14`、`§15.2`、`§18` 的引用）。§18 是同层（非跨级）路径，因为属于同一套
> `SharedComm` 枚举，一并记在这里。
>
> 已完成的修复不在正文重复任务清单——`git log` 和守护测试就是清单，§0.1 只留
> "哪一节对应哪个提交、由谁守"。正文保留的是**判据、不变量、守护映射与未修项**，
> 也就是"下次改动不能碰什么"。

## 0. 现在仍然成立的结论

| 结论 | 状态 | 详见 |
| --- | --- | --- |
| Intp 模板的 `+1` 行落在块外，本地路径越界写堆 | **已修**：索引钳制到块内 | §1，`tests/block/comm_index` |
| MPI Intp 收发两侧枚举的粗单元集合不同，长度不符 | **已修**：`intp::BuildStencil` 唯一枚举 | §16，`amr_comm` 的 `intp-count` |
| Aver 两侧在不同块的坐标系里取交（`recvs=10 sends=72`） | **已修**：`aver::BuildAverStencil` | §17，`cazsAref2d` OMP 全程 |
| `cazsAref2d` MPI 输出步后 `MPI_ERR_TRUNCATE` | **未修**，未定位 | §17.4 |
| 同层 partial 只刷 `getCommPopDir()` 的方向集 | **未修**：`Stream → Collide → Comm` 下发散（20 步 0.533）；`Collide → Stream → Comm` 下 2x2/3x3 逐位一致，只剩 1×N / N×1 的域边界残差（第 50 步 0.133） | §18，`PARTIAL_COMM_PLAN.md` |
| AMR 几何上 partial 的 `DirSends/DirRecvs` 越界（55 发 / 102 收 ≥ 块 `N`），283 个 Dir 打包格不在 `_collideFirst` | **未修** | §18.8.3 |
| `ApplyCellDynamicsWithHiddenComm` 没有 `count` 重载，子循环 AMR 步用不了 | **未修**：对 level 过滤的 plain 路径第 1 步 `ndiff=116901` | §18.8.4 |
| 非 MPI 构建下 hidden 步不做 halo 交换 | 已知限制，不是缺陷 | §18.8.4 |

## 0.0 缺陷清单与守护

| 缺陷 | 范围 | 状态 | 守护 |
| --- | --- | --- | --- |
| Intp 索引越界（本地） | 2D/3D 几何 | **已修**（§1） | `tests/block/comm_index`（11 几何，约 103 万对 stencil） |
| `cavref2d` 堆破坏 | 本地 Intp | **已修**（§1） | 同上；`amr_comm` 回归 575 项 |
| MPI Intp 收发布局不一致 | MPI 路径 | **已修**（§16） | `amr_comm` `intp-count`；`comm_index` 静态检查 |
| `cazsAref2d` 未 init MPI | 示例 | **已修**（§15.1） | 无自动测试 |
| `cazsblock2d` 未 init MPI | 示例 | **已修**（§17.5） | 无自动测试 |
| `cazsAref2d` Aver 收发长度不符 | 示例 + `SharedComm` | **已修**（§17.1） | `amr_comm` `aver-count`（"OMP 全程"不能当门禁，见 §17.7） |
| `cazsAref2d` MPI 输出步后 truncate | MPI 路径 | 未修（§17.4） | 无 |
| `cazsAref2d` 细化后间歇失败（16 线程 3/7；≤8 线程必失败） | AMR 运行时细化路径 | **未修**，与分支无关（§17.7） | 无 |
| 同层 partial 通信漏刷 halo | 2D/3D 几何，单 rank 可复现 | 未修（§18，含义见 `PARTIAL_COMM_PLAN.md`） | `tests/block/normal_comm_correctness`（默认只报告） |

## 0.1 提交索引（本文与分支的关系）

本文记录的修复都在 `dev-comm1024` 上，提交如下。表里没有的行（§18、§18.8.3、
§18.8.4）是**未修**项，没有对应提交。

| 文档节 | 提交 | 改了什么 | 守护 |
| --- | --- | --- | --- |
| §1 | `c4b2a7e` | Intp 模板的 `+1` 钳制到块内（2D/3D） | `tests/block/comm_index` |
| §2 | `6723677` | `flbcomm::checkCellIndex()`：越界即报告并 `exit(1)`，11 处调用点 | 越界路径本身无测试 |
| §14 / §16 | `05c9adf` | `intp::BuildStencil` 成为跨级 Intp 的唯一枚举，删掉手写收发枚举 | `amr_comm` 的 `intp-count`（`a631e01` 建测试，575 项） |
| §15.1 | `a438be2` | `cazsAref2d` 补 `mpi().init()` | 无自动测试 |
| §15.2 / §17 | `05c9adf` | `aver::BuildAverStencil` 统一 Aver 收发枚举 | `amr_comm` 的 `aver-count`；`cazsAref2d` OMP 全程 |
| §17.5 | `45283e0` | `cazsblock2d` 的 MPI 接线与收尾 | 无自动测试 |
| 背景 | `ad2b36c`、`f8f5107`、`a631e01` | 同层按深度合并计划、Aver/Intp 单一驱动、`amr_comm` 测试 | `make test` |

状态：提交索引见上表。本文与 `docs/PARTIAL_COMM_PLAN.md` 均已入库；新增未修项时按
§0.1 追加一行，不要把修复过程写回正文。

## 1. Intp 本地越界：根因与修法（已修）

`AddtoSharedIntpComm()`（2D `block_geometry2d.hh`，3D `block_geometry3d.hh` 同构）
对交集里每个粗单元在细块上取 2×2（3D 2×2×2）邻域，索引写成

```cpp
std::size_t Fid  = (iy * 2 + startFy) * block.getNx() + ix * 2 + startFx;
std::size_t Fid_ = Fid + block.getNx();   // 无条件向 +y 走一行细单元
```

`iy*2 + startFy` 可以等于 `ny-1`，于是 `Fid_` 越过块尾。`cavref2d` 的细块
122×22、`startFy = 21`（第 21 行已是 halo），`Fid_` 落到第 22 行：每步 80 次越界写
（`D=2/3` 各 40 次，与"+1 行"的两个模板逐一对应），整轮 100 步共 8000 次，首次越界
`id = 2705 = 22*122 + 21`。`popIntpCommunicate()` 只是按索引取 `CellPop[k]` 写，
不加检查。

**修法**：修在构造侧——细单元坐标越界时钳制到块内同一行/列的最后一个单元，语义是
"该模板在边界处退化为取边单元"，与 §17 对 Aver 邻域的处理同源。不在消费侧跳过：
跳过会少写一个细单元，那是真正的数值改变，且无法与"几何本来就不要求这个单元"区分。
3D 同函数用同一改法（八个 `Fid*`）。护栏是 `tests/block/comm_index`：修前先确认它
FAIL，修后 2D/3D 全部几何 `badSrc=0 / badDst=0`。

## 2. `flbcomm::checkCellIndex()`：报告并 `exit(1)`

`src/parallel/comm_plan.h:139`。保留"报告 + `exit(1)`"而不静默跳过，三条理由：

- 越界索引说明几何侧的枚举错了，静默跳过会把 bug 藏进数值里；
- 跳过会让某次交换少写一个单元，事后无法与"几何本就不需要它"区分；
- 打印块号、块大小、邻居块号后立即退出，比在析构阶段段错误容易定位得多。

调用点 11 处：`block_lattice.hh` 的 `mpiAverIntpSet` / `averCommunicate` /
`popIntpCommunicate`（3 处），`field_struct.hh` 的 `MPIAverCommunicate` /
`MPIIntpCommunicate` / `AllMPIAverCommunicate` / `AllMPIIntpCommunicate` 各自两套重载
（8 处）。

## 3. 范围界定：只有 Intp，只在不同粗细之间

独立探针扫了 8 个 2D 与 3 个 3D 几何的**全部**通信列表（`scan2.cpp`/`scan3d.cpp`，
未入库）：同层 `Comm.Comms`（含 corner comm）、`AverComm`（细→粗）、`IntpComm`
（粗→细）三类里，2D 只有 Intp 越界，3D 的 Aver 也 0 越界、Intp 越界（3D 同层未实测，
与 2D 同构）。原因：同层走 `getCellIdx` + `ExcludeCornerIdx`、Aver 走 `getCellIdx` +
`getRefinedCellIdx`，两侧是同一套 AABB 取交，边界由几何保证；只有 Intp 绕开几何库
手写枚举，为凑够 4/8 个插值源点而**无条件** `+1`。失效要两条同时成立：细块 base 被
域边界裁剪，且交集落在细块最后一行/列。

> 排查提示：探针里必须用 `geo.getBlock(findBlockIndex(id))`，不能用
> `geo.getBlock(id)`——后者按容器下标取块，block 顺序与 id 不一致时会给假阳性
> （第一版探针因此把同层一度误判为越界）。

## 14. MPI 的 Intp 交换：两侧枚举不一致（已修，见 §16）

本地钳制只解决本地路径；MPI 的 Intp 交换是第二个、独立的缺陷，把 `intp-count` 加回
`tests/block/amr_comm` 跑双 rank 即复现：单 rank 通过、双 rank 崩或挂（ASan 报
`mpiAverIntpSet` 越界，`block_lattice.hh:650`；不开 ASan 时停在
`MPIInterpolateCommunicate` 的 `MPI_Barrier` 下等消息；崩还是挂取决于 MPI 实现与时序，
根因同一）。

**根因**：收发两侧枚举的粗单元集合不同——接收端"细块 self ∩ 粗块 base"（65 个粗单元），
发送端"细块 base ∩ 粗块外扩 2 层"（66 个，`ext2` 是为了让 `-1` 偏移的模板在粗块外还有
源点）。两侧 `Cells` 的元素含义不同（粗 vs 细），长度天然对不上；此外还有"只有单侧
列表"的块对，发送端索引无钳制时 `startC - 1` 还会下溢成巨大的 `size_t`。

试过并否决的三种写法（勿重复）：去掉发送端 `startC - 1` 的偏移（差值不变，264/66 vs
260/65）；发送端改用 `nbaseblock` 代替 `getExtBlock(2)`（发送端变 0）；发送端改用接收
端的 `Cblock.getCellIdx(...)`（部分块 0、部分 128）——两侧坐标所属块不同（细块粗化帧
vs 细块自己的帧，尺度差 2 倍），换参数不可能对齐。

这不是"再改几行"：得先回答**插值模板在粗块边界之外是否允许有源点**，两条路都改变
数值。答案见 §16.2。

## 15. `cazsAref2d` 的启动阻塞

### 15.1 `LoadBalancing()` 段错误：没调 `mpi().init()`

`mpirun -np 1/2` 都段错误在 `BlockGeometryHelper2D<double>::LoadBalancing`
（`block_geometry2d.hh:1261`）：`main()` 无参、从未调用 `mpi().init()`，
`MpiManager::numTasks` 保持未初始化值（调试器里是 0），
`LoadBalancing(int ProcessNum = mpi().getSize())` 据此 `BlockIndex.resize(0)`，随后
`BlockIndex[0].push_back(...)` 访问空 vector。修法是 `main(int argc, char* argv[])` +
`mpi().init(&argc, &argv)`（`cazsArefblock2d.cpp:193`），与 `cavref2d`/`dambreak2d`
一致；`cazsblock2d` 同样的无参 `main()` 已在 §17.5 一并修掉。

### 15.2 `AddtoSharedAverComm` 的收发长度不符

构建几何时退出：`[SharedComm]: recvs and sends size not match: recvs=10 sends=72
ratio=7.2`（`setRecvSendIdx` 只接受 1:1 / 1:4 / 1:8）。根因是两次 `getCellIdx` 用在
不同的块坐标系里——粗化虚拟块 `nCblk` 的帧 vs `self` 尺度的 AABB，18 对 10 没有 1:4
关系；病态来源是细块 22×62 与粗块 42×42 的形状差异过大。修法见 §17.1。

### 15.3 一个错误写法（勿重复）

让 `VSends` 从 `Recvs` 派生（`loc / 2` 映射到 `nCblk`）：能跑完 200 步并打印
"Calculation Complete!"，但 10 个映射全部落在 `nCblk` 之外。**"能跑完"不等于
"正确"**，索引合法性要单独验证（做法见 `tests/block/comm_index`）。

## 16. MPI 的 Intp 交换：已修（2026-10-25）

### 16.1 复现与实测（修复前）

双 rank 死等或崩（§14）。独立探针双 rank 打印 `InitMPIIntpComm` 两侧枚举，把 §14 的
数字补全：`0→2` 发送 66（=264 个模板源）vs 接收 260；`1→2` 65 vs 260（字节数巧合
一致，集合完全不同）；`3→2` 65 vs **0**；`4→2` 64 vs **0**——除长度不符外，还有
"只有单侧列表"的块对。

### 16.2 语义决策（§14 那个问题的答案）

**插值模板在粗块边界之外不允许有源点**：粗源一律钳制到粗块的 full 范围（含 halo），
边界处退化为取边单元。与本地路径已接受的语义一致——单 rank 参考就是这个语义，MPI
必须与它一致。外扩方案（模板在边界处仍有完整 2×2 支撑）被否决：它要求本地路径也改回
外扩枚举并跨块取数，而"钳制"已由 `comm_index` 证明可测、可解释。

### 16.3 一个枚举定义，三种布局

`src/geometry/intp_stencil.h` 的 `intp::BuildStencil<D>()` 是"哪些粗单元参与 Intp"
的唯一官方定义，本地与 MPI、2D 与 3D 都从它出：

- 支撑域 = `intersection(细 full 块, 粗 base 块)`，按粗单元计数；
- 每个粗单元按 `getIntpWeight<D>()` 的行序展开 4（3D 8）个 stencil，每个读钳制后的
  2×2（2×2×2）粗邻域、写一个细单元；
- 钳制边界是 **full 块（含 halo）**。

接入 6 处调用点（2D/3D × 本地/发送/接收），只有三种布局：

| 调用点 | 布局 |
| --- | --- |
| `AddtoSharedIntpComm`（本地路径） | `[4 粗源, 1 细目标] × stencil` |
| `InitMPIIntpComm` 发送侧 | 每粗单元 4 stencil × 4 粗源 |
| `InitMPIIntpComm` 接收侧 | 每 stencil 1 细目标 |

收发两侧在**同一对 base 块**上调用同一函数，`send == recv × SrcNum` 由构造保证。
老的 `getExtBlock(2)`、`startC - 1`、`getCoasenedBlock` 枚举全部删除。护栏：
`mpiAverIntpSet`（接收 unpack）加 `flbcomm::checkCellIndex`；发送端索引由
`BuildStencil` 钳制生成。

### 16.4 验证

| 验证 | 结果 |
| --- | --- |
| `BuildStencil` vs 修前手写枚举（`amr_comm` 几何，逐位） | 4 块对 × 5120 项相等——本地索引不变 |
| `tests/block/comm_index`（本地 11 几何 + MPI Intp 静态检查） | 44 项全过 |
| `tests/block/amr_comm` 含 `intp-count` | **575 项全绿**（该路径修复前从未跑通） |
| 双 rank 恒等式 `send == recv*4` | 4 块对全部成立（含修前为 0 的 3→2、4→2） |

限制：`amr_comm` 只有 2D；3D 的 Intp 只有 `comm_index` 的静态检查，没有数值门禁。

### 16.5 不变式（给后续维护）

1. 任何对 `intp::BuildStencil` 的改动都是**数值变更**：本地单 rank 参考与 MPI 双 rank
   同时改变，`amr_comm` 无法区分"一起改对"与"一起改错"，需按 AGENTS.md §5 取
   per-configuration checksum。
2. 新增跨级通信路径必须复用 `intp::BuildStencil`，不得再手写枚举；`comm_index` 的
   MPI 检查按"recv == send × SrcNum + 索引在界内"审计每个块对。
3. 同类问题（Aver 的 `SharedComm` 长度不符）按同一路子修——已照此执行，见 §17。

## 17. Aver 收发统一 + 两个 CA 算例的并行（2026-10-25）

### 17.1 本地 Aver 长度不符（§15.2）的修复

`src/geometry/aver_stencil.h` 的
`aver::BuildAverStencil<D>(CBase, FBase, coarseOverlap, fineOverlap, ...)` 与 §16
同构：

- 支撑域 = `intersection(粗 FULL 块, 细 base 块)`，按粗单元计数；粗侧含朝向细块的
  overlap 环（交换写的就是这个环）；
- 每个粗单元的细源 = 粗化细帧（锚点 `FBase.min - 0.5*Fvox`，格距 `2*Fvox`）中该粗
  单元的 2×2（2×2×2）邻域，`loc*2 + off` 后**钳制到细化网格边界**（`aver_stencil.h:155`）；
- 三种布局（本地 `[4 细源,1 粗目标]×N`、MPI Sends、MPI Recvs）同一函数产出，
  `send == recv * SrcNum` 由构造保证。

接入 6 处：`AddtoSharedAverComm`（2D/3D 本地）与 `InitMPIAverComm` 收发（2D/3D），
旧的"粗化块 + 细化帧"两帧枚举（`getCoasenedBlock` + `getRefinedCellIdx`）删除。规整
几何（`amr_comm`）上新旧本地枚举逐位相等（4 对 320 项）。`cazsAref2d` 的病态几何在新
枚举下 20 个块对全部满足恒等式（`bad=0`），OMP 也能越过几何构建进入主循环——但
"跑完 50000 步"是**间歇**的（本机 16 线程 3/7，≤8 线程 0/6），原因见 §17.7。

> **更正（2026-10-28）**：上一版写"细侧止于 base"，不准确。支撑域确实止于细 base，
> 但邻域采样 `loc*2 + off` 被钳进细化网格 `nCmesh*2 - 1`（`aver_stencil.h:118,155`），
> 而该网格覆盖 base 加一格，所以**细源槽落到 base 之外（细 halo）是正常结果**：实测
> 每个粗块有 2–65 个细源槽在 halo。这不是缺陷，但任何"细源一定都在 base 内"的推理
> 都是错的。

### 17.2 overlap 不是级别规则

- `lv != 0 ? 2 : 1` 只出现在直接构造路径与 `Init(GeoHelper)`
  （`block_geometry2d.hh:124-131,176`）；helper 路径（本仓库全部用例）下所有块
  overlap = helper 的 `_Overlap` = 1。按级别规则传参会把 `amr_comm` 的 aver/intp
  搞挂（17028 越界），已回退。
- overlap 必须取**本块** `Block2D::getOverlap()`；Aver 与 Intp 的 MPI 分支两侧各传
  自己块的真实值。Intp 的 `BuildStencil` 因此是双 overlap 签名（fine/coarse 各一个）。
- 同一个"级别规则 vs 真实值"的错位在 §18.8.3 的 partial `Dir*` 索引上又出现一次，
  那次没有回退——它是个未修缺陷。

### 17.3 细化邻域钳制（17028 的根源）

Aver 的细化邻域 `loc*2 + off` 在支撑域贴边时越过细化网格（17028 = 第 130 行的根源），
已钳制到 `nCmesh*2 - 1`。对内部 stencil 是空操作（逐位对比探针确认规整几何不变）。

### 17.4 `cazsAref2d` MPI 的剩余问题（未修）

修复后 MPI 双 rank：越过旧死点与 truncate（step 1000 输出正常、Solid% 与 OMP 同量
级），但在输出步（`OutputStep=1000`）之后的 field 层 Aver/Intp 交换
（`runAverIntpPlan`）报 `MPI_ERR_TRUNCATE`。Aver/Intp 的 20 个块对收发计数已探针验证
全部满足恒等式；truncate 来自 count 过滤（`activeDepth`）下收发双侧激活子集与请求配对
的某一环，尚未定位。这是 MPI + AMR + 本算例的最后一个已知问题。

### 17.5 `cazsblock2d` 的 MPI 并行（顺带修复）

`main()` 加 `mpi().init`（同 §15.1），几何从直接构造
`BlockGeometry2D(Ni, Nj, Thread_Num, ...)`（无 rank 分配，MPI 下每 rank 块集为空 →
空跑）换成 Helper + `AdaptiveOptimization + LoadBalancing`。实测：OMP 2000 步正常；
MPI np=2 完整跑完 2000 步。已知差异：块缝处 CA 捕获序列不同导致 16/91204 格的 State
差异（Conc 同位差 0.19），属 AMR 块缝上 CA 算法的串行假设，非通信错误。

### 17.6 验证汇总

| 验证 | 结果 |
| --- | --- |
| `aver::BuildAverStencil` vs 旧本地枚举（规整几何，逐位） | 4 对 320 项相等 |
| `cazsAref2d` 几何 20 块对收发恒等式（探针，np=2） | bad=0 |
| `amr_comm` aver-count / intp-count（np=2 vs 单 rank） | 逐位一致 |
| `cazsAref2d` OMP 50000 步 | 间歇跑完：16 线程 3/7、≤8 线程 0/6（§17.7）；旧代码连几何都构建不出 |
| `cazsblock2d` OMP 2000 步 / MPI np=2 2000 步 | 均完整跑完（块缝 16 格差异已记录） |

限制：`cazsAref2d` MPI 的 truncate 未修（§17.4）；3D Aver/Intp 仍只有 `comm_index`
的静态检查，无数值门禁；`cazsAref2d` 的 OMP 运行只能证明"能启动"，不能证明数值——
细化后的间歇失败是既存缺陷（§17.7），且它不在任何测试里。

### 17.7 `cazsAref2d` 运行时细化的两个既存缺陷（未修）

§17.1 的"能跑"只到主循环；细化之后再走一段会间歇退出。2026-10-29 在 tip 与 `05c9adf`
上重跑，两个缺陷都在**合并基线 `ff01afd` 的同一份代码**里，与本分支无关
（`git diff 05c9adf HEAD -- src/` 只剩 `field_struct` 中 `#ifdef MPI_ENABLED` 内的删除，
`examples/` 无改动）。

- **16 线程，不确定**：`Thread_Num=16`、`TotalStep=50000` 下 tip 7 次跑完 3 次、
  `05c9adf` 14 次跑完 3 次。失败都在细化（第 1000 步）之后：第 1014 步
  `[BlockCA2d] Error ... deltaf: 1.2774`（`src/ca/zhu_stefanescu2d.hh:125`），或第 1649
  步 `Ceq > 1`；两个块同时在 stderr 报错、行文交错（`Apply_SimpleCapture` 是
  `#pragma omp parallel for` over `BlockZS`），同一二进制的两次运行落在不同分支——竞态。
  把 `RefineCheckStep` 设为 1e9（关掉动态细化、保留初始两级几何）后 3/3 全过：主循环与
  初始跨级通信干净，问题在"运行时细化 + 重初始化"。
- **≤8 线程，必失败且确定**：1/2/4 线程共 6 次全部在同一位置退出，`[ERROR] AABB<T, D>:
  min > max`，来自 `DynamicBlockLatticeHelper2D::PopFieldInit()`
  （`block_lattice.hh:2105`）——用**新**块号索引旧块列表：
  `for (iblock < BlockGeo.getBlockNum())` 之后取
  `BlockGeoHelper.getAllOldBasicBlock(iblock)`，探针实测越界那次 `n_old = 12`、
  `n_new = 22`，越界读到的 `BasicBlock` 再取 AABB 就 `exit(1)`。16 线程时两次细化的块数
  恰好相同（32/32）才绕开。

两条都不在任何测试里，`cazsAref2d` 因此不能当门禁，`aver-count`/`intp-count` 才是。

## 18. 同层级 partial 通信：只刷流入方向（未修）

`NormalCommunicate()`（`block_lattice.hh:1816`）对每个 halo 格只刷新
`getCommPopDir()`（`src/parallel/communicator.h:64`）给出的方向集 D；
`normalFullCommunicate()`（`:1835`）刷全部 q。两者只差 halo 的**未刷新槽 D̄**（全部 q
减去 D）。缺陷与 AMR 无关，`np=1` 即可复现，2D 与 3D 都有。

### 18.1 判据：full 是对的，partial 是错的

单块（`CreateBlocks(1,1)`，不存在任何 comm）是 ground truth：`Stream` + `Collide`
给出的就是正确值。跑 3 步后按**格心坐标**逐格比对（不能用 `int(px - min)` 取整，会
差一格）：`(40.5,1.5)` 单块 vs partial 差 6 个方向、vs full 差 0；`(40.5,2.5)` 同。
`full` 除第一行外与单块逐位相同，`partial` 处处差 6 个方向。⇒
`NormalFullCommunicate()` 是正确参考，缺陷在 partial。

**但缺陷不是"漏刷了内层要读的方向"。** 静态检查：2x2 / 3x3 / 2x1 / 1x2（120²，base
内缩 1）上，每个内层格经 `up = id - c_k` 所拉的 `(ghost, 方向)` 都落在某个 comm 的 D
集里，**0 违例**。而且没有真子集能按构造正确：D 是半空间集（2D D2Q9 面对 3 个、角对
5 个；3D D3Q19 面 5 / 棱 9 / 角 12）且 `opp(D) != D`，纯 bounce-back 的 ghost 需要
`opp(D) ⊆ D`，BGK 又把 q 个输入经 `rho/u` 混成 q 个输出——只有 `D` = 全部 q 才闭合。

### 18.2 量级取决于主循环顺序

2D D2Q9、FP64、一层 ghost、`overlap=1`、无 AMR、BC = 普通 bounce-back / 移动壁
（在 collide 内执行）、120²、按 base 格比较、ghost 由一次 full 交换初始化：

| 顺序（BC 位置） | 2x1 | 2x2 | 3x3 |
| --- | --- | --- | --- |
| `Stream → Collide → Comm`（`normal_comm_correctness`、`cavity2d`/`cavity3d` 的 hidden 路径） | 第 4 步首差：706 对，max 0.0060；第 20 步：1387 对，0.533 | 第 5 步：399 对，0.133；第 20 步：1387 对，0.533 | 未按对统计 |
| `Collide → Stream → Comm`（BC 在 collide 内） | 第 6 步：2 对，0.0167；第 50 步：3 对，0.133 | 均匀初值 **200 步 0 差异**；强梯度初值 100 步 0 | 40 步 0（梯度初值 20 步 0） |
| `Collide → Comm → Stream` | 第 3 步：706 对 | — | — |

"强梯度初值"指把初始 pop 乘 `1 + 0.02sin(0.2x) + 0.02cos(0.13y)`（全局坐标），第一个
顺序下这会把分叉提前到第 3 步。`1x1` 没有界面，两条路径恒等。
`cazsAref2d` / `openboundary2d` 的真实结构是 `Collide → Stream → BC.Apply → Comm`，
6x6 分解、120² 下 100 / 300 / 1000 步的内层最大差为 0.0131 / 0.0335 / 0.1526（近似
线性增长），同一配置下 full 与单块逐位相同。

### 18.3 被否决的子集

2x2、100 步，从"全部 q"里只丢一个 pop、其余 8 个照常通信：丢 1 `(1,0)` 内层最大差
3.2，丢 5/6/8 约 0.4，丢 7 `(1,-1)` 6.9e12。按格在 overlap 环上的位置分类同样无效：
2D 只把角格刷全 q 是 1419→1411（几乎不动），只把边格刷全 q 是 1419→7，全部刷全 q
才是 0；3D 只补角+棱 10030→9363，只补面 →677，全部 0。⇒ 缺陷主体在长条 comm（方向集
只覆盖 3/9 或 5/19 的那一类），"格在环上的位置"与"方向集是否完整"恰好错位。

原记录里"丢静止分量 q0 得到 0 差异，所以 q0 可以省"这条**降级为未解释**：q0 不参与
`Stream()` 的旋转，但 BGK 的 `rho` 求和包含它，与 §18.1 的闭合判据冲突；更可能是该
配置的对称性/早期时刻伪象。**不要**当作省带宽的依据。

### 18.4 守护测试

`tests/block/normal_comm_correctness` 比较同一分解下 `NormalCommunicate()` 与
`NormalFullCommunicate()` 的内层校验和。它**默认只报告、不失败**，`--strict` 才是通过
条件（否则 `make test` 会长期红）；AGENTS.md §10 把 `--strict` 记作这个已知缺口的验收
条件。两条局限：`normal_comm_correctness` 只跑单进程，`tests/feature/hidden_comm` 只
证明 hidden 与 plain 一致（两者错得一样），所以 **MPI 侧的 partial vs full 没有证据**。

### 18.5 结论的适用范围

- 对 `Stream → Collide → Comm`（hidden 路径）：**刷全 q 是唯一被证明正确的方案**。
  hidden + `CommMode::Full` 与 plain + full 逐位一致：3x3 120²、200 步、含 ghost 环的
  全部格，np=1 与 np=2 都 `maxabs = 0`；两级 AMR 几何 20 步、np=2/4 皆 `ndiff=0`。
  `tests/feature/hidden_comm` 已覆盖四种模式（`checks: 140, failures: 0`）。
- 对 `Collide → Stream → Comm`：实测 partial 在块缝上**逐位一致**（§18.8.2），差异只在
  域边界带。⇒ 不能说"只有刷全 q 才正确"；这两种顺序为何不同、最终取哪种语义，见
  `docs/PARTIAL_COMM_PLAN.md`。
- 把 hidden 步改成 full 的代价（np=2、单节点共享内存、`benchmarks/hidden_comm/2d`
  `-D_HIDDEN_PROFILE`、3–5 次取中位数）：2D 120²/10×10 344.7 → 363.2 µs/step
  （+5.4%，载荷 31.6 → 88.3 kB，×2.80）；2D 240²/5×5 1147 → 1272 µs（+10.9%，
  按阶段计时只 +3.2%；41.6 → 124.7 kB，×3.00）；3D 48³/4×4×4 20.6 → 28.2 ms
  （+37.3%，411 kB → 1.33 MB，×3.23）；np=1（零消息）752.0 → 770.2 µs（+2.4%，纯
  拆趟 + 拷贝）。暴露的等待只占约 1/4（`waitall` 12.1 → 17.0 µs @2D，1189 → 1685 µs
  @3D），其余是打包/解包/共享内存拷贝。

### 18.6 影响范围

| 示例 | 调用点 | 受影响 |
| --- | --- | --- |
| `cazsAref2d` | `NSLattice.Communicate(...)` @ `cazsArefblock2d.cpp:398,406` | 是 |
| `openboundary2d` | `NSLattice.Communicate(...)` @ `openbd2d.cpp:189` | 是（`thread_num=4` → 4 块） |
| `cavity2d` | hidden @ `cavity2d.cpp:253`，输出步 `:266` 与末次 checkpoint `:284` 用 full | 是（hidden 建在 partial 上） |
| `cavity3d` | hidden @ `cavity3d.cpp:257`，输出步 `:270` 与末次 checkpoint `:288` 用 full | **是**（更正，见 §18.8.5） |
| `couette2d` | `NormalFullCommunicate()` @ `couette2d.cpp:215` | 否（full） |
| `cavref2d` | `FullCommunicate(...)` @ `cavref2d.cpp:228` | 否（full） |
| `cazsblock2d` | field 路径 `getField<POP>().Communicate(...)` @ `cazsblock2d.cpp:424` | 否（复制全部 `array_dim`） |

### 18.7 尚未解释的两处残差

- `1xN` / `Nx1` 分解：2x1 / 1x2 / 4x1 有 2–8 个格从第 5–10 步开始偏离，到第 20 步
  约 0.0012 → 0.017（近似线性），位置在**域边界**格（如 loc `(3,1)` / `(58,1)`），
  不在块缝上。§18.2 第一个顺序下差异集中在贴域边界的 2 格带（那是 bounce-back 墙，
  pop 每步被 BC 覆写）。
- `(40.5,0.5)` 那一行（贴域边界、四个块交角）连 `NormalFullCommunicate()` 都与单块
  差 3 个方向。与上一条同域。

两条都建议单独立项，不要并进 partial 的修复。

## 18.8 本次复核（2026-10-28）

本节记录 2026-10-28 的复核：测得的量级在 §18.2，"每个真子集都失败"的实测在 §18.3
（README.md 的 §18.8 引用指到这里），机制解释与 AMR/hidden 路径的新发现如下。

### 18.8.1 顺序一（`Stream → Collide → Comm`）为什么漏

`ghost-in-D = 0`：每一步、每个被刷新的方向，两次运行的值**逐位相同**——partial 刷对
了它刷的那几个。未刷新槽从第 2 步开始不同（715 个槽），内层从第 4 步开始不同（706 /
15128 个 pop 槽）。第一个漏点：内层 `(1,2)` 拉环上的 `(0,3)`，`upInD = 0`——`(0,3)`
是本块**自己的外边界**，没有任何 comm 写它；`Stream()` 是整块循环数组旋转
（`block_lattice.hh:125`），把缝上这一圈的 D̄ 带到块的对侧。

⇒ 泄漏路径不是"某个方向没人刷"：ghost 参与碰撞（`ApplyCellDynamics` 的
`voxNum = getVoxNum()` 含 overlap 环，BGK 把 q 个输入经 `rho/u` 混成 q 个输出），它
D̄ 的那些**输出**经旋转沿环走，并由循环数组回绕到块的对侧；实测的第一处入口是块外边界
那圈**没有任何 comm 写**的环。所以"内层只拉 3 个方向"（静态检查 0 违例）并不足以让
partial 正确。

### 18.8.2 顺序二（`Collide → Stream → Comm`）为什么在缝上看起来精确

2x2、5 步：缝上 ghost 的 9 个槽里有 8–9 个等于邻居源格的对应槽，尽管只写了 3 个
（第 9 个差在末位）。原因很朴素：缝上的 ghost 与邻居的 base 格是**同一个物理格**，这
对格子自我同步，comm 只是把本来就对的值再写一遍。这是观察，不是定理——不能据此推出
"partial 在顺序二下正确"。

### 18.8.3 AMR 几何上 partial 的 `Dir*` 索引越界（未修）

加密几何上，partial 的 `DirSends` / `DirRecvs` 索引建在 helper 的
`overlap = (level != 0) ? 2 : 1` 帧里（`block_geometry2d.hh:586`，同文件 `:131`、
`:186`、`:985` 同一规则），而运行块用 `overlap = _overlap = helper.getOverlap()` = 1
（`block_geometry2d.hh:120-133`，`useHelperOlap = true`）。**该缺陷在合并基线
`ff01afd` 上逐配置相同，不是本分支引入的**：两棵树的构造路径逐行相同，同一探针对照。

`comm_index` 的 8 个几何、np=4 下的实测（计数随几何变化）：

| 配置 | send ≥ N | recv ≥ N | 打包格在环外 |
| --- | --- | --- | --- |
| lv2 inset | 39 | 70 | 148 |
| lv2 at corner | 6 | 6 | 55 |
| lv3 inset | 41 | 69 | 145 |
| uniform / ring refined | 0 | 0 | 0 |

- 越界索引由 `packNormalSend`（`block_lattice.hh:215`）读、`unpackNormalRecv`（`:231`）写；
- 打包格不在 `_collideFirst` 里，即**先打包、后碰撞**，发出去的是碰撞前的值；
- 同一几何上 `MPIComm` 的计数为 0——那条路径不受影响。

（早先记录的 `55 发 / 102 收 / 283 格` 来自一个未入库、几何未注明的探针，已无法复现；
上表取代它。）

用 `useHelperOlap = false` 重建运行几何后两侧集合一致，原因由此钉死在上面的 overlap
帧错位上。这与 §14（Intp 收发布局）和 §15.2（Aver 收发长度）是同一类错误的第三次
出现：两侧不在同一个帧里枚举同一个集合。

### 18.8.4 hidden 路径的三个边界

- `ApplyCellDynamicsWithHiddenComm` 只有一个重载（`block_lattice.h:502`），没有
  `count` / level 过滤参数，**子循环的 AMR 步不能用它**：对 level 过滤的 plain 路径
  实测第 1 步就 `ndiff = 116901, maxdiff = 0.0667`。
- 非 MPI 构建下 hidden 步不做任何 halo 交换，`block_lattice.hh:1553-1557` 直接退回
  `ApplyCellDynamics`。写单进程对比时要知道这一点。
- `_VOX_ENABLED` 下两个半趟都会错：它们用裸 `id` 和 `flagarr[id]`，而
  `ApplyCellDynamics` 用的是 `map[id]` / `getVoxNum()`（`block_lattice.hh:133-150`）。

### 18.8.5 两处更正

- `block_lattice.hh:73` 的注释说 `getPrevious()` 读邻居格。它读的是本格 stream 前的
  值（`CyclicArray::getPrevious`，`field.h:716-726`），是**自读**。这不影响 §18.8.1 的
  结论，但不要把 BC 里的 `getPrevious()` 当成"读 ghost"的来源。
- 本文上一版的影响范围表（以及 README.md:248-250）把 `cavity3d` 记为不受影响，错：
  `cavity3d.cpp:257` 每步调 `ApplyCellDynamicsWithHiddenComm<NSTask>`（默认 Partial），
  只有输出步（`:270`）和末次 checkpoint（`:288`）用 `NormalFullCommunicate()`。
  README 那两行待改。
