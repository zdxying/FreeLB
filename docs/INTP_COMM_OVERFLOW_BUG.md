# 通信的已知缺陷（Intp 越界、MPI 收发布局、cazsAref2d 启动、同层 partial 漏刷）

状态：本地 Intp 越界**已修**（§13）；MPI 的 Intp 收发布局**已修**（§16，
`intp::BuildStencil`）；本地 Aver 收发长度**已修**（§17，`aver::BuildAverStencil`，
`cazsAref2d` OMP 全程跑通）；MPI Aver 已过验证（`amr_comm` 575 项含双 rank
逐位一致），`cazsAref2d` MPI 尚有输出步后的 truncate 待查（§17.4）；
同层级 partial 通信漏刷 halo**未修**（§18，根因未定位）｜更新：2026-10-27

> 本文记录跨级（粗↔细）通信里发现的一组缺陷：现象、复现、根因、实测证据、
> 影响范围，以及已修/未修的边界。读之前先看 §0.0 的结论表。
>
> 已修部分有测试守护；未修部分都需要先定语义（见 §15.4），属于设计判断
> 而非补丁。§18 是同层（非跨级）路径的缺陷，因为属于同一套 `SharedComm`
> 枚举，一并记在这里。

## 0.0 结论一览

| 缺陷 | 范围 | 状态 | 守护 |
| --- | --- | --- | --- |
| Intp 索引越界（本地） | 2D/3D 几何 | **已修** | `tests/block/comm_index`（103 万对 stencil） |
| `cavref2d` 堆破坏 | 本地 Intp | **已修** | 同上；`amr_comm` 回归 575 项 |
| MPI Intp 收发布局不一致 | MPI 路径 | **已修** | `amr_comm` `intp-count`（单/双 rank 逐位一致）；`comm_index` 静态检查 |
| `cazsAref2d` 未 init MPI | 示例 | **已修** | 无自动测试 |
| `cazsAref2d` Aver 长度不符 | 示例 + `SharedComm` | **本地已修**（§17） | `amr_comm` aver-count；`cazsAref2d` OMP 全程 |
| `cazsblock2d` 未 init MPI | 示例 | **已修**（§17.5） | 无自动测试 |
| `cazsAref2d` MPI 输出步后 truncate | MPI 路径 | 未修（§17.4） | 无 |
| 同层 partial 通信漏刷 halo | 2D/3D 几何，单 rank 可复现 | 未修（§18，根因未定位） | `tests/block/normal_comm_correctness`（默认只报告） |

## 0. 一句话（指 §11 之前记录的原始缺陷，现已修复）

`AddtoSharedIntpComm()` 构造粗→细插值模板时无条件地在**细块索引**上 +1
（`Fid + 1`、`Fid + block.getNx()`），当粗块与细块的交集贴着细块上边界时，这个 +1
落到块外；`popIntpCommunicate()` 不加检查地按该索引写 `CellPop[k]`，于是越界写堆。

## 1. 现象

`examples/cavref2d` 跑完主循环、打印 "Calculation Complete!"，然后在 `main` 返回时
段错误。gdb 落在 `~_Tuple_impl<...BlockFieldManager...>`——即析构时堆已损坏。

之前看起来像"退出时才崩的小问题"，实际是每步都在破坏内存。

## 2. 复现

```bash
cd examples/cavref2d
# 临时把 cavityref2d.ini 的 TotalStep 改小、thread_num 改 1
g++ -std=c++17 -O1 -g -fsanitize=address -fopenmp \
    -DFLOAT_TYPE=double -D_UNROLLFOR -I ../../src/ -I ../../generated \
    -o /tmp/cavref_asan cavref2d.cpp && /tmp/cavref_asan
```

`-O2` 不带 ASan 时表现为"算完再崩"；带 ASan 时第一次 `FullCommunicate` 就报。

## 3. ASan 输出

```
ERROR: AddressSanitizer: heap-buffer-overflow
WRITE of size 8 at 0x... thread T0
0x... is located 160 bytes after 21472-byte region
    #0 popIntpCommunicate<2u>          src/data_struct/block_lattice.hh:2160
    #1 intpCommunicate                 src/data_struct/block_lattice.hh:2123
    #2 InterpolateCommunicate          src/data_struct/block_lattice.hh:1905
    #3 GOMP_parallel
    #4 InterpolateCommunicate          src/data_struct/block_lattice.hh:1901
    #5 FullCommunicate                 src/data_struct/block_lattice.hh:1940
    #6 main                            examples/cavref2d/cavref2d.cpp:228
```

分配栈落在 `CyclicArray<double>::operator=`（`src/data_struct/field.h:611`），
即 POP 的旋转缓冲——被写穿的是另一块 block 的分布函数。

## 4. 插桩得到的量化结果

在 `popIntpCommunicate` 里对 `comm.SendRecvCells[i+RecvOffset]` 做一次
`>= BLat.getN()` 检查后计数（插桩在 `/tmp` 的源码副本上，未进仓库）：

每个 `popIntpCommunicate<D>` 入口前比一次 `comm.SendRecvCells[i+RecvOffset] >= BLat.getN()`：

| 项 | 值 |
| --- | --- |
| 每步越界写次数 | **80**（`D=2` 40 次 + `D=3` 40 次） |
| 总步数（tol 收敛） | 100 |
| 整轮运行越界写总数 | **8000** |
| 涉及块对 | 全部来自 `self = block 0 → nbr = block 2` |
| 越界 `id` 范围 | `2705 … 2784` 每步一组；`2705 = 22*122 + 21`（第 22 行） |
| 目标块规模 | `N = 2684`（`nx = 122`, `ny = 22`） |

逐帧打印的形态（`thread_num = 1`）：

```
[OOBSTEP] count=0  total=0    thisStep=0   D0..3=0,0,0,0
[OOBSTEP] count=1  total=80   thisStep=80  D0..3=0,0,40,40
[OOBSTEP] count=2  total=160  thisStep=80  D0..3=0,0,80,80
...
[OOBSTEP] count=99 total=7920 thisStep=80  D0..3=0,0,3960,3960
```

`D=0/1` 从不越界，只有需要"+1 行"的那两个模板会。

## 5. 触发该块的几何

```
self  (细块, level 1, overlap 1)
      min = (-1, -1)   max = (121, 21)      nx = 122  ny = 22  N = 2684
      base min = (0, 0)     max = (120, 20)
nbr   (粗块, level 0)
      min = (18, 18)   max = (102, 102)     nx = 42   ny = 42  N = 1764
      base min = (20, 20)   max = (100, 100)
intersection(self, nbr.base) = (20, 20) – (100, 21)
      CNx = 40   CNy = 1
      startC = (0, 0)        （粗块索引）
      startF = (21, 21)      （细块索引）
```

细块只有 22 行（0..21），而 `startFy = 21`。细块 base 的 y 上界是 20，
**self 的第 21 行是 halo**。于是：

- 主写目标 `Fid` = 第 21 行 → 合法但落在 halo；
- 插值模板的第二个细单元 `Fid_ = Fid + block.getNx()` = 第 22 行 → **越界**。

`2705 = 22 * 122 + 21`：第 22 行、第 21 列。逐项对一下：

| | 行号 | 是否合法（0..21） |
| --- | --- | --- |
| 主写目标 `Fid`（`iy=0`） | 21 | 合法，但落在 halo 行 |
| `+x` 模板 `Fid + 1` | 21 | 合法 |
| `+y` 模板 `Fid_ = Fid + nx` | **22** | **越界** |
| `+x+y` 模板 `Fid_ + 1` | **22** | **越界** |

`CNy = 1`，所以 `iy` 只取 0，`Fid_` 的行号就是 `startFy + 1 = 22`。
越界只来自"+1 行"的两个模板，与实测 `D=2/3 各 40 次、D=0/1 为 0` 完全一致。

## 6. 根因

`src/geometry/block_geometry2d.hh` 的 `AddtoSharedIntpComm()`（3D 版
`src/geometry/block_geometry3d.hh:1179` 同构）：

```cpp
std::size_t Fid  = (iy * 2 + startFy) * block.getNx() + ix * 2 + startFx;
std::size_t Fid_ = Fid + block.getNx();   // <- 无条件向 +y 走一行细单元
// 四组：{Cid0..3, Fid}, {Cid0..3 +1, Fid+1},
//       {Cid0_..3_, Fid_}, {Cid0_..3_ +1, Fid_+1}
```

两个方向的 +1 都没有和块的实际上界比对：

- 粗侧 `Cid*` 依赖 `nblock` 的 self block，粗块 ample 不越界；
- 细侧 `Fid` / `Fid_` 只按 `startFy + 2*CNy` 推算，而这个上界在
  "细块 base 被裁剪、且交集落在细块最后一行"时恰好等于 `ny`。

判定只差一个：`maxFidRow_ = (CNy-1)*2 + startFy + 1` 与 `ny-1` 比。三个独立算例：

| 算例 | `self` | `nx`/`ny` | `CNy` | `startFy` | `maxFidRow` | `maxFidRow_` | `ny-1` |
| --- | --- | --- | --- | --- | --- | --- | --- |
| `cavref2d` | block 0 | 122 / 22 | 1 | 21 | 21 | **22** | 21 |
| `amr_comm` 新测试 | block 2 | 130 / 130 | 65 | 1 | 129 | **130** | 129 |
| `refblock` 几何 | block 2 | 122 / 122 | ? | ? | — | **N** | 121 |

三处都是"恰好超出 1 个元素"，形态一致，说明不是某个算例的特例。

`popIntpCommunicate()` 只是**消费**这个非法索引：

```cpp
// src/data_struct/block_lattice.hh:2154-2161
std::array<T*, LatSet::q> CellPop =
  BLat.template getField<POP<T, LatSet::q>>().getArray(comm.SendRecvCells[i+RecvOffset]);
for (unsigned int k = 0; k < LatSet::q; ++k) {
  ...
  *(CellPop[k]) = RefineConverter<T>::getPopF(averpop, feq[k], OmegaC);   // line 2160
}
```

所以**修在构造侧**（不再生成越界索引）还是**修在消费侧**（检查并跳过），
两者语义不同：前者改变插值的近似方式，后者只是丢弃越界的那一组。

## 7. 影响范围

- `examples/cavref2d`：每次运行 8000 次越界写，结果不可信。
- 触发条件是"细块 base 被域边界裁剪，且与粗邻居的交集只有一层"。
  `cavref2d` 的 `innercavity` 让外围块加密，正是这种形状。
- `examples/cazsAref2d`：跑不到这里就退出了（见 §9），未知是否同样触发。
- 3D 版 `AddtoSharedIntpComm` 结构相同，同样是"三个方向各 +1"，理论上同一类问题；
  **未实测**。
- MPI 路径（`InitMPIIntpComm`）走的是 `Cblock.getCellIdx` / `getRefinedCellIdx`，
  构造方式不同，**未确认**是否有同样问题。
- `AllComm.IntpComm` 与 `Comms` 用同一函数构造，同样受影响。

## 8. 为什么之前没暴露

- `cavref2d` 的崩溃发生在退出阶段，很容易被当成析构顺序问题；
- 越界写落在相邻块已分配的堆内存里，不会立刻 segfault，只是悄悄改坏别人的 POP；
- 现有测试没有一条覆盖 AMR 的 Intp 通信：
  `grep -rn "InterpolateCommunicate\|mpiIntp" tests/` 为空。

## 9. 相关但独立的问题

`examples/cazsAref2d` 在 `-DMPI_ENABLED` 下编译失败，原因是
`src/lbm/unit_converter.h:413` 在返回 `double` 的 `ConcConverter::getLatticeRho` 里
用了 `MPI_RANK(0)`（宏展开为裸 `return;`）。同文件 282 行的 `TempConverter` 已是正确写法
`IF_MPI_RANK(0) { ... }`。这是**编译期**缺陷，1 行可修。

需要特别说明：修好编译之后该示例仍然跑不起来——
`mpirun -np 1/2` 都在 `BlockGeometryHelper2D::LoadBalancing` 段错误，纯 CPU 构建（未改
`src/`）则在 `LoadBalancing` 之后报 `[SharedComm]: recvs and sends size not match`
（`src/parallel/communicator.h:478`）并 `exit(-1)`。git 历史 `c654e12`（2024-11）自己
记着 "known issue: communication with different refinement levels does not work
properly"。这条与本 bug 是两件事，不要混在一起。

## 10. 待决定

1. 修在构造侧还是消费侧（见 §6 末尾）；
2. 修不修 3D 版；
3. MPI 路径要不要一起核查；
4. 修完之后 `cavref2d` 的基线要重新取——现在的输出是在越界写之上算出来的。

按 `AGENTS.md` §13.4，「改数值结果」需作者先定，所以以上都挂起。

## 11. 当前状态：已加防护，未修根因

按"不改数值"的约束，先做了**消费侧防护**：

- `src/parallel/comm_plan.h` 新增 `flbcomm::checkCellIndex()`，越界时打印块号、
  块大小、邻居块号并以 `exit(1)` 终止，不静默跳过（跳过会把真 bug 藏起来）。
- 调用点 10 处：`block_lattice.hh` 的 `averCommunicate`、`popIntpCommunicate`；
  `field_struct.hh` 的 `Aver/AllAver/Intp/AllIntp` 各自的 `(count)` 与非 count 版本。

效果：

- 加防护的那个提交上，`tests/run_tests.sh --no-cuda` 仍是 **15 PASS / 0 FAIL /
  2 SKIP** —— 现有用例没有一个走到越界分支（`refblock` 的几何虽然会生成越界索引，
  但它从不调用 Intp）。`amr_comm` 合入后基准变为 16 PASS / 2 SKIP（含 CUDA 时
  18 PASS）。
- 新建的 `tests/block/amr_comm` 里，`normal/full/all/field-count` 和 `aver-count`
  共 19 个组合全部与单 rank 参考逐位一致；`intp-count` 则被防护抓到并报错：
  `cell index 16900 is outside block 2 (N = 16900), neighbour block 1`。
  这既是防护生效的证据，也说明 **`intp-count` 在根因修掉之前无法加入通过集**。

还没做的：修 `AddtoSharedIntpComm` 本身。它会改变 `cavref2d` 等的数值，
按 `AGENTS.md` §13.4 需要作者决定（见 §10）。

补记（同一分支后续两个提交之后）：

- `cavref2d` 现在**跑不完第一步**——它在第一次 `FullCommunicate(count)` 就撞上
  `checkCellIndex` 并 `exit(1)`，不再"算完再崩"。这是预期行为：与其在退出时
  崩溃，不如在越界的那一刻停下。副作用是它不能再当端到端门禁，验证改由
  `tests/block/amr_comm` 承担。
- `intp-count` 在 `amr_comm` 里仍然是红的（同一个越界），所以没有加入通过集。
  修掉几何之后把它加回去。

## 12. 范围界定：只有 Intp，只在不同粗细之间

用独立探针扫了 8 个 2D 几何与 3 个 3D 几何的**全部**通信列表，逐项比对索引
与其所属块的 `N`（`scan2.cpp` / `scan3d.cpp`，未进仓库）：

| 通信 | 2D | 3D |
| --- | --- | --- |
| 同层级 `Comm.Comms`（含 corner comm） | 0 越界 | 未测（同构） |
| `AverComm`（跨级，细→粗） | 0 越界 | 0 越界 |
| `IntpComm`（跨级，粗→细） | **有越界** | **有越界** |

代表性样本（每类列表记为 `[对数: 源侧越界/目的侧越界]`）：

```
2D lv1 island, inset      intp[524:src66/dst69]
2D lv2, at corner         intp[912:src0/dst235]
2D lv3, inset             intp[396:src103/dst2]
3D lv2 inset              intp[201248:src16900/dst17554]
3D lv2 corner             intp[158384:src0/dst27466]
```

为什么是这个形状：

- **同层级**走 `getCellIdx` + `ExcludeCornerIdx`，两侧同一套 AABB 取交，边界
  由几何保证；**Aver** 走 `getCellIdx` + `getRefinedCellIdx`，同样如此。
  （注意：这一句只说明"索引不会越界"。"取交"本身在每个方向少算最后一格，
  导致同层通信漏掉边界格——那是另一个缺陷，见 §18。）
- 只有 **Intp** 绕开几何库手工算索引（`AddtoSharedIntpComm`），为凑够 4/8 个
  插值源点而**无条件**做 `+1`。两条失效条件必须同时成立：细块 base 被域边界
  裁剪，且交集落在细块最后一行/列——此时 `+1` 恰好落到 `ny`/`nx`，越界一个元素。
  这也解释了 inset 配置源侧、目的侧都中招，而 corner 配置只有目的侧中招。

> 排查提示：探针里必须用 `geo.getBlock(findBlockIndex(id))` 而不是
> `geo.getBlock(id)`。后者按容器下标取块，block 顺序与 id 不一致时会报假阳性
> （我第一版就踩了这个坑，同层级一度被误判为越界）。

修复计划见 §13。**本文先只给范围与方案，不动代码。**

## 13. 修复计划

目标：**消除越界索引，同时不改动任何本来合法的索引。** 后者是硬约束——改动
合法索引会改变数值，而现在的数值建立在"会写坏堆"之上；应先修 bug、拿到干净
基线，再讨论数值。

### 13.1 改法

`AddtoSharedIntpComm` 的意图是：对交集里每个粗单元，在细块上取 2×2（3D 2×2×2）
邻域，产出 4（3D 8）个模板，每个 = 4（3D 8）个粗源 + 1 个细目的单元。它算

```cpp
Fid  = (iy*2 + startFy) * nx + ix*2 + startFx;
Fid_ = Fid + nx;                       // +y；3D 还有 +z 及组合
```

`iy*2 + startFy` 可以等于 `ny-1`，于是 `+nx` 越过块尾。

**改法**：给"细单元坐标"加一层钳制——越界时替换为块内同一行/列的最后一个
单元，而不是越界地址。语义是"该模板在边界处退化为取边单元"，与 `Aver` 在粗块
边界用 `getExtBlock` 取 halo 同源。

**为什么不在消费侧跳过**：`checkCellIndex()` 已经做到"报告而不静默"。若跳过，
`popIntpCommunicate` 会少写一个细单元——那是真正的数值改变，且无法与"几何本来
就不要求这个单元"区分。修在构造侧可以解释、可以测。

### 13.2 步骤

| Phase | 内容 | 门禁 |
| --- | --- | --- |
| R1 | 探针入库：`tests/block/comm_index`，8 个 2D + 3 个 3D 配置，`CHECK_EQ(badSrc,0)` / `CHECK_EQ(badDst,0)` | 修复前 FAIL（记录越界数），证明测试确实覆盖 |
| R2 | 修 2D `AddtoSharedIntpComm`：四个 `Fid*` 过钳制 | `comm_index` + `amr_comm` PASS |
| R3 | 修 3D 同函数：八个 `Fid*`（`+x/+y/+z` 及全部组合） | 同上；3D 三种配置都要覆盖 |
| R4 | `amr_comm` 把 `intp-count` 加回 `modes[]`，删掉排除说明 | 475 → 575 项全绿（实际） |
| R5 | `cavref2d` 取新基线（能跑完、不崩溃、末帧稳定） | 新旧 sha256 都记录，说明必然不同 |

门禁最后要跑 `bash tests/run_tests.sh`：预期 **19 PASS / 0 FAIL / 0 SKIP**
（`comm_index` 使计数再 +1，`AGENTS.md` §10 同步更新）。

### 13.3 风险

| 风险 | 处置 |
| --- | --- |
| 钳制误改本来合法的索引 | 只在超界时替换；`comm_index` 里加一条：修前修后的"合法索引集合"必须逐项相同 |
| 3D 漏掉某个 `+z` 组合 | 3D 走 `comm_index` 的三种配置；但 **`amr_comm` 只有 2D，3D 的 Intp 仍无数值门禁**，报告里要写明 |
| `cavref2d` 数值改变 | 预期如此：从"写坏堆"变成"正确插值"，不算回归；两组 sha256 都留档 |
| `checkCellIndex` 变成死代码 | 保留，作为几何侧再次回归的护栏 |

### 13.4 不做

- 不把 Intp 迁到 `CommPlan`。
- 不动 `Aver`（探针证明安全）。
- 不改 `checkCellIndex` 的"报告 + `exit(1)`"行为。
- 不修 `cazsAref2d` 的 `LoadBalancing` 崩溃（独立问题，见 §9）。

## 14. MPI 的 Intp 交换：收发两侧对不上（已修，见 §16；本节为历史记录）

§13 的索引钳制已经完成（提交 `[fix] geometry: keep the Intp stencil inside
its block`），`tests/block/comm_index` 覆盖 2D/3D 共 11 个几何、约 103 万对
stencil，本地路径不再产生越界索引。**但 MPI 的 Intp 交换仍然不工作**，这是
第二个、独立的缺陷，性质不同。**（本节为历史记录，修复见 §16。）**

### 14.1 症状

把 `intp-count` 加回 `tests/block/amr_comm` 跑双 rank，单 rank 通过、双 rank 崩：

```
==...==ERROR: AddressSanitizer: heap-buffer-overflow
WRITE of size 19008 ... 0 bytes after 18720-byte region
    #12 BlockLattice::mpiAverIntpSet        block_lattice.hh:654
    #13 BlockLatticeManager::MPIInterpolateCommunicate  block_lattice.hh:1293
```

### 14.2 实测数字

2D、64×64、16 格块、中央 2 级加密、2 rank、5 块：

| 角色 | 块对 | `Cells.size()` | 缓冲区字节 | `Cells` 元素含义 |
| --- | --- | --- | --- | --- |
| SEND | 0 → 2 | 1056 | 2376 | 由一个粗单元展开的 4 个粗源（264 个粗单元） |
| SEND | 1 → 2 | 1040 | 2340 | 260 个粗单元 |
| SEND | 3 → 2 | 1040 | 2340 | 260 个粗单元 |
| SEND | 4 → 2 | 1024 | 2304 | 256 个粗单元 |
| RECV | 2 ← 0 | 260 | 2340 | 每个元素一个**细**单元 |
| RECV | 2 ← 1 | 256 | 2304 | 每个元素一个**细**单元 |

发送缓冲按 `Cells.size() / (2^Dim) * q` 分配，接收缓冲按 `Cells.size() * q`，
而两侧 `Cells` 的元素含义不同（粗 vs 细），所以尺寸对不上。

只有 `0 → 2` 这对长度不符（发送 2376、接收 2340，差 36 字节）；其余三对
（`1 → 2`、`3 → 2`、`4 → 2`）发送与接收恰好都是 2340/2340、2340/2304、2304/0，
看起来一致纯属巧合（两端元素含义不同却凑出相同字节数）。只要有一对不符，
MPI 就会报长度错误，所以实际表现是整轮失败。

### 14.3 根因：两侧枚举的不是同一个粗单元集合

| | 代码位置 | 交集 | 本算例所得粗单元数 |
| --- | --- | --- | --- |
| 接收端 | `InitMPIIntpComm`，`Cblock.getCellIdx(block, nbaseblock, VRecvs)` | 细块 self ∩ 粗块 base，映射到细块的**粗化坐标系** | **65** |
| 发送端 | 同函数，`getIntersection(baseblock, nbaseblock.getExtBlock(2))` | 细块 base ∩ 粗块**外扩 2 层** | **66** |

`ext2` 的外扩是为了让 `-1` 偏移的插值模板在粗块外侧还有源点；接收端用的却
是不外扩的交集。**两侧对"哪些粗单元参与插值"的定义不一致**，所以消息长度天然
对不上。

### 14.4 试过的三种对齐写法（都失败，别重复）

| 尝试 | 结果 |
| --- | --- |
| 去掉发送端 `startC - 1` 的偏移 | 仍是 264/66 vs 260/65，差值不变 |
| 发送端用 `nbaseblock` 代替 `getExtBlock(2)` | 发送端变 **0** |
| 发送端改用接收端的 `Cblock.getCellIdx(block, nbaseblock, ...)` | 部分块变 0，部分变 128（应为 65） |

第三种失败得最说明问题：即使换成"同一个交集表达式"，两侧的坐标所属块不同
（接收端的 `VRecvs` 在细块的粗化帧里，发送端的 `Cid0` 在细块自己的帧里，
两者尺度差 2 倍），不是换个参数就能对齐。

### 14.5 为什么判断是"设计问题"而不是"再改几行"

要决定哪一侧对，得先回答一个语义问题：**插值模板在粗块边界之外，是否允许、
是否应该有源点？**

- 若允许（要让模板在边界处仍有完整的 2×2 支撑），发送端得多发一圈，接收端也
  必须按同样的外扩收集——两侧一起改。
- 若不允许（边界处退化为取边单元，与 §13 的钳制一致），发送端不应外扩——但
  那样 `-1` 偏移的模板在粗块最小角上会取到粗块外的索引。

这个问题在本地路径里被 §13 的钳制**掩盖**了（钳制后总是取块内边单元），所以
本地能跑、MPI 不能。选哪条路会改变数值，需要作者定。

### 14.6 当前处置（已过时，见 §16）

- ~~`tests/block/amr_comm` 的 `intp-count` 保持排除~~ 已加入通过集（§16.4）。
- `checkCellIndex()` 现在覆盖本地与 MPI 的接收 unpack 两处。
- 这条路径此前从未被任何算例实际使用，`amr_comm` 的 `intp-count` 是
  第一个真实消费者。

### 14.7 将来要修时的入口（已执行，见 §16）

1. 先定 §14.5 的语义（外扩 or 钳制），并写进 `docs/`。→ §16.2
2. 按该语义同时改 `InitMPIIntpComm` 的收发两侧，保证同一块对的两个
   `Cells.size()` 满足 `send == recv`。→ §16.3
3. 3D 版（`block_geometry3d.hh` 的 `InitMPIIntpComm`）同构，一并改。→ §16.3
4. 验证：把 `intp-count` 加回 `amr_comm`，单 rank 参照与双 rank 必须逐位一致。→ §16.4

## 15. `cazsAref2d` 的启动阻塞：一串前后相继的问题

这一节记录让 `examples/cazsAref2d` 在 MPI 下真正跑起来时依次撞到的障碍。
逐个修才能推进，所以按顺序记，避免重复排查。

### 15.1 已修：`LoadBalancing()` 段错误

- **现象**：`mpirun -np 1/2` 都在
  `BlockGeometryHelper2D<double>::LoadBalancing`（`block_geometry2d.hh:1418`）段错误。
- **根因**：`main()` 是无参的 `int main()`，**从未调用 `mpi().init()`**。
  `MpiManager::numTasks` 保持未初始化值（调试器里是 0），而
  `LoadBalancing(int ProcessNum = mpi().getSize())` 用它 `resize` `BlockIndex`，
  随后 `BlockIndex[0].push_back(...)` 访问空 vector。
- **修法**：`main(int argc, char* argv[])` + 开头 `mpi().init(&argc, &argv)`，
  与 `cavref2d` / `dambreak2d` 一致。
- **提交**：`[fix] cazsAref2d: initialise MPI before building the geometry`。
- **注意**：`examples/cazsblock2d`（`cazsblock2d.cpp:167`）是同样的
  `int main()`，同样没 init，**未修**。

### 15.2 已修（§17）：`AddtoSharedAverComm` 的收发长度对不上

修好 15.1 后，程序在构建几何时退出：

```
[SharedComm]: recvs and sends size not match: recvs=10 sends=72 ratio=7.2
```

（`src/parallel/communicator.h` 的 `setRecvSendIdx`，只接受 1:1 / 1:4 / 1:8。）

实测几何（`Ni=Nj=200`、`Cell_Len`、`BlockCellNx=20`、`seedcavity` 半径 10 格、
该区域 `refine()` 调了两次）：

```
self  lv0 42x42  min=(0.079,0.119) max=(0.121,0.161)   vox=0.001
extx      同 self
nbr   lv1 22x62  min=(0.1095,0.0895) max=(0.1205,0.1205) vox=0.0005
nbrbase    min=(0.11,0.09)  max=(0.12,0.12)
nCblk lv0 11x31  min=(0.1095,0.0895) max=(0.1205,0.1205)
```

**根因**：`AddtoSharedAverComm` 里两次 `getCellIdx` 用了不同的块坐标系——

```cpp
block.getCellIdx(baseblock_extx, nblock->getBaseBlock(), Recvs);    // self 帧  -> 10
nCblock.getCellIdx(nblock->getBaseBlock(), baseblock_extx, VSends); // nCblk 帧 -> 18
```

`nCblk` 是 `nbr` 粗化后的虚拟块（11×31），`baseblock_extx` 却是 `self` 的坐标域
（42×42 @0.001）。**在 `nCblk` 的坐标系里去和 `self` 尺度的 AABB 取交**，得到的
18 个粗单元与 `self` 侧的 10 个没有 1:4 关系。

细块 22×62 与粗块 42×42 的形状差异过大，是这个配置病态的根源：一个方向上
细块只覆盖 22 / 62 的窄条，另一个方向上又比粗块高。

### 15.3 试过但**错误**的写法（勿重复）

让 `VSends` 从 `Recvs` 派生（`loc / 2` 映射到 `nCblk` 索引）：

```cpp
for (std::size_t rid : Recvs) {
  const Vector<int, 2> loc = block.getLoc(rid);
  VSends.push_back(cy * nCblock.getNx() + cx);   // cx = loc[0]/2, cy = loc[1]/2
}
```

**能跑完 200 步并打印 "Calculation Complete!"，但它是错的**：插桩显示
`recvs=10 bad=10 nCblk=11x31`——10 个映射全部落在 `nCblk` 之外。跑通只是因为
越界索引恰好没触发崩溃，是假阳性。**这个写法没有提交。**

> 教训：这个例子里"能跑完"不等于"正确"，必须同时验证索引合法性
> （做法见 `tests/block/comm_index`）。

### 15.4 待决策

要继续，得先回答：**当细块与粗块的交集形状不是 1:4 的整数倍时，Aver 的粗单元
枚举应以哪一侧为准？**

- 以接收端（`self` 帧）为准：`VSends` 必须由 `Recvs` 决定，但要解决
  `nCblk` 帧与 `self` 帧的尺度换算（`nCblk` 是 `nbr` 粗化 1 级，而 `self` 的
  `baseblock_extx` 在 `self` 自己的帧里）。
- 改 `setRecvSendIdx` 支持任意比例：**会改变通信协议**，影响所有走
  `SharedComm` 的路径。
- 认定该 `.ini` 的几何本身不合理，先改成规整配置（细块形状与粗块匹配）再谈代码。

选项三最省事，但可能掩盖真问题。

### 15.5 相关

- 15.2 与 §14 是同一类问题的两种表现：**两侧对"哪些单元参与跨级通信"的定义不一致**。
  §14 在 Intp 的 MPI 路径（已修，见 §16），15.2 在 Aver 的本地路径（`SharedComm`），
  仍未修——修法应照 §16.3 的"两侧同一枚举"。
- `tests/block/comm_index` 目前不覆盖 `SharedComm` 的构造（它只扫已构建的
  列表）；如果将来修 15.2，应把 `setRecvSendIdx` 的调用比例也纳入检查。

## 16. MPI 的 Intp 交换：已修（2026-10-25）

### 16.1 复现（修复前）

§14.1 记录的是 ASan 下的 heap overflow。在修复前的当前树上（提交
`3efe560` 之后）实际表现为**挂起**：把 `intp-count` 临时加回 `amr_comm`
跑双 rank，单 rank 通过、双 rank 死等——gdb 落在 `MPI_Barrier`
（`MPIInterpolateCommunicate` 开头的 `mpi().barrier()`）下面的
inter-communicator allreduce，一个 rank 停在消息匹配上。崩溃还是挂起
取决于 MPI 实现与时序，根因同一。

独立探针（未入仓库）双 rank 打印 `InitMPIIntpComm` 两侧枚举结果，
复现并**扩展**了 §14.2 的数字：

| 块对 | 发送端粗单元 | 接收端细单元 | 备注 |
| --- | --- | --- | --- |
| 0 → 2 | 66（=264 模板源） | 260 | 长度不符（§14.2 的 2376 vs 2340 B） |
| 1 → 2 | 65 | 260 | 字节数巧合一致，集合完全不同 |
| 3 → 2 | 65 | **0** | 接收端没有生成该块对的列表 |
| 4 → 2 | 64 | **0** | 同上 |

即除长度不符外，还有"只有单侧列表"的块对——§14.2 的表格只列了两对
RECV，没有点破这一点。另：发送端索引无钳制，贴域边界时 `startC - 1`
会取到负坐标下溢成巨大的 `size_t`。

### 16.2 语义决策（§14.5 的回答）

**插值模板在粗块边界外不允许有源点**：粗源一律钳制到粗块 full 范围
（含 halo），边界处退化为取边单元。与 §13 本地路径已接受的语义一致，
单 rank 参考就是这个语义，MPI 路径必须与它一致。外扩方案（模板在边界
处仍有完整 2×2 支撑）被否决：它要求本地路径也改回外扩枚举并跨块取数，
而"钳制"已由 `comm_index` 证明可测、可解释。

### 16.3 改法：一个枚举定义，四个消费点

新增 `src/geometry/intp_stencil.h`：`intp::BuildStencil<D>()` 是
"哪些粗单元参与 Intp"的唯一官方定义，本地与 MPI、2D 与 3D 都从它出：

- 支撑域 = `intersection(细 full 块, 粗 base 块)` 按粗单元计数；
- 每个粗单元按 `getIntpWeight<D>()` 的行序展开 4（3D 8）个 stencil，
  每个 stencil 读钳制后的 2×2（2×2×2）粗邻域、写一个细单元；
- 钳制边界是 **full 块（含 halo）**，与 §13 一致。

四处消费：

| 调用点 | 布局 |
| --- | --- |
| `AddtoSharedIntpComm`（2D/3D，本地路径） | `[4 粗源, 1 细目标] × stencil` |
| `InitMPIIntpComm` 发送侧（2D/3D） | 每粗单元 4 stencil × 4 粗源 |
| `InitMPIIntpComm` 接收侧（2D/3D） | 每 stencil 1 细目标 |

收发两侧在**同一对 base 块**上调用同一函数，`send == recv × SrcNum`
由构造保证（base 块重建 full 块的方式与 `Block2D(base, olap)` 相同，
两侧结果逐位相同）。老的 `getExtBlock(2)`、`startC - 1`、
`getCoasenedBlock` 枚举全部删除。

护栏：`mpiAverIntpSet`（接收 unpack）加 `flbcomm::checkCellIndex`；
发送端索引由 BuildStencil 钳制生成，amr_comm 双 rank 全量运行验证。

### 16.4 验证

| 验证 | 结果 |
| --- | --- |
| 独立探针：`BuildStencil` vs 修前 `AddtoSharedIntpComm` 手写枚举，amr_comm 几何 | 4 块对**逐位相等**（5120 项/对）——本地路径索引不变 |
| `tests/block/comm_index`（本地 11 几何 + 新增 MPI Intp 静态检查） | 44 项全过 |
| `tests/block/amr_comm` 含 `intp-count` | **575 项全绿**：intp 四个 count 双 rank 与单 rank 逐位一致（该路径修复前从未跑通） |
| 双 rank 恒等式探针 | 4 块对 `send == recv*4` 全部成立（含修前单侧为 0 的 3→2、4→2） |

限制：`amr_comm` 只有 2D；3D 的 Intp 只有 `comm_index` 的静态检查
（枚举一致 + 索引在界内），没有数值门禁。

### 16.5 不变式（给后续维护）

1. 任何对 `intp::BuildStencil` 的改动都是**数值变更**：本地单 rank 参考
   与 MPI 双 rank 同时改变，`amr_comm` 无法区分"两个一起改对"与
   "两个一起改错"——需按 AGENTS.md §5 取 per-configuration checksum。
2. 新增跨级通信路径时必须复用 `intp::BuildStencil`，不得再手写枚举；
   `comm_index` 的 MPI 检查按"recv == send × SrcNum + 索引在界内"
   审计每个块对。
3. §15.2（Aver 的 `SharedComm` 长度不符）仍是同类问题的未修实例，
   修法应同样走"两侧同一枚举"的路子。→ 已照此执行，见 §17。

## 17. Aver 收发统一 + 两个 CA 算例的并行（2026-10-25）

### 17.1 本地 Aver 长度不符（§15.2）的修复

新增 `src/geometry/aver_stencil.h`：`aver::BuildAverStencil<D>(CBase, FBase,
coarseOverlap, fineOverlap, ...)` 是"哪些细单元喂给一个粗单元"的唯一官方
定义，与 §16 的 Intp 同构：

- 支撑域 = `intersection(粗 FULL 块, 细 base 块)` 按粗单元计数——粗侧含
  朝向细块的 overlap 环（交换写的就是这个环），细侧止于 base；
- 每个粗单元的细源 = 粗化细帧（锚点 `FBase.min - 0.5*Fvox`，格距
  `2*Fvox`）中该粗单元的 2×2（2×2×2）邻域，`loc*2 + off` 后**钳制到细化
  网格边界**（邻域触界语义，与 Intp 一致）；
- 三种布局（本地 `[4 细源,1 粗目标]×N`、MPI Sends、MPI Recvs）同一函数
  产出，`send == recv * SrcNum` 由构造保证。

接入 6 处：`AddtoSharedAverComm`（2D/3D 本地）与 `InitMPIAverComm` 收发
（2D/3D）。旧的 `getCoasenedBlock + getRefinedCellIdx` 两帧枚举删除。
规整几何（amr_comm）上新旧本地枚举**逐位相等**（独立探针，4 对 320 项）。

`cazsAref2d` 的病态几何（细块 22×62 vs 粗块 42×42，交集非 1:4 整数倍）
正是旧代码 `recvs=10 sends=72` 的来源；新枚举下该几何 20 个块对收发全部
满足恒等式（探针实测 bad=0），OMP **50000 步完整跑通**（此前几何构建即
退出）。§15.3 的"假阳性映射写法"已作废。

### 17.2 overlap 的真相（两次踩坑记录）

- overlap 不是级别规则（`lv!=0?2:1` 只适用于直接构造路径）；helper 路径
  （本仓库全部用例）下所有块 overlap = helper._Overlap = 1。按级别规则
  传参会把 amr_comm 的 aver/intp 搞挂（17028 越界），已回退。
- overlap 必须取**本块 Block2D::getOverlap()**；Aver 的 MPI 分支两侧都用
  自己块的真实值即可（两侧的真实值在本仓库所有几何里相同）。
- Intp 的 `BuildStencil` 已扩展为双 overlap 签名（fine/coarse 各一个），
  本地与 MPI 共 6 处调用点各自传真实值。

### 17.3 Intp 源索引的钳制补丁

Aver 的细化邻域 `loc*2+off` 在支撑域贴边时会越过细化网格（17028 = 第 130
行的根源），已钳制到 `nCmesh*2 - 1`。对内部 stencil 是空操作（逐位对比
探针确认规整几何不变）。

### 17.4 `cazsAref2d` MPI 的剩余问题（未修）

修复后 MPI 双 rank：越过旧死点与 truncate（step 1000 输出正常、Solid% 与
OMP 同量级），但在输出步（OutputStep=1000）后的 field 层 Aver/Intp 交换
（`runAverIntpPlan`）出现 `MPI_ERR_TRUNCATE`。Aver/Intp 的 20 个块对收发
计数已探针验证全部满足恒等式，truncate 来自 count 过滤（`activeDepth`）
下收发双侧激活子集与请求配对的某一环，尚未定位。这是 MPI + AMR + 本算例
的最后一个已知问题。

### 17.5 `cazsblock2d` 的 MPI 并行（顺带修复）

`main()` 加 `mpi().init`（同 §15.1），几何从直接构造
`BlockGeometry2D(Ni, Nj, Thread_Num, ...)`（无 rank 分配，MPI 下每 rank
块集为空 → 空跑）换成 Helper + `AdaptiveOptimization + LoadBalancing`。
实测：OMP 2000 步正常；MPI np=2 完整跑完 2000 步。已知差异：块缝处 CA
捕获序列不同导致 16/91204 格的 State 差异（Conc 同位差 0.19），属 AMR
块缝上 CA 算法的串行假设，非通信错误。

### 17.6 验证汇总

| 验证 | 结果 |
| --- | --- |
| `aver::BuildAverStencil` vs 旧本地枚举（规整几何，逐位） | 4 对 320 项相等 |
| `cazsAref2d` 几何 20 块对收发恒等式（探针，np=2） | bad=0 |
| `amr_comm` aver-count / intp-count（np=2 vs 单 rank） | 逐位一致 |
| `cazsAref2d` OMP 50000 步 | 完整跑完，"Calculation Complete!" |
| `cazsblock2d` OMP 2000 步 / MPI np=2 2000 步 | 均完整跑完（块缝 16 格差异已记录） |
| `comm_index` | 44 项全过 |

限制：`cazsAref2d` MPI 的 truncate 未修（§17.4）；3D Aver/Intp 仍只有
`comm_index` 静态检查无数值门禁；`cazsAref2d` 的 50000 步 OMP 结果是本
几何的首个基线（旧代码从未跑通过），无"修复前基线"可对比。

## 18. 同层级 partial 通信漏刷 halo（未修）

### 18.1 一句话

多块分解下用 `NormalCommunicate()` 驱动，轨迹会在**第 4 步**起偏离
`NormalFullCommunicate()` 并最终发散，`np=1` 即可复现。实测表明
**内部块（不贴域边界）的 comm 覆盖是完整的**，只有贴域边界的块在它与同层
邻居共享的边上少覆盖 1 格。根因尚未定位到具体一行（§18.3 记录了已否定
的三个假设）。

范围：2D 与 3D、单 rank 即可复现、与 AMR 无关。本节只记录，未修——修法
会改变数值结果，按 AGENTS.md §13.4 需作者决定。

### 18.2 现象与实测

`tests/block/normal_comm_correctness` 比较同一分解下 `NormalCommunicate()`
与 `NormalFullCommunicate()` 的内层校验和。固定网格分块，`np=1`：

| 网格 | 首次出现内层差异的步 | 首次差异位置 |
| --- | --- | --- |
| 1x1（无界面） | 不出现 | — |
| 2x1 | 第 4 步 | block 0 `(1,2)` |
| 1x2 | 第 4 步 | block 0 `(1,1)` |
| 3x3 | 第 4 步 | block 0 `(1,1)` |
| 6x6 | 第 4 步 | block 5 `(20,1)` |

200 步后的相对差（`--strict` 下失败，RC=1）：

```
2x1   5.5e+53   完全发散
1x2   3.3e-4    稳定但有偏差
6x6   5.1e+32
```

`1x1` 逐位相同（没有 halo，两条路径无事可做），这是本测试唯一恒过的一项。

3x3 分解的差异分布（第 4 步，全块统计）：

| 格类型 | 有差异 / 总数 |
| --- | --- |
| 角格（块四角） | 23 / 36 |
| 非角 overlap 格 | 663 / 1440 |
| 内层 | 476 / 14400 |

内层从第 4 步起被污染，所以这个缺陷不是"只在 halo 上脏"，而是会进入解。

按 comm 覆盖统计（3x3，第 0 步，`ol=1`）可以看清缺失的分布。`miss` 指该
边未被任何 `SharedComm` 目标覆盖的格数，整边 42 表示那条边没有同层邻居
（正常）：

```
BLOCK 0 EDGE   miss L/R/T/B = 42/1/42/1
BLOCK 1 EDGE   miss L/R/T/B =  1/1/42/0
BLOCK 2 EDGE   miss L/R/T/B =  1/42/42/1
BLOCK 3 EDGE   miss L/R/T/B = 42/0/1/1
BLOCK 4 INTER  miss L/R/T/B =  0/0/0/0     <- 内部块，无缺失
BLOCK 5 EDGE   miss L/R/T/B =  0/42/1/1
BLOCK 6 EDGE   miss L/R/T/B = 42/1/1/42
BLOCK 7 EDGE   miss L/R/T/B =  1/1/0/42
BLOCK 8 EDGE   miss L/R/T/B =  1/42/1/42
```

两条可直接读出的事实：

- **内部块（block 4）没有任何缺失**；
- **贴域边界的块在它与同层邻居共享的边上少覆盖 1 格**，位置在坐标轴起点端。

### 18.3 根因（未定位）

**结论：根因尚未定位。** 本节只记录已确证的现象与被排除的假设，避免下一个人
重复同一条弯路。

已确证：

1. **缺陷真实存在**。`tests/block/normal_comm_correctness` 在 `--strict` 下
   三个多块几何全部失败（§18.2）。
2. **内部块没有缺失**。3x3 分解中不贴域边界的 block 4，四个方向的 comm
   覆盖率为 `0/0/0/0`。
3. **贴域边界的块才有缺失**，且缺在它与同层邻居共享的边上，位置固定：
   `miss L/R/T/B = 1` 的那一条边（详见 §18.2）。
4. **被误摘的格在 `2x1` 下没有生成 corner comm**（`nComms == 1`），在 3x3
   下部分块有单格 comm（`pairs==1`），部分没有——两者都有缺失。

已排除的假设（都实测过，不是推理）：

| 假设 | 实测结果 |
| --- | --- |
| `ExcludeCornerIdx()` 摘了格却没建 corner comm | 否。3x3 的 block 1 上它 `excluded=0`（空操作）；`2x1` 同理 |
| `getLocIdxRange()` 的 `round()` 少算一格 | 否。`intsec y=[0,120)` → `1..120` 与「格 j 覆盖 `[j-1,j)`」一致 |
| `getExtBlock(1)` 在域边界不向外扩 | 否。内部块与贴域块都从 40×40 扩到 42×42 |
| `getCellIdx()` 给出的格数不足 | 否。内部块、贴域块每条边都是 40 格，与几何相符 |
| 每条共享边都缺一格 | 否。内部块零缺失 |
| 坐标帧错配（`whichCorner` 按 base Mesh=40 解码 ext1 帧 id） | 未获支持。`id=39` 在两种帧下都解成 `(39,0)`；且 `ExcludeCornerIdx()` 在贴域块上 `excluded=0` |

一条值得注意但不构成结论的事实：贴域块的 `base` 帧 Mesh 是 `[40,40]`，而
通信列表用的是 `ext1`/块自身帧 `[42,42]`，两套帧同时存在于 `InitComm()` 的
上下文里。上面已排除"帧错配导致 `whichCorner` 判错"这条（实测不符），但
"两套帧混用"本身仍是这个函数最复杂的地方，排查时值得优先看清每个 id 归属
哪一帧。

建议接下来做的事：

- 在 `InitComm()` 里对贴域块打印 `Recvs` 的完整 id、`CornerRecvs`、以及
  `whichCorner()` 的输入帧，确认角格判定到底用的哪套 Mesh；
- 对照 `AllComms`（`getSelfBlock()`，也是 42 帧）是否同样受影响——若只
  `Comms` 受影响而 `AllComms` 不受，说明差异在帧的选择而非算术；
- 修好之前不要改 `getLocIdxRange()` 或 `getExtBlock()`：上面已排除它们。

> 本节迁移自一份未入库的 checkpoint 计划文档的「已知限制 3」（该文档只在
> 本地存在，故此处不给路径）。原文三处说法经实测不成立：
>
> 1. "从第 5 步起" → 实为**第 4 步**（2x1/1x2/3x3/6x6 一致）。
> 2. "根因是 `InitComm()` 把边 comm 的角格摘给单独的 corner comm，而方向集
>    不覆盖" → 多处 `ExcludedCornerIdx()` 是空操作，且缺失与是否建了 corner
>    comm 不相关。
> 3. 行号 `470-489` → 实为 `469-495`。
>
> 迁移过程中我自己也先后否定了三个猜测（`getLocIdxRange` 的 `round()`、
> `getExtBlock()` 不扩边、坐标帧错配），都记录在上面的排除表里。

另有一项独立未确认：为什么两条路径会在**不同方向**上分歧（`NormalFull`
复制全部 q 个方向，`Normal` 只复制 `CommDirection` 里的）。实测差异方向
全在 `popDirs` 之外，与「`Stream()` 之后陈旧值传播」的解释一致，但未做
逐方向对照验证。

### 18.4 影响范围

走本地 partial 路径（`Communicate()` 第一个动作即 `NormalCommunicate()`）
且是多块分解的示例：

| 示例 | 调用点 | 受影响 |
| --- | --- | --- |
| `cazsAref2d` | `NSLattice.Communicate(count)` @ `cazsArefblock2d.cpp:398,406` | 是 |
| `openboundary2d` | `NSLattice.Communicate(count)` @ `openbd2d.cpp:189` | 是（`thread_num=4` → 4 块） |
| `cazsblock2d` | `getField<POP>().Communicate(count)` @ `cazsblock2d.cpp:424,434` | 否，走 field 路径，复制全部 `array_dim` |
| `cavity2d` / `cavity3d` / `couette2d` / `cavref2d` | `NormalFullCommunicate()` | 否 |

MPI 侧**预计同源，但未实测**：`DirSends`/`DirRecvs` 的 cell 列表取自
`SharedComm`（`block_geometry2d.hh:626-635`），方向由同一个 `Direction` 经
`getCommPopDir()` 展开；hidden comm 建立在 partial 之上。按代码路径推断同样
受影响，但没有对应的 MPI 用例证据——`normal_comm_correctness` 只跑单进程。

### 18.5 守护与如何修

守护：`tests/block/normal_comm_correctness`。它默认**只报告不失败**
（`--strict` 才转失败），因为一旦默认失败，`make test` 会长期红。修好
之后应以 `--strict` 作为通过条件。

修法前提：§18.3 尚未把根因定位到具体一行，**现阶段不应据此改代码**。§18.3
末尾列了下一步该查的三件事，先做那些。

唯一可以确定的方向是改在**几何层**而不是消费侧：`NormalCommunicate()` /
`NormalFullCommunicate()` 都忠实遍历 `Comm.Comms`，列表里没有的格它们不会
写，所以在消费侧加逻辑只会掩盖问题。

连带影响：`getLocIdxRange()` 有 4 个调用点
（`basic_geometry.hh:489/515/570/599`——`forEach` 两个、`getCellIdx` 两个），
任何改换算语义的方案都会波及所有基于 AABB 的几何标记，不只是通信。若最终只
需要修通信，应新增一条独立的枚举路径，不要让 `forEach` 跟着变。

不论哪种修法都会改变数值结果：`cazsAref2d`、`openboundary2d` 受影响；
`cavity2d`/`cavity3d`/`couette2d` 用 `NormalFullCommunicate()` 且为单块，
应不受影响。按 AGENTS.md §13.4/§5 需要先取 per-configuration checksum，并把
`regression/cavity2d` 当"未误伤"的证据。

不要照原文的思路改 `CornerRecvs` 的守卫：实测那里是空操作，改它不会让缺失
的格被覆盖。
