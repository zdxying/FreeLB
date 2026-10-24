# 跨级通信的已知缺陷（Intp 越界、MPI 收发布局、cazsAref2d 启动）

状态：本地 Intp 越界**已修**（§13，`tests/block/comm_index` 守护）；
MPI 的 Intp/Aver 收发布局**未修**（§14、§15）｜更新：2026-10-24

> 本文记录跨级（粗↔细）通信里发现的一组缺陷：现象、复现、根因、实测证据、
> 影响范围，以及已修/未修的边界。读之前先看 §0 的结论表。
>
> 已修部分有测试守护；未修部分都需要先定语义（见 §14.5、§15.4），属于设计判断
> 而非补丁。

## 0.0 结论一览

| 缺陷 | 范围 | 状态 | 守护 |
| --- | --- | --- | --- |
| Intp 索引越界（本地） | 2D/3D 几何 | **已修** | `tests/block/comm_index`（103 万对 stencil） |
| `cavref2d` 堆破坏 | 本地 Intp | **已修** | 同上；`amr_comm` 回归 475 项 |
| MPI Intp 收发布局不一致 | MPI 路径 | 未修 | 无（`intp-count` 排除在 `amr_comm` 外） |
| `cazsAref2d` 未 init MPI | 示例 | **已修** | 无自动测试 |
| `cazsAref2d` Aver 长度不符 | 示例 + `SharedComm` | 未修 | 无 |
| `cazsblock2d` 未 init MPI | 示例 | 未修 | 无 |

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
| R4 | `amr_comm` 把 `intp-count` 加回 `modes[]`，删掉排除说明 | 475 → 约 520 项全绿 |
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

## 14. MPI 的 Intp 交换：收发两侧对不上（未修，设计层）

§13 的索引钳制已经完成（提交 `[fix] geometry: keep the Intp stencil inside
its block`），`tests/block/comm_index` 覆盖 2D/3D 共 11 个几何、约 103 万对
stencil，本地路径不再产生越界索引。**但 MPI 的 Intp 交换仍然不工作**，这是
第二个、独立的缺陷，性质不同。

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

### 14.6 当前处置

- `tests/block/amr_comm` 的 `intp-count` 保持排除，注释里写明两条缺陷与实测数字。
- `checkCellIndex()` 只覆盖本地路径；MPI 路径的症状是 MPI 层报 heap overflow。
- 这条路径**从未被任何算例实际使用**：`cazsAref2d` 编译通过后仍在
  `LoadBalancing` 崩（§9），`cavref2d` 是单进程（走本地路径），`amr_comm`
  历史上把 `intp-count` 排除。也就是说 MPI + Intp 至今是死代码。

### 14.7 将来要修时的入口

1. 先定 §14.5 的语义（外扩 or 钳制），并写进 `docs/`。
2. 按该语义同时改 `InitMPIIntpComm` 的收发两侧，保证同一块对的两个
   `Cells.size()` 满足 `send == recv`。
3. 3D 版（`block_geometry3d.hh` 的 `InitMPIIntpComm`）同构，一并改。
4. 验证：把 `intp-count` 加回 `amr_comm`，单 rank 参照与双 rank 必须逐位一致。
   若两者本就用了不同的粗单元集合，需先让本地路径也走同一套枚举。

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

### 15.2 未修：`AddtoSharedAverComm` 的收发长度对不上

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
  §14 在 Intp 的 MPI 路径，15.2 在 Aver 的本地路径（`SharedComm`）。
- `tests/block/comm_index` 目前不覆盖 `SharedComm` 的构造（它只扫已构建的
  列表）；如果将来修 15.2，应把 `setRecvSendIdx` 的调用比例也纳入检查。
