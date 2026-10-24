# Intp 通信在细块上边界越界写（bug 记录）

状态：已定位，未修复｜发现：2026-10-24｜影响：`cavref2d`、任何"细块 base 被域边界裁剪"的 AMR 算例

> 本文只记录这个 bug 本身：现象、复现、根因、证据、影响范围。
> 修复方案尚未决定，`cavref2d` 的数值会因为修它而改变，需要作者拍板。

## 0. 一句话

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
