/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY;
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR
 * PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with
 * FreeLB. If not, see <https://www.gnu.org/licenses/>.
 *
 */

// multiblock_local.cpp -- single-rank, multi-block, no MPI.  Hidden comm must
// refresh the neighbouring block's overlap every step like plain
// collide-then-NormalFullCommunicate.
// Checks per dimension:
//   1. hidden and plain agree bit-for-bit on the same 2x2 block grid;
//   2. interior is independent of block decomposition (wall layer excluded);
//   3. field-manager Normal/All same-rank copies make recv cells equal sources;
//   4. the populations of the receive cells are consumed by the step: filling
//      them with NaN reaches the block's owned cells (halo-poison probe).
// Check 1 is the regression (hidden used to skip exchanges without MPI).

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <map>
#include <memory>
#include <utility>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;
using Lat2 = D2Q9<T>;
using Lat3 = D3Q19<T>;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
static constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

static constexpr int kSteps = 30;

struct Checksum {
  double sum{};
  double sumsq{};
  double max{};
};

template <typename LatSet>
struct Sim {
  using T = typename LatSet::FloatType;
  static constexpr unsigned int D = LatSet::d;
  using Helper =
    std::conditional_t<D == 2, BlockGeometryHelper2D<T>, BlockGeometryHelper3D<T>>;
  using GeoType = std::conditional_t<D == 2, BlockGeometry2D<T>, BlockGeometry3D<T>>;

  using FIELDS = TypePack<RHO<T>, VELOCITY<T, D>, POP<T, LatSet::q>>;
  using CELL = Cell<T, LatSet, FIELDS>;
  using BulkTask =
    tmp::Key_TypePair<AABBFlag,
                      collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
  using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
  using BBMVTask =
    tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
  using NSTask =
    tmp::TaskSelector<tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>, std::uint8_t, CELL>;

  int N[3]{};  // domain size, in cells
  BaseConverter<T> conv;
  std::unique_ptr<GeoType> geo;
  std::unique_ptr<BlockFieldManager<FLAG, T, D>> flag;
  std::unique_ptr<BlockLatticeManager<T, LatSet, FIELDS>> lat;

  Sim(int Ni, int Nj, int Nk, int bx, int by, int bz, int overlap = 1)
      : conv(LatSet::cs2) {
    N[0] = Ni;
    N[1] = Nj;
    N[2] = Nk;
    conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(Ni), T(0.1), T(0.02));
    if constexpr (D == 2) {
      AABB<T, 2> cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)});
      AABB<T, 2> toplid(Vector<T, 2>{T(1), T(Nj - 1)},
                        Vector<T, 2>{T(Ni - 1), T(Nj)});
      Helper helper(Ni, Nj, cavity, T(1), 20, 2, overlap);
      helper.CreateBlocks(bx, by);
      helper.LoadBalancing(1);
      geo = std::make_unique<GeoType>(helper);
      init(cavity, toplid);
    } else {
      AABB<T, 3> cavity(Vector<T, 3>{}, Vector<T, 3>{T(Ni), T(Nj), T(Nk)});
      AABB<T, 3> toplid(Vector<T, 3>{T(1), T(Nj - 1), T(1)},
                        Vector<T, 3>{T(Ni - 1), T(Nj), T(Nk - 1)});
      Helper helper(Ni, Nj, Nk, cavity, T(1), 20, overlap);
      helper.CreateBlocks(bx, by, bz);
      helper.LoadBalancing(1);
      geo = std::make_unique<GeoType>(helper);
      init(cavity, toplid);
    }
  }

  void init(const AABB<T, D>& cavity, const AABB<T, D>& toplid) {
    flag = std::make_unique<BlockFieldManager<FLAG, T, D>>(*geo, VoidFlag);
    flag->forEach(cavity, [](FLAG& f, std::size_t id) { f.SetField(id, AABBFlag); });
    flag->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    flag->forEach(toplid, [](FLAG& f, std::size_t id) {
      if (util::isFlag(f.get(id), BouncebackFlag)) f.SetField(id, BBMovingWallFlag);
    });

    ValuePack<T, Vector<T, D>, T> iv(T(1), Vector<T, D>{}, T{});
    iv = ValuePack<T, Vector<T, D>, T>(conv.getLatRhoInit(), Vector<T, D>{}, T{});
    lat = std::make_unique<BlockLatticeManager<T, LatSet, FIELDS>>(*geo, iv, conv);

    Vector<T, D> Uw{};
    Uw[0] = T(0.1);
    lat->template getField<VELOCITY<T, D>>().forEach(
      toplid, *flag, BBMovingWallFlag,
      [&](auto& f, std::size_t id) { f.SetField(id, Uw); });
  }

  template <flbcomm::CommMode Mode>
  void stepHidden() {
    lat->Stream();
    lat->template ApplyCellDynamicsWithHiddenComm<NSTask, Mode>(*flag);
  }

  template <flbcomm::CommMode Mode>
  void stepPlain() {
    lat->Stream();
    lat->template ApplyCellDynamics<NSTask>(*flag);
    if constexpr (Mode == flbcomm::CommMode::Full) {
      lat->NormalFullCommunicate();
    } else {
      lat->NormalAllCommunicate();
    }
  }

  // Populations over the cells each block owns, skipping a one-cell layer at the
  // domain boundary (global coordinate 1 and N-2).  The block's own overlap ring
  // is skipped by construction.
  //
  // The boundary layer is excluded because a wall cell's populations pointing
  // into the solid are refreshed only by the in-block cyclic wrap of the array,
  // so their value depends on the block length; they are swapped into the
  // solid-facing slot on every bounce-back and never reach the fluid.  The
  // interior behind them is what must not depend on the decomposition.
  Checksum checksum() const {
    Checksum c;
    for (const auto& bl : lat->getBlockLats()) {
      auto& popf = bl.template getField<POP<T, LatSet::q>>();
      const int ol = bl.getOverlap();
      const auto proj = bl.getProjection();
      const auto baseMin = bl.getBlock().getBaseBlock().getMin();
      const int g0 = static_cast<int>(std::lround(double(baseMin[0])));
      const int g1 = static_cast<int>(std::lround(double(baseMin[1])));
      const int g2 = D == 3 ? static_cast<int>(std::lround(double(baseMin[2]))) : 0;
      for (int k = D == 3 ? ol : 0; k < (D == 3 ? bl.getNz() - ol : 1); ++k) {
        const int gk = g2 + (k - ol);
        if (D == 3 && (gk < 2 || gk >= N[2] - 2)) continue;
        for (int j = ol; j < bl.getNy() - ol; ++j) {
          const int gj = g1 + (j - ol);
          if (gj < 2 || gj >= N[1] - 2) continue;
          for (int i = ol; i < bl.getNx() - ol; ++i) {
            const int gi = g0 + (i - ol);
            if (gi < 2 || gi >= N[0] - 2) continue;
            const std::size_t id =
              D == 3 ? static_cast<std::size_t>(k) * proj[2] +
                         static_cast<std::size_t>(j) * proj[1] + i
                     : static_cast<std::size_t>(j) * bl.getNx() + i;
            for (unsigned int d = 0; d < LatSet::q; ++d) {
              const double v = static_cast<double>(popf.getField(d)[id]);
              c.sum += v;
              c.sumsq += v * v;
              c.max = std::abs(v) > c.max ? std::abs(v) : c.max;
            }
          }
        }
      }
    }
    return c;
  }
};

// Field-manager halos are a different path from the lattice one: the free
// surface and the CA drive them every step.  Their same-rank copy must also run
// without MPI.  The field is filled from the global position, so a correct copy
// makes every receive cell equal the send cell it mirrors.
template <typename LatSet>
static void runFieldHalo(int Ni, int Nj, int Nk, int bx, int by, int bz,
                         const char* tag) {
  using T = typename LatSet::FloatType;
  static constexpr unsigned int D = LatSet::d;
  using VelField = BlockFieldManager<VELOCITY<T, D>, T, D>;
  using BlockFieldT = BlockField<VELOCITY<T, D>, T, D>;

  Sim<LatSet> sim(Ni, Nj, Nk, bx, by, bz);
  VelField vel(*sim.geo, Vector<T, D>{});

  for (auto& bf : vel.getBlockFields()) {
    const auto& block = bf.getBlock();
    const int ol = block.getOverlap();
    const auto mesh = block.getBaseBlock().getMesh();
    auto& arr = bf.getField(0);
    for (int k = 0; k < (D == 3 ? mesh[2] : 1); ++k) {
      for (int j = 0; j < mesh[1]; ++j) {
        for (int i = 0; i < mesh[0]; ++i) {
          Vector<int, D> loc{};
          loc[0] = i + ol;
          loc[1] = j + ol;
          if constexpr (D == 3) loc[2] = k + ol;
          // Block-local content: a missing copy leaves the destination with
          // its own value, so the pair check below is not vacuous.
          const std::size_t id = block.getIndex(loc);
          const T base = static_cast<T>(block.getBlockId() * 100000) +
                         static_cast<T>(id);
          Vector<T, D> value{};
          for (unsigned int d = 0; d < D; ++d) value[d] = base + static_cast<T>(d);
          arr[id] = value;
        }
      }
    }
  }

  auto checkPairs = [&](bool all, const char* what) {
    std::size_t pairs = 0;
    for (auto& bf : vel.getBlockFields()) {
      const auto& block = bf.getBlock();
      const auto& comms = all ? block.getCommunicator().AllComm.Comms
                              : block.getCommunicator().Comm.Comms;
      auto& dst = bf.getField(0);
      for (const SharedComm& comm : comms) {
        const BlockFieldT* src = nullptr;
        for (auto& other : vel.getBlockFields())
          if (other.getBlock().getBlockId() == comm.SendBlockId) src = &other;
        CHECK(src != nullptr);
        if (!src) continue;
        const auto& srcArr = src->getField(0);
        for (std::size_t i = 0; i < comm.SendRecvCells.size(); i += 2) {
          for (unsigned int d = 0; d < D; ++d) {
            CHECK_NEAR(dst[comm.SendRecvCells[i + 1]][d],
                       srcArr[comm.SendRecvCells[i]][d], 0.0);
          }
          ++pairs;
        }
      }
    }
    std::printf("[multiblock_local] %s field halo %s: %zu pairs checked\n", tag,
                what, pairs);
    CHECK(pairs > 0);
  };

  vel.NormalCommunicate();
  checkPairs(false, "normal");
  vel.AllNormalCommunicate();
  checkPairs(true, "all");
}

// Halo-consumption probe: the populations of the receive cells -- the ones a
// neighbour supplies -- are inputs of the next step, not dead storage.  Filling
// them with NaN must reach the block's owned cells, because only the block's
// own collision and stream can carry it inward.  A receive cell that some
// block also reads as a send source is left alone: poisoning it would corrupt
// the neighbour instead of testing this block's own step.
//
// afterCollide poisons the post-collision values before the stream, which asks
// whether a supplied cell's collision result is read before the next exchange
// overwrites it; otherwise the exchange output is poisoned and the following
// collision and stream consume it.
template <typename LatSet>
static void checkHaloPoison(int Ni, int Nj, int Nk, int bx, int by, int bz,
                            const char* tag, bool afterCollide) {
  using T = typename LatSet::FloatType;
  static constexpr unsigned int D = LatSet::d;
  Sim<LatSet> sim(Ni, Nj, Nk, bx, by, bz);

  auto& lats = sim.lat->getBlockLats();
  const std::size_t nb = lats.size();
  std::map<int, std::size_t> local;
  for (std::size_t i = 0; i < nb; ++i) local[lats[i].getBlock().getBlockId()] = i;

  // SendRecvCells is a flat (neighbour cell, local cell) list: the even entry
  // is the source cell in the block named by SendBlockId.
  std::vector<std::vector<std::uint8_t>> sendSource(nb);
  for (std::size_t i = 0; i < nb; ++i) sendSource[i].assign(lats[i].getN(), 0);
  for (std::size_t i = 0; i < nb; ++i) {
    for (const SharedComm& comm : lats[i].getBlock().getCommunicator().Comm.Comms) {
      const auto it = local.find(comm.SendBlockId);
      if (it == local.end()) continue;
      auto& mark = sendSource[it->second];
      const auto& cells = comm.SendRecvCells;
      for (std::size_t e = 0; e + 1 < cells.size(); e += 2) mark[cells[e]] = 1;
    }
  }

  std::vector<std::vector<std::size_t>> poisonCells(nb);
  std::vector<std::uint8_t> seen;
  std::vector<std::size_t> recv;
  std::size_t poisoned = 0;
  for (std::size_t i = 0; i < nb; ++i) {
    seen.assign(lats[i].getN(), 0);
    for (const SharedComm& comm : lats[i].getBlock().getCommunicator().Comm.Comms) {
      comm.getRecvvector(recv);
      for (std::size_t r : recv) {
        if (seen[r]) continue;
        seen[r] = 1;
        if (!sendSource[i][r]) {
          poisonCells[i].push_back(r);
          ++poisoned;
        }
      }
    }
  }
  CHECK(poisoned > 0);

  auto collide = [&]() {
    sim.lat->template ApplyCellDynamics<typename Sim<LatSet>::NSTask>(*sim.flag);
  };
  auto stream = [&]() { sim.lat->Stream(); };
  auto exchange = [&]() { sim.lat->NormalFullCommunicate(); };
  auto poison = [&]() {
    const T nanv = std::numeric_limits<T>::quiet_NaN();
    for (std::size_t b = 0; b < nb; ++b) {
      auto& popf = lats[b].template getField<POP<T, LatSet::q>>();
      for (unsigned int k = 0; k < LatSet::q; ++k) {
        auto& arr = popf.getField(k);
        for (std::size_t id : poisonCells[b]) arr.set(id, nanv);
      }
    }
  };
  auto countNaN = [&](std::size_t& owned, std::size_t& ghost) {
    owned = 0;
    ghost = 0;
    for (auto& bl : lats) {
      auto& popf = bl.template getField<POP<T, LatSet::q>>();
      const std::size_t nx = bl.getNx();
      const std::size_t ny = bl.getNy();
      const std::size_t nz = D == 3 ? bl.getNz() : 1;
      const std::size_t ol = bl.getOverlap();
      for (unsigned int k = 0; k < LatSet::q; ++k) {
        const auto& arr = popf.getField(k);
        for (std::size_t id = 0; id < bl.getN(); ++id) {
          if (arr[id] == arr[id]) continue;
          const std::size_t x = id % nx;
          const std::size_t y = (id / nx) % ny;
          const std::size_t z = id / (nx * ny);
          const bool isGhost = x < ol || y < ol || (D == 3 && z < ol) ||
                               x + ol >= nx || y + ol >= ny ||
                               (D == 3 && z + ol >= nz);
          (isGhost ? ghost : owned) += 1;
        }
      }
    }
  };

  // Warm-up step so the clean state is not the trivial equilibrium, then check
  // the poison is what introduces the NaN.
  collide();
  stream();
  exchange();
  std::size_t nanOwned = 0, nanGhost = 0;
  countNaN(nanOwned, nanGhost);
  CHECK_EQ(nanOwned, std::size_t(0));
  CHECK_EQ(nanGhost, std::size_t(0));

  if (afterCollide) {
    collide();
    poison();
    stream();
    exchange();
  } else {
    poison();
    collide();
    stream();
    exchange();
  }
  countNaN(nanOwned, nanGhost);
  std::printf("[multiblock_local] %s halo poison %s: poisoned=%zu nan_owned=%zu nan_ghost=%zu\n",
              tag, afterCollide ? "after-collide" : "after-exchange", poisoned, nanOwned,
              nanGhost);
  CHECK(nanOwned > 0);
}

template <typename LatSet>
static Checksum run(int Ni, int Nj, int Nk, int bx, int by, int bz, bool hidden,
                    bool all, int overlap = 1) {
  Sim<LatSet> sim(Ni, Nj, Nk, bx, by, bz, overlap);
  for (int s = 0; s < kSteps; ++s) {
    if (hidden) {
      if (all) {
        sim.template stepHidden<flbcomm::CommMode::All>();
      } else {
        sim.template stepHidden<flbcomm::CommMode::Full>();
      }
    } else {
      if (all) {
        sim.template stepPlain<flbcomm::CommMode::All>();
      } else {
        sim.template stepPlain<flbcomm::CommMode::Full>();
      }
    }
  }
  return sim.checksum();
}

static void expectSame(const Checksum& ref, const Checksum& got, double rel,
                       const char* what) {
  const double ts = rel * std::max(1.0, std::abs(ref.sum));
  const double tq = rel * std::max(1.0, std::abs(ref.sumsq));
  const double tm = rel * std::max(1e-30, std::abs(ref.max));
  std::printf("[multiblock_local] %-32s sum %.12e / %.12e (tol %.1e)\n", what,
              ref.sum, got.sum, ts);
  CHECK_NEAR(got.sum, ref.sum, ts);
  CHECK_NEAR(got.sumsq, ref.sumsq, tq);
  CHECK_NEAR(got.max, ref.max, tm);
}

int main() {
  // 2D, 32 x 32, 2 x 2 blocks.
  const Checksum one2 = run<Lat2>(32, 32, 1, 1, 1, 1, true, false);
  const Checksum hid2 = run<Lat2>(32, 32, 1, 2, 2, 1, true, false);
  const Checksum pla2 = run<Lat2>(32, 32, 1, 2, 2, 1, false, false);
  expectSame(pla2, hid2, 1e-12, "2d hidden Full vs plain Full");
  expectSame(one2, hid2, 1e-10, "2d one block vs 2x2 Full");

  runFieldHalo<Lat2>(32, 32, 1, 2, 2, 1, "2d");
  checkHaloPoison<Lat2>(32, 32, 1, 2, 2, 1, "2d", false);
  checkHaloPoison<Lat2>(32, 32, 1, 2, 2, 1, "2d", true);

  const Checksum hid2a = run<Lat2>(32, 32, 1, 2, 2, 1, true, true);
  const Checksum pla2a = run<Lat2>(32, 32, 1, 2, 2, 1, false, true);
  expectSame(pla2a, hid2a, 1e-12, "2d hidden All vs plain All");

  // Overlap 2: All sends a two-layer slab, so phase 1 must cover it.
  const Checksum hid2aOv = run<Lat2>(32, 32, 1, 2, 2, 1, true, true, 2);
  const Checksum pla2aOv = run<Lat2>(32, 32, 1, 2, 2, 1, false, true, 2);
  expectSame(pla2aOv, hid2aOv, 1e-12, "2d hidden All overlap2 vs plain");

  // 3D, 16^3, 2 x 2 x 2 blocks.
  const Checksum one3 = run<Lat3>(16, 16, 16, 1, 1, 1, true, false);
  runFieldHalo<Lat3>(16, 16, 16, 2, 2, 2, "3d");
  checkHaloPoison<Lat3>(16, 16, 16, 2, 2, 2, "3d", false);
  checkHaloPoison<Lat3>(16, 16, 16, 2, 2, 2, "3d", true);

  const Checksum hid3 = run<Lat3>(16, 16, 16, 2, 2, 2, true, false);
  const Checksum pla3 = run<Lat3>(16, 16, 16, 2, 2, 2, false, false);
  expectSame(pla3, hid3, 1e-12, "3d hidden Full vs plain Full");
  expectSame(one3, hid3, 1e-10, "3d one block vs 2x2x2 Full");

  const Checksum hid3aOv = run<Lat3>(16, 16, 16, 2, 2, 2, true, true, 2);
  const Checksum pla3aOv = run<Lat3>(16, 16, 16, 2, 2, 2, false, true, 2);
  expectSame(pla3aOv, hid3aOv, 1e-12, "3d hidden All overlap2 vs plain");

  return flbtest::summary("multiblock_local");
}
