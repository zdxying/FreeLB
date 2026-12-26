/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 *
 * FreeLB is free software: you can redistribute it and/or modify it under
 * the terms of the GNU General Public License as published by the Free
 * Software Foundation, either version 3 of the License, or (at your option)
 * any later version.
 *
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY
 * WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS
 * FOR A PARTICULAR PURPOSE. See the GNU General Public License for more
 * details.
 *
 * You should have received a copy of the GNU General Public License along
 * with FreeLB. If not, see <https://www.gnu.org/licenses/>.
 *
 */

// partition_planner.cpp
// Rank-first recursive box partition: deterministic active-cell coverage,
// rank/block metrics, P/T scaling, and cost comparison against the existing
// RCB and greedy paths on uniform and asymmetric geometries.

#include <cmath>
#include <cstdint>
#include <random>
#include <algorithm>
#include <iostream>
#include <limits>
#include <string>
#include <vector>

#include "freelb.h"
#include "freelb.hh"

#include "../../test_util.h"

using T = FLOAT;

int Thread_Num = 1;

namespace {

constexpr std::uint8_t VoidFlag = std::uint8_t(1);
constexpr std::uint8_t ActiveFlag = std::uint8_t(2);

flbgeo::VoxelGeometry<T> makeUniform(int n) {
  const AABB<T, 3> domain(Vector<T, 3>{}, Vector<T, 3>{T(n), T(n), T(n)});
  flbgeo::VoxelGeometryBuilder<T> builder(n, n, n, domain, T(1), T(1.5));
  builder.addBox(domain, 1, 1, flbgeo::VoxelRole::Domain);
  return builder.build();
}

// Fluid only in [0, n/2)^3; the other seven eighths are solid.  A coarse
// uniform block table puts every active cell in one block, so greedy
// assignment by AABB size cannot balance active work.
flbgeo::VoxelGeometry<T> makeCorner(int n) {
  const T L = T(n);
  const T h = T(n / 2);
  const AABB<T, 3> domain(Vector<T, 3>{}, Vector<T, 3>{L, L, L});
  flbgeo::VoxelGeometryBuilder<T> builder(n, n, n, domain, T(1), T(1.5));
  builder.addBox(domain, 1, 1, flbgeo::VoxelRole::Domain);
  builder.addBox(AABB<T, 3>(Vector<T, 3>{h, T(0), T(0)},
                            Vector<T, 3>{L, L, L}),
                 2, 2, flbgeo::VoxelRole::Solid);
  builder.addBox(AABB<T, 3>(Vector<T, 3>{T(0), h, T(0)},
                            Vector<T, 3>{h, L, L}),
                 2, 2, flbgeo::VoxelRole::Solid);
  builder.addBox(AABB<T, 3>(Vector<T, 3>{T(0), T(0), h},
                            Vector<T, 3>{h, h, L}),
                 2, 2, flbgeo::VoxelRole::Solid);
  return builder.build();
}

void prepare(BlockGeometryHelper3D<T>& helper,
             const flbgeo::VoxelGeometry<T>& geometry) {
  helper.getFlagField().Init(geometry, ActiveFlag, VoidFlag);
}

void printMetrics(const char* label, const flbgeo::PartitionMetrics& m) {
  if (mpi().getRank() == 0) {
    std::cout << "[block/partition_planner] " << label
              << " blocks=" << m.Blocks << " active=" << m.TotalActive
              << " max_active_ratio=" << m.MaxActiveRatio
              << " overlap=" << m.OverlapRatio
              << " cut=" << m.CrossRankCutRatio << " cost=" << m.Cost
              << std::endl;
  }
}

template <unsigned int D>
T probeValue(const Vector<T, D>& pos, const Vector<T, D>& origin, T vox) {
  T value = T(1);
  for (unsigned int d = 0; d < D; ++d) {
    const long g = std::lround((pos[d] - origin[d]) / vox);
    value += T(g) * T(std::ldexp(1.0, 3 * static_cast<int>(d)));
  }
  return value;
}

// Scramble halo cells, run both plain exchange tables and verify every halo
// position owned by an active cell against its physical-position value.
// NormalCommunicate refreshes the first halo layer, AllNormalCommunicate every
// overlap layer; returns the number of checked second-or-deeper ghost cells.
template <unsigned int D, typename GeoT>
std::size_t checkHaloExchange(GeoT& geo,
                              const std::vector<std::uint8_t>& active,
                              const Vector<int, D>& baseMesh,
                              const Vector<T, D>& origin, T vox) {
  BlockFieldManager<RHO<T>, T, D> field(geo, T(0));
  int maxOverlap = 0;
  for (const auto& bf : field.getBlockFields()) {
    maxOverlap = std::max(maxOverlap, bf.getBlock().getOverlap());
  }
  std::size_t deepTotal = 0;
  for (int pass = 0; pass < 2; ++pass) {
    for (auto& bf : field.getBlockFields()) {
      auto& block = bf.getBlock();
      auto& arr = bf.getField(0);
      const auto& bmesh = block.getBaseBlock().getMesh();
      const int ov = block.getOverlap();
      for (std::size_t id = 0; id < arr.size(); ++id) {
        const Vector<int, D> loc = block.getLoc(id);
        bool owned = true;
        for (unsigned int d = 0; d < D; ++d) {
          if (loc[d] < ov || loc[d] >= ov + bmesh[d]) owned = false;
        }
        arr[id] = owned ? probeValue(block.getVoxel(loc), origin, vox)
                        : T(-777777);
      }
    }

    if (pass == 0) field.NormalCommunicate();
    else field.AllNormalCommunicate();

    std::size_t localBad = 0;
    std::size_t localChecked = 0;
    std::size_t localDeep = 0;
    for (auto& bf : field.getBlockFields()) {
      auto& block = bf.getBlock();
      auto& arr = bf.getField(0);
      const auto& bmesh = block.getBaseBlock().getMesh();
      const int ov = block.getOverlap();
      for (std::size_t id = 0; id < arr.size(); ++id) {
        const Vector<int, D> loc = block.getLoc(id);
        bool owned = true;
        int layer = 0;
        for (unsigned int d = 0; d < D; ++d) {
          if (loc[d] < ov || loc[d] >= ov + bmesh[d]) owned = false;
          int out = 0;
          if (loc[d] < ov) out = ov - loc[d];
          else if (loc[d] >= ov + bmesh[d]) out = loc[d] - (ov + bmesh[d] - 1);
          layer = std::max(layer, out);
        }
        if (owned) continue;
        if (pass == 0 && layer > 1) continue;
        const Vector<T, D> pos = block.getVoxel(loc);
        Vector<int, D> g;
        bool inside = true;
        for (unsigned int d = 0; d < D; ++d) {
          g[d] = static_cast<int>(std::lround((pos[d] - origin[d]) / vox));
          if (g[d] < 0 || g[d] >= baseMesh[d]) inside = false;
        }
        if (!inside) continue;
        std::size_t gid = static_cast<std::size_t>(g[0]) +
                          static_cast<std::size_t>(g[1]) * baseMesh[0];
        if constexpr (D == 3) {
          gid += static_cast<std::size_t>(g[2]) * baseMesh[0] * baseMesh[1];
        }
        if (gid >= active.size() || active[gid] == 0) continue;
        ++localChecked;
        if (layer > 1) ++localDeep;
        const T expected = probeValue(pos, origin, vox);
        if (std::abs(arr[id] - expected) > T(1e-12)) ++localBad;
      }
    }
#ifdef MPI_ENABLED
    unsigned long long badSum = 0, checkedSum = 0, blockSum = 0, deepSum = 0;
    const unsigned long long localBadULL = localBad;
    const unsigned long long localCheckedULL = localChecked;
    const unsigned long long localBlockULL = geo.getBlocks().size();
    const unsigned long long localDeepULL = localDeep;
    MPI_Allreduce(&localBadULL, &badSum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&localCheckedULL, &checkedSum, 1, MPI_UNSIGNED_LONG_LONG,
                  MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(&localBlockULL, &blockSum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                  MPI_COMM_WORLD);
    MPI_Allreduce(&localDeepULL, &deepSum, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                  MPI_COMM_WORLD);
    CHECK_EQ(badSum, 0ULL);
    if (blockSum > 1 && (pass == 1 || maxOverlap == 1)) {
      CHECK(checkedSum > 0);
    }
    deepTotal = static_cast<std::size_t>(deepSum);
#else
    CHECK_EQ(localBad, std::size_t(0));
    if (geo.getBlocks().size() > 1 && (pass == 1 || maxOverlap == 1)) {
      CHECK(localChecked > 0);
    }
    deepTotal = localDeep;
#endif
  }
  return deepTotal;
}

template <typename GeoT>
void checkCrossRankLinks(const GeoT& geo, int worldSize) {
#ifdef MPI_ENABLED
  unsigned long long local = 0;
  for (const auto& block : geo.getBlocks()) {
    local += block.getCommunicator().MPIComm.Recvs.size();
    local += block.getCommunicator().AllMPIComm.Recvs.size();
  }
  unsigned long long total = 0;
  MPI_Allreduce(&local, &total, 1, MPI_UNSIGNED_LONG_LONG, MPI_SUM,
                MPI_COMM_WORLD);
  if (worldSize > 1) CHECK(total > 0);
  else CHECK_EQ(total, 0ULL);
#else
  (void)geo;
  (void)worldSize;
#endif
}

double guardedCost(const flbgeo::PartitionMetrics& m) {
  const double over = std::max(0.0, m.MaxActiveRatio - 1.03);
  return m.Cost + 100.0 * over * over;
}

using SmallLeaves = std::vector<std::pair<flbgeo::PartitionBox<3>, int>>;

std::vector<SmallLeaves> smallGuillotine(
    const flbgeo::PartitionGrid<T, 3>& grid, flbgeo::PartitionBox<3> box,
    int parts) {
  if (!flbgeo::TrimBoxToActive(grid, box)) return {};
  if (parts <= 1) return {{{box, 0}}};
  std::vector<SmallLeaves> out;
  const std::size_t total = grid.sumBox(box.Lo, box.Hi);
  for (int axis = 0; axis < 3; ++axis) {
    const int lo = box.Lo[axis];
    const int hi = box.Hi[axis];
    if (hi - lo + 1 < 2) continue;
    for (int c = lo + 1; c <= hi; ++c) {
      flbgeo::PartitionBox<3> l = box, r = box;
      l.Hi[axis] = c - 1;
      r.Lo[axis] = c;
      const std::size_t la = grid.sumBox(l.Lo, l.Hi);
      const std::size_t ra = total - la;
      if (la == 0 || ra == 0) continue;
      for (int lp = 1; lp <= parts - 1; ++lp) {
        if (static_cast<int>(la) < lp ||
            static_cast<int>(ra) < parts - lp) {
          continue;
        }
        const auto Ls = smallGuillotine(grid, l, lp);
        const auto Rs = smallGuillotine(grid, r, parts - lp);
        for (const auto& L : Ls) {
          for (const auto& R : Rs) {
            SmallLeaves comb = L;
            for (auto pr : R) {
              pr.second += lp;
              comb.push_back(pr);
            }
            out.push_back(std::move(comb));
          }
        }
      }
    }
  }
  return out;
}

std::vector<std::uint8_t> makeBoxUnionMask(int nx, int ny, int nz,
                                           std::uint32_t seed) {
  std::mt19937 rng(seed);
  std::vector<std::uint8_t> active(
      static_cast<std::size_t>(nx) * ny * nz, 0);
  const int boxCount = 2 + static_cast<int>(rng() % 5);
  for (int b = 0; b < boxCount; ++b) {
    const int x0 = static_cast<int>(rng() % (nx - 20));
    const int y0 = static_cast<int>(rng() % (ny - 20));
    const int z0 = static_cast<int>(rng() % (nz - 20));
    const int sx = 8 + static_cast<int>(rng() % 70);
    const int sy = 8 + static_cast<int>(rng() % 50);
    const int sz = 8 + static_cast<int>(rng() % 40);
    for (int z = z0; z < std::min(nz, z0 + sz); ++z)
      for (int y = y0; y < std::min(ny, y0 + sy); ++y)
        for (int x = x0; x < std::min(nx, x0 + sx); ++x)
          active[static_cast<std::size_t>(x) +
                 (static_cast<std::size_t>(y) +
                  static_cast<std::size_t>(z) * ny) *
                     nx] = 1;
  }
  return active;
}

// Mirrors makeCorpusMask in benchmarks/partition_planner/bench.cpp so the
// corpus smoke subset tests the exact scenarios of the offline benchmark.
std::vector<std::uint8_t> makeCorpusMask(int shape, int trial, int nx, int ny,
                                         int nz) {
  std::mt19937 rng(7777u + static_cast<std::uint32_t>(shape * 1009) +
                   static_cast<std::uint32_t>(trial * 97));
  std::vector<std::uint8_t> a(static_cast<std::size_t>(nx) * ny * nz, 0);
  auto idx = [&](int x, int y, int z) {
    return static_cast<std::size_t>(x) +
           (static_cast<std::size_t>(y) + static_cast<std::size_t>(z) * ny) *
               nx;
  };
  if (shape == 0) {
    const int nb = 2 + static_cast<int>(rng() % 5);
    for (int b = 0; b < nb; ++b) {
      const int x0 = static_cast<int>(rng() % (nx - 20));
      const int y0 = static_cast<int>(rng() % (ny - 20));
      const int z0 = static_cast<int>(rng() % (nz - 20));
      const int sx = 8 + static_cast<int>(rng() % 70);
      const int sy = 8 + static_cast<int>(rng() % 50);
      const int sz = 8 + static_cast<int>(rng() % 40);
      for (int z = z0; z < std::min(nz, z0 + sz); ++z)
        for (int y = y0; y < std::min(ny, y0 + sy); ++y)
          for (int x = x0; x < std::min(nx, x0 + sx); ++x) a[idx(x, y, z)] = 1;
    }
  } else if (shape == 1) {
    const double cy = static_cast<double>(rng() % 40);
    const double sy = 0.3 + 0.5 * (rng() % 100) / 100.0;
    const double sz = 0.2 + 0.4 * (rng() % 100) / 100.0;
    for (int z = 0; z < nz; ++z)
      for (int y = 0; y < ny; ++y)
        for (int x = 0; x < nx; ++x) {
          const double dy = y - (cy + sy * x);
          const double dz = z - (20 + sz * x);
          if (dy * dy + dz * dz < 18 * 18) a[idx(x, y, z)] = 1;
        }
  } else if (shape == 2) {
    for (int z = 0; z < nz; ++z)
      for (int y = 0; y < ny; ++y)
        for (int x = 0; x < nx; ++x) {
          const double d = std::pow((x - nx / 2) / 70.0, 2) +
                           std::pow((y - ny / 2) / 45.0, 2) +
                           std::pow((z - nz / 2) / 35.0, 2);
          if (d < 1.0 && d > 0.65) a[idx(x, y, z)] = 1;
        }
  } else if (shape == 3) {
    for (int z = 10; z < 50; ++z)
      for (int y = 10; y < 110; ++y)
        for (int x = 10; x < 40; ++x) a[idx(x, y, z)] = 1;
    for (int z = 10; z < 50; ++z)
      for (int y = 10; y < 35; ++y)
        for (int x = 10; x < 180; ++x) a[idx(x, y, z)] = 1;
  } else if (shape == 4) {
    for (int z = 0; z < nz; ++z)
      for (int y = 0; y < ny; ++y)
        for (int x = 20; x < 170; ++x)
          if (x % 17 < 3) a[idx(x, y, z)] = 1;
  } else if (shape == 5) {
    for (int z = 20; z < 76; ++z)
      for (int y = 20; y < 108; ++y)
        for (int x = 20; x < 172; ++x)
          if (rng() % 100 < 15) a[idx(x, y, z)] = 1;
  } else if (shape == 6) {
    for (int z = 20; z < 80; ++z)
      for (int y = 15; y < 115; ++y)
        for (int x = 20; x < 175; ++x)
          if (x < 50 || x >= 145 || y < 40) a[idx(x, y, z)] = 1;
  } else {
    for (int z = 0; z < nz; ++z)
      for (int y = 30; y < std::min(ny, 230); ++y)
        for (int x = 30; x < std::min(nx, 230); ++x)
          if ((x + y + z) % 5 != 0) a[idx(x, y, z)] = 1;
  }
  return a;
}

bool planHasCleanCoverage(
    const BasicBlock<T, 3>& base, const std::vector<std::uint8_t>& active,
    const std::vector<BasicBlock<T, 3>>& blocks,
    const std::vector<std::vector<int>>& rb, std::size_t expectedRanks) {
  if (rb.size() != expectedRanks) return false;
  const int nx = base.getNx(), ny = base.getNy(), nz = base.getNz();
  const auto baseMin = base.getIdxBlock().getMin();
  std::vector<int> count(static_cast<std::size_t>(nx) * ny * nz, 0);
  std::vector<int> seen(blocks.size(), 0);
  for (std::size_t r = 0; r < rb.size(); ++r) {
    for (int id : rb[r]) {
      if (id < 0 || id >= static_cast<int>(blocks.size())) return false;
      if (blocks[id].getBlockId() != id || seen[id]++) return false;
      const auto b0 = blocks[id].getIdxBlock().getMin();
      const auto m = blocks[id].getMesh();
      for (int z = 0; z < m[2]; ++z)
        for (int y = 0; y < m[1]; ++y)
          for (int x = 0; x < m[0]; ++x) {
            const int gx = b0[0] - baseMin[0] + x;
            const int gy = b0[1] - baseMin[1] + y;
            const int gz = b0[2] - baseMin[2] + z;
            if (gx < 0 || gx >= nx || gy < 0 || gy >= ny || gz < 0 || gz >= nz)
              return false;
            ++count[static_cast<std::size_t>(gx) +
                    (static_cast<std::size_t>(gy) +
                     static_cast<std::size_t>(gz) * ny) *
                        nx];
          }
    }
  }
  for (std::size_t i = 0; i < blocks.size(); ++i)
    if (seen[i] != 1) return false;
  for (std::size_t i = 0; i < count.size(); ++i) {
    if (count[i] > 1) return false;
    if (active[i] && count[i] != 1) return false;
  }
  return true;
}

bool samePlanLayout(const flbgeo::PartitionPlan<T, 3>& a,
                    const flbgeo::PartitionPlan<T, 3>& b) {
  if (a.Blocks.size() != b.Blocks.size() || a.RankBlocks != b.RankBlocks)
    return false;
  for (std::size_t i = 0; i < a.Blocks.size(); ++i) {
    for (int d = 0; d < 3; ++d) {
      if (a.Blocks[i].getIdxBlock().getMin()[d] !=
              b.Blocks[i].getIdxBlock().getMin()[d] ||
          a.Blocks[i].getMesh()[d] != b.Blocks[i].getMesh()[d]) {
        return false;
      }
    }
  }
  return true;
}

// One block per rank as single-cell slabs; for overlap 2 the slabs are
// separated by one cell, so the only cross-rank link is a second halo layer
// and needs a neighbor table extended by the actual overlap.
void checkOverlapFixture3D(int P, int ov) {
  const int pitch = ov > 1 ? 2 : 1;
  const int nx = pitch * P;
  const int ny = 4;
  const int nz = 4;
  const AABB<T, 3> domain(Vector<T, 3>{},
                          Vector<T, 3>{T(nx), T(ny), T(nz)});
  BlockGeometryHelper3D<T> helper(nx, ny, nz, domain, T(1), 8, ov, 0, false);
  const BasicBlock<T, 3> base = helper.getBaseBlock();
  flbgeo::PartitionPlan<T, 3> plan;
  plan.RankBlocks.resize(static_cast<std::size_t>(P));
  for (int r = 0; r < P; ++r) {
    flbgeo::PartitionBox<3> box;
    box.Lo[0] = box.Hi[0] = pitch * r;
    box.Lo[1] = 0;
    box.Hi[1] = ny - 1;
    box.Lo[2] = 0;
    box.Hi[2] = nz - 1;
    plan.Blocks.push_back(flbgeo::MakeBlockFromBox(base, box, r));
    plan.RankBlocks[static_cast<std::size_t>(r)].push_back(r);
  }
  helper.ApplyPartitionPlan(plan);
  BlockGeometry3D<T> geo(helper);
  std::vector<std::uint8_t> active(static_cast<std::size_t>(nx) * ny * nz, 0);
  for (int z = 0; z < nz; ++z)
    for (int y = 0; y < ny; ++y)
      for (int x = 0; x < nx; x += pitch) {
        active[static_cast<std::size_t>(x) +
               (static_cast<std::size_t>(y) +
                static_cast<std::size_t>(z) * ny) * nx] = 1;
      }
  const std::size_t deep = checkHaloExchange<3>(
      geo, active, base.getMesh(), base.getMinCenter(), base.getVoxelSize());
  if (P > 1 && ov > 1) CHECK(deep > 0);
  checkCrossRankLinks(geo, P);
}

void checkOverlapFixture2D(int P, int ov) {
  const int pitch = ov > 1 ? 2 : 1;
  const int nx = pitch * P;
  const int ny = 4;
  const AABB<T, 2> domain(Vector<T, 2>{}, Vector<T, 2>{T(nx), T(ny)});
  BlockGeometryHelper2D<T> helper(nx, ny, domain, T(1), 8, 2, ov);
  const BasicBlock<T, 2> base = helper.getBaseBlock();
  flbgeo::PartitionPlan<T, 2> plan;
  plan.RankBlocks.resize(static_cast<std::size_t>(P));
  for (int r = 0; r < P; ++r) {
    flbgeo::PartitionBox<2> box;
    box.Lo[0] = box.Hi[0] = pitch * r;
    box.Lo[1] = 0;
    box.Hi[1] = ny - 1;
    plan.Blocks.push_back(flbgeo::MakeBlockFromBox(base, box, r));
    plan.RankBlocks[static_cast<std::size_t>(r)].push_back(r);
  }
  helper.ApplyPartitionPlan(plan);
  BlockGeometry2D<T> geo(helper);
  std::vector<std::uint8_t> active(static_cast<std::size_t>(nx) * ny, 0);
  for (int y = 0; y < ny; ++y)
    for (int x = 0; x < nx; x += pitch) {
      active[static_cast<std::size_t>(x) +
             static_cast<std::size_t>(y) * nx] = 1;
    }
  const std::size_t deep = checkHaloExchange<2>(
      geo, active, base.getMesh(), base.getMinCenter(), base.getVoxelSize());
  if (P > 1 && ov > 1) CHECK(deep > 0);
  checkCrossRankLinks(geo, P);
}

}  // namespace

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);
  const int P = mpi().getSize();

  for (int ov : {1, 2}) {
    checkOverlapFixture3D(P, ov);
    checkOverlapFixture2D(P, ov);
  }

  // --- uniform domain: planner must match RCB, support P/T, be deterministic
  constexpr int N = 60;
  const AABB<T, 3> domain(Vector<T, 3>{}, Vector<T, 3>{T(N), T(N), T(N)});
  const flbgeo::VoxelGeometry<T> uniform = makeUniform(N);
  const std::size_t uniformActive =
      uniform.countRole(flbgeo::VoxelRole::Domain);
  CHECK_EQ(uniformActive, static_cast<std::size_t>(N) * N * N);

  flbgeo::PartitionParams params;
  params.Ranks = P;
  params.Threads = 1;
  params.Overlap = 1;

  BlockGeometryHelper3D<T> plannerHelper(N, N, N, domain, T(1), 8, 1, 0, false);
  prepare(plannerHelper, uniform);
  const flbgeo::PartitionMetrics plannerMetrics =
      plannerHelper.RankFirstDecomposition(params, false);
  printMetrics("planner-uniform", plannerMetrics);
  CHECK_EQ(plannerMetrics.Blocks, P);
  CHECK_EQ(plannerMetrics.TotalActive, uniformActive);
  CHECK_EQ(plannerMetrics.MaxBlocksPerRank, 1);
  CHECK_NEAR(plannerMetrics.MaxActiveRatio, 1.0, 1e-12);
  CHECK(plannerMetrics.Cost > 0.);
  plannerHelper.ValidateActiveCoverage(VoidFlag, false);

  // Non-power-of-two rank counts: RCB rejects them, the planner splits the
  // part budget proportionally to active work.  R != P previews offline so a
  // layout that cannot be owned by this world is never installed on the helper.
  for (int R : {2, 3, 4}) {
    BlockGeometryHelper3D<T> rankHelper(N, N, N, domain, T(1), 8, 1, 0, false);
    prepare(rankHelper, uniform);
    const auto layoutBefore = rankHelper.GetBlockLayout();
    flbgeo::PartitionParams rp;
    rp.Ranks = R;
    rp.Threads = 1;
    rp.Overlap = 1;
    if (R == P) {
      const flbgeo::PartitionMetrics rm =
          rankHelper.RankFirstDecomposition(rp, false);
      CHECK_EQ(rm.Blocks, R);
      CHECK_EQ(rm.TotalActive, uniformActive);
      CHECK_NEAR(rm.MaxActiveRatio, 1.0, 1e-12);
      rankHelper.ValidateActiveCoverage(VoidFlag, false);
    } else {
      const auto plan = rankHelper.PlanPartition(rp);
      CHECK_EQ(plan.RankBlocks.size(), static_cast<std::size_t>(R));
      CHECK_EQ(plan.Blocks.size(), static_cast<std::size_t>(R));
      std::size_t ownedActive = 0;
      for (std::size_t count : plan.Metrics.RankActive) ownedActive += count;
      CHECK_EQ(ownedActive, uniformActive);
      CHECK_NEAR(plan.Metrics.MaxActiveRatio, 1.0, 1e-12);
      CHECK(rankHelper.GetBlockLayout() == layoutBefore);
    }
  }

  // Default params resolve Ranks to the MPI size and produce a geometry with
  // working cross-rank links on a fresh helper.
  {
    BlockGeometryHelper3D<T> defHelper(N, N, N, domain, T(1), 8, 1, 0, false);
    prepare(defHelper, uniform);
    const flbgeo::PartitionMetrics dm =
        defHelper.RankFirstDecomposition(flbgeo::PartitionParams{}, false);
    CHECK_EQ(dm.Ranks, P);
    CHECK_EQ(defHelper.getAllBlockIndices().size(), static_cast<std::size_t>(P));
    BlockGeometry3D<T> dgeo(defHelper);
    const auto& base = defHelper.getBaseBlock();
    checkHaloExchange<3>(dgeo, defHelper.BuildActiveMask(VoidFlag),
                         base.getMesh(), base.getMinCenter(),
                         base.getVoxelSize());
    checkCrossRankLinks(dgeo, P);
  }

  // Preview plans with arbitrary Ranks do not mutate the helper; applying a
  // plan with non-sequential block ids remaps them cleanly.
  {
    BlockGeometryHelper3D<T> preview(N, N, N, domain, T(1), 8, 1, 0, false);
    prepare(preview, uniform);
    preview.CreateBlocks(3, 3, 3);
    preview.LoadBalancing(P);
    const auto before = preview.GetBlockLayout();
    flbgeo::PartitionParams pp;
    pp.Ranks = P + 2;
    const auto previewOnly = preview.PlanPartition(pp);
    CHECK_EQ(previewOnly.RankBlocks.size(), static_cast<std::size_t>(P + 2));
    CHECK(preview.GetBlockLayout() == before);

    flbgeo::PartitionParams ap;
    ap.Ranks = P;
    ap.Threads = 2;
    auto custom = preview.PlanPartition(ap);
    for (std::size_t i = 0; i < custom.Blocks.size(); ++i) {
      custom.Blocks[i].setBlockId(37 + 5 * static_cast<int>(i));
    }
    for (auto& row : custom.RankBlocks) {
      for (int& id : row) id = 37 + 5 * id;
    }
    CHECK(flbgeo::ValidatePartitionPlanAssignment(custom, P, nullptr));
    preview.ApplyPartitionPlan(custom);
    BlockGeometry3D<T> pgeo(preview);
    const auto& base = preview.getBaseBlock();
    checkHaloExchange<3>(pgeo, preview.BuildActiveMask(VoidFlag),
                         base.getMesh(), base.getMinCenter(),
                         base.getVoxelSize());
  }

  // Pure assignment validation rejects rank-count mismatches, duplicate,
  // missing, unknown and invalid block ids without exiting the process.
  {
    BlockGeometryHelper3D<T> vh(N, N, N, domain, T(1), 8, 1, 0, false);
    prepare(vh, uniform);
    flbgeo::PartitionParams vp;
    vp.Ranks = P;
    const auto good = vh.PlanPartition(vp);
    std::string err;
    CHECK(flbgeo::ValidatePartitionPlanAssignment(good, P, &err));

    CHECK(!flbgeo::ValidatePartitionPlanAssignment(good, P + 1, &err));
    auto badRows = good;
    badRows.RankBlocks.resize(static_cast<std::size_t>(P + 1));
    CHECK(!flbgeo::ValidatePartitionPlanAssignment(badRows, P, &err));

    auto dup = good;
    dup.RankBlocks[0].push_back(dup.RankBlocks[0].front());
    CHECK(!flbgeo::ValidatePartitionPlanAssignment(dup, P, &err));

    auto missing = good;
    missing.RankBlocks[0].erase(missing.RankBlocks[0].begin());
    CHECK(!flbgeo::ValidatePartitionPlanAssignment(missing, P, &err));

    auto unknown = good;
    unknown.RankBlocks[0][0] = 999999;
    CHECK(!flbgeo::ValidatePartitionPlanAssignment(unknown, P, &err));

    auto negId = good;
    negId.Blocks[0].setBlockId(-3);
    CHECK(!flbgeo::ValidatePartitionPlanAssignment(negId, P, &err));
  }

  // Determinism: the same input produces the same block table, and applying
  // the plan twice is idempotent.
  const std::vector<BlockLayoutEntry> layoutOnce =
      plannerHelper.GetBlockLayout();
  BlockGeometryHelper3D<T> plannerAgain(N, N, N, domain, T(1), 8, 1, 0, false);
  prepare(plannerAgain, uniform);
  plannerAgain.RankFirstDecomposition(params, false);
  CHECK(layoutOnce == plannerAgain.GetBlockLayout());
  plannerHelper.RankFirstDecomposition(params, false);
  CHECK(layoutOnce == plannerHelper.GetBlockLayout());

  // P/T: two blocks per rank, still balanced by active work; more blocks
  // increase the halo overlap.
  params.Threads = 2;
  BlockGeometryHelper3D<T> threadedHelper(N, N, N, domain, T(1), 8, 1, 0, false);
  prepare(threadedHelper, uniform);
  const flbgeo::PartitionMetrics threadedMetrics =
      threadedHelper.RankFirstDecomposition(params, false);
  printMetrics("planner-uniform-T2", threadedMetrics);
  CHECK_EQ(threadedMetrics.Blocks, 2 * P);
  CHECK_EQ(threadedMetrics.MaxBlocksPerRank, 2);
  CHECK_NEAR(threadedMetrics.MaxActiveRatio, 1.0, 1e-12);
  CHECK(threadedMetrics.OverlapRatio > plannerMetrics.OverlapRatio);
  threadedHelper.ValidateActiveCoverage(VoidFlag, false);
  {
    BlockGeometry3D<T> tgeo(threadedHelper);
    const auto& base = threadedHelper.getBaseBlock();
    checkHaloExchange<3>(tgeo, threadedHelper.BuildActiveMask(VoidFlag),
                         base.getMesh(), base.getMinCenter(),
                         base.getVoxelSize());
    checkCrossRankLinks(tgeo, P);
  }

  // Applying over a previous LoadBalancing() replaces, rather than reuses, its
  // MPI neighbour table (Threads=2 also creates multiple blocks per rank).
  {
    BlockGeometryHelper3D<T> reused(N, N, N, domain, T(1), 8, 1, 0, false);
    prepare(reused, uniform);
    reused.CreateBlocks(4, 4, 4);
    reused.LoadBalancing(P);
    flbgeo::PartitionParams rp2;
    rp2.Threads = 2;
    const auto rm = reused.RankFirstDecomposition(rp2, false);
    CHECK_EQ(rm.Ranks, P);
    BlockGeometry3D<T> rgeo(reused);
    const auto& base = reused.getBaseBlock();
    checkHaloExchange<3>(rgeo, reused.BuildActiveMask(VoidFlag), base.getMesh(),
                         base.getMinCenter(), base.getVoxelSize());
    checkCrossRankLinks(rgeo, P);
  }

  // Old RCB candidate on the same uniform geometry: the planner must not be
  // worse under the shared surrogate cost.
  if (P > 1 && (P & (P - 1)) == 0) {
    BlockGeometryHelper3D<T> rcbHelper(N, N, N, domain, T(1), 8, 1, 0, false);
    prepare(rcbHelper, uniform);
    rcbHelper.RCBOptimization(P);
    rcbHelper.LoadBalancing(P);
    const flbgeo::PartitionMetrics rcbMetrics = rcbHelper.MeasurePartition(1);
    printMetrics("rcb-uniform", rcbMetrics);
    CHECK(plannerMetrics.Cost <= rcbMetrics.Cost + 1e-9);
    CHECK(plannerMetrics.MaxActiveRatio <= rcbMetrics.MaxActiveRatio + 1e-12);
  }

  // --- asymmetric geometry: active cells only in one corner octant
  constexpr int M = 32;
  const AABB<T, 3> cornerDomain(Vector<T, 3>{}, Vector<T, 3>{T(M), T(M), T(M)});
  const flbgeo::VoxelGeometry<T> corner = makeCorner(M);
  const std::size_t cornerActive =
      corner.countRole(flbgeo::VoxelRole::Domain);
  CHECK_EQ(cornerActive, static_cast<std::size_t>(M / 2) * (M / 2) * (M / 2));

  if (P > 1) {
    flbgeo::PartitionParams planParams;
    planParams.Ranks = P;
    planParams.Threads = 1;
    planParams.Overlap = 1;

    BlockGeometryHelper3D<T> cornerPlanner(M, M, M, cornerDomain, T(1), 8, 1,
                                           0, false);
    prepare(cornerPlanner, corner);
    const flbgeo::PartitionMetrics cornerPlanMetrics =
        cornerPlanner.RankFirstDecomposition(planParams, false);
    printMetrics("planner-corner", cornerPlanMetrics);
    CHECK_EQ(cornerPlanMetrics.TotalActive, cornerActive);
    // With P=3, 4096 active cells cannot divide equally (best ratio 1.03125).
    CHECK(cornerPlanMetrics.MaxActiveRatio < 1.05);
    cornerPlanner.ValidateActiveCoverage(VoidFlag, false);

    // Existing greedy assignment over a manual 2x2x2 table: all active work
    // lands on the ranks owning the one non-void block.
    BlockGeometryHelper3D<T> greedyHelper(M, M, M, cornerDomain, T(1), 8, 1,
                                          0, false);
    prepare(greedyHelper, corner);
    greedyHelper.CreateBlocks(2, 2, 2);
    greedyHelper.LoadBalancing(P);
    const flbgeo::PartitionMetrics greedyMetrics =
        greedyHelper.MeasurePartition(1);
    printMetrics("greedy-corner", greedyMetrics);
    CHECK_EQ(greedyMetrics.TotalActive, cornerActive);
    CHECK(cornerPlanMetrics.MaxActiveRatio < greedyMetrics.MaxActiveRatio);
    CHECK(cornerPlanMetrics.Cost < greedyMetrics.Cost);

    // Existing AdaptiveOptimization + greedy path on the same geometry.
    BlockGeometryHelper3D<T> adaptiveHelper(M, M, M, cornerDomain, T(1), 8, 1,
                                            0, false);
    prepare(adaptiveHelper, corner);
    adaptiveHelper.AdaptiveOptimization(P);
    adaptiveHelper.LoadBalancing(P);
    const flbgeo::PartitionMetrics adaptiveMetrics =
        adaptiveHelper.MeasurePartition(1);
    printMetrics("adaptive-greedy-corner", adaptiveMetrics);
    CHECK_EQ(adaptiveMetrics.TotalActive, cornerActive);
    CHECK(cornerPlanMetrics.Cost < adaptiveMetrics.Cost);

    // Existing RCB candidate on the asymmetric geometry (printed for
    // comparison; the planner trims void space so its cost should be lower).
    if ((P & (P - 1)) == 0) {
      BlockGeometryHelper3D<T> cornerRcb(M, M, M, cornerDomain, T(1), 8, 1,
                                         0, false);
      prepare(cornerRcb, corner);
      cornerRcb.RCBOptimization(P);
      cornerRcb.LoadBalancing(P);
      const flbgeo::PartitionMetrics cornerRcbMetrics =
          cornerRcb.MeasurePartition(1);
      printMetrics("rcb-corner", cornerRcbMetrics);
      CHECK_EQ(cornerRcbMetrics.TotalActive, cornerActive);
    }
  }

  // Cut search and weight invariants: coarse-to-fine is a superset of
  // coarse-only and a subset of exhaustive search for one node.
  {
    constexpr int N3 = 300;
    const AABB<T, 3> dom3(Vector<T, 3>{T(0), T(0), T(0)},
                          Vector<T, 3>{T(N3), T(40), T(40)});
    BasicBlock<T, 3> base(T(1), dom3,
                          AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                                       Vector<int, 3>{N3 - 1, 39, 39}));
    flbgeo::PartitionGrid<T, 3> grid(base, std::vector<std::uint8_t>{});
    flbgeo::PartitionBox<3> box;
    for (int d = 0; d < 3; ++d) box.Lo[d] = 0;
    box.Hi[0] = N3 - 1;
    box.Hi[1] = 39;
    box.Hi[2] = 39;
    const std::size_t expectedFaces =
        static_cast<std::size_t>(299 * 40 * 40 + 2 * 300 * 39 * 40);
    CHECK_EQ(grid.getActiveFaces(), expectedFaces);

    flbgeo::PartitionParams coarseP;
    coarseP.MaxCutCandidates = 32;
    coarseP.CutRefineTop = 0;
    auto coarseCut = flbgeo::ChooseCut(grid, box, 4, coarseP, true);

    flbgeo::PartitionParams refineP = coarseP;
    refineP.CutRefineTop = 4;
    auto refineCut = flbgeo::ChooseCut(grid, box, 4, refineP, true);

    flbgeo::PartitionParams exactP;
    exactP.MaxCutCandidates = 0;
    exactP.CutRefineTop = 0;
    auto exactCut = flbgeo::ChooseCut(grid, box, 4, exactP, true);
    CHECK(coarseCut.Valid && refineCut.Valid && exactCut.Valid);
    CHECK(refineCut.Score <= coarseCut.Score + 1e-12);
    CHECK(exactCut.Score <= refineCut.Score + 1e-12);

    // Without the non-negative cross-rank term the minimum score cannot rise.
    auto localCut = flbgeo::ChooseCut(grid, box, 4, coarseP, false);
    CHECK(localCut.Score <= coarseCut.Score + 1e-12);

    // With Overlap as the only active weight, cutting perpendicular to x
    // minimises halo volume; larger Overlap increases the penalty and the
    // score is linear in the Overlap weight itself.
    flbgeo::PartitionParams ovP;
    ovP.Weights = flbgeo::PartitionCostWeights{};
    ovP.Weights.ActiveBalance = 0;
    ovP.Weights.AllocatedBalance = 0;
    ovP.Weights.CrossRankCut = 0;
    ovP.Weights.Overlap = 1;
    ovP.Overlap = 1;
    auto ov1 = flbgeo::ChooseCut(grid, box, 4, ovP, true);
    ovP.Overlap = 3;
    auto ov3 = flbgeo::ChooseCut(grid, box, 4, ovP, true);
    CHECK_EQ(ov1.Axis, 0);
    CHECK_EQ(ov3.Axis, 0);
    CHECK(ov3.Score > ov1.Score);
    ovP.Overlap = 1;
    ovP.Weights.Overlap = 3;
    auto w3 = flbgeo::ChooseCut(grid, box, 4, ovP, true);
    CHECK_NEAR(w3.Score, 3.0 * ov1.Score, 1e-12);

    // Binary-search TrimBoxToActive matches brute force on random sparse masks.
    {
      std::mt19937 rng(4242);
      bool trimOk = true;
      for (int t = 0; t < 40; ++t) {
        std::vector<std::uint8_t> am(40 * 32 * 24, 0);
        for (auto& v : am) v = (rng() % 100 < 7) ? 1 : 0;
        BasicBlock<T, 3> rb(T(1), AABB<T, 3>(Vector<T, 3>{0, 0, 0},
                                             Vector<T, 3>{40, 32, 24}),
                            AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                                         Vector<int, 3>{39, 31, 23}));
        flbgeo::PartitionGrid<T, 3> rgrid(rb, am);
        flbgeo::PartitionBox<3> bx;
        bx.Lo[0] = rng() % 20; bx.Hi[0] = bx.Lo[0] + 5 + rng() % 15;
        bx.Lo[1] = rng() % 16; bx.Hi[1] = bx.Lo[1] + 3 + rng() % 10;
        bx.Lo[2] = rng() % 12; bx.Hi[2] = bx.Lo[2] + 3 + rng() % 8;
        flbgeo::PartitionBox<3> ref = bx;
        Vector<int, 3> lo = ref.Hi, hi = ref.Lo;
        bool any = false;
        for (int z = ref.Lo[2]; z <= ref.Hi[2]; ++z)
          for (int y = ref.Lo[1]; y <= ref.Hi[1]; ++y)
            for (int x = ref.Lo[0]; x <= ref.Hi[0]; ++x)
              if (am[x + y * 40 + z * 40 * 32]) {
                any = true;
                lo[0] = std::min(lo[0], x); hi[0] = std::max(hi[0], x);
                lo[1] = std::min(lo[1], y); hi[1] = std::max(hi[1], y);
                lo[2] = std::min(lo[2], z); hi[2] = std::max(hi[2], z);
              }
        const bool got = flbgeo::TrimBoxToActive(rgrid, bx);
        if (got != any) trimOk = false;
        if (any) {
          for (int d = 0; d < 3; ++d)
            if (bx.Lo[d] != lo[d] || bx.Hi[d] != hi[d]) trimOk = false;
        }
      }
      CHECK(trimOk);
    }

    // Exact cut-plane face counts match a brute-force scan over the plane.
    {
      std::mt19937 rng(999);
      std::vector<std::uint8_t> am(24 * 16 * 12, 0);
      for (auto& v : am) v = (rng() % 100 < 30) ? 1 : 0;
      BasicBlock<T, 3> rb(T(1),
                          AABB<T, 3>(Vector<T, 3>{0, 0, 0},
                                     Vector<T, 3>{24, 16, 12}),
                          AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                                       Vector<int, 3>{23, 15, 11}));
      flbgeo::PartitionGrid<T, 3> g(rb, am);
      flbgeo::PartitionBox<3> bx;
      const int lo[3] = {2, 1, 1};
      const int hi[3] = {20, 14, 10};
      for (int d = 0; d < 3; ++d) { bx.Lo[d] = lo[d]; bx.Hi[d] = hi[d]; }
      const auto faces = flbgeo::ComputeCutFaceCounts(g, bx);
      auto idx = [&](int x, int y, int z) {
        return static_cast<std::size_t>(x) +
               (static_cast<std::size_t>(y) +
                static_cast<std::size_t>(z) * 16) *
                   24;
      };
      bool ok = true;
      for (int axis = 0; axis < 3; ++axis) {
        for (int c = lo[axis] + 1; c <= hi[axis]; ++c) {
          std::size_t brute = 0;
          const int xlo = (axis == 0) ? c - 1 : lo[0];
          const int xhi = (axis == 0) ? c - 1 : hi[0];
          const int ylo = (axis == 1) ? c - 1 : lo[1];
          const int yhi = (axis == 1) ? c - 1 : hi[1];
          const int zlo = (axis == 2) ? c - 1 : lo[2];
          const int zhi = (axis == 2) ? c - 1 : hi[2];
          for (int z = zlo; z <= zhi; ++z)
            for (int y = ylo; y <= yhi; ++y)
              for (int x = xlo; x <= xhi; ++x) {
                int p1[3] = {x, y, z};
                int p2[3] = {x, y, z};
                p2[axis] += 1;
                if (am[idx(p1[0], p1[1], p1[2])] &&
                    am[idx(p2[0], p2[1], p2[2])]) {
                  ++brute;
                }
              }
          if (faces[axis][static_cast<std::size_t>(c - lo[axis])] != brute) {
            ok = false;
          }
        }
      }
      CHECK(ok);
    }

    // Layout validation rejects invalid rank tables, overlapping blocks,
    // out-of-base blocks and uncovered active cells.
    {
      constexpr int B = 8;
      auto mk = [&](int x0, int x1, int y0, int y1, int z0, int z1, int id) {
        return BasicBlock<T, 3>(
            T(1),
            AABB<T, 3>(Vector<T, 3>{T(x0), T(y0), T(z0)},
                       Vector<T, 3>{T(x1 + 1), T(y1 + 1), T(z1 + 1)}),
            AABB<int, 3>(Vector<int, 3>{x0, y0, z0},
                         Vector<int, 3>{x1, y1, z1}),
            id);
      };
      const BasicBlock<T, 3> base = mk(0, B - 1, 0, B - 1, 0, B - 1, -1);
      const auto active = std::vector<std::uint8_t>(
          static_cast<std::size_t>(B) * B * B, 1);
      std::string err;
      const std::vector<BasicBlock<T, 3>> good = {
          mk(0, 3, 0, B - 1, 0, B - 1, 0),
          mk(4, B - 1, 0, B - 1, 0, B - 1, 1)};
      CHECK(flbgeo::ValidatePartitionLayout(good, {{0}, {1}}, &err));
      CHECK(err.empty());
      CHECK(!flbgeo::ValidatePartitionLayout(good, {}, &err));
      CHECK(!err.empty());
      auto dupId = good;
      dupId[1].setBlockId(0);
      CHECK(!flbgeo::ValidatePartitionLayout(dupId, {{0}, {1}}, &err));
      CHECK(!flbgeo::ValidatePartitionLayout(good, {{0}}, &err));
      CHECK(!flbgeo::ValidatePartitionLayout(good, {{0}, {1, 7}}, &err));
      CHECK(!flbgeo::ValidatePartitionLayout(good, {{0}, {0, 1}}, &err));
      CHECK(flbgeo::ValidatePartitionLayout(good, {{0}, {1}}, &err));
      CHECK(err.empty());

      const auto mGood = flbgeo::MeasurePartitionLayout(base, active, good,
                                                        {{0}, {1}}, 1, {}, &err);
      CHECK(err.empty());
      CHECK_EQ(mGood.TotalActive, active.size());

      const std::vector<BasicBlock<T, 3>> overlap = {
          mk(0, 5, 0, B - 1, 0, B - 1, 0),
          mk(4, B - 1, 0, B - 1, 0, B - 1, 1)};
      flbgeo::MeasurePartitionLayout(base, active, overlap, {{0}, {1}}, 1, {},
                                    &err);
      CHECK(!err.empty());
      const std::vector<BasicBlock<T, 3>> outside = {
          mk(0, B, 0, B - 1, 0, B - 1, 0)};
      flbgeo::MeasurePartitionLayout(base, active, outside, {{0}}, 1, {}, &err);
      CHECK(!err.empty());
      const std::vector<BasicBlock<T, 3>> partial = {
          mk(0, 3, 0, B - 1, 0, B - 1, 0)};
      flbgeo::MeasurePartitionLayout(base, active, partial, {{0}}, 1, {}, &err);
      CHECK(!err.empty());
    }

    // Repeated planning with refinement and custom weights is deterministic.
    BlockGeometryHelper3D<T> asym(48, 48, 48,
                                  AABB<T, 3>(Vector<T, 3>{0, 0, 0},
                                             Vector<T, 3>{48, 48, 48}),
                                  T(1), 8, 2, 0, false);
    prepare(asym, makeCorner(48));
    flbgeo::PartitionParams wp;
    wp.Ranks = P;
    wp.Threads = 2;
    wp.Overlap = 2;
    wp.Weights.Overlap = 2.0;
    wp.Weights.CrossRankCut = 1.5;
    wp.MaxCutCandidates = 16;
    wp.CutRefineTop = 3;
    const auto wPlan1 = asym.PlanPartition(wp);
    const auto wPlan2 = asym.PlanPartition(wp);
    CHECK(samePlanLayout(wPlan1, wPlan2));
    CHECK_EQ(wPlan1.Metrics.TotalActive, static_cast<std::size_t>(24 * 24 * 24));
    // Reported Cost stays on the canonical default weights even when search
    // weights differ, so layouts from different parameters are comparable.
    CHECK_NEAR(wPlan1.Metrics.Cost,
               flbgeo::ComputePartitionCost(wPlan1.Metrics), 1e-12);

    std::size_t baseSum = 0;
    for (std::size_t v : wPlan1.Metrics.RankBase) baseSum += v;
    CHECK_EQ(baseSum, wPlan1.Metrics.TotalBase);
  }

  // Cache-axis preference: a central void column in a cube makes the balanced
  // cut prefer the x/y planes and leave a z-long block; the search-only
  // shape term keeps the contiguous x extent longest.
  {
    constexpr int C = 40;
    std::vector<std::uint8_t> active(static_cast<std::size_t>(C) * C * C, 1);
    for (int z = 0; z < 28; ++z)
      for (int y = 16; y < 24; ++y)
        for (int x = 16; x < 24; ++x)
          active[static_cast<std::size_t>(x) +
                 (static_cast<std::size_t>(y) + static_cast<std::size_t>(z) * C) *
                     C] = 0;
    BasicBlock<T, 3> base(T(1),
                          AABB<T, 3>(Vector<T, 3>{0, 0, 0},
                                     Vector<T, 3>{T(C), T(C), T(C)}),
                          AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                                       Vector<int, 3>{C - 1, C - 1, C - 1}));
    flbgeo::PartitionParams pref;
    pref.Ranks = 4;
    pref.Threads = 1;
    pref.Overlap = 1;
    const auto prefPlan = flbgeo::PlanPartition<T, 3>(base, active, pref);
    CHECK(planHasCleanCoverage(base, active, prefPlan.Blocks,
                               prefPlan.RankBlocks, 4));
    bool allXLongest = true;
    for (const auto& b : prefPlan.Blocks) {
      const auto m = b.getMesh();
      if (m[0] < m[1] || m[0] < m[2]) allXLongest = false;
    }
    CHECK(allXLongest);

    flbgeo::PartitionParams noPref = pref;
    noPref.CacheAxisWeight = 0;
    const auto noPrefPlan = flbgeo::PlanPartition<T, 3>(base, active, noPref);
    bool anyXShort = false;
    for (const auto& b : noPrefPlan.Blocks) {
      const auto m = b.getMesh();
      if (m[0] < m[1] || m[0] < m[2]) anyXShort = true;
    }
    CHECK(anyXShort);
  }

  // Cache-axis fallback: a weight that pushes a corpus mask above the 1.05
  // rank-load ceiling retries without the shape term and keeps the balanced
  // layout.
  {
    const int nx = 192, ny = 128, nz = 96;
    BasicBlock<T, 3> base(T(1),
                          AABB<T, 3>(Vector<T, 3>{0, 0, 0},
                                     Vector<T, 3>{T(nx), T(ny), T(nz)}),
                          AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                                       Vector<int, 3>{nx - 1, ny - 1, nz - 1}));
    const auto active = makeCorpusMask(0, 3, nx, ny, nz);
    flbgeo::PartitionParams sp;
    sp.Ranks = 7;
    sp.Threads = 1;
    sp.Overlap = 2;
    sp.CacheAxisWeight = 0.05;
    const auto guarded = flbgeo::PlanPartition<T, 3>(base, active, sp);
    flbgeo::PartitionParams plain = sp;
    plain.CacheAxisWeight = 0;
    const auto plainPlan = flbgeo::PlanPartition<T, 3>(base, active, plain);
    CHECK(guarded.Metrics.MaxActiveRatio <= 1.05);
    CHECK(samePlanLayout(guarded, plainPlan));
  }

  // Soft-cap regression fixture: pure linear local active weights let one rank
  // reach 11.7% overload; default soft cap brings it under 1.05 with less halo.
  // Cache-axis preference is disabled so only the load cap varies.
  {
    const int nx = 192, ny = 128, nz = 96;
    BasicBlock<T, 3> base(T(1),
                          AABB<T, 3>(Vector<T, 3>{0, 0, 0},
                                     Vector<T, 3>{T(nx), T(ny), T(nz)}),
                          AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                                       Vector<int, 3>{nx - 1, ny - 1, nz - 1}));
    const auto active = makeBoxUnionMask(nx, ny, nz, 8068);
    flbgeo::PartitionParams lp;
    lp.Ranks = 7;
    lp.Threads = 1;
    lp.Overlap = 1;
    lp.CacheAxisWeight = 0;
    lp.ActiveBalancePenalty = 0;
    const auto linPlan = flbgeo::PlanPartition<T, 3>(base, active, lp);
    flbgeo::PartitionParams dp = lp;
    dp.ActiveBalancePenalty = 200;
    dp.ActiveBalanceCap = 0.03;
    const auto defPlan = flbgeo::PlanPartition<T, 3>(base, active, dp);
    CHECK(linPlan.Metrics.MaxActiveRatio > 1.10);
    CHECK(defPlan.Metrics.MaxActiveRatio < 1.05);
    CHECK(defPlan.Metrics.MaxActiveRatio < linPlan.Metrics.MaxActiveRatio);
    CHECK(defPlan.Metrics.OverlapRatio < linPlan.Metrics.OverlapRatio);
    std::size_t ownedActive = 0;
    for (std::size_t v : defPlan.Metrics.RankActive) ownedActive += v;
    CHECK_EQ(ownedActive, defPlan.Metrics.TotalActive);
  }

  // Exact small-instance optimality check against all guillotine box
  // partitions into R non-empty active leaves, using the load-guarded cost.
  for (int shape = 0; shape < 2; ++shape) {
    constexpr int nx = 10, ny = 8, nz = 8;
    std::vector<std::uint8_t> active(nx * ny * nz, 0);
    for (int z = 0; z < nz; ++z)
      for (int y = 0; y < ny; ++y)
        for (int x = 0; x < nx; ++x) {
          const bool on =
              shape == 0
                  ? ((x < 6 && y < 4) || (x < 3 && y < 8) || (z < 3 && x < 8))
                  : (std::abs(T(y) - T(1.6) - T(0.45 * x)) < T(1.8) && z >= 1 &&
                     z < 7);
          if (on) active[x + y * nx + z * nx * ny] = 1;
        }
    BasicBlock<T, 3> base(T(1),
                          AABB<T, 3>(Vector<T, 3>{0, 0, 0},
                                     Vector<T, 3>{T(nx), T(ny), T(nz)}),
                          AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                                       Vector<int, 3>{nx - 1, ny - 1, nz - 1}));
    flbgeo::PartitionGrid<T, 3> grid(base, active);
    for (int R : {2, 3}) {
      for (int ov : {1, 2}) {
        double bestGuarded = std::numeric_limits<double>::max();
        for (const auto& part : smallGuillotine(grid, {{0, 0, 0}, {nx - 1, ny - 1, nz - 1}}, R)) {
          if (static_cast<int>(part.size()) != R) continue;
          std::vector<BasicBlock<T, 3>> blocks;
          std::vector<std::vector<int>> rb(R);
          for (std::size_t i = 0; i < part.size(); ++i) {
            blocks.push_back(flbgeo::MakeBlockFromBox(base, part[i].first,
                                                      static_cast<int>(i)));
            rb[part[i].second].push_back(static_cast<int>(i));
          }
          const auto m = flbgeo::MeasurePartitionLayout(base, active, blocks,
                                                        rb, ov);
          std::size_t sumR = 0;
          for (std::size_t v : m.RankActive) sumR += v;
          if (sumR != m.TotalActive || m.Blocks != R) continue;
          bestGuarded = std::min(bestGuarded, guardedCost(m));
        }
        flbgeo::PartitionParams pp;
        pp.Ranks = R;
        pp.Threads = 1;
        pp.Overlap = ov;
        const auto plan = flbgeo::PlanPartition<T, 3>(base, active, pp);
        const double gap = guardedCost(plan.Metrics) / bestGuarded - 1.0;
        std::size_t ownedActive = 0;
        for (std::size_t v : plan.Metrics.RankActive) ownedActive += v;
        CHECK_EQ(ownedActive, plan.Metrics.TotalActive);
        CHECK(gap < 0.05);
      }
    }
  }

  // --- 2-D planner path (all cells active, no flag field in the 2-D helper)
  {
    constexpr int N2 = 32;
    const AABB<T, 2> domain2(Vector<T, 2>{}, Vector<T, 2>{T(N2), T(N2)});
    BlockGeometryHelper2D<T> helper2d(N2, N2, domain2, T(1), 8, 2, 1);
    helper2d.CreateBlocks(2, 2);
    flbgeo::PartitionParams p2;
    p2.Threads = 1;
    p2.Overlap = 1;
    const flbgeo::PartitionMetrics m2 = helper2d.RankFirstDecomposition(p2);
    CHECK_EQ(m2.Ranks, P);
    CHECK_EQ(m2.TotalActive, static_cast<std::size_t>(N2) * N2);
    CHECK_EQ(m2.Blocks, P);
    CHECK(m2.MaxActiveRatio < 1.05);
    BlockGeometry2D<T> geo2(helper2d);
    const auto& base2 = helper2d.getBaseBlock();
    checkHaloExchange<2>(geo2, helper2d.BuildActiveMask(), base2.getMesh(),
                         base2.getMinCenter(), base2.getVoxelSize());
    checkCrossRankLinks(geo2, P);
  }

  // Corpus smoke subset (8 families x R{3,5}, T=1, ov=1): hard physical gates
  // only; surrogate Cost rankings belong to benchmarks/partition_planner.
  for (int shape = 0; shape < 8; ++shape) {
    const int nx = shape == 7 ? 256 : 192;
    const int ny = shape == 7 ? 256 : 128;
    const int nz = shape == 7 ? 3 : 96;
    const BasicBlock<T, 3> base(
        T(1), AABB<T, 3>(Vector<T, 3>{0, 0, 0}, Vector<T, 3>{T(nx), T(ny), T(nz)}),
        AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                     Vector<int, 3>{nx - 1, ny - 1, nz - 1}));
    const auto active = makeCorpusMask(shape, 0, nx, ny, nz);
    for (int R : {3, 5}) {
      flbgeo::PartitionParams p;
      p.Ranks = R;
      p.Threads = 1;
      p.Overlap = 1;
      const auto plan = flbgeo::PlanPartition<T, 3>(base, active, p);
      const auto again = flbgeo::PlanPartition<T, 3>(base, active, p);
      CHECK(planHasCleanCoverage(base, active, plan.Blocks, plan.RankBlocks, R));
      CHECK(plan.Metrics.MaxActiveRatio < 1.05);
      CHECK(samePlanLayout(plan, again));
    }
  }

  return flbtest::summary("block/partition_planner");
}
