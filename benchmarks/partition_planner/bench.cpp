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

// bench.cpp
// Offline serial partition benchmark on synthetic non-uniform active masks.
// No MPI world is started and no MLUPS is measured; surrogate metrics screen
// layouts before throughput runs.
//
// Usage:
//   ./partition_planner_bench.exe [mode] [config] [csv_path]
//     mode   = quick (default) | full | exact-small
//     config = default | linear | coarse-only | exhaustive | all
//              quick defaults to all, full and exact-small to default
//     csv_path (optional): write one row per (config, case) to this CSV file
//
// Modes and hard exit gates:
//   quick: 8 mask families x 1 seed x R{3,5} x T=1 x ov=1 (16 cases per config).
//   full: 8 mask families x 5 seeds x R{3,4,5,6,7} x T{1,2,4} x ov{1,2}
//         (1200 cases per config).
//   Exit code is non-zero if any config has overlapping/out-of-base boxes,
//   uncovered active cells, non-deterministic spot checks, or if config
//   "default" exceeds MaxActiveRatio 1.05 (5% rank-overload ceiling).  Other
//   configs (e.g. "linear" with the soft cap off) report overload counts for
//   contrast without failing the binary.
//   exact-small: exact guillotine optimum by full enumeration on 30 small
//   configurations (R=2,3,4 on 10x8x8 masks); reports both canonical Cost and
//   GuardedCost = Cost + 100*max(0, MaxActiveRatio - 1.03)^2 gaps.  Only layout
//   validity is a hard exit gate here (non-zero gaps are diagnostics).

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

#include "freelb.h"
#include "freelb.hh"

int Thread_Num = 1;

namespace {

using Grid3 = flbgeo::PartitionGrid<double, 3>;
using Box3 = flbgeo::PartitionBox<3>;
using Leaves = std::vector<std::pair<Box3, int>>;

double guardedCost(const flbgeo::PartitionMetrics& m) {
  const double over = std::max(0.0, m.MaxActiveRatio - 1.03);
  return m.Cost + 100.0 * over * over;
}

// Deterministic active masks over 192x128x96 (family 7 uses 256x256x3).
// Families: 0 random box union, 1 slanted tube, 2 hollow shell, 3 L shape,
// 4 periodic slabs, 5 sparse speckles, 6 U shape, 7 thin slab.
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
          const double d =
              std::pow((x - nx / 2) / 70.0, 2) +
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

BasicBlock<double, 3> makeBase(int nx, int ny, int nz) {
  return BasicBlock<double, 3>(
      1.0,
      AABB<double, 3>(Vector<double, 3>{0.0, 0.0, 0.0},
                      Vector<double, 3>{static_cast<double>(nx),
                                        static_cast<double>(ny),
                                        static_cast<double>(nz)}),
      AABB<int, 3>(Vector<int, 3>{0, 0, 0},
                   Vector<int, 3>{nx - 1, ny - 1, nz - 1}));
}

// Stronger than active-count ratios alone: blocks disjoint and inside base,
// every active cell owned exactly once, and RankBlocks a permutation of ids.
bool verifyLayout(const BasicBlock<double, 3>& base,
                  const std::vector<std::uint8_t>& active,
                  const std::vector<BasicBlock<double, 3>>& blocks,
                  const std::vector<std::vector<int>>& rb,
                  std::size_t expectedRanks) {
  if (rb.size() != expectedRanks) return false;
  const int nx = base.getNx(), ny = base.getNy(), nz = base.getNz();
  const auto baseMin = base.getIdxBlock().getMin();
  std::vector<int> cellCount(static_cast<std::size_t>(nx) * ny * nz, 0);
  std::vector<int> blockSeen(blocks.size(), 0);
  std::vector<int> idToBi(blocks.size(), -1);
  for (std::size_t i = 0; i < blocks.size(); ++i) {
    const int id = blocks[i].getBlockId();
    if (id < 0 || id >= static_cast<int>(blocks.size()) || idToBi[id] >= 0)
      return false;
    idToBi[id] = static_cast<int>(i);
  }
  for (const auto& row : rb) {
    for (int id : row) {
      if (id < 0 || id >= static_cast<int>(blocks.size()) || idToBi[id] < 0)
        return false;
      const int bi = idToBi[id];
      if (blockSeen[bi]++) return false;
      const auto b0 = blocks[bi].getIdxBlock().getMin();
      const auto mesh = blocks[bi].getMesh();
      for (int z = 0; z < mesh[2]; ++z)
        for (int y = 0; y < mesh[1]; ++y)
          for (int x = 0; x < mesh[0]; ++x) {
            const int gx = b0[0] - baseMin[0] + x;
            const int gy = b0[1] - baseMin[1] + y;
            const int gz = b0[2] - baseMin[2] + z;
            if (gx < 0 || gx >= nx || gy < 0 || gy >= ny || gz < 0 || gz >= nz)
              return false;
            ++cellCount[static_cast<std::size_t>(gx) +
                        (static_cast<std::size_t>(gy) +
                         static_cast<std::size_t>(gz) * ny) *
                            nx];
          }
    }
  }
  for (std::size_t i = 0; i < blocks.size(); ++i)
    if (blockSeen[i] != 1) return false;
  for (std::size_t i = 0; i < cellCount.size(); ++i) {
    if (cellCount[i] > 1) return false;
    if (active[i] && cellCount[i] != 1) return false;
  }
  return true;
}

bool sameLayout(const flbgeo::PartitionPlan<double, 3>& a,
                const flbgeo::PartitionPlan<double, 3>& b) {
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

flbgeo::PartitionParams configParams(const std::string& name, int R, int T,
                                     int ov) {
  flbgeo::PartitionParams p;
  p.Ranks = R;
  p.Threads = T;
  p.Overlap = ov;
  if (name == "default") return p;
  if (name == "linear") {
    p.ActiveBalancePenalty = 0;
    return p;
  }
  if (name == "coarse-only") {
    p.CutRefineTop = 0;
    return p;
  }
  if (name == "exhaustive") {
    p.MaxCutCandidates = 0;
    return p;
  }
  return p;
}

bool knownConfig(const std::string& name) {
  return name == "default" || name == "linear" || name == "coarse-only" ||
         name == "exhaustive";
}

struct CaseSpec {
  int shape = 0, trial = 0, R = 1, T = 1, ov = 1;
};

uint64_t packKey(const Box3& b, int parts) {
  uint64_t k = 0;
  int shift = 0;
  for (int d = 0; d < 3; ++d) {
    k |= static_cast<uint64_t>(b.Lo[d]) << shift;
    shift += 5;
  }
  for (int d = 0; d < 3; ++d) {
    k |= static_cast<uint64_t>(b.Hi[d]) << shift;
    shift += 5;
  }
  k |= static_cast<uint64_t>(parts) << shift;
  return k;
}

struct ExactGuillotine {
  const Grid3& grid;
  std::unordered_map<uint64_t, std::vector<Leaves>> memo;

  std::vector<Leaves> solve(Box3 box, int parts) {
    if (!flbgeo::TrimBoxToActive(grid, box)) return {};
    const uint64_t key = packKey(box, parts);
    const auto it = memo.find(key);
    if (it != memo.end()) return it->second;
    std::vector<Leaves> out;
    if (parts <= 1) {
      out = {{{box, 0}}};
      memo.emplace(key, out);
      return out;
    }
    const std::size_t total = grid.sumBox(box.Lo, box.Hi);
    for (int axis = 0; axis < 3; ++axis) {
      const int lo = box.Lo[axis], hi = box.Hi[axis];
      if (hi - lo + 1 < 2) continue;
      for (int c = lo + 1; c <= hi; ++c) {
        Box3 l = box, r = box;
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
          const std::vector<Leaves> Ls = solve(l, lp);
          const std::vector<Leaves> Rs = solve(r, parts - lp);
          for (const auto& L : Ls) {
            for (const auto& R : Rs) {
              Leaves comb = L;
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
    memo.emplace(key, out);
    return out;
  }
};

}  // namespace

int main(int argc, char** argv) {
  const std::string mode = argc > 1 ? argv[1] : "quick";
  std::string configSel =
      argc > 2 ? argv[2] : (mode == "quick" ? "all" : "default");
  const std::string csvPath = argc > 3 ? argv[3] : "";

  if (mode != "quick" && mode != "full" && mode != "exact-small") {
    std::cerr << "unknown mode: " << mode
              << " (expected quick, full or exact-small)" << std::endl;
    return 2;
  }
  std::vector<std::string> configs;
  if (mode == "exact-small") {
    if (configSel == "all")
      configs = {"default", "linear", "coarse-only", "exhaustive"};
    else
      configs = {configSel};
  } else if (configSel == "all") {
    configs = {"default", "linear", "coarse-only", "exhaustive"};
  } else {
    configs = {configSel};
  }
  for (const auto& c : configs) {
    if (!knownConfig(c)) {
      std::cerr << "unknown config: " << c
                << " (expected default, linear, coarse-only, exhaustive or all)"
                << std::endl;
      return 2;
    }
  }
  if (std::find(configs.begin(), configs.end(), "default") == configs.end()) {
    configs.insert(configs.begin(), "default");
  }

  std::ofstream csv;
  if (!csvPath.empty()) {
    csv.open(csvPath);
    if (!csv) {
      std::cerr << "cannot open CSV file: " << csvPath << std::endl;
      return 2;
    }
    csv << std::setprecision(12);
    if (mode == "exact-small")
      csv << "config,ranks,overlap,valid,raw_gap,guarded_gap\n";
    else
      csv << "config,shape,trial,ranks,threads,overlap,total_active,blocks,"
             "max_active_ratio,max_base_ratio,max_allocated_ratio,"
             "overlap_ratio,cross_rank_cut_ratio,cost,guarded_cost,valid,plan_ms\n";
  }

  int hardFailures = 0;
  if (mode == "exact-small") {
    struct SmallDef {
      double bestRaw, bestGuarded;
    };
    struct SmallCase {
      BasicBlock<double, 3> base;
      std::vector<std::uint8_t> active;
      int R, ov;
    };
    std::vector<SmallCase> cases;
    std::vector<SmallDef> bests;

    for (int s = 0; s < 6; ++s) {
      constexpr int nx = 10, ny = 8, nz = 8;
      std::vector<std::uint8_t> a(nx * ny * nz, 0);
      for (int z = 0; z < nz; ++z)
        for (int y = 0; y < ny; ++y)
          for (int x = 0; x < nx; ++x) {
            bool on = false;
            if (s == 0)
              on = (x < 6 && y < 4) || (x < 3 && y < 8) || (z < 3 && x < 8);
            else if (s == 1)
              on = (x < 3 && y < 4 && z < 5) ||
                   (x >= 6 && y >= 3 && z >= 2 && (x + y) % 2 == 0);
            else if (s == 2)
              on = std::abs(y - 1.6 - 0.45 * x) < 1.8 && z >= 1 && z < 7;
            else if (s == 3)
              on = ((x % 3) != 1) && (y > 0 && y < 7);
            else if (s == 4) {
              const int r2 = (x - 5) * (x - 5) + (y - 4) * (y - 4);
              on = r2 >= 4 && r2 <= 14;
            } else
              on = ((x * 7 + y * 13 + z * 5) % 11) < 6 && !(x == 4 && y == 4);
            if (on) a[x + y * nx + z * nx * ny] = 1;
          }
      const auto base = makeBase(nx, ny, nz);
      Grid3 grid(base, a);
      ExactGuillotine ex{grid, {}};
      for (int ov : {1, 2}) {
        for (int R : {2, 3, 4}) {
          if (R == 4 && s % 2 != 0) continue;
          cases.push_back({base, a, R, ov});
          double bRaw = std::numeric_limits<double>::max();
          double bG = std::numeric_limits<double>::max();
          for (const auto& part : ex.solve({{0, 0, 0}, {nx - 1, ny - 1, nz - 1}}, R)) {
            if (static_cast<int>(part.size()) != R) continue;
            std::vector<BasicBlock<double, 3>> blocks;
            std::vector<std::vector<int>> rb(R);
            for (std::size_t i = 0; i < part.size(); ++i) {
              blocks.push_back(flbgeo::MakeBlockFromBox(
                  base, part[i].first, static_cast<int>(i)));
              rb[part[i].second].push_back(static_cast<int>(i));
            }
            const auto m = flbgeo::MeasurePartitionLayout(base, a, blocks, rb, ov);
            std::size_t sumR = 0;
            for (std::size_t v : m.RankActive) sumR += v;
            if (sumR != m.TotalActive || m.Blocks != R) continue;
            bRaw = std::min(bRaw, m.Cost);
            bG = std::min(bG, guardedCost(m));
          }
          bests.push_back({bRaw, bG});
        }
      }
    }

    for (const auto& cfgName : configs) {
      double sumRaw = 0, sumGuard = 0, maxRaw = 0, maxGuard = 0;
      int hitRaw = 0, hitGuard = 0, invalid = 0;
      for (std::size_t i = 0; i < cases.size(); ++i) {
        const auto& sc = cases[i];
        const auto p = configParams(cfgName, sc.R, 1, sc.ov);
        const auto plan = flbgeo::PlanPartition<double, 3>(sc.base, sc.active, p);
        const bool ok = verifyLayout(sc.base, sc.active, plan.Blocks,
                                     plan.RankBlocks,
                                     static_cast<std::size_t>(sc.R));
        if (!ok) {
          ++invalid;
          if (csv) csv << cfgName << ',' << sc.R << ',' << sc.ov << ",0,0,0\n";
          continue;
        }
        const double rawGap = plan.Metrics.Cost / bests[i].bestRaw - 1.0;
        const double guardGap =
            guardedCost(plan.Metrics) / bests[i].bestGuarded - 1.0;
        sumRaw += rawGap;
        sumGuard += guardGap;
        maxRaw = std::max(maxRaw, rawGap);
        maxGuard = std::max(maxGuard, guardGap);
        if (rawGap < 1e-9) ++hitRaw;
        if (guardGap < 1e-9) ++hitGuard;
        if (csv)
          csv << cfgName << ',' << sc.R << ',' << sc.ov << ",1," << rawGap << ','
              << guardGap << '\n';
      }
      const double n = static_cast<double>(cases.size());
      std::cout << "[exact-small] config=" << cfgName << " cases=" << cases.size()
                << " invalid=" << invalid << "\n"
                << "  GuardedCost gap avg=" << sumGuard / n * 100.0
                << "% max=" << maxGuard * 100.0 << "% exact=" << hitGuard << "/"
                << cases.size() << "\n"
                << "  canonical Cost gap avg=" << sumRaw / n * 100.0
                << "% max=" << maxRaw * 100.0 << "% exact=" << hitRaw << "/"
                << cases.size() << std::endl;
      if (invalid > 0) hardFailures += invalid;
    }
    std::cout << (hardFailures == 0 ? "PASS" : "FAIL") << std::endl;
    return hardFailures == 0 ? 0 : 1;
  }

  std::vector<CaseSpec> caseSpecs;
  if (mode == "quick") {
    for (int shape = 0; shape < 8; ++shape)
      for (int R : {3, 5}) caseSpecs.push_back({shape, 0, R, 1, 1});
  } else {
    for (int shape = 0; shape < 8; ++shape)
      for (int trial = 0; trial < 5; ++trial)
        for (int ov : {1, 2})
          for (int R : {3, 4, 5, 6, 7})
            for (int T : {1, 2, 4}) caseSpecs.push_back({shape, trial, R, T, ov});
  }

  std::vector<double> defaultCosts;
  bool haveDefaultCosts = false;
  for (const auto& cfgName : configs) {
    int invalid = 0, detFail = 0, over105 = 0;
    double actSum = 0, actMax = 0, baseSum = 0, allocSum = 0, ovSum = 0, cutSum = 0;
    double costSum = 0, relVsDefSum = 0, msSum = 0;
    int withDefault = 0;
    for (std::size_t ci = 0; ci < caseSpecs.size(); ++ci) {
      const auto& cs = caseSpecs[ci];
      const int nx = cs.shape == 7 ? 256 : 192;
      const int ny = cs.shape == 7 ? 256 : 128;
      const int nz = cs.shape == 7 ? 3 : 96;
      const auto base = makeBase(nx, ny, nz);
      const auto active = makeCorpusMask(cs.shape, cs.trial, nx, ny, nz);
      const auto p = configParams(cfgName, cs.R, cs.T, cs.ov);

      const auto t0 = std::chrono::steady_clock::now();
      const auto plan = flbgeo::PlanPartition<double, 3>(base, active, p);
      const double ms =
          std::chrono::duration<double, std::milli>(
              std::chrono::steady_clock::now() - t0)
              .count();

      const auto& m = plan.Metrics;
      const bool ok = verifyLayout(base, active, plan.Blocks, plan.RankBlocks,
                                   static_cast<std::size_t>(cs.R));
      if (!ok) ++invalid;
      if (m.MaxActiveRatio > 1.05) ++over105;
      if (ci % 20 == 0) {
        const auto again = flbgeo::PlanPartition<double, 3>(base, active, p);
        if (!sameLayout(plan, again)) ++detFail;
      }

      if (cfgName == "default") defaultCosts.push_back(m.Cost);
      if (haveDefaultCosts && ci < defaultCosts.size()) {
        relVsDefSum += (m.Cost - defaultCosts[ci]) / defaultCosts[ci];
        ++withDefault;
      }

      actSum += m.MaxActiveRatio;
      actMax = std::max(actMax, m.MaxActiveRatio);
      baseSum += m.MaxBaseRatio;
      allocSum += m.MaxAllocatedRatio;
      ovSum += m.OverlapRatio;
      cutSum += m.CrossRankCutRatio;
      costSum += m.Cost;
      msSum += ms;

      if (csv) {
        csv << cfgName << ',' << cs.shape << ',' << cs.trial << ',' << cs.R << ','
            << cs.T << ',' << cs.ov << ',' << m.TotalActive << ',' << m.Blocks
            << ',' << m.MaxActiveRatio << ',' << m.MaxBaseRatio << ','
            << m.MaxAllocatedRatio << ',' << m.OverlapRatio << ','
            << m.CrossRankCutRatio << ',' << m.Cost << ',' << guardedCost(m) << ','
            << (ok ? 1 : 0) << ',' << ms << '\n';
      }
    }
    if (cfgName == "default") haveDefaultCosts = true;

    const double n = static_cast<double>(caseSpecs.size());
    std::cout << "[" << mode << "] config=" << cfgName << " cases=" << caseSpecs.size()
              << " invalid=" << invalid << " detFail=" << detFail
              << " over1.05=" << over105
              << " | actAvg=" << actSum / n << " actMax=" << actMax
              << " | baseAvg=" << baseSum / n << " allocAvg=" << allocSum / n
              << " ovAvg=" << ovSum / n << " cutAvg=" << cutSum / n
              << " | costAvg=" << costSum / n;
    if (withDefault > 0)
      std::cout << " relCostVsDefault="
                << relVsDefSum / withDefault * 100.0 << "%";
    std::cout << " planMsAvg=" << msSum / n << std::endl;

    hardFailures += invalid + detFail;
    if (cfgName == "default" && over105 > 0) hardFailures += over105;
  }
  std::cout << (hardFailures == 0 ? "PASS" : "FAIL") << std::endl;
  return hardFailures == 0 ? 0 : 1;
}
