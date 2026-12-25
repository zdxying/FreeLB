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

#include <cstdint>
#include <iostream>
#include <vector>

#include "freelb.h"
#include "freelb.hh"

#include "../../test_util.h"

using T = FLOAT;
using LatSet = D3Q19<T>;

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

}  // namespace

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);
  const int P = mpi().getSize();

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
  // part budget proportionally to active work instead.
  for (int R : {2, 3, 4}) {
    BlockGeometryHelper3D<T> rankHelper(N, N, N, domain, T(1), 8, 1, 0, false);
    prepare(rankHelper, uniform);
    flbgeo::PartitionParams rp;
    rp.Ranks = R;
    rp.Threads = 1;
    rp.Overlap = 1;
    const flbgeo::PartitionMetrics rm =
        rankHelper.RankFirstDecomposition(rp, false);
    CHECK_EQ(rm.Blocks, R);
    CHECK_EQ(rm.TotalActive, uniformActive);
    CHECK_NEAR(rm.MaxActiveRatio, 1.0, 1e-12);
    rankHelper.ValidateActiveCoverage(VoidFlag, false);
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
    CHECK_NEAR(cornerPlanMetrics.MaxActiveRatio, 1.0, 1e-9);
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

  // --- 2-D planner path (all cells active, no flag field in the 2-D helper)
  {
    constexpr int N2 = 32;
    const AABB<T, 2> domain2(Vector<T, 2>{}, Vector<T, 2>{T(N2), T(N2)});
    BlockGeometryHelper2D<T> helper2d(N2, N2, domain2, T(1), 8, 2, 1);
    helper2d.CreateBlocks(2, 2);
    flbgeo::PartitionParams p2;
    p2.Ranks = P > 1 ? P : 1;
    p2.Threads = 1;
    p2.Overlap = 1;
    const flbgeo::PartitionMetrics m2 = helper2d.RankFirstDecomposition(p2);
    CHECK_EQ(m2.TotalActive, static_cast<std::size_t>(N2) * N2);
    CHECK_EQ(m2.Blocks, p2.Ranks);
    CHECK_NEAR(m2.MaxActiveRatio, 1.0, 1e-12);
  }

  return flbtest::summary("block/partition_planner");
}
