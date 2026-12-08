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
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// multigpu.cu
//
// Host-staged multi-rank correctness reference.  Not a scaling test.

#include <array>
#include <cstdlib>
#include <iostream>
#include <string>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"
#include "../../comm_spawn_util.h"

using T = FLOAT;
using LatSet = D2Q9<T>;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
static constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

static constexpr int kSteps = 50;
static constexpr int kBlocksX = 2;
static constexpr int kBlocksY = 1;
static constexpr int kNi = 64;
static constexpr int kNj = 64;

using flbtest::BlockMap;

struct Sim {
  AABB<T, 2> cavity;
  AABB<T, 2> toplid;
  BlockGeometryHelper2D<T> GeoHelper;
  BlockGeometry2D<T>* Geo;
  BlockFieldManager<FLAG, T, LatSet::d>* FlagFM;
  BaseConverter<T> Conv;
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using cudevFIELDS = typename ExtractCudevFieldPack<FIELDS>::cudev_pack;
  using CELL = cudev::Cell<T, LatSet, cudevFIELDS>;
  using BulkTask =
    tmp::Key_TypePair<AABBFlag, collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
  using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
  using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
  using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
  using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;
  BlockLatticeManager<T, LatSet, FIELDS>* Lattice;

  Sim(int Ni, int Nj, int blockXNum, int blockYNum)
      : cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni), T(Nj)}),
        toplid(T(1), T((Nj - 1)), T(Ni - 1), T(Nj)),
        GeoHelper(Ni, Nj, cavity, T(1), 20),
        Geo(nullptr),
        FlagFM(nullptr),
        Conv(LatSet::cs2),
        Lattice(nullptr) {
    // Manual decomposition: LoadBalancing(np) decides ownership, not the
    // number of blocks, so the parent and the children solve the same problem.
    GeoHelper.CreateBlocks(blockXNum, blockYNum);
    GeoHelper.LoadBalancing(mpi().getSize());
    Geo = new BlockGeometry2D<T>(GeoHelper);

    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(Ni), T(0.1), T(0.02));
    FlagFM = new BlockFieldManager<FLAG, T, LatSet::d>(*Geo, VoidFlag);
    FlagFM->forEach(cavity,
                    [&](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
    FlagFM->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    FlagFM->forEach(toplid, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag)) field.SetField(id, BBMovingWallFlag);
    });
    ValuePack<T, Vector<T, LatSet::d>, T> initValues(T(1), Vector<T, LatSet::d>{}, T{});
    initValues =
      ValuePack<T, Vector<T, LatSet::d>, T>(Conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
    Lattice = new BlockLatticeManager<T, LatSet, FIELDS>(*Geo, initValues, Conv);
    Vector<T, LatSet::d> LatU_Wall = Conv.getLatticeU(Vector<T, 2>{T(0.1), T(0)});
    Lattice->getField<VELOCITY<T, LatSet::d>>().forEach(
      toplid, *FlagFM, BBMovingWallFlag,
      [&](auto& field, std::size_t id) { field.SetField(id, LatU_Wall); });
  }

  ~Sim() {
    delete Lattice;
    delete FlagFM;
    delete Geo;
  }

  void upload() {
    for (auto& bl : Lattice->getBlockLats()) {
      // Make the block interface visible from step 0.  With a uniform initial
      // field the lid-driven perturbation does not reach the interface within
      // the test window, so a missing exchange would go unnoticed.  The offset
      // depends only on the global block id, so parent and children start from
      // the same state.
      auto& popf = bl.template getField<POP<T, LatSet::q>>();
      const T eps = T(0.01) * T(bl.getBlock().getBlockId() + 1);
      for (unsigned int d = 0; d < LatSet::q; ++d) {
        auto& arr = popf.getField(d);
        for (std::size_t i = 0; i < arr.size(); ++i) arr[i] += eps;
      }
      bl.template getField<POP<T, LatSet::q>>().copyToDevice();
      bl.template getField<RHO<T>>().copyToDevice();
      bl.template getField<VELOCITY<T, LatSet::d>>().copyToDevice();
    }
    FlagFM->copyToDevice();
  }

  void step() {
    Lattice->template CuDevHostStagedStep<NSTask, CELL>(*FlagFM);
  }

  // Negative control: the same device step without the halo exchange.  The
  // child-only path is selected by FLB_MULTIGPU_SKIP_EXCHANGE so the parent
  // reference still exchanges; a passing checksum would mean the test does not
  // actually cover the interface.
  void stepNoExchange() {
    for (std::size_t i = 0; i < Lattice->getBlockLats().size(); ++i) {
      auto& bl = Lattice->getBlockLat(static_cast<int>(i));
      bl.template CuDevApplyCellDynamics<NSTask, CELL>(
        FlagFM->getBlockField(static_cast<int>(i)).getField(0));
      bl.CuDevStream();
      bl.template getField<POP<T, LatSet::q>>().copyToHost();
      bl.template getField<POP<T, LatSet::q>>().copyToDevice();
    }
  }

  // Population checksum over the inner cells.  The overlap layer is filled by
  // the comm path and is not compared; the inner cells drive the next step, so
  // a wrong halo value propagates into them within a few steps.
  BlockMap checksum() const {
    BlockMap out;
    const int ol = 1;
    for (const auto& bl : Lattice->getBlockLats()) {
      auto& popf = bl.template getField<POP<T, LatSet::q>>();
      const int nx = bl.getNx(), ny = bl.getNy();
      double sum = 0, sumsq = 0, max = 0;
      for (int j = ol; j < ny - ol; ++j) {
        for (int i = ol; i < nx - ol; ++i) {
          const std::size_t id = static_cast<std::size_t>(j) * nx + i;
          for (unsigned int d = 0; d < LatSet::q; ++d) {
            const double v = static_cast<double>(popf.getField(d)[id]);
            sum += v;
            sumsq += v * v;
            max = std::abs(v) > max ? std::abs(v) : max;
          }
        }
      }
      auto& c = out[bl.getBlock().getBlockId()];
      c[0] += sum;
      c[1] += sumsq;
      c[2] = std::max(c[2], max);
    }
    return out;
  }
};

using flbtest::childFile;
using flbtest::readBlocks;
using flbtest::spawnChildren;
using flbtest::writeBlocks;

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);
  const std::string mode = argc > 1 ? argv[1] : "parent";

  // ---- child: one block per rank, host-staged exchange, dump the block ----
  if (mode == "child") {
    {
      Sim sim(kNi, kNj, kBlocksX, kBlocksY);
      sim.upload();
      const bool skipExchange = std::getenv("FLB_MULTIGPU_SKIP_EXCHANGE") != nullptr;
      for (int i = 0; i < kSteps; ++i) {
        if (skipExchange) {
          sim.stepNoExchange();
        } else {
          sim.step();
        }
      }
      writeBlocks(childFile("p0", mpi().getSize(), mpi().getRank()), sim.checksum());
    }
    // Spawned child: leave the MPI world.  MpiManager's destructor calls
    // MPI_Finalize(), so do not call it here as well.
    MPI_Comm parent = MPI_COMM_NULL;
    MPI_Comm_get_parent(&parent);
    if (parent != MPI_COMM_NULL) {
      MPI_Barrier(parent);
      MPI_Comm_disconnect(&parent);
    }
    return 0;
  }

  // ---- parent: one rank, both blocks local, no MPI in the reference ----
  if (std::system("rm -f child_p0_*.txt") != 0) CHECK(false);
  BlockMap ref;
  {
    Sim sim(kNi, kNj, kBlocksX, kBlocksY);
    sim.upload();
    for (int i = 0; i < kSteps; ++i) sim.step();
    ref = sim.checksum();
  }
  CHECK(!ref.empty());

  if (!spawnChildren("multigpu.exe", 2, {"child"})) {
    std::cerr << "[cuda/multigpu] MPI_Comm_spawn failed" << std::endl;
    CHECK(false);
    return 1;
  }

  BlockMap got;
  int files = 0;
  for (int r = 0; r < 2; ++r) {
    BlockMap part;
    if (!readBlocks(childFile("p0", 2, r), part)) continue;
    ++files;
    for (const auto& kv : part) {
      // every block must be owned by exactly one rank
      CHECK(got.find(kv.first) == got.end());
      got[kv.first] = kv.second;
    }
  }
  CHECK_EQ(files, 2);
  CHECK_EQ(got.size(), ref.size());
  std::size_t compared = 0;
  for (const auto& kv : ref) {
    auto it = got.find(kv.first);
    if (it == got.end()) {
      CHECK(false);
      continue;
    }
    // bitwise: the host-staged exchange must not move a single value
    CHECK(it->second[0] == kv.second[0]);
    CHECK(it->second[1] == kv.second[1]);
    CHECK(it->second[2] == kv.second[2]);
    ++compared;
  }
  CHECK_EQ(compared, ref.size());
  if (flbtest::failures() == 0) {
    if (mpi().getRank() == 0) {
      std::cout << "[cuda/multigpu] " << got.size()
                << " blocks match the np=1 reference" << std::endl;
    }
    if (std::system("rm -f child_p0_*.txt") != 0) CHECK(false);
  }
  return flbtest::summary("cuda/multigpu");
}
