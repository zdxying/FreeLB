// full-loop scaling benchmark, 3D
//
//   ./scaling_bench3d.exe [N] [blocksPerSide] [steps] [blocks|rcb] [threads] [full|hidden]
//   mpirun -np 8 ./scaling_bench3d.exe 128 4 50 blocks 1 full
//
// One step is the whole solver loop:
//
//   full   : ApplyCellDynamics -> Stream -> NormalFullCommunicate
//   hidden : Stream -> ApplyCellDynamicsWithHiddenComm
//
// Boundaries are applied inside the collision, through the bounce-back tasks in
// the task selector, exactly as examples/cavity3d does (its BM.Apply() call is
// commented out); there is no separate boundary manager in the loop.
//
// "full" refreshes every population, so the halo is correct and the run is
// reproducible; it is the default.  "hidden" is the partial-exchange schedule
// the 2-D/3-D examples use (known defect, see README "MPI communication") and is
// here only for comparison.
//
// The reported MLUPS uses owned cells (Base CellNum), not the allocated block
// storage, so block sizes are comparable; the halo share is printed separately.
// Thread_Num is a runtime value (the block-level #pragma reads it) and the build
// carries -fopenmp, so the thread axis is real.  There is deliberately no
// _HIDDEN_PROFILE: the phase timing is always on and does not change the code
// under test.

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>

#include "freelb.h"
#include "freelb.hh"

using T = FLOAT;
using LatSet = D3Q19<T>;

int Thread_Num = 1;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
static constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
using CELL = Cell<T, LatSet, FIELDS>;
using BulkTask =
  tmp::Key_TypePair<AABBFlag, collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;

using LatMgr = BlockLatticeManager<T, LatSet, FIELDS>;
using FlagMgr = BlockFieldManager<FLAG, T, LatSet::d>;

// Lid-driven cavity on a block decomposition.  Setup mirrors
// benchmarks/cavity3d; the difference is the MPI decomposition (helper blocks +
// LoadBalancing) and the per-step schedule, which is selectable.
struct Sim {
  AABB<T, 3> cavity;
  AABB<T, 3> toplid;
  BlockGeometryHelper3D<T> GeoHelper;
  BlockGeometry3D<T>* Geo;
  FlagMgr* FlagFM;
  BaseConverter<T> Conv;
  LatMgr* Lattice;
  std::size_t owned;

  Sim(int N, int b, bool rcb)
      : cavity(Vector<T, 3>{}, Vector<T, 3>{T(N), T(N), T(N)}),
        toplid(Vector<T, 3>{T(1), T(1), T(N - 1)}, Vector<T, 3>{T(N - 1), T(N - 1), T(N)}),
        GeoHelper(N, N, N, cavity, T(1), 20),
        Geo(nullptr),
        FlagFM(nullptr),
        Conv(LatSet::cs2),
        Lattice(nullptr),
        owned(0) {
    if (rcb) {
      // cobisect splits the longest axis at the median cell count read from the
      // helper's flag field, so the field must describe the domain first; an
      // uninitialised field is all void and produces empty blocks.  Flag 1 is
      // the void value RCBOptimization assumes.
      flbgeo::VoxelGeometryBuilder<T> builder(N, N, N, cavity, T(1));
      builder.addBox(cavity, 0, 0, flbgeo::VoxelRole::Domain);
      flbgeo::VoxelGeometry<T> geo = builder.build();
      GeoHelper.getFlagField().Init(geo, std::uint8_t{2}, VoidFlag);
      GeoHelper.RCBOptimization(mpi().getSize());
    } else {
      GeoHelper.CreateBlocks(b, b, b);
    }
    GeoHelper.LoadBalancing(mpi().getSize());

    Geo = new BlockGeometry3D<T>(GeoHelper);
    owned = Geo->getBaseCellNum();
    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(N), T(0.1), T(0.02));
    FlagFM = new FlagMgr(*Geo, VoidFlag);
    FlagFM->forEach(cavity, [&](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
    FlagFM->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    FlagFM->forEach(toplid, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag)) field.SetField(id, BBMovingWallFlag);
    });

    ValuePack<T, Vector<T, LatSet::d>, T> iv(Conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
    Lattice = new LatMgr(*Geo, iv, Conv);
    Vector<T, LatSet::d> LatU_Wall = Conv.getLatticeU(Vector<T, 3>{T(0.1), T(0), T(0)});
    Lattice->getField<VELOCITY<T, LatSet::d>>().forEach(
      toplid, *FlagFM, BBMovingWallFlag,
      [&](auto& field, std::size_t id) { field.SetField(id, LatU_Wall); });
  }

  ~Sim() {
    delete Lattice;
    delete FlagFM;
    delete Geo;
  }

  void stepFull() {
    Lattice->template ApplyCellDynamics<NSTask>(*FlagFM);
    Lattice->Stream();
    Lattice->NormalFullCommunicate();
  }

  void stepHidden() {
    Lattice->Stream();
    Lattice->template ApplyCellDynamicsWithHiddenComm<NSTask>(*FlagFM);
  }
};

int main(int argc, char** argv) {
  mpi().init(&argc, &argv);
  const int N = argc > 1 ? std::atoi(argv[1]) : 128;
  const int b = argc > 2 ? std::atoi(argv[2]) : 4;
  const int steps = argc > 3 ? std::atoi(argv[3]) : 50;
  const bool rcb = argc > 4 && std::strcmp(argv[4], "rcb") == 0;
  Thread_Num = argc > 5 ? std::atoi(argv[5]) : 1;
  const bool hidden = argc > 6 && std::strcmp(argv[6], "hidden") == 0;

  Sim sim(N, b, rcb);

  // Decomposition and message layout, so a row in the results file can be read
  // without re-running the case.
  std::map<int, std::size_t> perRank;
  std::size_t entries = 0, commCells = 0, blocks = 0;
  for (auto& bl : sim.Lattice->getBlockLats()) {
    ++blocks;
    for (auto& comm : bl.getBlock().getCommunicator().DirSends) {
      ++entries;
      commCells += comm.Cells.size();
      perRank[comm.TargetRank] += comm.Cells.size();
    }
  }
  if (mpi().getRank() == 0) {
    std::printf("[config] N=%d b=%d ranks=%d steps=%d threads=%d decomp=%s "
                "schedule=%s\n",
                N, b, mpi().getSize(), steps, Thread_Num, rcb ? "rcb" : "blocks",
                hidden ? "hidden" : "full");
    std::printf("[layout] local blocks=%zu  communicators/step=%zu  cells/comm=%.1f\n", blocks,
                entries, entries ? double(commCells) / entries : 0.0);
    std::printf("[layout] coalesced messages/step=%zu  cells/message=%.1f\n", perRank.size(),
                perRank.empty() ? 0.0 : double(commCells) / perRank.size());
    std::printf("  Base CellNum: %zu\n", sim.owned);
  }

  for (int i = 0; i < 10; ++i) (hidden ? sim.stepHidden() : sim.stepFull());
  mpi().barrier();

  double best = 1e30;
  double collide = 0, stream = 0, comm = 0;
  for (int rep = 0; rep < 3; ++rep) {
    mpi().barrier();
    const auto t0 = std::chrono::steady_clock::now();
    for (int i = 0; i < steps; ++i) {
      if (hidden) {
        sim.stepHidden();
      } else {
        const auto ta = std::chrono::steady_clock::now();
        sim.Lattice->template ApplyCellDynamics<NSTask>(*sim.FlagFM);
        const auto tb = std::chrono::steady_clock::now();
        sim.Lattice->Stream();
        const auto tc = std::chrono::steady_clock::now();
        sim.Lattice->NormalFullCommunicate();
        const auto td = std::chrono::steady_clock::now();
        collide += std::chrono::duration<double>(tb - ta).count();
        stream += std::chrono::duration<double>(tc - tb).count();
        comm += std::chrono::duration<double>(td - tc).count();
      }
    }
    const auto t1 = std::chrono::steady_clock::now();
    const double s = std::chrono::duration<double>(t1 - t0).count();
    if (s < best) best = s;
    mpi().barrier();
  }

  if (mpi().getRank() == 0) {
    const double mlups = double(sim.owned) * steps / best / 1e6;
    std::printf("[result] best=%.4f s  MLUPS=%.2f\n", best, mlups);
    if (!hidden) {
      const double tot = collide + stream + comm;
      auto pct = [tot](double v) { return tot > 0 ? 100.0 * v / tot : 0.0; };
      std::printf("[profile] collide=%5.1f%%  stream=%5.1f%%  comm=%5.1f%%\n", pct(collide),
                  pct(stream), pct(comm));
    }
    const auto cs = frelb_diag::PopChecksumHost(
      sim.Lattice->getBlockLat(0).getField<POP<T, LatSet::q>>(), sim.Lattice->getBlockLat(0).getN(),
      LatSet::q);
    std::printf("[checksum] block0 sum=%.6e sumsq=%.6e maxabs=%.6e\n", cs[0], cs[1], cs[2]);
  }
  return 0;
}
