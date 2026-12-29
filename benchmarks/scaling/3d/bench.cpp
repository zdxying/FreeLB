// full-loop scaling benchmark, 3D
//
//   ./scaling_bench3d.exe [N] [blocksPerSide] [steps] [blocks|rcb|planner|adaptive]
//                         [threads] [full|hidden] [uniform|corner|slab|shell]
//                         [planBlocks] [cutW] [overlapW]
//   ./scaling_bench3d.exe --describe          print scalar size, compiler, profile/MPI flags
//   mpirun -np 8 ./scaling_bench3d.exe 128 4 50 blocks 1 full
//   mpirun -np 4 ./scaling_bench3d.exe 128 4 50 planner 1 full slab
//
// Non-uniform geometries (corner, slab, shell) report MLUPS on owned non-void
// cells, which is the same active workload for every decomposition;
// planBlocks is the planner's blocks-per-rank target, cutW/overlapW override
// its search weights.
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
// reproducible; it is the default.  "hidden" is the schedule the 2-D/3-D
// examples use and is here only for comparison: under its default Full exchange
// it is correct, but its Partial variant refreshes a subset of populations and
// no proper subset is closed under collision.
//
// The reported MLUPS and the [metric] line use global non-void owned cells
// (Owned CellNum), not the allocated block storage, so block sizes are
// comparable.  Thread_Num is a runtime value (the block-level #pragma reads it)
// and the build carries -fopenmp, so the thread axis is real.  A PROFILE=1 build
// adds _HIDDEN_PROFILE for the hidden step's phase split; that macro serializes
// the interior collision under OpenMP, so use it for phase attribution only.

#include <chrono>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <map>
#include <string>

#include "freelb.h"
#include "freelb.hh"

using T = FLOAT;
using LatSet = D3Q19<T>;

int Thread_Num = 1;

#ifdef _HIDDEN_PROFILE
static constexpr int kProfileBuild = 1;
#else
static constexpr int kProfileBuild = 0;
#endif
#ifdef MPI_ENABLED
static constexpr int kMpiBuild = 1;
#else
static constexpr int kMpiBuild = 0;
#endif

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
static constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

enum class Decomp { Blocks, Rcb, Planner, Adaptive };

flbgeo::VoxelGeometry<T> makeRecord(int N, const std::string& geom) {
  const AABB<T, 3> domain(Vector<T, 3>{}, Vector<T, 3>{T(N), T(N), T(N)});
  flbgeo::VoxelGeometryBuilder<T> builder(N, N, N, domain, T(1), T(1.5));
  builder.addBox(domain, 1, 1, flbgeo::VoxelRole::Domain);
  if (geom == "corner") {
    const T h = T(N / 2);
    builder.addBox(AABB<T, 3>(Vector<T, 3>{h, T(0), T(0)},
                              Vector<T, 3>{T(N), T(N), T(N)}),
                   2, 2, flbgeo::VoxelRole::Solid);
    builder.addBox(AABB<T, 3>(Vector<T, 3>{T(0), h, T(0)},
                              Vector<T, 3>{h, T(N), T(N)}),
                   2, 2, flbgeo::VoxelRole::Solid);
    builder.addBox(AABB<T, 3>(Vector<T, 3>{T(0), T(0), h},
                              Vector<T, 3>{h, h, T(N)}),
                   2, 2, flbgeo::VoxelRole::Solid);
  } else if (geom == "slab") {
    const T hx = T(N / 2);
    const T hz = T(N / 4);
    builder.addBox(AABB<T, 3>(Vector<T, 3>{hx, T(0), T(0)},
                              Vector<T, 3>{T(N), T(N), T(N)}),
                   2, 2, flbgeo::VoxelRole::Solid);
    builder.addBox(AABB<T, 3>(Vector<T, 3>{T(0), T(0), hz},
                              Vector<T, 3>{hx, T(N), T(N)}),
                   2, 2, flbgeo::VoxelRole::Solid);
  } else if (geom == "shell") {
    const T h = T(N / 2);
    builder.addBox(AABB<T, 3>(Vector<T, 3>{h, T(0), T(0)},
                              Vector<T, 3>{T(N), T(N), T(N)}),
                   2, 2, flbgeo::VoxelRole::Solid);
    builder.addBox(AABB<T, 3>(Vector<T, 3>{T(0), h, T(0)},
                              Vector<T, 3>{h, T(N), T(N)}),
                   2, 2, flbgeo::VoxelRole::Solid);
    builder.addBox(AABB<T, 3>(Vector<T, 3>{T(0), T(0), h},
                              Vector<T, 3>{h, h, T(N)}),
                   2, 2, flbgeo::VoxelRole::Solid);
    // Off-centre, anisotropic cavity: axes trade cut-face area against
    // trimmed-box halo, which makes the planner weights observable.
    builder.addBox(AABB<T, 3>(Vector<T, 3>{T(N / 8), T(N / 8), T(N / 8)},
                              Vector<T, 3>{T(7 * N / 16), T(N / 4),
                                           T(3 * N / 8)}),
                   2, 2, flbgeo::VoxelRole::Solid);
  }
  return builder.build();
}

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
  flbgeo::PartitionMetrics partitionMetrics;
  Decomp decomp;
  std::string geom;

  Sim(int N, int b, Decomp decompIn, const std::string& geomIn,
      int plannerThreads = 1, double crossWeight = 0.5,
      double overlapWeight = 0.5)
      : cavity(Vector<T, 3>{}, Vector<T, 3>{T(N), T(N), T(N)}),
        toplid(Vector<T, 3>{T(1), T(1), T(N - 1)}, Vector<T, 3>{T(N - 1), T(N - 1), T(N)}),
        GeoHelper(N, N, N, cavity, T(1), 20),
        Geo(nullptr),
        FlagFM(nullptr),
        Conv(LatSet::cs2),
        Lattice(nullptr),
        owned(0),
        decomp(decompIn),
        geom(geomIn) {
    // The active-cell flag field is the input of the active-aware
    // decompositions (RCB median, planner, adaptive) and of the partition
    // metrics; an uninitialised field is all void and would yield empty blocks.
    const flbgeo::VoxelGeometry<T> record = makeRecord(N, geom);
    GeoHelper.getFlagField().Init(record, AABBFlag, VoidFlag);
    if (decomp == Decomp::Rcb) {
      GeoHelper.RCBOptimization(mpi().getSize());
      GeoHelper.LoadBalancing(mpi().getSize());
    } else if (decomp == Decomp::Planner) {
      flbgeo::PartitionParams p;
      p.Ranks = mpi().getSize();
      p.Threads = plannerThreads;
      p.Overlap = GeoHelper.getOverlap();
      p.Weights.CrossRankCut = crossWeight;
      p.Weights.Overlap = overlapWeight;
      GeoHelper.RankFirstDecomposition(p, false);
    } else if (decomp == Decomp::Adaptive) {
      GeoHelper.CreateBlocks(1, 1, 1);
      GeoHelper.AdaptiveOptimization(mpi().getSize());
      GeoHelper.LoadBalancing(mpi().getSize());
    } else {
      GeoHelper.CreateBlocks(b, b, b);
      GeoHelper.LoadBalancing(mpi().getSize());
    }
    partitionMetrics = GeoHelper.MeasurePartition(GeoHelper.getOverlap());

    Geo = new BlockGeometry3D<T>(GeoHelper);
    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(N), T(0.1), T(0.02));
    FlagFM = new FlagMgr(*Geo, VoidFlag);
    flbgeo::writeVoxelFlags(record, *FlagFM, AABBFlag, VoidFlag);
    // Flag-domain walls: bulk cells adjacent to void become bounce-back, and
    // void cells stay void for every decomposition shape.
    FlagFM->template SetupBoundary<LatSet>(AABBFlag, VoidFlag, BouncebackFlag);
    FlagFM->forEach(toplid, [&](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag)) {
        field.SetField(id, BBMovingWallFlag);
      }
    });
    // Fixed active workload: owned non-void cells, not the AABB base cells of
    // the blocks, so trimmed decompositions share the same throughput
    // denominator.
    owned = Geo->getTotalOwnedCellNum(*FlagFM, VoidFlag);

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
  // --describe reports what this binary was built with, without an MPI world.
  // The driver records the result in the CSV header: switching FLOAT_TYPE
  // needs `make clean`, and a stale binary would otherwise write rows that
  // look identical to the previous precision.
  if (argc > 1 && std::strcmp(argv[1], "--describe") == 0) {
    std::printf("[build] scalar=%zu cc=%s profile=%d mpi=%d\n", sizeof(T),
                __VERSION__, kProfileBuild, kMpiBuild);
    return 0;
  }
  mpi().init(&argc, &argv);
  const int N = argc > 1 ? std::atoi(argv[1]) : 128;
  const int b = argc > 2 ? std::atoi(argv[2]) : 4;
  const int steps = argc > 3 ? std::atoi(argv[3]) : 50;
  Decomp decomp = Decomp::Blocks;
  if (argc > 4) {
    if (std::strcmp(argv[4], "rcb") == 0) {
      decomp = Decomp::Rcb;
    } else if (std::strcmp(argv[4], "planner") == 0) {
      decomp = Decomp::Planner;
    } else if (std::strcmp(argv[4], "adaptive") == 0) {
      decomp = Decomp::Adaptive;
    } else if (std::strcmp(argv[4], "blocks") != 0) {
      std::fprintf(stderr, "unknown decomposition: %s\n", argv[4]);
      return 1;
    }
  }
  Thread_Num = argc > 5 ? std::atoi(argv[5]) : 1;
#if defined(_HIDDEN_PROFILE) && defined(_OPENMP)
  if (Thread_Num > 1) {
    std::fprintf(stderr, "[warn] _HIDDEN_PROFILE serializes interior collision; "
                         "use a PROFILE=0 build for OpenMP throughput\n");
  }
#endif
  const bool hidden = argc > 6 && std::strcmp(argv[6], "hidden") == 0;
  const std::string geom = argc > 7 ? argv[7] : "uniform";
  if (geom != "uniform" && geom != "corner" && geom != "slab" &&
      geom != "shell") {
    std::fprintf(stderr, "unknown geometry: %s\n", geom.c_str());
    return 1;
  }
  const int plannerThreads = argc > 8 ? std::atoi(argv[8]) : 1;
  const double crossWeight = argc > 9 ? std::atof(argv[9]) : 0.5;
  const double overlapWeight = argc > 10 ? std::atof(argv[10]) : 0.5;

  Sim sim(N, b, decomp, geom, plannerThreads, crossWeight, overlapWeight);

  // Decomposition and message layout, so a row in the results file can be read
  // without re-running the case.
  std::map<int, std::size_t> perRank;
  std::size_t entries = 0, commCells = 0, blocks = 0;
  for (auto& bl : sim.Lattice->getBlockLats()) {
    ++blocks;
#ifdef MPI_ENABLED
    for (auto& comm : bl.getBlock().getCommunicator().DirSends) {
      ++entries;
      commCells += comm.Cells.size();
      perRank[comm.TargetRank] += comm.Cells.size();
    }
#endif
  }
  const char* decompName = decomp == Decomp::Rcb       ? "rcb"
                           : decomp == Decomp::Planner ? "planner"
                           : decomp == Decomp::Adaptive ? "adaptive"
                                                        : "blocks";
  if (mpi().getRank() == 0) {
    std::printf("[config] N=%d b=%d ranks=%d steps=%d threads=%d decomp=%s "
                "schedule=%s geom=%s plan_threads=%d cut_w=%.3f ov_w=%.3f\n",
                N, b, mpi().getSize(), steps, Thread_Num, decompName,
                hidden ? "hidden" : "full", geom.c_str(), plannerThreads,
                crossWeight, overlapWeight);
    std::printf("[layout] local blocks=%zu  communicators/step=%zu  cells/comm=%.1f\n", blocks,
                entries, entries ? double(commCells) / entries : 0.0);
    std::printf("[layout] coalesced messages/step=%zu  cells/message=%.1f\n", perRank.size(),
                perRank.empty() ? 0.0 : double(commCells) / perRank.size());
    const auto& pm = sim.partitionMetrics;
    std::printf("[partition] blocks=%d max_blocks/rank=%d active=%zu "
                "max_active=%.4f overlap=%.4f max_alloc=%.4f max_base=%.4f "
                "cut=%.5f cost=%.4f\n",
                pm.Blocks, pm.MaxBlocksPerRank, pm.TotalActive, pm.MaxActiveRatio,
                pm.OverlapRatio, pm.MaxAllocatedRatio, pm.MaxBaseRatio,
                pm.CrossRankCutRatio, pm.Cost);
    std::printf("  Owned CellNum: %zu\n", sim.owned);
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
    std::printf("[metric] owned_global=%zu best_s=%.6f mlups_owned=%.4f\n", sim.owned,
                best, mlups);
    std::printf("[result] best=%.4f s  MLUPS=%.2f\n", best, mlups);
    if (!hidden) {
      const double tot = collide + stream + comm;
      auto pct = [tot](double v) { return tot > 0 ? 100.0 * v / tot : 0.0; };
      std::printf("[profile] collide=%5.1f%%  stream=%5.1f%%  comm=%5.1f%%\n", pct(collide),
                  pct(stream), pct(comm));
    } else {
#ifdef _HIDDEN_PROFILE
      const HiddenCommProfile& p = g_hiddenCommProfile;
      const double ptot = p.collideFirst + p.send + p.recv + p.collideLast +
                          p.waitall + p.shared + p.set;
      auto ppct = [ptot](double v) { return ptot > 0 ? 100.0 * v / ptot : 0.0; };
      std::printf("[profile] steps=%ld  requests/step=%.1f\n", p.calls,
                  p.calls ? double(p.sendRequests) / p.calls : 0.0);
      std::printf("[profile] collideFirst=%5.1f%%  send=%5.1f%%  recv=%5.1f%%  collideLast=%5.1f%%\n",
                  ppct(p.collideFirst), ppct(p.send), ppct(p.recv), ppct(p.collideLast));
      std::printf("[profile] waitall=%5.1f%%  shared=%5.1f%%  set=%5.1f%%\n",
                  ppct(p.waitall), ppct(p.shared), ppct(p.set));
      std::printf("[profile] absolute: collideFirst=%.3f send=%.3f recv=%.3f collideLast=%.3f "
                  "waitall=%.3f shared=%.3f set=%.3f\n",
                  p.collideFirst, p.send, p.recv, p.collideLast, p.waitall, p.shared, p.set);
#endif
    }
    const auto cs = flbdiag::PopChecksumHost(
      sim.Lattice->getBlockLat(0).getField<POP<T, LatSet::q>>(), sim.Lattice->getBlockLat(0).getN(),
      LatSet::q);
    std::printf("[checksum] block0 sum=%.6e sumsq=%.6e maxabs=%.6e\n", cs[0], cs[1], cs[2]);
  }
  return 0;
}
