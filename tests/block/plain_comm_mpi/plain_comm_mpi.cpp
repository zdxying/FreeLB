// Coalesced plain communication: results must not depend on the rank count.
//
// MPINormalCommunicate(), MPINormalFullCommunicate() and
// MPINormalAllCommunicate() post one message per peer instead of one per
// communicator.  Coalescing only changes where the message boundaries are, not
// which cell receives which value, so a fixed decomposition must produce
// bit-identical fields no matter how the blocks are spread over ranks.
//
// The reference is this process running alone (np = 1): every neighbour is
// local, so the MPI path is not involved at all.  The children then run the
// same decomposition on 2 and 4 ranks; their per-block checksums must match the
// reference exactly (compared at 17 digits, i.e. round-trip exact).
//
// This also covers the tag derivation: the Dir tags are unique per logical
// message and the plan uses the smallest one, while the Full/All plans use the
// block ids.  A wrong order would silently swap two blocks' halos, which shows
// up here immediately.
//
// Built with mpic++ (see Makefile).  The parent process re-launches itself with
// MPI_Comm_spawn, the same way tests/block/checkpoint_decomp does.

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <string>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;
using LatSet = D2Q9<T>;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
static constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

static constexpr int kSteps = 100;
static constexpr int kBlocksX = 4;
static constexpr int kBlocksY = 4;

struct Sim {
  AABB<T, 2> cavity;
  AABB<T, 2> toplid;
  BlockGeometryHelper2D<T> GeoHelper;
  BlockGeometry2D<T>* Geo;
  BlockFieldManager<FLAG, T, LatSet::d>* FlagFM;
  BaseConverter<T> Conv;
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using CELL = Cell<T, LatSet, FIELDS>;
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
    // Manual decomposition: AdaptiveOptimization(np) would re-split the domain
    // for a given process count, so the runs would not be solving the same
    // problem.  LoadBalancing(np) only decides who owns which block.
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

  void step(const std::string& mode) {
    Lattice->Stream();
    Lattice->template ApplyCellDynamics<NSTask>(*FlagFM);
    if (mode == "partial") {
      Lattice->NormalCommunicate();
    } else if (mode == "full") {
      Lattice->NormalFullCommunicate();
    } else if (mode == "mixed") {
      // Both plans in one step: they must not share or clobber each other's
      // buffers.  The full exchange is a superset of the partial one, so the
      // field has to end up identical to the full-only run.
      Lattice->NormalCommunicate();
      Lattice->NormalFullCommunicate();
    } else {
      Lattice->NormalAllCommunicate();
    }
  }

  // Per-block checksum over the inner cells.  The overlap layer is filled by
  // the comm path and legitimately depends on which scheme ran, so it is not
  // compared; the inner cells are what drives the next step.
  void dumpBlockChecksums(const std::string& path) const {
    const int ol = 1;
    std::ofstream os(path, std::ios::trunc);
    os << std::setprecision(17);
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
      os << bl.getBlock().getBlockId() << " " << sum << " " << sumsq << " " << max << "\n";
    }
  }
};

using BlockMap = std::map<int, std::array<double, 3>>;

static bool readBlocks(const std::string& path, BlockMap& out) {
  std::ifstream is(path);
  if (!is) return false;
  std::string line;
  while (std::getline(is, line)) {
    std::istringstream ls(line);
    int id = -1;
    std::array<double, 3> c{0, 0, 0};
    ls >> id >> c[0] >> c[1] >> c[2];
    if (id >= 0) out[id] = c;
  }
  return true;
}

static std::string childFile(const std::string& mode, int np, int rank) {
  return "child_" + mode + "_" + std::to_string(np) + "_" + std::to_string(rank) + ".txt";
}

// Spawn `count` copies of this binary in "child" mode for the given comm path.
static void spawnChildren(int count, const std::string& mode) {
  char* cmd = (char*)"./plain_comm_mpi.exe";
  char* arg0 = (char*)"child";
  char* arg1 = (char*)mode.c_str();
  char* argv[] = {arg0, arg1, nullptr};
  MPI_Comm inter;
  std::vector<int> errcodes(static_cast<std::size_t>(count), 0);
  const int rc = MPI_Comm_spawn(cmd, argv, count, MPI_INFO_NULL, 0, MPI_COMM_SELF, &inter,
                                errcodes.data());
  if (rc != MPI_SUCCESS) {
    std::cerr << "[plain_comm_mpi] MPI_Comm_spawn failed" << std::endl;
    CHECK(false);
    return;
  }
  MPI_Barrier(inter);
  MPI_Comm_disconnect(&inter);
}

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);
  const std::string mode = argc > 1 ? argv[1] : "main";

  // ---- child: run the requested comm path on this rank, dump the blocks ----
  if (mode == "child") {
    const std::string comm = argc > 2 ? argv[2] : "partial";
    Sim sim(120, 120, kBlocksX, kBlocksY);
    for (int i = 0; i < kSteps; ++i) sim.step(comm);
    sim.dumpBlockChecksums(childFile(comm, mpi().getSize(), mpi().getRank()));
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

  // ---- parent: one rank, all blocks local, no MPI in the reference --------
  const char* modes[] = {"partial", "full", "all", "mixed"};
  const int counts[] = {2, 4};

  if (std::system("rm -f child_*.txt ref_*.txt") != 0) CHECK(false);

  for (const char* m : modes) {
    BlockMap ref;
    {
      Sim sim(120, 120, kBlocksX, kBlocksY);
      for (int i = 0; i < kSteps; ++i) sim.step(m);
      sim.dumpBlockChecksums(std::string("ref_") + m + ".txt");
    }
    CHECK(readBlocks(std::string("ref_") + m + ".txt", ref));
    CHECK(!ref.empty());

    for (int np : counts) {
      spawnChildren(np, m);
      BlockMap got;
      int files = 0;
      for (int r = 0; r < np; ++r) {
        BlockMap part;
        if (!readBlocks(childFile(m, np, r), part)) continue;
        ++files;
        for (const auto& kv : part) {
          // every block must be owned by exactly one rank
          CHECK(got.find(kv.first) == got.end());
          got[kv.first] = kv.second;
        }
      }
      CHECK_EQ(files, np);
      CHECK_EQ(got.size(), ref.size());
      std::size_t compared = 0;
      for (const auto& kv : ref) {
        auto it = got.find(kv.first);
        if (it == got.end()) {
          CHECK(false);
          continue;
        }
        // bitwise: coalescing must not move a single value
        CHECK(it->second[0] == kv.second[0]);
        CHECK(it->second[1] == kv.second[1]);
        CHECK(it->second[2] == kv.second[2]);
        ++compared;
      }
      CHECK_EQ(compared, ref.size());
      if (mpi().getRank() == 0) {
        std::cout << "[plain_comm_mpi] " << m << " np=" << np << ": " << got.size()
                  << " blocks match the single-rank reference" << std::endl;
      }
    }
  }

  // keep the dumps around when something failed, they are the first thing to
  // look at; a passing run leaves nothing behind
  if (flbtest::failures() == 0) {
    if (std::system("rm -f child_*.txt ref_*.txt") != 0) CHECK(false);
  }
  return flbtest::summary("plain_comm_mpi");
}
