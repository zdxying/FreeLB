// hidden communication must be equivalent to a normal communicate
//
// ApplyCellDynamicsWithHiddenComm hides the MPI latency behind the collision of
// the interior cells.  Two things are required for it to be equivalent to
// Stream + ApplyCellDynamics + NormalCommunicate, and both were missing:
//
//   1. the shared-memory (same-rank neighbour) halo exchange -- the scheme only
//      ever did the MPI part, so a block whose neighbour lives on the same rank
//      never had its overlap refreshed.  It went unnoticed because every
//      configuration exercised so far had exactly one block per rank;
//   2. Full/All collide owned interior cells after the owned-edge phase;
//      Partial refreshes only a direction subset, so it must still collide the
//      full remaining cell set including ghost cells.
//
// The same schedule now also drives the full (MPIComm) and all (AllMPIComm)
// exchanges, and a BlockFieldManager exchange can be split around the step with
// PostNormalCommunicate() / FinishNormalCommunicate().  All four modes are
// compared here, on one rank (hidden vs plain) and across two ranks (child
// process vs the one-rank reference).
//
// The test builds a 2x2 block grid, so every block has neighbours in more than
// one direction, and compares the two schemes cell by cell.

#include <cstdlib>
#include <iostream>
#include <string>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_sim.h"
#include "../../test_util.h"
#include "../../comm_spawn_util.h"

using namespace flbtest;

using T = FLOAT;
using LatSet = D2Q9<T>;

static constexpr int kSteps = 20;

using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
using CELL = Cell<T, LatSet, FIELDS>;
using BulkTask =
  tmp::Key_TypePair<AABBFlag, collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;
using VelField = BlockFieldManager<VELOCITY<T, LatSet::d>, T, LatSet::d>;

enum class Mode { Partial, Full, All, Field };

static const char* modeName(Mode m) {
  switch (m) {
    case Mode::Partial: return "partial";
    case Mode::Full: return "full";
    case Mode::All: return "all";
    case Mode::Field: return "field";
  }
  return "?";
}

static Mode parseMode(const std::string& s) {
  if (s == "full") return Mode::Full;
  if (s == "all") return Mode::All;
  if (s == "field") return Mode::Field;
  return Mode::Partial;
}

// One lid-driven cavity on a fixed 2x2 block grid.  CreateBlocks(bx, by) is
// rank independent, LoadBalancing(np) only decides who owns which block, so the
// same block set can be run with any number of ranks.
struct Sim {
  AABB<T, 2> cavity;
  AABB<T, 2> toplid;
  BlockGeometryHelper2D<T> GeoHelper;
  BlockGeometry2D<T>* Geo;
  BlockFieldManager<FLAG, T, LatSet::d>* FlagFM;
  VelField* VelFM;
  BaseConverter<T> Conv;
  BlockLatticeManager<T, LatSet, FIELDS>* Lattice;

  Sim(int Ni, int Nj, int bx, int by, int overlap = 1)
      : cavity(boxDomain<T, 2>(Ni, Nj)),
        toplid(movingLid(boxDomain<T, 2>(Ni, Nj), 1)),
        GeoHelper(Ni, Nj, cavity, T(1), 20, 2, overlap),
        Geo(nullptr),
        FlagFM(nullptr),
        VelFM(nullptr),
        Conv(makeCavityConverter<LatSet>(Ni)),
        Lattice(nullptr) {
    GeoHelper.CreateBlocks(bx, by);
    GeoHelper.LoadBalancing(mpi().getSize());
    Geo = new BlockGeometry2D<T>(GeoHelper);
    FlagFM = new BlockFieldManager<FLAG, T, LatSet::d>(*Geo, VoidFlag);
    initCavityFlags<LatSet>(*FlagFM, cavity, toplid);
    ValuePack<T, Vector<T, LatSet::d>, T> iv(Conv.getLatRhoInit(),
                                             Vector<T, LatSet::d>{}, T{});
    Lattice = new BlockLatticeManager<T, LatSet, FIELDS>(*Geo, iv, Conv);
    setLidVelocity<LatSet>(*Lattice, *FlagFM, toplid, Conv);

    // Independent field manager used by the split-exchange test.  Its values
    // depend on the block id, so receiving the wrong block's halo is visible.
    VelFM = new VelField(*Geo, Vector<T, LatSet::d>{});
    for (auto& bf : VelFM->getBlockFields()) {
      const double b0 = 0.01 * bf.getBlock().getBlockId();
      auto& arr = bf.getField(0);
      for (std::size_t i = 0; i < arr.size(); ++i)
        arr[i] = Vector<T, LatSet::d>{T(b0 + 1e-3), T(-b0 - 1e-6 * double(i))};
    }
  }
  ~Sim() {
    delete Lattice;
    delete VelFM;
    delete FlagFM;
    delete Geo;
  }

  // Local update of the test field.  It reads the halos too, so over several
  // steps a wrong halo refresh propagates into the interior.
  void updateField() {
    for (auto& bf : VelFM->getBlockFields()) {
      auto& arr = bf.getField(0);
      for (std::size_t i = 0; i < arr.size(); ++i) {
        arr[i] = Vector<T, LatSet::d>{T(0.5) * arr[i][0] + T(1e-4),
                                      T(0.5) * arr[i][1] - T(1e-4)};
      }
    }
  }

  template <Mode M>
  void stepHidden() {
    if constexpr (M == Mode::Field) {
      updateField();
      VelFM->PostNormalCommunicate();
      Lattice->Stream();
      Lattice->template ApplyCellDynamicsWithHiddenComm<
        NSTask, flbcomm::CommMode::Full>(*FlagFM);
      VelFM->FinishNormalCommunicate();
    } else {
      Lattice->Stream();
      if constexpr (M == Mode::Partial) {
        // Partial is deliberately explicit: the default is Full.
        Lattice->template ApplyCellDynamicsWithHiddenComm<
          NSTask, flbcomm::CommMode::Partial>(*FlagFM);
      } else if constexpr (M == Mode::Full) {
        Lattice->template ApplyCellDynamicsWithHiddenComm<
          NSTask, flbcomm::CommMode::Full>(*FlagFM);
      } else {
        Lattice->template ApplyCellDynamicsWithHiddenComm<
          NSTask, flbcomm::CommMode::All>(*FlagFM);
      }
    }
  }

  template <Mode M>
  void stepPlain() {
    if constexpr (M == Mode::Field) {
      updateField();
      VelFM->NormalCommunicate();
      Lattice->Stream();
      Lattice->template ApplyCellDynamics<NSTask>(*FlagFM);
      Lattice->NormalFullCommunicate();
    } else {
      Lattice->Stream();
      Lattice->template ApplyCellDynamics<NSTask>(*FlagFM);
      if constexpr (M == Mode::Partial) {
        Lattice->NormalCommunicate();
      } else if constexpr (M == Mode::Full) {
        Lattice->NormalFullCommunicate();
      } else {
        Lattice->NormalAllCommunicate();
      }
    }
  }

  void step(Mode m, bool hidden) {
    switch (m) {
      case Mode::Partial: hidden ? stepHidden<Mode::Partial>() : stepPlain<Mode::Partial>(); break;
      case Mode::Full: hidden ? stepHidden<Mode::Full>() : stepPlain<Mode::Full>(); break;
      case Mode::All: hidden ? stepHidden<Mode::All>() : stepPlain<Mode::All>(); break;
      case Mode::Field: hidden ? stepHidden<Mode::Field>() : stepPlain<Mode::Field>(); break;
    }
  }

  // Per-block checksum: block id -> (sum, sumsq, maxabs).  The field
  // checksum sums every velocity component.
  BlockMap checksum(Mode m) const {
    BlockMap out;
    if (m == Mode::Field) {
      for (const auto& bf : VelFM->getBlockFields()) {
        const auto& arr = bf.getField(0);
        double sum = 0, sumsq = 0, mx = 0;
        for (std::size_t id = 0; id < arr.size(); ++id) {
          for (unsigned int d = 0; d < LatSet::d; ++d) {
            const double v = static_cast<double>(arr[id][d]);
            sum += v;
            sumsq += v * v;
            const double a = v < 0 ? -v : v;
            if (a > mx) mx = a;
          }
        }
        out[bf.getBlock().getBlockId()] = {sum, sumsq, mx};
      }
    } else {
      for (auto& bl : Lattice->getBlockLats()) {
        auto& popf = bl.template getField<POP<T, LatSet::q>>();
        const std::size_t n = bl.getN();
        double sum = 0, sumsq = 0, mx = 0;
        for (std::size_t id = 0; id < n; ++id)
          for (unsigned int d = 0; d < LatSet::q; ++d) {
            const double v = static_cast<double>(popf.getField(d)[id]);
            sum += v;
            sumsq += v * v;
            const double a = v < 0 ? -v : v;
            if (a > mx) mx = a;
          }
        out[bl.getBlock().getBlockId()] = {sum, sumsq, mx};
      }
    }
    return out;
  }
};

static void checkSame(const BlockMap& a, const BlockMap& b) {
  CHECK_EQ(a.size(), b.size());
  for (const auto& kv : a) {
    const auto it = b.find(kv.first);
    CHECK(it != b.end());
    if (it == b.end()) continue;
    CHECK_EQ(it->second[0], kv.second[0]);
    CHECK_EQ(it->second[1], kv.second[1]);
    CHECK_EQ(it->second[2], kv.second[2]);
  }
}

int main(int argc, char** argv) {
  mpi().init(&argc, &argv);
  const std::string modeArg = argc > 1 ? argv[1] : "main";

  // ---- child: run the hidden scheme with THIS rank's blocks ----
  if (modeArg == "write") {
    const Mode m = parseMode(argc > 2 ? argv[2] : "partial");
    const int overlap = argc > 3 ? std::atoi(argv[3]) : 1;
    Sim sim(60, 60, 2, 2, overlap);
    for (int i = 0; i < kSteps; ++i) sim.step(m, true);
    const std::string tag = "hidden_" + std::string(modeName(m)) +
                            (overlap > 1 ? "_ov" + std::to_string(overlap) : "");
    writeBlocks(childFile(tag, mpi().getSize(), mpi().getRank()),
                sim.checksum(m));
    // no MPI_Finalize() here: MpiManager's destructor does it, calling it
    // twice aborts with "MPI_Finalize() was called after MPI_FINALIZE"
    disconnectParent();
    return 0;
  }

  // ---- parent: a single process ----
  if (std::system("rm -f child_hidden_*.txt hidden_*_1rank.txt plain_*_1rank.txt") != 0)
    CHECK(false);

  // All with overlap=2 is included: its send list reaches beyond the one-cell
  // ring collided in phase 1.
  struct Case {
    Mode mode;
    int overlap;
  };
  const Case cases[] = {{Mode::Partial, 1}, {Mode::Full, 1}, {Mode::All, 1},
                        {Mode::Field, 1}, {Mode::All, 2}};
  for (const Case& c : cases) {
    const std::string name = modeName(c.mode);
    const std::string ovSuffix =
      c.overlap > 1 ? "_ov" + std::to_string(c.overlap) : "";
    const std::string tag = name + ovSuffix;

    // 1) one rank owning all four blocks: hidden vs plain, cell by cell
    BlockMap hidden;
    {
      Sim hid(60, 60, 2, 2, c.overlap);
      Sim pln(60, 60, 2, 2, c.overlap);
      for (int i = 0; i < kSteps; ++i) {
        hid.step(c.mode, true);
        pln.step(c.mode, false);
      }
      const std::string hp = "hidden_" + tag + "_1rank.txt";
      const std::string pp = "plain_" + tag + "_1rank.txt";
      writeBlocks(hp, hid.checksum(c.mode));
      writeBlocks(pp, pln.checksum(c.mode));
      IF_MPI_RANK(0) {
        std::cout << "[hidden_comm] mode=" << name
                  << " overlap=" << c.overlap << " ranks=" << mpi().getSize()
                  << " local blocks=" << hid.Lattice->getBlockLats().size()
                  << std::endl;
      }
      CHECK(readBlocks(hp, hidden));
      BlockMap plain;
      CHECK(readBlocks(pp, plain));
      checkSame(hidden, plain);
      CHECK(hidden.size() == std::size_t(4));
    }

    // 2) two ranks, two blocks each: must match the one-rank reference
    if (!spawnChildren("hidden_comm.exe", 2,
                       {"write", name, std::to_string(c.overlap)})) {
      std::cerr << "[hidden_comm] MPI_Comm_spawn failed" << std::endl;
      CHECK(false);
    }
    BlockMap child;
    for (int r = 0; r < 2; ++r) {
      BlockMap part;
      if (!readBlocks(childFile("hidden_" + tag, 2, r), part)) continue;
      for (const auto& kv : part) child[kv.first] = kv.second;
    }
    CHECK(child.size() == std::size_t(4));
    for (const auto& kv : child) {
      const auto it = hidden.find(kv.first);
      CHECK(it != hidden.end());  // every child block must be one of the local ones
      if (it == hidden.end()) continue;
      CHECK_EQ(it->second[0], kv.second[0]);
      CHECK_EQ(it->second[1], kv.second[1]);
      CHECK_EQ(it->second[2], kv.second[2]);
    }
  }

  if (std::system("rm -f child_hidden_*.txt hidden_*_1rank.txt plain_*_1rank.txt") != 0)
    CHECK(false);

  return flbtest::summary("hidden_comm");
}
