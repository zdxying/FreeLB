// Ghost-to-owner additive scatter (EXCESSC-style flux exchange).
//
// A block's halo cell carries the contribution produced for the neighbour's
// owned cell.  NormalScatterAddCommunicate must add every halo value into the
// owner's base cell, preserve the owner's own base value, and clear the halo so
// a repeated call is a no-op.  The reference runs with every block local; the
// spawned children run the same decomposition on two ranks, where the same
// links cross the MPI plan, and must produce bit-identical base-field
// checksums.

#include <array>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"
#include "../../comm_spawn_util.h"

using T = FLOAT;
using flbtest::BlockMap;
using flbtest::childFile;

static double globalSum(double v) {
#ifdef MPI_ENABLED
  if (mpi().getSize() > 1) {
    double out = 0.0;
    MPI_Allreduce(&v, &out, 1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    return out;
  }
#endif
  return v;
}

struct Sim {
  AABB<T, 2> cavity;
  BlockGeometryHelper2D<T> GeoHelper;
  BlockGeometry2D<T>* Geo;
  BlockFieldManager<RHO<T>, T, 2>* FM;

  Sim()
      : cavity(Vector<T, 2>{}, Vector<T, 2>{T(32), T(16)}),
        GeoHelper(32, 16, cavity, T(1), 16),
        Geo(nullptr),
        FM(nullptr) {
    // 2x2 blocks: under np=2 each rank owns a vertical pair (local links)
    // and has horizontal/diagonal neighbours across MPI.
    GeoHelper.CreateBlocks(2, 2);
    GeoHelper.LoadBalancing(mpi().getSize());
    Geo = new BlockGeometry2D<T>(GeoHelper);
    FM = new BlockFieldManager<RHO<T>, T, 2>(*Geo, T(0));
    for (auto& bf : FM->getBlockFields()) {
      auto& arr = bf.getField(0);
      const double b0 = 10.0 * bf.getBlock().getBlockId();
      for (std::size_t i = 0; i < arr.size(); ++i)
        arr[i] = T(b0 + 1.0 + 0.01 * static_cast<double>(i));
    }
  }

  ~Sim() {
    delete FM;
    delete Geo;
  }

  template <typename Func>
  void forBaseCells(Func&& fn) const {
    for (const auto& bf : FM->getBlockFields()) {
      const auto& blk = bf.getBlock();
      const int ol = blk.getOverlap();
      const int nx = blk.getNx();
      const int bnx = blk.getBaseBlock().getNx();
      const int bny = blk.getBaseBlock().getNy();
      const auto& arr = bf.getField(0);
      for (int j = ol; j < ol + bny; ++j)
        for (int i = ol; i < ol + bnx; ++i)
          fn(blk.getBlockId(), arr[static_cast<std::size_t>(j) * nx + i]);
    }
  }

  double baseSum() const {
    double sum = 0;
    forBaseCells([&](int, T v) { sum += static_cast<double>(v); });
    return sum;
  }

  double linkedHaloSum() const {
    double sum = 0;
    for (const auto& bf : FM->getBlockFields()) {
      const auto& comm = bf.getBlock().getCommunicator();
      const auto& arr = bf.getField(0);
      for (const SharedComm& sc : comm.Comm.Comms) {
        for (std::size_t i = 1; i < sc.SendRecvCells.size(); i += 2)
          sum += static_cast<double>(arr[sc.SendRecvCells[i]]);
      }
#ifdef MPI_ENABLED
      for (const DistributedComm& dc : comm.MPIComm.Recvs) {
        for (std::size_t id : dc.Cells) sum += static_cast<double>(arr[id]);
      }
#endif
    }
    return sum;
  }

  BlockMap baseChecksum() const {
    BlockMap out;
    for (const auto& bf : FM->getBlockFields()) {
      const auto& blk = bf.getBlock();
      const int ol = blk.getOverlap();
      const int nx = blk.getNx();
      const int bnx = blk.getBaseBlock().getNx();
      const int bny = blk.getBaseBlock().getNy();
      const auto& arr = bf.getField(0);
      double sum = 0, sumsq = 0, mx = 0;
      for (int j = ol; j < ol + bny; ++j) {
        for (int i = ol; i < ol + bnx; ++i) {
          const double v = static_cast<double>(arr[static_cast<std::size_t>(j) * nx + i]);
          sum += v;
          sumsq += v * v;
          mx = std::abs(v) > mx ? std::abs(v) : mx;
        }
      }
      out[blk.getBlockId()] = {sum, sumsq, mx};
    }
    return out;
  }

  void runAndCheck() {
    const double base0 = globalSum(baseSum());
    const double sent = globalSum(linkedHaloSum());
    FM->NormalScatterAddCommunicate();
    const double base1 = globalSum(baseSum());
    const double haloAfter = globalSum(linkedHaloSum());
    FM->NormalScatterAddCommunicate();
    const double base2 = globalSum(baseSum());
    CHECK_NEAR(base1, base0 + sent, 1e-9 * (std::abs(base0) + std::abs(sent) + 1.0));
    CHECK_NEAR(haloAfter, 0.0, 1e-12);
    CHECK_NEAR(base2, base1, 1e-12);
  }
};

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);
  const std::string mode = argc > 1 ? argv[1] : "main";

  if (mode == "child") {
    Sim sim;
    sim.runAndCheck();
    flbtest::writeBlocks(childFile("scatter", mpi().getSize(), mpi().getRank()),
                         sim.baseChecksum());
    {
      std::ofstream os("child_status_" + std::to_string(mpi().getSize()) + "_" +
                           std::to_string(mpi().getRank()) + ".txt",
                       std::ios::trunc);
      os << flbtest::failures() << " " << flbtest::checks() << "\n";
    }
    MPI_Comm parent = MPI_COMM_NULL;
    MPI_Comm_get_parent(&parent);
    if (parent != MPI_COMM_NULL) {
      MPI_Barrier(parent);
      MPI_Comm_disconnect(&parent);
    }
    return 0;
  }

  if (std::system("rm -f child_*.txt") != 0) CHECK(false);
  BlockMap ref;
  {
    Sim sim;
    sim.runAndCheck();
    ref = sim.baseChecksum();
  }
  CHECK(!ref.empty());
  CHECK_EQ(flbtest::failures(), 0);

  const int np = 2;
  if (!flbtest::spawnChildren("field_scatter.exe", np, {"child"})) {
    std::cerr << "[field_scatter] MPI_Comm_spawn failed" << std::endl;
    CHECK(false);
    return 1;
  }
  BlockMap got;
  int files = 0;
  for (int r = 0; r < np; ++r) {
    BlockMap part;
    if (!flbtest::readBlocks(childFile("scatter", np, r), part)) continue;
    ++files;
    for (const auto& kv : part) {
      CHECK(got.find(kv.first) == got.end());
      got[kv.first] = kv.second;
    }
    int childFailures = 1;
    int childChecks = 0;
    std::ifstream is("child_status_" + std::to_string(np) + "_" +
                     std::to_string(r) + ".txt");
    if (is) is >> childFailures >> childChecks;
    CHECK_EQ(childFailures, 0);
    CHECK(childChecks > 0);
  }
  CHECK_EQ(files, np);
  CHECK_EQ(got.size(), ref.size());
  for (const auto& kv : ref) {
    auto it = got.find(kv.first);
    if (it == got.end()) {
      CHECK(false);
      continue;
    }
    CHECK(it->second[0] == kv.second[0]);
    CHECK(it->second[1] == kv.second[1]);
    CHECK(it->second[2] == kv.second[2]);
  }
  return flbtest::summary("block/field_scatter");
}
