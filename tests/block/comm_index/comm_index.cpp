// Communication index validity: every index a comm list stores must address a
// cell of the block it belongs to.
//
// The Aver/Intp lists are built by hand in AddtoSharedAverComm() /
// AddtoSharedIntpComm() rather than through getCellIdx(), and the Intp one adds
// +1 in each direction to reach the extra interpolation source.  When the
// refined block's base is clipped by the domain edge, that +1 lands on row or
// column N of the block: the old index addressed whatever allocation followed,
// so the exchange silently corrupted the heap.
//
// This target enumerates geometries and asserts that no list stores such an
// index.  It does not run an exchange -- an out-of-range index is wrong on its
// own, whether or not the value is ever read.  The MPI Intp lists only exist
// across ranks, so the target runs under MPI_RANKS = 4.
//
// Same-level DirSends/DirRecvs are scanned too: they are built by
// flbgeo::BuildSameLevelLinks from the receiver's and sender's block overlap,
// and every entry must stay inside the block's cell count.
//
// Layout: an Aver/Intp entry is AverSrcNum sources followed by one target, so
// the sources index the *neighbour* block and the target indexes *this* block.
// Same-level Comms are flat 1:1 pairs, even = neighbour, odd = self.
//
// Note: always look blocks up with geo.getBlock(findBlockIndex(id)), never
// geo.getBlock(id).  The latter takes a container index, and the container
// order does not match the block ids, which produces false failures.

#include <cstdio>
#include <string>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
#include "../../test_util.h"

using T = FLOAT;

// One configuration's verdict.
struct Verdict {
  long pairs = 0;
  long badSrc = 0;
  long badDst = 0;
  long dirCells = 0;
  bool bad() const { return badSrc != 0 || badDst != 0; }
};

// Same-level list: flat pairs of (neighbour cell, self cell).
template <typename BLOCK, typename GEO>
static void scanSame(const std::vector<SharedComm>& comms, const BLOCK& self, const GEO& geo,
                     Verdict& v) {
  for (const SharedComm& c : comms) {
    const auto& nbr = geo.getBlock(static_cast<int>(geo.findBlockIndex(c.SendBlockId)));
    const std::size_t n = c.SendRecvCells.size();
    for (std::size_t i = 0; i + 1 < n; i += 2) {
      ++v.pairs;
      if (c.SendRecvCells[i] >= nbr.getN()) ++v.badSrc;
      if (c.SendRecvCells[i + 1] >= self.getN()) ++v.badDst;
    }
  }
}

// Aver/Intp list: kSrc neighbour cells then one self cell.
template <typename BLOCK, typename GEO>
static void scanAverIntp(const std::vector<SharedComm>& comms, const BLOCK& self,
                         const GEO& geo, std::size_t kSrc, Verdict& v) {
  const std::size_t stride = kSrc + 1;
  for (const SharedComm& c : comms) {
    const auto& nbr = geo.getBlock(static_cast<int>(geo.findBlockIndex(c.SendBlockId)));
    const std::size_t n = c.SendRecvCells.size();
    // A list whose length is not a whole number of stencils is malformed too.
    if (n % stride != 0) {
      ++v.badSrc;
      continue;
    }
    for (std::size_t base = 0; base < n; base += stride) {
      ++v.pairs;
      for (std::size_t k = 0; k < kSrc; ++k) {
        if (c.SendRecvCells[base + k] >= nbr.getN()) {
          ++v.badSrc;
          break;
        }
      }
      if (c.SendRecvCells[base + kSrc] >= self.getN()) ++v.badDst;
    }
  }
}

template <typename BLOCK>
static void scanDir(const std::vector<DistributedComm>& recvs,
                    const std::vector<DistributedComm>& sends, const BLOCK& self,
                    Verdict& v) {
  for (const DistributedComm& c : recvs) {
    v.dirCells += static_cast<long>(c.Cells.size());
    for (std::size_t id : c.Cells)
      if (id >= self.getN()) ++v.badDst;
  }
  for (const DistributedComm& c : sends) {
    v.dirCells += static_cast<long>(c.Cells.size());
    for (std::size_t id : c.Cells)
      if (id >= self.getN()) ++v.badSrc;
  }
}

template <typename BLOCK, typename GEO>
static Verdict scanBlock(const BLOCK& b, const GEO& geo, std::size_t kSrc) {
  Verdict v;
  const auto& comm = b.getCommunicator();
  scanSame(comm.Comm.Comms, b, geo, v);
  scanDir(comm.DirRecvs, comm.DirSends, b, v);
  scanAverIntp(comm.Comm.AverComm, b, geo, kSrc, v);
  scanAverIntp(comm.Comm.IntpComm, b, geo, kSrc, v);
  scanAverIntp(comm.AllComm.AverComm, b, geo, kSrc, v);
  scanAverIntp(comm.AllComm.IntpComm, b, geo, kSrc, v);
  return v;
}

// MPI Intp invariant: every list entry must address a cell of the block it
// belongs to, and across ranks the fine-side recv cells and coarse-side send
// cells must describe the same stencil set, i.e. sum(send) == sum(recv) * kSrc.
// The per-pair check cannot be done locally once the peer block lives on
// another rank, so the pair relation is reduced over MPI_COMM_WORLD.  Both
// lists are produced by intp::BuildStencil, so a violation means the
// enumeration itself broke.
struct MpiVerdict {
  long sharedPairs = 0;
  long recvCells = 0;
  long sendCells = 0;
  long badSrc = 0;
  long badDst = 0;
  bool bad() const { return badSrc != 0 || badDst != 0; }
};

template <typename GEO>
static MpiVerdict scanMPIIntpLocal(const GEO& geo) {
  MpiVerdict v;
  for (const auto& b : geo.getBlocks()) {
    for (const DistributedComm& r : b.getCommunicator().MPIComm.IntpRecvs) {
      v.recvCells += static_cast<long>(r.Cells.size());
      for (std::size_t id : r.Cells)
        if (id >= b.getN()) ++v.badDst;
    }
    for (const DistributedComm& s : b.getCommunicator().MPIComm.IntpSends) {
      v.sendCells += static_cast<long>(s.Cells.size());
      for (std::size_t id : s.Cells)
        if (id >= b.getN()) ++v.badSrc;
    }
  }
  return v;
}

static void reduceMPI(MpiVerdict& v) {
#ifdef MPI_ENABLED
  long in[5] = {v.sharedPairs, v.recvCells, v.sendCells, v.badSrc, v.badDst};
  long out[5] = {0, 0, 0, 0, 0};
  MPI_Allreduce(in, out, 5, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  v.sharedPairs = out[0];
  v.recvCells = out[1];
  v.sendCells = out[2];
  v.badSrc = out[3];
  v.badDst = out[4];
#else
  (void)v;
#endif
}

static long g_mpiPairs = 0;
static long g_sharedPairs = 0;
static long g_dirCells = 0;

static void report(const char* name, const Verdict& v, const MpiVerdict& m) {
  std::printf(
    "[comm_index] %-30s pairs=%-7ld dir=%-7ld badSrc=%-5ld badDst=%-5ld "
    "mpiRecv=%-6ld mpiSend=%-6ld mpiBadSrc=%-5ld mpiBadDst=%-5ld %s\n",
    name, m.sharedPairs, v.dirCells, v.badSrc, v.badDst, m.recvCells, m.sendCells,
    m.badSrc, m.badDst, (v.bad() || m.bad()) ? "FAIL" : "ok");
}

// ---------------------------------------------------------------------------
// 2D configurations
// ---------------------------------------------------------------------------
template <typename GEO>
static long countNoneDirections(const GEO& geo) {
  long bad = 0;
  for (const auto& b : geo.getBlocks()) {
    for (const auto& c : b.getCommunicator().Comm.Comms)
      if (c.Direction == NONE) ++bad;
#ifdef MPI_ENABLED
    for (const auto& c : b.getCommunicator().DirRecvs)
      if (c.Direction == NONE) ++bad;
    for (const auto& c : b.getCommunicator().DirSends)
      if (c.Direction == NONE) ++bad;
#endif
  }
  return bad;
}

template <typename RefineFn>
static void run2D(const char* name, int ni, int nj, int blockLen, RefineFn&& refine,
                  int overlap = 1, int bx = 0, int by = 0) {
  AABB<T, 2> domain(Vector<T, 2>{T(0), T(0)}, Vector<T, 2>{T(ni), T(nj)});
  BlockGeometryHelper2D<T> helper(ni, nj, domain, T(1), blockLen, 2, overlap);
  helper.forEachBlockCell([&](BasicBlock<T, 2>& b) { refine(b); });
  helper.CheckRefine();
  if (bx > 0) helper.CreateBlocks(bx, by);
  else helper.CreateBlocks();
  helper.LoadBalancing(mpi().getSize());
  BlockGeometry2D<T> geo(helper);
  CHECK_EQ(countNoneDirections(geo), 0L);

  Verdict v;
  const std::size_t kSrc = flbcomm::AverSrcNum(2);
  for (const auto& b : geo.getBlocks()) {
    const Verdict p = scanBlock(b, geo, kSrc);
    v.pairs += p.pairs;
    v.badSrc += p.badSrc;
    v.badDst += p.badDst;
    v.dirCells += p.dirCells;
  }
  MpiVerdict m = scanMPIIntpLocal(geo);
  m.sharedPairs = v.pairs;
  reduceMPI(m);
  report(name, v, m);
  g_sharedPairs += m.sharedPairs;
  g_dirCells += v.dirCells;
  CHECK_EQ(v.badSrc, 0);
  CHECK_EQ(v.badDst, 0);
  CHECK_EQ(m.badSrc, 0);
  CHECK_EQ(m.badDst, 0);
  CHECK_EQ(m.sendCells, m.recvCells * static_cast<long>(kSrc));
  g_mpiPairs += m.recvCells + m.sendCells;
}

template <typename RefineFn>
static void run3D(const char* name, int n, int blockLen, RefineFn&& refine,
                  int overlap = 1, int bx = 0, int by = 0, int bz = 0) {
  AABB<T, 3> domain(Vector<T, 3>{T(0), T(0), T(0)}, Vector<T, 3>{T(n), T(n), T(n)});
  BlockGeometryHelper3D<T> helper(n, n, n, domain, T(1), blockLen, overlap);
  helper.forEachBlockCell([&](BasicBlock<T, 3>& b) { refine(b); });
  helper.CheckRefine();
  if (bx > 0) helper.CreateBlocks(bx, by, bz);
  else helper.CreateBlocks();
  helper.LoadBalancing(mpi().getSize());
  BlockGeometry3D<T> geo(helper);
  CHECK_EQ(countNoneDirections(geo), 0L);

  Verdict v;
  const std::size_t kSrc = flbcomm::AverSrcNum(3);
  for (const auto& b : geo.getBlocks()) {
    const Verdict p = scanBlock(b, geo, kSrc);
    v.pairs += p.pairs;
    v.badSrc += p.badSrc;
    v.badDst += p.badDst;
    v.dirCells += p.dirCells;
  }
  MpiVerdict m = scanMPIIntpLocal(geo);
  m.sharedPairs = v.pairs;
  reduceMPI(m);
  report(name, v, m);
  g_sharedPairs += m.sharedPairs;
  g_dirCells += v.dirCells;
  CHECK_EQ(v.badSrc, 0);
  CHECK_EQ(v.badDst, 0);
  CHECK_EQ(m.badSrc, 0);
  CHECK_EQ(m.badDst, 0);
  CHECK_EQ(m.sendCells, m.recvCells * static_cast<long>(kSrc));
  g_mpiPairs += m.recvCells + m.sendCells;
}

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);

  // --- 2D: no refinement, so no cross-level list exists at all --------------
  run2D("2D uniform", 64, 64, 16, [](BasicBlock<T, 2>&) {});
  run2D("2D uniform overlap=2", 64, 64, 16, [](BasicBlock<T, 2>&) {}, 2, 4, 4);

  // --- 2D: refined island, inset (the transition ring is generated) --------
  {
    AABB<T, 2> in(Vector<T, 2>{T(16), T(16)}, Vector<T, 2>{T(48), T(48)});
    run2D("2D lv1 inset", 64, 64, 16, [&](BasicBlock<T, 2>& b) {
      if (isOverlapped(b, in)) b.refine(1);
    });
  }
  // --- 2D: island touching the edge, so the refined base gets clipped ------
  {
    AABB<T, 2> in(Vector<T, 2>{T(0), T(0)}, Vector<T, 2>{T(32), T(32)});
    run2D("2D lv1 at corner", 64, 64, 16, [&](BasicBlock<T, 2>& b) {
      if (isOverlapped(b, in)) b.refine(1);
    });
  }
  {
    AABB<T, 2> in(Vector<T, 2>{T(24), T(24)}, Vector<T, 2>{T(40), T(40)});
    run2D("2D lv2 inset", 64, 64, 16, [&](BasicBlock<T, 2>& b) {
      if (isOverlapped(b, in)) b.refine(2);
    });
  }
  {
    AABB<T, 2> in(Vector<T, 2>{T(0), T(0)}, Vector<T, 2>{T(24), T(24)});
    run2D("2D lv2 at corner", 64, 64, 16, [&](BasicBlock<T, 2>& b) {
      if (isOverlapped(b, in)) b.refine(2);
    });
  }
  {
    AABB<T, 2> in(Vector<T, 2>{T(24), T(24)}, Vector<T, 2>{T(40), T(40)});
    run2D("2D lv2 centred 96", 96, 96, 16, [&](BasicBlock<T, 2>& b) {
      if (isOverlapped(b, in)) b.refine(2);
    });
  }
  {
    AABB<T, 2> in(Vector<T, 2>{T(32), T(32)}, Vector<T, 2>{T(48), T(48)});
    run2D("2D lv3 inset", 64, 64, 16, [&](BasicBlock<T, 2>& b) {
      if (isOverlapped(b, in)) b.refine(3);
    });
  }
  {
    AABB<T, 2> in(Vector<T, 2>{T(8), T(8)}, Vector<T, 2>{T(56), T(56)});
    run2D("2D ring refined", 64, 64, 16, [&](BasicBlock<T, 2>& b) {
      if (!isOverlapped(b, in)) b.refine(1);
    });
  }

  // --- 3D: same shapes, 8 sources per stencil ------------------------------
  {
    AABB<T, 3> in(Vector<T, 3>{T(24), T(24), T(24)}, Vector<T, 3>{T(40), T(40), T(40)});
    run3D("3D lv1 inset", 64, 16, [&](BasicBlock<T, 3>& b) {
      if (isOverlapped(b, in)) b.refine(1);
    });
  }
  {
    AABB<T, 3> in(Vector<T, 3>{T(24), T(24), T(24)}, Vector<T, 3>{T(40), T(40), T(40)});
    run3D("3D lv2 inset", 64, 16, [&](BasicBlock<T, 3>& b) {
      if (isOverlapped(b, in)) b.refine(2);
    });
  }
  {
    AABB<T, 3> in(Vector<T, 3>{T(0), T(0), T(0)}, Vector<T, 3>{T(24), T(24), T(24)});
    run3D("3D lv2 at corner", 64, 16, [&](BasicBlock<T, 3>& b) {
      if (isOverlapped(b, in)) b.refine(2);
    });
  }

  run3D("3D uniform overlap=2", 64, 16, [](BasicBlock<T, 3>&) {}, 2, 2, 2, 2);

  // The run must actually exercise all three list families; otherwise a test
  // that silently stopped building them would still pass.
#ifdef MPI_ENABLED
  long dirTotal = 0;
  MPI_Allreduce(&g_dirCells, &dirTotal, 1, MPI_LONG, MPI_SUM, MPI_COMM_WORLD);
  g_dirCells = dirTotal;
#endif
  CHECK(g_sharedPairs > 0);
  CHECK(g_mpiPairs > 0);
  CHECK(g_dirCells > 0);

  return flbtest::summary("block/comm_index");
}
