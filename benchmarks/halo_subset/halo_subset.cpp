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

// halo_subset.cpp
// Decision-evidence measurement for the same-rank halo tax.  It used to be a
// test target; the decision is closed, so it now lives under benchmarks/ and
// is not part of the test gate.
//
// Is the outward population subset closed?  This is the go/no-go for copying
// only the populations that flow outward through a face instead of all q.
//
// Five variants, advanced in lockstep over the same steps on the same manual
// decomposition:
//
//   (1) collide every allocated cell, then NormalFullCommunicate()
//   (2) collide the S1 set only,         then NormalFullCommunicate()
//   (3) collide the S1 set only,         then NormalCommunicate()
//   (4) collide every allocated cell,    then NormalCommunicate()   (control)
//   (5) collide every cell through the explicit cell-list loop, then
//       NormalFullCommunicate()                                     (self-check)
//
// S1 = the owned box [overlap, N-2*overlap] of every block plus every outer
// shell cell that no neighbour supplies (the union of Comm.Comms[].Recv is
// subtracted).  This is the set S1 would collide, and it rests on the premise
// the test measures: that a receive cell's collision result is never read
// because the copy overwrites the cell.
//
// (2) vs (1) asks whether skipping the receive cells' collision is observable
// at all.  (3) vs (2) asks the S0.5 question: with the halo no longer collided,
// is the outward direction subset (CommDirection, the per-link
// flbexperimental::getCommPopDir()) enough to reproduce the full copy?  If it is not, S2 is dead.
// (4) is the control that separates the two: the same-level partial copy
// already has a recorded defect (same-level partial copy), so
// without it a (3) vs (2) difference could not be attributed.  (3) vs (4)
// is the remaining pair: it holds the subset copy fixed and changes only the
// collision set, so it answers whether the S1 change is observable when the
// copy is CommMode::Partial (a (3) vs (2) difference mixes both changes).
// (5) is the harness self-check: the explicit cell-list loop must reproduce
// ApplyCellDynamics exactly, otherwise (2) vs (1) would measure the loop
// instead of the skipped cells.
//
// The step order is the full loop's order, not the unit tests':
//   collide -> Stream() -> same-rank copy
// (benchmarks/scaling/3d, "full : ApplyCellDynamics -> Stream ->
// NormalFullCommunicate"), which is also the order under which the partial
// copy is recorded as consistent in 2D.  A second, diagnostic group repeats
// (1), (2), (3), (4) with Stream() before the collision: the two orders differ in
// whether the collision result of a receive cell is streamed into the adjacent
// owned cell before the copy overwrites it, so the pair answers why the
// collision-set change is or is not observable.
//
// The measured quantity is exact: every population of every owned cell is
// compared, so "equal" means bit-identical, and the checksum (sum, sum of
// squares, max abs over all blocks) is reported per variant and per step.
// Differences are also split by the cell's distance from the owned box
// boundary (0 = adjacent to the halo) and by whether the cell is bulk fluid.
//
// PASS is the S0.5 answer: the outward subset is closed, i.e. (2) equals (1)
// and (3) equals (2) bit for bit.  The measured answer is NO: under the plain
// loop order the receive cell's collision result is streamed into the adjacent
// owned cell before the copy overwrites the cell, so (2) already differs from
// (1); and with the halo no longer collided, the outward subset alone does not
// reproduce the full copy.  Skipping the collision and the subset copy are
// therefore both numerical changes, and S1/S2 as specified cannot land
// bit-identically.
//
// The default run reports those two comparisons as known issues so the suite
// stays green while the measurement is recorded; `--strict` turns them into
// failures, which is the mode a future fix has to pass.
//
// One process owns all blocks (2x2 or 2x2x2), so only the same-rank copy is
// exercised; no mpirun is needed.

#include <array>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <type_traits>
#include <vector>

#include "freelb.h"
#include "freelb.hh"
// The measurement still uses the test assertion helpers; it is not part of the
// test gate.
#include "../../tests/test_util.h"

using T = FLOAT;

static constexpr std::uint8_t VoidFlag = std::uint8_t(1);
static constexpr std::uint8_t AABBFlag = std::uint8_t(2);
static constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
static constexpr std::uint8_t BBMovingWallFlag = std::uint8_t(8);

static constexpr int kSteps = 50;

enum class Variant { FullFull, S1Full, S1Partial, FullPartial, IdsAllFull };

static const char* variantName(Variant v) {
  switch (v) {
    case Variant::FullFull: return "(1) collide-all + full copy   ";
    case Variant::S1Full: return "(2) collide-S1  + full copy   ";
    case Variant::S1Partial: return "(3) collide-S1  + partial copy";
    case Variant::FullPartial: return "(4) collide-all + partial copy";
    case Variant::IdsAllFull: return "(5) collide-ids-all + full copy";
  }
  return "?";
}

template <typename LatSet>
struct Sim {
  using FIELDS = TypePack<RHO<T>, VELOCITY<T, LatSet::d>, POP<T, LatSet::q>>;
  using CELL = Cell<T, LatSet, FIELDS>;
  using BulkTask =
    tmp::Key_TypePair<AABBFlag,
                      collision::BGK<moment::rhoU<CELL>, equilibrium::SecondOrder<CELL>>>;
  using BBTask = tmp::Key_TypePair<BouncebackFlag, collision::BounceBack<CELL>>;
  using BBMVTask = tmp::Key_TypePair<BBMovingWallFlag, collision::BounceBackMovingWall<CELL>>;
  using TaskCollection = tmp::TupleWrapper<BulkTask, BBTask, BBMVTask>;
  using NSTask = tmp::TaskSelector<TaskCollection, std::uint8_t, CELL>;
  using Geo = std::conditional_t<LatSet::d == 2, BlockGeometry2D<T>, BlockGeometry3D<T>>;
  using FlagField = BlockFieldManager<FLAG, T, LatSet::d>;
  using LatMan = BlockLatticeManager<T, LatSet, FIELDS>;

  // Exact difference of the owned cells' populations against another run.
  struct Diff {
    std::size_t ndiff = 0;   // differing (cell, population) pairs
    std::size_t nwall = 0;   // ... on cells that are not bulk fluid
    std::size_t nnan = 0;    // ... with a non-finite value on either side
    std::array<std::size_t, 4> byDist = {0, 0, 0, 0};  // cells from the halo
    double maxabs = 0.0;
    double maxrel = 0.0;
    bool has = false;
    int blockId = -1, q = -1, flag = -1;
    int i = 0, j = 0, k = 0;
    double a = 0.0, b = 0.0;  // this run, other run
    int maxBlockId = -1, maxQ = -1, maxI = 0, maxJ = 0, maxK = 0;
    double maxA = 0.0, maxB = 0.0;
  };

  BaseConverter<T> Conv;
  Geo* Geo_ = nullptr;
  FlagField* Flag_ = nullptr;
  LatMan* Lat_ = nullptr;
  // the S1 cell set, per block
  std::vector<std::vector<std::size_t>> s1_;
  std::size_t allocated = 0, owned = 0, receive = 0, s1num = 0;

  template <typename Helper>
  Sim(Helper& H, const AABB<T, LatSet::d>& cavity, const AABB<T, LatSet::d>& lid,
      int charLen)
      : Conv(LatSet::cs2) {
    Geo_ = new Geo(H);
    Conv.ConvertFromRT(T(1), T(0.56), T(0.001), T(charLen), T(0.1), T(0.02));

    Flag_ = new FlagField(*Geo_, VoidFlag);
    Flag_->forEach(cavity,
                   [](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
    Flag_->template SetupBoundary<LatSet>(cavity, BouncebackFlag);
    Flag_->forEach(lid, [](FLAG& field, std::size_t id) {
      if (util::isFlag(field.get(id), BouncebackFlag))
        field.SetField(id, BBMovingWallFlag);
    });

    ValuePack<T, Vector<T, LatSet::d>, T> initValues(
      T(1), Vector<T, LatSet::d>{}, T{});
    initValues = ValuePack<T, Vector<T, LatSet::d>, T>(
      Conv.getLatRhoInit(), Vector<T, LatSet::d>{}, T{});
    Lat_ = new LatMan(*Geo_, initValues, Conv);

    Vector<T, LatSet::d> uPhys(T(0));
    uPhys[0] = T(0.1);
    const Vector<T, LatSet::d> uLat = Conv.getLatticeU(uPhys);
    Lat_->template getField<VELOCITY<T, LatSet::d>>().forEach(
      lid, *Flag_, BBMovingWallFlag,
      [&](auto& field, std::size_t id) { field.SetField(id, uLat); });

    buildSets();
  }

  ~Sim() {
    delete Lat_;
    delete Flag_;
    delete Geo_;
  }
  Sim(const Sim&) = delete;
  Sim& operator=(const Sim&) = delete;

  static std::size_t index(const Vector<int, LatSet::d>& pr, int i, int j, int k) {
    std::size_t id = static_cast<std::size_t>(i) * pr[0] +
                     static_cast<std::size_t>(j) * pr[1];
    if constexpr (LatSet::d == 3)
      id += static_cast<std::size_t>(k) * pr[2];
    return id;
  }

  // Owned box of a block in its full (halo included) mesh frame.  In 2D the
  // third axis is a single layer, so it has no overlap ring of its own.
  static bool ownedCell(int i, int j, int k, int ol, int nx, int ny, int nz) {
    (void)nz;
    const bool xy = (i >= ol && i < nx - ol && j >= ol && j < ny - ol);
    if constexpr (LatSet::d == 2) {
      (void)k;
      return xy;
    } else {
      return xy && k >= ol && k < nz - ol;
    }
  }

  // distance (in cells) from the owned box boundary; 3 means "3 or more"
  static int innerDist(int i, int j, int k, int ol, int nx, int ny, int nz) {
    int d = std::min(i - ol, nx - ol - 1 - i);
    d = std::min(d, j - ol);
    d = std::min(d, ny - ol - 1 - j);
    if constexpr (LatSet::d == 3) {
      d = std::min(d, k - ol);
      d = std::min(d, nz - ol - 1 - k);
    } else {
      (void)k;
      (void)nz;
    }
    return std::min(d, 3);
  }

  // The S1 set: the owned box of every block, plus the outer shell cells that
  // are not one of this block's receive cells (neighbour-supplied cells are the
  // only ones the copy overwrites before anything reads them).
  void buildSets() {
    const auto& bls = Lat_->getBlockLats();
    s1_.assign(bls.size(), {});
    allocated = owned = receive = s1num = 0;
    for (std::size_t ib = 0; ib < bls.size(); ++ib) {
      const auto& block = bls[ib].getBlock();
      const int ol = block.getOverlap();
      const int nx = block.getNx(), ny = block.getNy(), nz = block.getNz();
      const auto& pr = block.getProjection();
      const std::size_t n = block.getN();

      std::vector<char> recv(n, 0);
      std::size_t nrecv = 0;
      for (const SharedComm& comm : block.getCommunicator().Comm.Comms) {
        std::vector<std::size_t> r;
        comm.getRecvvector(r);
        for (std::size_t id : r) {
          if (!recv[id]) {
            recv[id] = 1;
            ++nrecv;
          }
        }
      }

      std::size_t nowned = 0;
      for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
          for (int i = 0; i < nx; ++i) {
            const std::size_t id = index(pr, i, j, k);
            if (ownedCell(i, j, k, ol, nx, ny, nz)) {
              ++nowned;
              s1_[ib].push_back(id);
              continue;
            }
            if (recv[id]) continue;  // a neighbour supplies this cell
            s1_[ib].push_back(id);
          }

      allocated += n;
      owned += nowned;
      receive += nrecv;
      s1num += s1_[ib].size();
    }
  }

  // Cell dynamics over an explicit cell list, the way the first half of the
  // hidden-communication step does it (flag dispatch per cell, no per-cell
  // branch above it).
  void collideIds(bool s1Only) {
    auto& bls = Lat_->getBlockLats();
    for (std::size_t ib = 0; ib < bls.size(); ++ib) {
      CELL cell(0, bls[ib]);
      const auto& flagarr = Flag_->getBlockField(static_cast<int>(ib)).getField(0);
      if (s1Only) {
        for (std::size_t id : s1_[ib]) {
          cell.setId(id);
          NSTask::Execute(flagarr[id], cell);
        }
      } else {
        const std::size_t n = bls[ib].getN();
        for (std::size_t id = 0; id < n; ++id) {
          cell.setId(id);
          NSTask::Execute(flagarr[id], cell);
        }
      }
    }
  }

  // collide -> Stream -> copy is the solver's plain loop
  // (benchmarks/scaling/3d "full"); `streamFirst` runs the other order
  // (Stream -> collide -> copy) as a diagnostic only.
  void step(Variant v, bool streamFirst) {
    const bool s1collide = (v == Variant::S1Full || v == Variant::S1Partial);
    const bool partial = (v == Variant::S1Partial || v == Variant::FullPartial);
    auto collide = [&]() {
      if (s1collide)
        collideIds(true);
      else if (v == Variant::IdsAllFull)
        collideIds(false);  // same loop, every cell: harness self-check
      else
        Lat_->template ApplyCellDynamics<NSTask>(*Flag_);
    };
    if (streamFirst) {
      Lat_->Stream();
      collide();
    } else {
      collide();
      Lat_->Stream();
    }
    if (partial)
      Lat_->NormalCommunicate();
    else
      Lat_->NormalFullCommunicate();
  }

  int findBlock(int blockId) const {
    const auto& bls = Lat_->getBlockLats();
    for (std::size_t i = 0; i < bls.size(); ++i)
      if (bls[i].getBlock().getBlockId() == blockId) return static_cast<int>(i);
    return -1;
  }

  // sum / sum of squares / max abs of the populations of the owned cells of
  // every block; `nonfinite` counts non-finite values there.
  std::array<double, 3> ownedChecksum(std::size_t& nonfinite) const {
    std::array<double, 3> s{0.0, 0.0, 0.0};
    nonfinite = 0;
    for (const auto& bl : Lat_->getBlockLats()) {
      const auto& popf = bl.template getField<POP<T, LatSet::q>>();
      const int ol = bl.getOverlap();
      const int nx = bl.getNx(), ny = bl.getNy(), nz = bl.getNz();
      const auto& pr = bl.getBlock().getProjection();
      for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
          for (int i = 0; i < nx; ++i) {
            if (!ownedCell(i, j, k, ol, nx, ny, nz)) continue;
            const std::size_t id = index(pr, i, j, k);
            for (unsigned int d = 0; d < LatSet::q; ++d) {
              const double v = static_cast<double>(popf.getField(d)[id]);
              if (!std::isfinite(v)) ++nonfinite;
              s[0] += v;
              s[1] += v * v;
              const double a = std::fabs(v);
              if (a > s[2]) s[2] = a;
            }
          }
    }
    return s;
  }

  Diff diffOwned(const Sim& other) const {
    Diff d;
    const auto& bls = Lat_->getBlockLats();
    for (std::size_t ib = 0; ib < bls.size(); ++ib) {
      const auto& bl = bls[ib];
      const int gid = bl.getBlock().getBlockId();
      const int ob = other.findBlock(gid);
      if (ob < 0) {
        // both runs must be built from the same decomposition; comparing
        // different blocks silently would make the result meaningless
        std::fprintf(stderr, "[halo_subset] block %d missing in the other run\n", gid);
        std::exit(1);
      }
      const auto& flagarr = Flag_->getBlockField(static_cast<int>(ib)).getField(0);
      const auto& pa = bl.template getField<POP<T, LatSet::q>>();
      const auto& po =
        other.Lat_->getBlockLat(ob).template getField<POP<T, LatSet::q>>();
      const int ol = bl.getOverlap();
      const int nx = bl.getNx(), ny = bl.getNy(), nz = bl.getNz();
      const auto& pr = bl.getBlock().getProjection();
      for (int k = 0; k < nz; ++k)
        for (int j = 0; j < ny; ++j)
          for (int i = 0; i < nx; ++i) {
            if (!ownedCell(i, j, k, ol, nx, ny, nz)) continue;
            const std::size_t id = index(pr, i, j, k);
            const int dist = innerDist(i, j, k, ol, nx, ny, nz);
            for (unsigned int q = 0; q < LatSet::q; ++q) {
              const double a = static_cast<double>(pa.getField(q)[id]);
              const double b = static_cast<double>(po.getField(q)[id]);
              if (a == b) continue;
              ++d.ndiff;
              ++d.byDist[dist];
              if (flagarr[id] != AABBFlag) ++d.nwall;
              if (!std::isfinite(a) || !std::isfinite(b)) ++d.nnan;
              const double ad = std::fabs(a - b);
              if (ad > d.maxabs) {
                d.maxabs = ad;
                d.maxBlockId = gid;
                d.maxQ = static_cast<int>(q);
                d.maxI = i;
                d.maxJ = j;
                d.maxK = k;
                d.maxA = a;
                d.maxB = b;
              }
              const double den = std::max(std::fabs(a), std::fabs(b));
              if (den > 0.0) {
                const double r = ad / den;
                if (r > d.maxrel) d.maxrel = r;
              }
              if (!d.has) {
                d.has = true;
                d.blockId = gid;
                d.q = static_cast<int>(q);
                d.flag = static_cast<int>(flagarr[id]);
                d.i = i;
                d.j = j;
                d.k = k;
                d.a = a;
                d.b = b;
              }
            }
          }
    }
    return d;
  }
};

// which step a comparison first went red
template <typename LatSet>
struct First {
  int exact = -1;
  typename Sim<LatSet>::Diff d;
  int checksum = -1;
};

template <typename LatSet, typename Helper>
static void runWithHelper(Helper& H, const AABB<T, LatSet::d>& cavity,
                          const AABB<T, LatSet::d>& lid, int bx, int by, int bz,
                          int charLen, const char* dimName, const char* latName,
                          bool strict) {
  Sim<LatSet> s1(H, cavity, lid, charLen);
  Sim<LatSet> s2(H, cavity, lid, charLen);
  Sim<LatSet> s3(H, cavity, lid, charLen);
  Sim<LatSet> s4(H, cavity, lid, charLen);
  Sim<LatSet> s5(H, cavity, lid, charLen);
  // diagnostic group: the other loop order (Stream -> collide -> copy)
  Sim<LatSet> s6(H, cavity, lid, charLen);
  Sim<LatSet> s7(H, cavity, lid, charLen);
  Sim<LatSet> s8(H, cavity, lid, charLen);
  Sim<LatSet> s9(H, cavity, lid, charLen);

  struct Slot {
    Sim<LatSet>* sim;
    Variant v;
    bool streamFirst;
  };
  Slot slots[9] = {{&s1, Variant::FullFull, false},
                   {&s2, Variant::S1Full, false},
                   {&s3, Variant::S1Partial, false},
                   {&s4, Variant::FullPartial, false},
                   {&s5, Variant::IdsAllFull, false},
                   {&s6, Variant::FullFull, true},
                   {&s7, Variant::S1Full, true},
                   {&s8, Variant::S1Partial, true},
                   {&s9, Variant::FullPartial, true}};
  const Variant vars[5] = {Variant::FullFull, Variant::S1Full, Variant::S1Partial,
                           Variant::FullPartial, Variant::IdsAllFull};

  IF_MPI_RANK(0) {
    std::printf(
      "\n=== halo_subset %s %s N=%d blocks=%dx%dx%d steps=%d ranks=%d\n",
      dimName, latName, charLen, bx, by, bz, kSteps, mpi().getSize());
    std::printf(
      "    blocks=%zu allocated=%zu owned=%zu receive=%zu (%.1f%% of allocated) "
      "s1=%zu (%.1f%% of allocated)\n",
      s1.Lat_->getBlockLats().size(), s1.allocated, s1.owned, s1.receive,
      100.0 * double(s1.receive) / double(s1.allocated), s1.s1num,
      100.0 * double(s1.s1num) / double(s1.allocated));
  }

  // structural guard: the experiment must actually skip something
  CHECK(s1.receive > 0);
  CHECK(s1.s1num < s1.allocated);
  CHECK(s1.owned > 0);

  First<LatSet> f21, f32, f31, f41, f34, f51, f76, f87, f98;
  std::array<double, 3> cs[9] = {};
  std::size_t nf[9] = {0, 0, 0, 0, 0, 0, 0, 0, 0};

  auto firstDiff = [](First<LatSet>& f, const Sim<LatSet>& a, const Sim<LatSet>& b,
                      int st) {
    if (f.exact >= 0) return;
    const auto d = a.diffOwned(b);
    if (d.ndiff == 0) return;
    f.exact = st;
    f.d = d;
  };

  for (int st = 1; st <= kSteps; ++st) {
    for (int v = 0; v < 9; ++v) slots[v].sim->step(slots[v].v, slots[v].streamFirst);

    firstDiff(f21, s2, s1, st);  // (2) vs (1)
    firstDiff(f32, s3, s2, st);  // (3) vs (2)
    firstDiff(f31, s3, s1, st);  // (3) vs (1)
    firstDiff(f41, s4, s1, st);  // (4) vs (1), control
    firstDiff(f34, s3, s4, st);  // (3) vs (4), S1 alone on the partial copy
    firstDiff(f51, s5, s1, st);  // (5) vs (1), harness self-check
    firstDiff(f76, s7, s6, st);  // diagnostic order: (2) vs (1)
    firstDiff(f87, s8, s7, st);  // diagnostic order: (3) vs (2)
    firstDiff(f98, s8, s9, st);  // diagnostic order: (3) vs (4)

    for (int v = 0; v < 9; ++v) cs[v] = slots[v].sim->ownedChecksum(nf[v]);
    auto firstSum = [&](First<LatSet>& f, int a, int b, int st) {
      if (f.checksum >= 0) return;
      if (cs[a][0] != cs[b][0] || cs[a][1] != cs[b][1] || cs[a][2] != cs[b][2])
        f.checksum = st;
    };
    firstSum(f21, 1, 0, st);
    firstSum(f32, 2, 1, st);
    firstSum(f31, 2, 0, st);
    firstSum(f41, 3, 0, st);
    firstSum(f34, 2, 3, st);
    firstSum(f51, 4, 0, st);
    firstSum(f76, 6, 5, st);
    firstSum(f87, 7, 6, st);
    firstSum(f98, 7, 8, st);
  }

  IF_MPI_RANK(0) {
    std::printf("    -- order collide -> Stream -> copy (the solver's plain loop)\n");
    for (int v = 0; v < 5; ++v) {
      std::printf("    %s sum=%.17g sumsq=%.17g maxabs=%.17g nonfinite=%zu\n",
                  variantName(vars[v]), cs[v][0], cs[v][1], cs[v][2], nf[v]);
    }
    auto report = [&](const char* label, const First<LatSet>& f) {
      if (f.exact < 0) {
        std::printf(
          "    %-30s bit-identical over %d steps (0 differing populations, "
          "checksum identical)\n",
          label, kSteps);
        return;
      }
      std::printf(
        "    %-30s FIRST DIFF step %d (checksum step %d): ndiff=%zu "
        "[cells: dist0=%zu dist1=%zu dist2=%zu dist>=3=%zu] non-bulk=%zu "
        "nonfinite=%zu maxabs=%.17g maxrel=%.3e\n",
        label, f.exact, f.checksum, f.d.ndiff, f.d.byDist[0], f.d.byDist[1],
        f.d.byDist[2], f.d.byDist[3], f.d.nwall, f.d.nnan, f.d.maxabs, f.d.maxrel);
      std::printf(
        "    %-30s first: block=%d (i=%d,j=%d,k=%d) flag=%d pop=%d %.17g vs "
        "%.17g | max: block=%d (i=%d,j=%d,k=%d) pop=%d %.17g vs %.17g\n",
        "", f.d.blockId, f.d.i, f.d.j, f.d.k, f.d.flag, f.d.q, f.d.a, f.d.b,
        f.d.maxBlockId, f.d.maxI, f.d.maxJ, f.d.maxK, f.d.maxQ, f.d.maxA,
        f.d.maxB);
    };
    report("(2) vs (1)", f21);
    report("(3) vs (2)  [S0.5]", f32);
    report("(4) vs (1)  [control]", f41);
    report("(3) vs (4)  [S1 on partial]", f34);
    report("(3) vs (1)", f31);
    report("(5) vs (1)  [self-check]", f51);

    std::printf("    -- order Stream -> collide -> copy (diagnostic only)\n");
    for (int v = 5; v < 9; ++v) {
      std::printf("    %s sum=%.17g sumsq=%.17g maxabs=%.17g nonfinite=%zu\n",
                  variantName(slots[v].v), cs[v][0], cs[v][1], cs[v][2], nf[v]);
    }
    report("(2b) vs (1b)", f76);
    report("(3b) vs (2b)", f87);
    report("(3b) vs (4b)  [S1 on partial]", f98);
  }

  // Harness self-check: colliding every cell through the explicit cell-list
  // loop must reproduce ApplyCellDynamics exactly, otherwise a (2) vs (1)
  // difference cannot be attributed to the skipped cells.
  CHECK(f51.exact < 0);
  // S0.5: skipping the receive cells' collision must be unobservable, and the
  // outward subset must then reproduce the full copy bit for bit.  Measured
  // negative; report by default, gate under --strict (see the file header).
  const bool closed = (f21.exact < 0) && (f32.exact < 0);
  ++flbtest::checks();
  if (!closed) {
    if (strict) {
      ++flbtest::failures();
      std::cerr << "STRICT: the outward subset is not closed (" << dimName << ")"
                << std::endl;
    } else {
      IF_MPI_RANK(0) {
        std::printf(
          "    KNOWN ISSUE: S1/S2 are numerical changes here (run with --strict "
          "to gate a future fix)\n");
      }
    }
  }

  IF_MPI_RANK(0) {
    std::printf("    S0.5 %s: %s\n", dimName,
                closed ? "outward subset CLOSED (S2 precondition holds)"
                       : "outward subset NOT closed (S2 is dead on this case)");
  }
}

template <typename LatSet>
static void runCase(int N, int bx, int by, int bz, const char* dimName,
                    const char* latName, bool strict) {
  Vector<T, LatSet::d> lo = Vector<T, LatSet::d>(T(0));
  Vector<T, LatSet::d> hi = Vector<T, LatSet::d>(T(N));
  const AABB<T, LatSet::d> cavity(lo, hi);
  Vector<T, LatSet::d> lidLo = Vector<T, LatSet::d>(T(1));
  Vector<T, LatSet::d> lidHi = Vector<T, LatSet::d>(T(N - 1));
  lidLo[LatSet::d - 1] = T(N - 1);
  lidHi[LatSet::d - 1] = T(N);
  const AABB<T, LatSet::d> lid(lidLo, lidHi);

  if constexpr (LatSet::d == 2) {
    (void)bz;
    BlockGeometryHelper2D<T> H(N, N, cavity, T(1), 20);
    H.CreateBlocks(bx, by);
    H.LoadBalancing(mpi().getSize());
    runWithHelper<LatSet>(H, cavity, lid, bx, by, 1, N, dimName, latName, strict);
  } else {
    BlockGeometryHelper3D<T> H(N, N, N, cavity, T(1), 20);
    H.CreateBlocks(bx, by, bz);
    H.LoadBalancing(mpi().getSize());
    runWithHelper<LatSet>(H, cavity, lid, bx, by, bz, N, dimName, latName, strict);
  }
}

int main(int argc, char* argv[]) {
  mpi().init(&argc, &argv);
  bool strict = false;
  for (int i = 1; i < argc; ++i)
    if (std::strcmp(argv[i], "--strict") == 0) strict = true;

  // 3D is the case the plan needs (the 19-direction set has face/edge/corner
  // links, the 2D 9-direction one only face/corner).
  runCase<D3Q19<T>>(32, 2, 2, 2, "3D", "D3Q19", strict);
  // 2D: the configuration where the partial copy is recorded as consistent.
  runCase<D2Q9<T>>(64, 2, 2, 0, "2D", "D2Q9", strict);

  return flbtest::summary("benchmarks/halo_subset");
}
