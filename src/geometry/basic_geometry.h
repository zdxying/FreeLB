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

// basic_geometry.h

#pragma once

// used in isOverlapped() 
#include <limits>

#include <vector>
// uint8_t size_t
#include <cstdint>
// pow()
// #include <cmath>
// std::max(), std::min()
#include <algorithm>

#include "data_struct/Vector.h"
// NbrDirection: geometry-level concept, kept in a leaf header
#include "utils/nbr_direction.h"

// axis-aligned bounding box (AABB) class
// all the voxels in the computational domain are inside the AABB
template <typename T, unsigned int D>
class AABB {
 protected:
  // max and min point of AABB
  Vector<T, D> _min;
  Vector<T, D> _max;
  // extension of AABB
  Vector<T, D> _extension;
  // center of AABB
  Vector<T, D> _center;

 public:
  // get
  const Vector<T, D>& getMin() const { return _min; }
  const Vector<T, D>& getMax() const { return _max; }
  const Vector<T, D>& getExtension() const { return _extension; }
  const Vector<T, D>& getCenter() const { return _center; }
  //
  AABB(const Vector<T, D>& min, const Vector<T, D>& max)
      : _min(min), _max(max), _extension(max - min), _center((_min + _max) / T(2)) {check();}
  AABB(const Vector<T, D>& centre, T extension0, T extension1, T extension2 = T(0))
      : _center(centre) {
    if constexpr (D == 2) {
      _extension = Vector<T, 2>{extension0, extension1};
      _min = _center - _extension / T(2);
      _max = _center + _extension / T(2);
    } else {
      _extension = Vector<T, 3>{extension0, extension1, extension2};
      _min = _center - _extension / T(2);
      _max = _center + _extension / T(2);
    }
    check();
  }
  AABB(const AABB<T, D>& aabb)
      : _min(aabb.getMin()), _max(aabb.getMax()), _extension(aabb.getExtension()),
        _center(aabb.getCenter()) {}
  AABB() : _min(T(0)), _max(T(0)), _extension(T(0)), _center(T(0)) {}

  // check if a point Vector<S, D> is inside the AABB, with additional template parameter
  // S
  template <typename S>
  bool IsInside(const Vector<S, D>& pt) const;
  // check if a point Vector<T, D> is inside the AABB
  virtual bool isInside(const Vector<T, D>& pt) const;
  // get extended AABB
  AABB<T, D> getExtended(T extension = T(1)) const;
  AABB<T, D> getExtended(const Vector<T, D>& extension) const;
  // get Resized AABB
  AABB<T, D> getResized(T factor) const;
  // get overlapped local cell index
  // designed to call on AABB<int, D>
  // AABBa.getOverlappedCellIdx(AABBb, cellIdx) will add a's local cell index to cellIdx
  // legacy function, use getCellIdx instead
  void getOverlappedCellIdx(const AABB<int, D>& aabb, std::vector<int>& cellIdx) const;
  // get local index of a point in the block without checking if is inside
  // call on AABB<int, D>
  std::size_t getLocIdx(const Vector<int, D>& pt) const;
  // get overlapped global cell index
  // designed to call on AABB<int, D>,
  // 2 AABBs is supposed to be described in the same coordinate system
  // legacy function, use getCellIdx instead
  void getOverlappedCellIdx(const AABB<int, D>& aabb, std::vector<int>& cellIdx,
                            const Vector<int, D>& shift) const;
  // get local index of a point in the block without checking if is inside
  // call on AABB<int, D>
  std::size_t getLocIdx(const Vector<int, D>& pt, const Vector<int, D>& shift) const;

  // called on AABB<int, D>
  void divide(int Nx, int Ny, std::vector<AABB<int, 2>>& subAABBs) const;
  void divide(int Nx, int Ny, int Nz, std::vector<AABB<int, 3>>& subAABBs) const;

 private:
  // check min and max
  void check();
};

// get intersection of 2 AABBs without checking if is intersected
template <typename T, unsigned int D>
AABB<T, D> getIntersection(const AABB<T, D>& aabb0, const AABB<T, D>& aabb1) {
  if constexpr (D == 2) {
    Vector<T, 2> min{std::max(aabb0.getMin()[0], aabb1.getMin()[0]),
                     std::max(aabb0.getMin()[1], aabb1.getMin()[1])};
    Vector<T, 2> max{std::min(aabb0.getMax()[0], aabb1.getMax()[0]),
                     std::min(aabb0.getMax()[1], aabb1.getMax()[1])};
    return AABB<T, 2>{min, max};
  } else if constexpr (D == 3) {
    Vector<T, 3> min{std::max(aabb0.getMin()[0], aabb1.getMin()[0]),
                     std::max(aabb0.getMin()[1], aabb1.getMin()[1]),
                     std::max(aabb0.getMin()[2], aabb1.getMin()[2])};
    Vector<T, 3> max{std::min(aabb0.getMax()[0], aabb1.getMax()[0]),
                     std::min(aabb0.getMax()[1], aabb1.getMax()[1]),
                     std::min(aabb0.getMax()[2], aabb1.getMax()[2])};
    return AABB<T, 3>{min, max};
  }
}

// check if 2 AABBs are connected(including sharing a common point or edge or face)
// if overlapped, also return true  
template <typename T, unsigned int D>
bool isAdjacent(const AABB<T, D>& aabb0, const AABB<T, D>& aabb1) {
  constexpr T eps = std::numeric_limits<T>::epsilon();
  if constexpr (D == 2) {
    Vector<T, 2> min{std::max(aabb0.getMin()[0], aabb1.getMin()[0]),
                     std::max(aabb0.getMin()[1], aabb1.getMin()[1])};
    Vector<T, 2> max{std::min(aabb0.getMax()[0], aabb1.getMax()[0]),
                     std::min(aabb0.getMax()[1], aabb1.getMax()[1])};
    // check
    for (unsigned int i = 0; i < D; i++) {
      if (min[i] > max[i] + eps) return false;
    }
    return true;

  } else if constexpr (D == 3) {
    Vector<T, 3> min{std::max(aabb0.getMin()[0], aabb1.getMin()[0]),
                     std::max(aabb0.getMin()[1], aabb1.getMin()[1]),
                     std::max(aabb0.getMin()[2], aabb1.getMin()[2])};
    Vector<T, 3> max{std::min(aabb0.getMax()[0], aabb1.getMax()[0]),
                     std::min(aabb0.getMax()[1], aabb1.getMax()[1]),
                     std::min(aabb0.getMax()[2], aabb1.getMax()[2])};
    // check
    for (unsigned int i = 0; i < D; i++) {
      if (min[i] > max[i] + eps) return false;
    }
    return true;

  }
}

// contiguous blocks(share a common edge or face) are NOT overlapped
template <typename T, typename U, unsigned int D>
bool isOverlapped(const AABB<T, D>& aabb0, const AABB<U, D>& aabb1) {
  static_assert(D == 2 || D == 3, "Error: Dimension is not supported!");
  // prevent blocks sharing the same edge or face from being considered as overlapped
  constexpr T eps = std::numeric_limits<T>::epsilon(); // * 1000;
  if constexpr (D == 2) {
    return ((aabb0.getMin()[0] + eps) < aabb1.getMax()[0] &&
            (aabb0.getMin()[1] + eps) < aabb1.getMax()[1] &&
            (aabb1.getMin()[0] + eps) < aabb0.getMax()[0] &&
            (aabb1.getMin()[1] + eps) < aabb0.getMax()[1]);
  } else if constexpr (D == 3) {
    return ((aabb0.getMin()[0] + eps) < aabb1.getMax()[0] &&
            (aabb0.getMin()[1] + eps) < aabb1.getMax()[1] &&
            (aabb0.getMin()[2] + eps) < aabb1.getMax()[2] &&
            (aabb1.getMin()[0] + eps) < aabb0.getMax()[0] &&
            (aabb1.getMin()[1] + eps) < aabb0.getMax()[1] &&
            (aabb1.getMin()[2] + eps) < aabb0.getMax()[2]);
  }
}

// check if AABB a is inside AABB b, if a == b, return true
template <typename T, unsigned int D>
bool isInside(const AABB<T, D>& a, const AABB<T, D>& b) {
  constexpr T eps = std::numeric_limits<T>::epsilon();
  for (unsigned int i = 0; i < D; i++) {
    if (a.getMin()[i] < b.getMin()[i] - eps || a.getMax()[i] > b.getMax()[i] + eps) {
      return false;
    }
  }
  return true;
}


/*
geometry of a block structure
public AABB<T, D>: position of the block
  _min{x, y, z} _max{_min + voxsize*{Nx-1, Ny-1, Nz-1}}
AABB<int, D> IndexBlock: global index block
  _min{i, j, k} _max{i + Nx - 1, j + Ny - 1, k + Nz - 1}
Vector<int, D> Mesh: Mesh parameter of the block
  {Nx, Ny, Nz}
Projection: {1, Nx} or {1, Nx, Nx*Ny}
int N: N = Nx * Ny * Nz
T VoxelSize: voxel size
Vector<T, D> MinCenter: min cell center
  _min + Vector<T, D>{T(0.5) * voxsize}
int BlockId: block id
*/
template <typename T, unsigned int D>
class BasicBlock : public AABB<T, D> {
 protected:
  // _min{minx, miny, minz}
  // _max{minx + Nx - 1, miny + Ny - 1, minz + Nz - 1}
  // (IndexBlock.getExtension()+1) * VoxelSize = _extension
  AABB<int, D> IndexBlock;
  // Mesh{Nx, Ny, Nz}
  Vector<int, D> Mesh;
  // N = Nx * Ny * Nz
  std::size_t N;
  // Projection: {1, Nx} or {1, Nx, Nx*Ny}
  Vector<int, D> Projection;
  // voxel size
  T VoxelSize;
  // min cell center
  Vector<T, D> MinCenter;
  // for block structure
  int BlockId;
  // ref level
  std::uint8_t _level;

 public:
  BasicBlock() = default;
  BasicBlock(T voxsize, const AABB<T, D>& aabb, const AABB<int, D>& idxblock,
             int blockid = -1)
      : AABB<T, D>(aabb), IndexBlock(idxblock), Mesh(idxblock.getExtension() + Vector<int, D>{1}), 
        VoxelSize(voxsize), MinCenter(aabb.getMin() + Vector<T, D>{T(0.5) * voxsize}), 
         BlockId(blockid), _level(std::uint8_t{}) {
    if constexpr (D == 2) {
      N = Mesh[0] * Mesh[1];
      Projection = Vector<int, 2>{1, Mesh[0]};
    } else if constexpr (D == 3) {
      N = Mesh[0] * Mesh[1] * Mesh[2];
      Projection = Vector<int, 3>{1, Mesh[0], Mesh[0] * Mesh[1]};
    }
  }
  // for refined block, voxelsize should satisfy: newvoxsize = parent_voxsize / 2;
  // indexblock is the GLOBAL index block
  BasicBlock(std::uint8_t level, T newvoxsize, int blockid, const AABB<T, D>& aabb,
             const AABB<int, D>& idxblock, const Vector<int, D>& mesh)
      : AABB<T, D>(aabb), IndexBlock(idxblock), Mesh(mesh), VoxelSize(newvoxsize), 
      MinCenter(aabb.getMin() + Vector<T, D>{T(0.5) * newvoxsize}),
      BlockId(blockid), _level(level) {
    if constexpr (D == 2) {
      N = Mesh[0] * Mesh[1];
      Projection = Vector<int, 2>{1, Mesh[0]};
    } else if constexpr (D == 3) {
      N = Mesh[0] * Mesh[1] * Mesh[2];
      Projection = Vector<int, 3>{1, Mesh[0], Mesh[0] * Mesh[1]};
    }
  }
  // get
  const AABB<int, D>& getIdxBlock() const { return IndexBlock; }
  const AABB<T, D>& getAABB() const { return *this; }
  const Vector<int, D>& getProjection() const { return Projection; }
  const Vector<int, D>& getMesh() const { return Mesh; }
  Vector<int, D>* getMeshPtr() { return &Mesh; }
  const Vector<T, D>& getMinCenter() const { return MinCenter; }

  int getNx() const { return Mesh[0]; }
  int getNy() const { return Mesh[1]; }
  int getNz() const {
    if constexpr (D == 3) return Mesh[2];
    else if constexpr (D == 2) return 1;
  }
  // return total number of cells in the block
  std::size_t getN() const { return N; }

  std::uint8_t getLevel() const { return _level; }
  T getVoxelSize() const { return VoxelSize; }
  int getBlockId() const { return BlockId; }
  void setBlockId(int id) { BlockId = id; }

  // getExtBlock(Vector<int, D>{ext})
  BasicBlock<T, D> getExtBlock(int ext = 1) const;
  // get the extended block, similar to getExtended in AABB
  BasicBlock<T, D> getExtBlock(const Vector<int, D>& extension) const;
  // suggested to call on base block to get refined base block, deltalevel>0
  BasicBlock<T, D> getRefinedBlock(std::uint8_t deltalevel = std::uint8_t(1)) const;
  void refine(std::uint8_t deltalevel = std::uint8_t(1));
  // suggested to call on base block to get coarsened base block, _deltalevel>0
  BasicBlock<T, D> getCoasenedBlock(std::uint8_t _deltalevel = std::uint8_t(1)) const;
  void coarsen(std::uint8_t _deltalevel = std::uint8_t(1));

  // resize the block, by FACE moving along its normal direction
  // deltaX is the number of layers of cells to be added(+) or removed(-) from the block
  // fromDir is the FACE direction of the block to be resized, so ONLY 1 direction is allowed
  // the FACE will be moved along the direction of fromDir by deltaX layers
  void resize(int deltaX, NbrDirection fromDir);

  // get cell center
  inline Vector<T, D> getVoxel(const Vector<int, D>& locidx) const {
    return MinCenter + (locidx * VoxelSize);
  }
  // get LOCAL index of a point in the block, pos is the Global position
  std::size_t getIndex_t(const Vector<T, D>& pos) const;
  // get LOCAL index of a point in the block, locidx is the LOCAL IDX position
  std::size_t getIndex(const Vector<int, D>& locidx) const;
  // get location index of a point in the block, id is the LOCAL index
  void getLoc(std::size_t id, Vector<int, D>& locidx) const;
  Vector<int, D> getLoc(std::size_t id) const;
  Vector<int, D> getLoc(const Vector<T, D>& pos) const;
  // get real position in the block
  void getLoc_t(std::size_t id, Vector<T, D>& pos) const;
  Vector<T, D> getLoc_t(std::size_t id) const;
  Vector<T, D> getLoc_t(Vector<int, D>& locidx) const;

  // get min and max LOCAL index(within the current BasicBlock) of a given AABB
  void getLocIdxRange(const AABB<T, D>& AABBs, Vector<int, D>& idx_min,
                      Vector<int, D>& idx_max) const;

  // lambda functions take LOCAL index: func(std::size_t idx)
  template <typename Func>
  void forEach(const Func& func);

  template <typename Func>
  void forEach(const AABB<T, D>& AABBs, const Func& func);

  // lambda functions take LOCAL index, for cells with specific flag
  template <typename ArrayType, typename Func>
  void forEach(const AABB<T, D>& AABBs, const ArrayType& flag, std::uint8_t fromflag,
               const Func& func);

  template <typename ArrayType, typename Func>
  void forEach(const ArrayType& flag, std::uint8_t fromflag, const Func& func);

  // Cell indices of the intersection of two AABBs, counted in this block;
  // cellIdx is cleared first (call on an extended BasicBlock).
  void getCellIdx(const AABB<T, D>& base, const AABB<T, D>& AABBs,
                  std::vector<std::size_t>& cellIdx) const;

  // Cells inside both AABBs are added to cellIdx.
  void getCellIdx(const AABB<T, D>& AABBs, std::vector<std::size_t>& cellIdx) const;

  // Remove corner cells from the getCellIdx() result and collect them in ExIdx.
  bool ExcludeCornerIdx(std::vector<std::size_t>& Idx,
                       std::vector<std::size_t>& ExIdx) const;
  // Same, removing corner cells from both Idxbase and Idxnbr.
  bool ExcludeCornerIdx(std::vector<std::size_t>& Idxbase,
                       std::vector<std::size_t>& Idxnbr,
                       std::vector<std::size_t>& ExIdxbase,
                       std::vector<std::size_t>& ExIdxnbr) const;

  // use the result of getCellIdx(), but will exclude edge(3d) cells
  bool ExcludeEdgeIdx(std::vector<std::size_t>& Idxbase,
                      std::vector<std::size_t>& Idxnbr, 
                      std::vector<std::vector<std::size_t>>& ExIdxbase, 
                      std::vector<std::vector<std::size_t>>& ExIdxnbr) const;
                      
  // use the result of getCellIdx(), but will exclude inner cells
  // remain only edge|corner(2d)/ face|edge|corner(3d) cells
  bool ExcludeInnerIdx(std::vector<std::size_t>& Idxbase,
                      std::vector<std::size_t>& Idxnbr,
                      std::vector<std::size_t>& ExIdxbase,
                       std::vector<std::size_t>& ExIdxnbr) const; 
  
  // get corner index of the block, sorted by order(x->y->z, smallest->largest)
  // 4 for 2D, 8 for 3D
  void getCornerIdx(std::vector<std::size_t>& cornerIdx) const;
  // get edge index of the block, sorted by order(smallest->largest)
  // the edge should be marked by a direction vector pointing from the center to the edge of the block
  // 4 for 2D, 12 for 3D
  void getEdgeIdx(std::vector<std::size_t>& edgeIdx, const Vector<int, D>& dir) const;
  // get face index of the block, sorted by order(x->y->z, smallest->largest)
  // the face should be marked by a direction vector pointing from the center to the face of the block
  // 0 for 2D, 6 for 3D
  void getFaceIdx(std::vector<std::size_t>& faceIdx, const Vector<int, D>& dir) const;

  // find which corner the point is in, return -1 if not on corner
  int whichCorner(const Vector<int, D>& pt) const;
  int whichCorner(std::size_t idx) const;
  // find which edge the point is in, return -1 if not on edge
  int whichEdge(const Vector<int, D>& pt) const;
  int whichEdge(std::size_t idx) const;
  // find which face the point is in, return -1 if not on face
  int whichFace(const Vector<int, D>& pt) const;
  int whichFace(std::size_t idx) const;
  int whichFace(const BasicBlock<T, D>& nbr) const;
  
  // get the AABB of the face of the block
  AABB<T, 3> getFace(NbrDirection face) const;

  // find which nbr type the nblock is to the current block
  // input nbr block should be baseblock WITHOUT any extension
  // 1. corner 2. edge 3. face 0. NOT nbr
  int whichNbrType(const BasicBlock<T, D>& nbr) const;

  // get indices of refined cells based on the current cell index
  // delta level should be 1
  void getRefinedCellIdx(std::size_t idx, std::vector<std::size_t>& refinedIdx) const;
};

namespace flbgeo {

// Recursive coordinate bisection of existing blocks: split along the longest
// center-coordinate extent at the cell-count median and recurse with half the
// ranks per side.  Blocks keep their ids; the spatial grouping balances the cut
// surface across ranks.
template <typename T, unsigned int D>
void rcbAssignBlocks(const std::vector<BasicBlock<T, D>>& blocks, int processNum,
                     std::vector<std::vector<int>>& blockIndex) {
  blockIndex.clear();
  if (processNum <= 0 || blocks.empty()) return;
  blockIndex.resize(static_cast<std::size_t>(processNum));
  std::vector<int> ids;
  ids.reserve(blocks.size());
  for (const BasicBlock<T, D>& block : blocks) ids.push_back(block.getBlockId());

  auto weightOf = [&](int id) {
    return blocks[static_cast<std::size_t>(id)].getN();
  };
  auto centerOf = [&](int id) -> Vector<T, D> {
    return blocks[static_cast<std::size_t>(id)].getCenter();
  };

  auto assign = [&](auto&& self, std::vector<int>& subset, int r0, int r1) -> void {
    if (subset.empty() || r0 >= r1) return;
    const int ranks = r1 - r0;
    if (ranks == 1 || subset.size() == 1) {
      for (int id : subset) blockIndex[static_cast<std::size_t>(r0)].push_back(id);
      return;
    }
    std::size_t total = 0;
    Vector<T, D> lo = centerOf(subset[0]);
    Vector<T, D> hi = lo;
    for (int id : subset) {
      total += weightOf(id);
      const Vector<T, D> c = centerOf(id);
      for (unsigned int d = 0; d < D; ++d) {
        if (c[d] < lo[d]) lo[d] = c[d];
        if (c[d] > hi[d]) hi[d] = c[d];
      }
    }
    int axis = 0;
    T extent = hi[0] - lo[0];
    for (unsigned int d = 1; d < D; ++d) {
      const T e = hi[d] - lo[d];
      if (e > extent) {
        extent = e;
        axis = d;
      }
    }
    std::sort(subset.begin(), subset.end(), [&](int a, int b) {
      const Vector<T, D> ca = centerOf(a);
      const Vector<T, D> cb = centerOf(b);
      if (ca[axis] != cb[axis]) return ca[axis] < cb[axis];
      for (unsigned int d = 0; d < D; ++d) {
        if (d == static_cast<unsigned int>(axis)) continue;
        if (ca[d] != cb[d]) return ca[d] < cb[d];
      }
      return a < b;
    });
    const int leftRanks = ranks / 2;
    const int rightRanks = ranks - leftRanks;
    std::size_t prefix = 0;
    std::size_t split = 1;
    double bestDiff = std::numeric_limits<double>::max();
    for (std::size_t i = 1; i < subset.size(); ++i) {
      prefix += weightOf(subset[i - 1]);
      const double lhs = static_cast<double>(prefix) * rightRanks;
      const double rhs = static_cast<double>(total - prefix) * leftRanks;
      const double diff = lhs > rhs ? lhs - rhs : rhs - lhs;
      if (diff < bestDiff) {
        bestDiff = diff;
        split = i;
      }
    }
    std::vector<int> left(subset.begin(), subset.begin() + static_cast<std::ptrdiff_t>(split));
    std::vector<int> right(subset.begin() + static_cast<std::ptrdiff_t>(split), subset.end());
    self(self, left, r0, r0 + leftRanks);
    self(self, right, r0 + leftRanks, r1);
  };
  assign(assign, ids, 0, processNum);
}

}  // namespace flbgeo



#include "geometry/block_divide.h"


// calculate the Standard Deviation of the number of points in each block
template <typename T, unsigned int D>
T ComputeBlockNStdDev(const std::vector<BasicBlock<T, D>> &Blocks) {
  // an empty block set has no deviation; returning 0 avoids a 0/0 -> NaN that
  // would otherwise be printed by PrintInfo for block sets built without
  // _BasicBlocks (e.g. the BlockReader construction path)
  if (Blocks.empty()) return T{};
  T mean{};
  for (const BasicBlock<T, D> &block : Blocks) {
    mean += block.getN();
  }
  mean /= Blocks.size();
  T stdDev{};
  for (const BasicBlock<T, D> &block : Blocks) {
    stdDev += std::pow((static_cast<T>(block.getN()) / mean - T(1)), 2);
  }
  stdDev = std::sqrt(stdDev / Blocks.size());
  return stdDev;
}

// only 1 layer of overlapped cells will be considered
template <typename T>
std::size_t ComputeOverlappedCellNum(const std::vector<BasicBlock<T, 3>> &Blocks) {
  std::size_t sum{};

  for (std::size_t iblock = 0; iblock < Blocks.size(); ++iblock) {
    const BasicBlock<T, 3> &block = Blocks[iblock];

    for (std::size_t jblock = 0; jblock < Blocks.size(); ++jblock) {
      if (iblock == jblock) continue;

      const BasicBlock<T, 3> &nblock = Blocks[jblock];
      if (block.whichNbrType(nblock) == 3) {
        // has face neighbor
        // get intersection
        const AABB<T, 3> intsec = getIntersection(block, nblock);
        // get extension
        Vector<int, 3> ext{};
        for (unsigned int i = 0; i < 3; ++i) {
          ext[i] = int(std::round(intsec.getExtension()[i] / block.getVoxelSize()));
        }
        // calculate the number of overlapped cells
        if (ext[0] == 0) {
          sum += ext[1] * ext[2];
        } else if (ext[1] == 0) {
          sum += ext[0] * ext[2];
        } else if (ext[2] == 0) {
          sum += ext[0] * ext[1];
        }
      }
    }
  }

  return sum;
}

using CellTagType = std::uint8_t;
enum BlockCellTag : CellTagType { none = 1, refine = 2, coarsen = 4, inside = 8 };


template <typename T, unsigned int D>
class BlockGeometryHelperBase : public BasicBlock<T, D> {
  protected:
  // base block
  BasicBlock<T, D> _BaseBlock;

  // rectanglar blocks
  std::vector<BasicBlock<T, D>> _BasicBlocks0;
  // store old geometry info for data transfer, blockcomms are not needed here
  // simply store basicblocks is ok since block could be constructed from basicblock
  std::vector<BasicBlock<T, D>> _BasicBlocks1;
  // exchange flag for _BasicBlocks0 and _BasicBlocks1
  bool _Exchanged;

  // for mpi
  std::vector<std::vector<int>> _BlockIndex0;
  std::vector<std::vector<int>> _BlockIndex1;
  std::vector<std::vector<BasicBlock<T, D>*>> _BlockIndexPtr0;
  std::vector<std::vector<BasicBlock<T, D>*>> _BlockIndexPtr1;
  bool _IndexExchanged;


  std::size_t getTotalBaseCellNum() {
    std::size_t sum = 0;
    for (BasicBlock<T, D>& block : getAllBasicBlocks()) {
      sum += block.getN();
    }
    return sum;
  }

  // get all new basic blocks
  std::vector<BasicBlock<T, D>>& getAllBasicBlocks() {
    if (_Exchanged)
      return _BasicBlocks1;
    else
      return _BasicBlocks0;
  }
  BasicBlock<T, D>& getAllBasicBlock(std::size_t id) { return getAllBasicBlocks()[id]; }
  const BasicBlock<T, D>& getAllBasicBlock(std::size_t id) const {
    return getAllBasicBlocks()[id];
  }
  // get all old basic blocks
  std::vector<BasicBlock<T, D>>& getAllOldBasicBlocks() {
    if (_Exchanged)
      return _BasicBlocks0;
    else
      return _BasicBlocks1;
  }
  BasicBlock<T, D>& getAllOldBasicBlock(std::size_t id) { return getAllOldBasicBlocks()[id]; }
  const BasicBlock<T, D>& getAllOldBasicBlock(std::size_t id) const {
    return getAllOldBasicBlocks()[id];
  }

  std::vector<std::vector<int>>& getAllBlockIndices() {
    if (_IndexExchanged)
      return _BlockIndex1;
    else
      return _BlockIndex0;
  }
  std::vector<std::vector<int>>& getAllOldBlockIndices() {
    if (_IndexExchanged)
      return _BlockIndex0;
    else
      return _BlockIndex1;
  }


  std::vector<std::vector<BasicBlock<T, D>*>>& getAllBlockIndexPtrs() {
    if (_IndexExchanged)
      return _BlockIndexPtr1;
    else
      return _BlockIndexPtr0;
  }
  // get basic blocks from std::vector<std::vector<BasicBlock<T, D>*>> _BlockIndexPtr
  // the mpi()-dependent accessors below are declared here and defined
  // out-of-line in basic_geometry.hh, where MpiManager is a complete type
  std::vector<std::vector<BasicBlock<T, D>*>>& getAllOldBlockIndexPtrs() {
    if (_IndexExchanged)
      return _BlockIndexPtr0;
    else
      return _BlockIndexPtr1;
  }
  std::vector<BasicBlock<T, D>*>& getBasicBlocks();
  BasicBlock<T, D>& getBasicBlock(int id);
  const BasicBlock<T, D>& getBasicBlock(int id) const;

  std::vector<BasicBlock<T, D>*>& getOldBasicBlocks();
  BasicBlock<T, D>& getOldBasicBlock(int id);
  const BasicBlock<T, D>& getOldBasicBlock(int id) const;


};