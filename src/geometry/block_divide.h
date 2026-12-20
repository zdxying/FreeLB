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

// block_divide.h
// block splitting helpers for 2D and 3D BasicBlock lists

#pragma once

#include "geometry/basic_geometry.h"

template <typename T>
static void DivideBlock2D(BasicBlock<T, 2>& block, int blocknum,
                          std::vector<AABB<int, 2>>& blocksvec) {
  // IndexBlock is in coarse (base-level) index units, while getNx()/getNy()
  // return the fine mesh (Mesh = index extent * 2^level).  The division is
  // applied to the index AABB, so it must be driven by the index extent.
  // Using the fine mesh over-divides refined blocks (level > 0) and yields
  // child AABBs with min > max.
  const AABB<int, 2>& IdxBlock = block.getIdxBlock();
  const Vector<int, 2> idxmesh = IdxBlock.getExtension() + Vector<int, 2>{1};
  DivideBlock2D<T>(idxmesh[0], idxmesh[1], blocknum, IdxBlock, blocksvec);
}

template <typename T>
static void DivideBlock2D(BasicBlock<T, 2>& block, int blockXNum, int blockYNum, 
                          std::vector<AABB<int, 2>>& blocksvec) {
  block.getIdxBlock().divide(blockXNum, blockYNum, blocksvec);
}

template <typename T>
static void DivideBlock2D(BasicBlock<T, 2>& block, int blocknum,
                          std::vector<BasicBlock<T, 2>>& basicblocksvec) {
  std::vector<AABB<int, 2>> blocksvec;
  const AABB<int, 2>& IdxBlock = block.getIdxBlock();
  // divide block (index-space extent, not the fine mesh; see the AABB overload)
  const Vector<int, 2> idxmesh = IdxBlock.getExtension() + Vector<int, 2>{1};
  DivideBlock2D<T>(idxmesh[0], idxmesh[1], blocknum, IdxBlock, blocksvec);
  // construct basicblocks from aabb
  std::uint8_t level = block.getLevel();
  T voxsize = block.getVoxelSize();
  const Vector<T, 2>& Min = block.getMin();
  int ratio = static_cast<int>(std::pow(2, static_cast<int>(level)));
  int blockid = 0;
  for (const AABB<int, 2>& idxaabb : blocksvec) {
    // relative index location
    Vector<int, 2> idxmin = idxaabb.getMin() - IdxBlock.getMin();
    Vector<int, 2> idxmax = idxaabb.getMax() - IdxBlock.getMin();
    Vector<T, 2> min = Min + voxsize * ratio * idxmin;
    // remember to add Vector<int, 2>{1}
    Vector<T, 2> max = Min + voxsize * ratio * (idxmax + Vector<int, 2>{1});
    AABB<T, 2> aabb{min, max};
    // mesh
    Vector<int, 2> Mesh = (idxaabb.getExtension() + Vector<int, 2>{1}) * ratio;
    basicblocksvec.emplace_back(level, voxsize, blockid, aabb, idxaabb, Mesh);
    ++blockid;
  }
}

template <typename T>
static void DivideBlock2D(BasicBlock<T, 2>& block, int blockXNum, int blockYNum, 
                          std::vector<BasicBlock<T, 2>>& basicblocksvec) {
  std::vector<AABB<int, 2>> blocksvec;
  const AABB<int, 2>& IdxBlock = block.getIdxBlock();
  // divide block
  block.getIdxBlock().divide(blockXNum, blockYNum, blocksvec);
  // construct basicblocks from aabb
  std::uint8_t level = block.getLevel();
  T voxsize = block.getVoxelSize();
  const Vector<T, 2>& Min = block.getMin();
  int ratio = static_cast<int>(std::pow(2, static_cast<int>(level)));
  int blockid = 0;
  for (const AABB<int, 2>& idxaabb : blocksvec) {
    // relative index location
    Vector<int, 2> idxmin = idxaabb.getMin() - IdxBlock.getMin();
    Vector<int, 2> idxmax = idxaabb.getMax() - IdxBlock.getMin();
    Vector<T, 2> min = Min + voxsize * ratio * idxmin;
    // remember to add Vector<int, 2>{1}
    Vector<T, 2> max = Min + voxsize * ratio * (idxmax + Vector<int, 2>{1});
    AABB<T, 2> aabb{min, max};
    // mesh
    Vector<int, 2> Mesh = (idxaabb.getExtension() + Vector<int, 2>{1}) * ratio;
    basicblocksvec.emplace_back(level, voxsize, blockid, aabb, idxaabb, Mesh);
    ++blockid;
  }
}

template <typename T>
static void DivideBlock2D(int NX, int NY, int blocknum, const AABB<int, 2>& idxAABBs,
                          std::vector<AABB<int, 2>>& blocksvec) {
  // int NX = _Nx - 2;
  // int NY = _Ny - 2;
  // inner AABB of the domain
  // AABB<int, 2> idxAABBs(Vector<int, 2>(1, 1), Vector<int, 2>(NX, NY));
  if (blocknum == 1) {
    blocksvec.push_back(idxAABBs);
    return;
  }
  int Xblocks = 0;
  int Yblocks = 0;
  // bestratio in the range of (0, +inf)
  T bestRatio = T(NX) / T(NY);
  // init difratio, >= 1, make sure in the first loop, dist_to_bestRatio <= difRatio
  T difRatio = std::fabs(bestRatio - 1) + 1;
  for (int i = 1; i <= blocknum; i++) {
    int j = blocknum / i;
    // find the Xblocks and Yblocks with the closest ratio to bestRatio
    T dist_to_bestRatio = std::fabs(bestRatio - T(i) / T(j));
    if (dist_to_bestRatio <= difRatio) {
      difRatio = dist_to_bestRatio;
      Xblocks = i;
      Yblocks = j;
    }
  }

  T ratio = T(Xblocks) / T(Yblocks);
  int rest = blocknum - Xblocks * Yblocks;
  // xy + rest = blocknum
  // = x(y - rest) + (x + 1)rest
  // = y(x - rest) + (y + 1)rest

  // create aabbs
  if (rest == 0) {
    idxAABBs.divide(Xblocks, Yblocks, blocksvec);
    return;
  }

  // (Yblocks - rest) may be negative, but (Xblocks - rest) is always positive
  if (ratio < bestRatio && (Yblocks - rest) >= 0) {
    // divide along y direction
    // x(y - rest) 
    int rest_blocknum = Xblocks * (Yblocks - rest);
    T bestVolume = (T)NX * NY * rest_blocknum / (T)blocknum;
    // int (x(y - rest)/blocknum) * NY
    int seg_Y = (int)(bestVolume / (T)NX);
    Vector<int, 2> min0 = idxAABBs.getMin();
    Vector<int, 2> max0 = Vector<int, 2>{idxAABBs.getMax()[0], min0[1] + seg_Y - 1};
    Vector<int, 2> min1 = Vector<int, 2>{min0[0], min0[1] + seg_Y};
    Vector<int, 2> max1 = idxAABBs.getMax();
    // Yblocks - rest may be 0 and seg_Y - 1 may be -1; skip the empty child AABB.
    if (seg_Y - 1 >= 0) {
      AABB<int, 2> Child_0(min0, max0);
      Child_0.divide(Xblocks, Yblocks - rest, blocksvec);
    }
    AABB<int, 2> Child_1(min1, max1);
    Child_1.divide(Xblocks + 1, rest, blocksvec);
  } else {
    // divide along x direction
    // y(x - rest), note that (Xblocks - rest) >= 1
    int rest_blocknum = Yblocks * (Xblocks - rest);
    T bestVolume = (T)NX * NY * rest_blocknum / (T)blocknum;
    // int (y(x - rest)/blocknum + 0.9999) * NX
    int seg_X = (int)(bestVolume / (T)NY + 0.9999);
    Vector<int, 2> min0 = idxAABBs.getMin();
    Vector<int, 2> max0 = Vector<int, 2>{min0[0] + seg_X - 1, idxAABBs.getMax()[1]};
    Vector<int, 2> min1 = Vector<int, 2>{min0[0] + seg_X, min0[1]};
    Vector<int, 2> max1 = idxAABBs.getMax();
    // Skip the empty child AABB when seg_X - 1 < 0.
    if (seg_X - 1 >= 0) {
      AABB<int, 2> Child_0(min0, max0);
      Child_0.divide(Xblocks - rest, Yblocks, blocksvec);
    }
    AABB<int, 2> Child_1(min1, max1);
    Child_1.divide(rest, Yblocks + 1, blocksvec);
  }
}


template <typename T>
static void DivideBlock3D(BasicBlock<T, 3>& block, int blocknum,
                          std::vector<AABB<int, 3>>& blocksvec) {
  DivideBlock3D<T>(block.getNx(), block.getNy(), block.getNz(), blocknum,
                   block.getIdxBlock(), blocksvec);
}

template <typename T>
static void DivideBlock3D(BasicBlock<T, 3>& block, int blockXNum, int blockYNum, int blockZNum,
                          std::vector<AABB<int, 3>>& blocksvec) {
  block.getIdxBlock().divide(blockXNum, blockYNum, blockZNum, blocksvec);
}

template <typename T>
static void DivideBlock3D(BasicBlock<T, 3>& block, int blocknum,
                          std::vector<BasicBlock<T, 3>>& basicblocksvec) {
  std::vector<AABB<int, 3>> blocksvec;
  const AABB<int, 3>& IdxBlock = block.getIdxBlock();
  // divide block (index-space extent, not the fine mesh; see DivideBlock2D)
  const Vector<int, 3> idxmesh = IdxBlock.getExtension() + Vector<int, 3>{1};
  DivideBlock3D<T>(idxmesh[0], idxmesh[1], idxmesh[2], blocknum, IdxBlock,
                   blocksvec);
  // construct basicblocks from aabb
  std::uint8_t level = block.getLevel();
  T voxsize = block.getVoxelSize();
  const Vector<T, 3>& Min = block.getMin();
  int ratio = static_cast<int>(std::pow(2, static_cast<int>(level)));
  int blockid = 0;
  for (const AABB<int, 3>& idxaabb : blocksvec) {
    // relative index location
    Vector<int, 3> idxmin = idxaabb.getMin() - IdxBlock.getMin();
    Vector<int, 3> idxmax = idxaabb.getMax() - IdxBlock.getMin();
    Vector<T, 3> min = Min + voxsize * ratio * idxmin;
    // remember to add Vector<int, 3>{1}
    Vector<T, 3> max = Min + voxsize * ratio * (idxmax + Vector<int, 3>{1});
    AABB<T, 3> aabb{min, max};
    // mesh
    Vector<int, 3> Mesh = (idxaabb.getExtension() + Vector<int, 3>{1}) * ratio;
    basicblocksvec.emplace_back(level, voxsize, blockid, aabb, idxaabb, Mesh);
    ++blockid;
  }
}

template <typename T>
static void DivideBlock3D(BasicBlock<T, 3>& block, int blockXNum, int blockYNum, int blockZNum,
                          std::vector<BasicBlock<T, 3>>& basicblocksvec) {
  std::vector<AABB<int, 3>> blocksvec;
  const AABB<int, 3>& IdxBlock = block.getIdxBlock();
  // divide block
  block.getIdxBlock().divide(blockXNum, blockYNum, blockZNum, blocksvec);
  // construct basicblocks from aabb
  std::uint8_t level = block.getLevel();
  T voxsize = block.getVoxelSize();
  const Vector<T, 3>& Min = block.getMin();
  int ratio = static_cast<int>(std::pow(2, static_cast<int>(level)));
  int blockid = 0;
  for (const AABB<int, 3>& idxaabb : blocksvec) {
    // relative index location
    Vector<int, 3> idxmin = idxaabb.getMin() - IdxBlock.getMin();
    Vector<int, 3> idxmax = idxaabb.getMax() - IdxBlock.getMin();
    Vector<T, 3> min = Min + voxsize * ratio * idxmin;
    // remember to add Vector<int, 3>{1}
    Vector<T, 3> max = Min + voxsize * ratio * (idxmax + Vector<int, 3>{1});
    AABB<T, 3> aabb{min, max};
    // mesh
    Vector<int, 3> Mesh = (idxaabb.getExtension() + Vector<int, 3>{1}) * ratio;
    basicblocksvec.emplace_back(level, voxsize, blockid, aabb, idxaabb, Mesh);
    ++blockid;
  }
}

template <typename T>
static void DivideBlock3D(int NX, int NY, int NZ, int blocknum,
                          const AABB<int, 3>& idxAABBs,
                          std::vector<AABB<int, 3>>& blocksvec) {
  if (blocknum == 1) {
    blocksvec.push_back(idxAABBs);
    return;
  }
  Vector<int, 3> AABBminIdx = idxAABBs.getMin();
  Vector<int, 3> AABBmaxIdx = idxAABBs.getMax();

  int iXX = 1;
  int iYY = 1;
  int iZZ = blocknum;
  int nX = NX / iXX;
  int bestIx = iXX;
  int nY = NY / iYY;
  int bestIy = iYY;
  int nZ = NZ / iZZ;
  int bestIz = iZZ;
  T bestRatio =
    ((T)(NX / iXX) / (T)(NY / iYY) - 1) * ((T)(NX / iXX) / (T)(NY / iYY) - 1) +
    ((T)(NY / iYY) / (T)(NZ / iZZ) - 1) * ((T)(NY / iYY) / (T)(NZ / iZZ) - 1) +
    ((T)(NZ / iZZ) / (T)(NX / iXX) - 1) * ((T)(NZ / iZZ) / (T)(NX / iXX) - 1);

  for (int iX = 1; iX <= blocknum; iX++) {
    for (int iY = 1; iY * iX <= blocknum; iY++) {
      for (int iZ = blocknum / (iX * iY); iZ * iY * iX <= blocknum; iZ++) {
        if ((iX + 1) * iY * iZ > blocknum && iX * (iY + 1) * iZ > blocknum) {
          T ratio =
            ((T)(NX / iX) / (T)(NY / iY) - 1) * ((T)(NX / iX) / (T)(NY / iY) - 1) +
            ((T)(NY / iY) / (T)(NZ / iZ) - 1) * ((T)(NY / iY) / (T)(NZ / iZ) - 1) +
            ((T)(NZ / iZ) / (T)(NX / iX) - 1) * ((T)(NZ / iZ) / (T)(NX / iX) - 1);
          if (ratio < bestRatio) {
            bestRatio = ratio;
            bestIx = iX;
            bestIy = iY;
            bestIz = iZ;
            nX = NX / iX;
            nY = NY / iY;
            nZ = NZ / iZ;
          }
        }
      }
    }
  }

  int rest = blocknum - bestIx * bestIy * bestIz;

  if (rest == 0) {
    idxAABBs.divide(bestIx, bestIy, bestIz, blocksvec);
    return;
  } else {

    // add in z than in y direction
    // 1
    if (nZ > nY && nZ > nX) {
      int restY = rest % bestIy;
      // split in two cuboid
      if (restY == 0) {
        int restX = rest / bestIy;

        std::vector<AABB<int, 2>> GeoHelperVec;
        AABB<int, 2> AABBXZ(Vector<int, 2>{AABBminIdx[0], AABBminIdx[2]},
                            Vector<int, 2>{AABBmaxIdx[0], AABBmaxIdx[2]});
        DivideBlock2D<T>(NX, NZ, bestIx * bestIz + restX, AABBXZ, GeoHelperVec);

        int miny_child = AABBminIdx[1];
        for (int iY = 0; iY < bestIy; iY++) {
          int Ny_child = (NY + bestIy - iY - 1) / bestIy;
          for (AABB<int, 2>& aabb : GeoHelperVec) {
            blocksvec.emplace_back(Vector<int, 3>{aabb.getMin()[0], miny_child, aabb.getMin()[1]},
                                   Vector<int, 3>{aabb.getMax()[0], miny_child + Ny_child - 1, aabb.getMax()[1]});
          }
          miny_child += Ny_child;
        }
        return;
      }

      // split in four cuboid

      int restX = rest / bestIy + 1;
      int Ny_child = 0;
      int miny_child = AABBminIdx[1];
      int splited_nY = (int)(NY * (T)((bestIx * bestIz + restX) * restY) / (T)blocknum);

      std::vector<AABB<int, 2>> GeoHelperVec0;
      AABB<int, 2> AABBXZ0(Vector<int, 2>{AABBminIdx[0], AABBminIdx[2]},
                            Vector<int, 2>{AABBmaxIdx[0], AABBmaxIdx[2]});
      DivideBlock2D<T>(NX, NZ, bestIx * bestIz + restX, AABBXZ0, GeoHelperVec0);

      for (int iY = 0; iY < restY; iY++) {
        Ny_child = (splited_nY + restY - iY - 1) / restY;
        for (AABB<int, 2>& aabb : GeoHelperVec0) {
          blocksvec.emplace_back(Vector<int, 3>{aabb.getMin()[0], miny_child, aabb.getMin()[1]},
                                 Vector<int, 3>{aabb.getMax()[0], miny_child + Ny_child - 1, aabb.getMax()[1]});
        }
        miny_child += Ny_child;
      }

      splited_nY = NY - splited_nY;
      restX = rest / bestIy;

      std::vector<AABB<int, 2>> GeoHelperVec1;
      AABB<int, 2> AABBXZ1(Vector<int, 2>{AABBminIdx[0], AABBminIdx[2]},
                            Vector<int, 2>{AABBmaxIdx[0], AABBmaxIdx[2]});
      DivideBlock2D<T>(NX, NZ, bestIx * bestIz + restX, AABBXZ1, GeoHelperVec1);

      for (int iY = 0; iY < bestIy - restY; iY++) {
        Ny_child = (splited_nY + bestIy - restY - iY - 1) / (bestIy - restY);
        for (AABB<int, 2>& aabb : GeoHelperVec1) {
          blocksvec.emplace_back(Vector<int, 3>{aabb.getMin()[0], miny_child, aabb.getMin()[1]},
                                 Vector<int, 3>{aabb.getMax()[0], miny_child + Ny_child - 1, aabb.getMax()[1]});
        }
        miny_child += Ny_child;
      }
      return;
    }
    // 1

    // add in x than in y direction
    // 2
    else if (nX > nY && nX > nZ) {
      int restY = rest % bestIy;
      // split in two cuboid
      if (restY == 0) {
        int restZ = rest / bestIy;

        std::vector<AABB<int, 2>> GeoHelperVec;
        AABB<int, 2> AABBXZ(Vector<int, 2>{AABBminIdx[0], AABBminIdx[2]},
                            Vector<int, 2>{AABBmaxIdx[0], AABBmaxIdx[2]});
        DivideBlock2D<T>(NX, NZ, bestIx * bestIz + restZ, AABBXZ, GeoHelperVec);

        int miny_child = AABBminIdx[1];
        for (int iY = 0; iY < bestIy; iY++) {
          int Ny_child = (NY + bestIy - iY - 1) / bestIy;
          for (AABB<int, 2>& aabb : GeoHelperVec) {
            blocksvec.emplace_back(Vector<int, 3>{aabb.getMin()[0], miny_child, aabb.getMin()[1]},
                                   Vector<int, 3>{aabb.getMax()[0], miny_child + Ny_child - 1, aabb.getMax()[1]});
          }
          miny_child += Ny_child;
        }
        return;
      }

      // split in four cuboid

      int restZ = rest / bestIy + 1;
      int Ny_child = 0;
      int miny_child = AABBminIdx[1];
      int splited_nY = (int)(NY * (T)((bestIx * bestIz + restZ) * restY) / (T)blocknum);

      std::vector<AABB<int, 2>> GeoHelperVec0;
      AABB<int, 2> AABBXZ0(Vector<int, 2>{AABBminIdx[0], AABBminIdx[2]},
                            Vector<int, 2>{AABBmaxIdx[0], AABBmaxIdx[2]});
      DivideBlock2D<T>(NX, NZ, bestIx * bestIz + restZ, AABBXZ0, GeoHelperVec0);

      for (int iY = 0; iY < restY; iY++) {
        Ny_child = (splited_nY + restY - iY - 1) / restY;
        for (AABB<int, 2>& aabb : GeoHelperVec0) {
          blocksvec.emplace_back(Vector<int, 3>{aabb.getMin()[0], miny_child, aabb.getMin()[1]},
                                 Vector<int, 3>{aabb.getMax()[0], miny_child + Ny_child - 1, aabb.getMax()[1]});
        }
        miny_child += Ny_child;
      }

      splited_nY = NY - splited_nY;
      restZ = rest / bestIy;

      std::vector<AABB<int, 2>> GeoHelperVec1;
      AABB<int, 2> AABBXZ1(Vector<int, 2>{AABBminIdx[0], AABBminIdx[2]},
                            Vector<int, 2>{AABBmaxIdx[0], AABBmaxIdx[2]});
      DivideBlock2D<T>(NX, NZ, bestIx * bestIz + restZ, AABBXZ1, GeoHelperVec1);

      for (int iY = 0; iY < bestIy - restY; iY++) {
        Ny_child = (splited_nY + bestIy - restY - iY - 1) / (bestIy - restY);
        for (AABB<int, 2>& aabb : GeoHelperVec1) {
          blocksvec.emplace_back(Vector<int, 3>{aabb.getMin()[0], miny_child, aabb.getMin()[1]},
                                 Vector<int, 3>{aabb.getMax()[0], miny_child + Ny_child - 1, aabb.getMax()[1]});
        }
        miny_child += Ny_child;
      }
      return;
    }
    // 2

    // add in y than in x direction
    // 3
    else {
      int restX = rest % bestIx;
      // split in two cuboid
      if (restX == 0) {
        int restZ = rest / bestIx;
        
        std::vector<AABB<int, 2>> GeoHelperVec;
        AABB<int, 2> AABBZY(Vector<int, 2>{AABBminIdx[2], AABBminIdx[1]},
                            Vector<int, 2>{AABBmaxIdx[2], AABBmaxIdx[1]});
        DivideBlock2D<T>(NZ, NY, bestIz * bestIy + restZ, AABBZY, GeoHelperVec);

        int minx_child = AABBminIdx[0];
        for (int iX = 0; iX < bestIx; iX++) {
          int Nx_child = (NX + bestIx - iX - 1) / bestIx;
          for (AABB<int, 2>& aabb : GeoHelperVec) {
            blocksvec.emplace_back(Vector<int, 3>{minx_child, aabb.getMin()[1], aabb.getMin()[0]},
                                   Vector<int, 3>{minx_child + Nx_child - 1, aabb.getMax()[1], aabb.getMax()[0]});
          }
          minx_child += Nx_child;
        }
        return;
      }

      // split in four cuboid

      int restZ = rest / bestIx + 1;
      int Nx_child = 0;
      int minx_child = AABBminIdx[0];
      int splited_nX = (int)(NX * (T)((bestIz * bestIy + restZ) * restX) / (T)blocknum);

      std::vector<AABB<int, 2>> GeoHelperVec0;
      AABB<int, 2> AABBZY0(Vector<int, 2>{AABBminIdx[2], AABBminIdx[1]},
                          Vector<int, 2>{AABBmaxIdx[2], AABBmaxIdx[1]});
      DivideBlock2D<T>(NZ, NY, bestIz * bestIy + restZ, AABBZY0, GeoHelperVec0);

      for (int iX = 0; iX < restX; iX++) {
        Nx_child = (splited_nX + restX - iX - 1) / restX;
        for (AABB<int, 2>& aabb : GeoHelperVec0) {
          blocksvec.emplace_back(Vector<int, 3>{minx_child, aabb.getMin()[1], aabb.getMin()[0]},
                                 Vector<int, 3>{minx_child + Nx_child - 1, aabb.getMax()[1], aabb.getMax()[0]});
        }
        minx_child += Nx_child;
      }

      splited_nX = NX - splited_nX;
      restZ = rest / bestIx;

      std::vector<AABB<int, 2>> GeoHelperVec1;
      AABB<int, 2> AABBZY1(Vector<int, 2>{AABBminIdx[2], AABBminIdx[1]},
                          Vector<int, 2>{AABBmaxIdx[2], AABBmaxIdx[1]});
      DivideBlock2D<T>(NZ, NY, bestIz * bestIy + restZ, AABBZY1, GeoHelperVec1);

      for (int iX = 0; iX < bestIx - restX; iX++) {
        Nx_child = (splited_nX + bestIx - restX - iX - 1) / (bestIx - restX);
        for (AABB<int, 2>& aabb : GeoHelperVec1) {
          blocksvec.emplace_back(Vector<int, 3>{minx_child, aabb.getMin()[1], aabb.getMin()[0]},
                                 Vector<int, 3>{minx_child + Nx_child - 1, aabb.getMax()[1], aabb.getMax()[0]});
        }
        minx_child += Nx_child;
      }
      return;
    }
  }
}
