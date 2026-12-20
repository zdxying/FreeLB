/* This file is part of FreeLB
 * 
 * Copyright (C) 2024 Yuan Man
 * E-mail contact: ymmanyuan@outlook.com
 * The most recent progress of FreeLB will be updated at
 * <https://github.com/zdxying/FreeLB>
 * 
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of the GNU
 * General Public License as published by the Free Software Foundation, either version 3 of the
 * License, or (at your option) any later version.
 * 
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even
 * the implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public
 * License for more details.
 * 
 * You should have received a copy of the GNU General Public License along with FreeLB. If not, see
 * <https://www.gnu.org/licenses/>.
 * 
 */

// interpolation.h
// Coarse/fine interpolation weights, the (IntpSource-based) average /
// interpolation kernels, the packing overloads and the 2D block-level field
// transfer helpers.  communicator.h includes this header for the weight table
// without depending on the large field.h; field.h includes it for the field
// helpers.

#pragma once

#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

#include "utils/alias.h"  // IntpSource

// get predefined interp weight
template <typename T>
constexpr std::array<std::array<T, 4>, 4> getIntpWeight2D() {
  return 
  {{{T{0.0625}, T{0.1875}, T{0.1875}, T{0.5625}},
    {T{0.1875}, T{0.0625}, T{0.5625}, T{0.1875}},
    {T{0.1875}, T{0.5625}, T{0.0625}, T{0.1875}},
    {T{0.5625}, T{0.1875}, T{0.1875}, T{0.0625}}}};
}

template <typename T>
constexpr std::array<std::array<T, 8>, 8> getIntpWeight3D() {
  return
{{{T{0.015625}, T{0.046875}, T{0.046875}, T{0.140625}, T{0.046875}, T{0.140625}, T{0.140625}, T{0.421875}},
  {T{0.046875}, T{0.015625}, T{0.140625}, T{0.046875}, T{0.140625}, T{0.046875}, T{0.421875}, T{0.140625}},
  {T{0.046875}, T{0.140625}, T{0.015625}, T{0.046875}, T{0.140625}, T{0.421875}, T{0.046875}, T{0.140625}},
  {T{0.140625}, T{0.046875}, T{0.046875}, T{0.015625}, T{0.421875}, T{0.140625}, T{0.140625}, T{0.046875}},
  {T{0.046875}, T{0.140625}, T{0.140625}, T{0.421875}, T{0.015625}, T{0.046875}, T{0.046875}, T{0.140625}},
  {T{0.140625}, T{0.046875}, T{0.421875}, T{0.140625}, T{0.046875}, T{0.015625}, T{0.140625}, T{0.046875}},
  {T{0.140625}, T{0.421875}, T{0.046875}, T{0.140625}, T{0.046875}, T{0.140625}, T{0.015625}, T{0.046875}},
  {T{0.421875}, T{0.140625}, T{0.140625}, T{0.046875}, T{0.140625}, T{0.046875}, T{0.046875}, T{0.015625}}}};
}

template <typename T, unsigned int D>
constexpr auto getIntpWeight() {
  if constexpr (D == 2) {
    return getIntpWeight2D<T>();
  } else {
    return getIntpWeight3D<T>();
  }
}

// simple average over the neighbouring fine cells (4 in 2D, 8 in 3D)
template <typename FloatType, unsigned int Dim, typename ArrayType>
typename ArrayType::value_type getAverage(const ArrayType& Arr,
                                          const IntpSource<Dim>& src) {
  using datatype = typename ArrayType::value_type;
  datatype Aver = datatype{};
  if constexpr (Dim == 2) {
    Aver = (Arr[src[0]] + Arr[src[1]] + Arr[src[2]] + Arr[src[3]]) * FloatType(0.25);
  } else if constexpr (Dim == 3) {
    Aver = (Arr[src[0]] + Arr[src[1]] + Arr[src[2]] + Arr[src[3]] + Arr[src[4]] +
            Arr[src[5]] + Arr[src[6]] + Arr[src[7]]) *
           FloatType(0.125);
  }
  return Aver;
}

// interpolation from neighboring fine cells using precomputed weights
template <unsigned int D, typename FloatType, unsigned int Dim, typename ArrayType>
typename ArrayType::value_type getInterpolation(const ArrayType& Arr,
                                                const IntpSource<Dim>& src) {
  using datatype = typename ArrayType::value_type;
  datatype Intp = datatype{};
  if constexpr (Dim == 2) {
    Intp = Arr[src[0]] * getIntpWeight<FloatType, Dim>()[D][0] +
           Arr[src[1]] * getIntpWeight<FloatType, Dim>()[D][1] +
           Arr[src[2]] * getIntpWeight<FloatType, Dim>()[D][2] +
           Arr[src[3]] * getIntpWeight<FloatType, Dim>()[D][3];
  } else if constexpr (Dim == 3) {
    Intp = Arr[src[0]] * getIntpWeight<FloatType, Dim>()[D][0] +
           Arr[src[1]] * getIntpWeight<FloatType, Dim>()[D][1] +
           Arr[src[2]] * getIntpWeight<FloatType, Dim>()[D][2] +
           Arr[src[3]] * getIntpWeight<FloatType, Dim>()[D][3] +
           Arr[src[4]] * getIntpWeight<FloatType, Dim>()[D][4] +
           Arr[src[5]] * getIntpWeight<FloatType, Dim>()[D][5] +
           Arr[src[6]] * getIntpWeight<FloatType, Dim>()[D][6] +
           Arr[src[7]] * getIntpWeight<FloatType, Dim>()[D][7];
  }
  return Intp;
}


template <typename T, unsigned int D>
class BasicBlock;

// field data communication: interpolate from coarse to fine
template <typename CFIELD, typename FFIELD, typename FloatType>
void FieldInterpolation2D(const CFIELD& CField, FFIELD& FField,
                          const BasicBlock<FloatType, 2>& CBlock,
                          const BasicBlock<FloatType, 2>& CBaseBlock,
                          const BasicBlock<FloatType, 2>& FBlock,
                          const BasicBlock<FloatType, 2>& FBaseBlock) {
  const FloatType Cvoxsize = CBlock.getVoxelSize();
  const FloatType Fvoxsize = FBlock.getVoxelSize();
  // get intersection
  const AABB<FloatType, 2> intsec = getIntersection(CBaseBlock, FBaseBlock);
  int CNx = static_cast<int>(std::round(intsec.getExtension()[0] / Cvoxsize));
  int CNy = static_cast<int>(std::round(intsec.getExtension()[1] / Cvoxsize));
  // get start index of intsec in CBlock
  Vector<FloatType, 2> startC = intsec.getMin() - CBlock.getMin();
  int startCx_ = static_cast<int>(std::round(startC[0] / Cvoxsize));
  int startCy_ = static_cast<int>(std::round(startC[1] / Cvoxsize));
  // shift 1 voxel to left bottom for interpolation
  int startCx = startCx_ - 1;
  int startCy = startCy_ - 1;
  // start index of intsec in FBlock
  Vector<FloatType, 2> startF = intsec.getMin() - FBlock.getMin();
  int startFx = static_cast<int>(std::round(startF[0] / Fvoxsize));
  int startFy = static_cast<int>(std::round(startF[1] / Fvoxsize));
  // shift 1 voxel to right top for interpolation
  int startFx_ = startFx + 1;
  int startFy_ = startFy + 1;

  for (unsigned int iArr = 0; iArr < CFIELD::array_dim; ++iArr) {
    const auto& CArray = CField.getField(iArr);
    auto& FArray = FField.getField(iArr);
    // interpolation
    // 0
    for (int iy = 0; iy < CNy; ++iy) {
      for (int ix = 0; ix < CNx; ++ix) {
        std::size_t Cid0 = (iy + startCy) * CBlock.getNx() + ix + startCx;
        std::size_t Cid1 = Cid0 + 1;
        std::size_t Cid2 = Cid0 + CBlock.getNx();
        std::size_t Cid3 = Cid2 + 1;
        std::size_t Fid = (iy * 2 + startFy) * FBlock.getNx() + ix * 2 + startFx;
        FArray[Fid] = CArray[Cid0] * FloatType(0.0625) +
                      CArray[Cid1] * FloatType(0.1875) +
                      CArray[Cid2] * FloatType(0.1875) + CArray[Cid3] * FloatType(0.5625);
      }
    }
    // 1
    for (int iy = 0; iy < CNy; ++iy) {
      for (int ix = 0; ix < CNx; ++ix) {
        std::size_t Cid0 = (iy + startCy) * CBlock.getNx() + ix + startCx_;
        std::size_t Cid1 = Cid0 + 1;
        std::size_t Cid2 = Cid0 + CBlock.getNx();
        std::size_t Cid3 = Cid2 + 1;
        std::size_t Fid = (iy * 2 + startFy) * FBlock.getNx() + ix * 2 + startFx_;
        FArray[Fid] = CArray[Cid0] * FloatType(0.1875) +
                      CArray[Cid1] * FloatType(0.0625) +
                      CArray[Cid2] * FloatType(0.5625) + CArray[Cid3] * FloatType(0.1875);
      }
    }
    // 2
    for (int iy = 0; iy < CNy; ++iy) {
      for (int ix = 0; ix < CNx; ++ix) {
        std::size_t Cid0 = (iy + startCy_) * CBlock.getNx() + ix + startCx;
        std::size_t Cid1 = Cid0 + 1;
        std::size_t Cid2 = Cid0 + CBlock.getNx();
        std::size_t Cid3 = Cid2 + 1;
        std::size_t Fid = (iy * 2 + startFy_) * FBlock.getNx() + ix * 2 + startFx;
        FArray[Fid] = CArray[Cid0] * FloatType(0.1875) +
                      CArray[Cid1] * FloatType(0.5625) +
                      CArray[Cid2] * FloatType(0.0625) + CArray[Cid3] * FloatType(0.1875);
      }
    }
    // 3
    for (int iy = 0; iy < CNy; ++iy) {
      for (int ix = 0; ix < CNx; ++ix) {
        std::size_t Cid0 = (iy + startCy_) * CBlock.getNx() + ix + startCx_;
        std::size_t Cid1 = Cid0 + 1;
        std::size_t Cid2 = Cid0 + CBlock.getNx();
        std::size_t Cid3 = Cid2 + 1;
        std::size_t Fid = (iy * 2 + startFy_) * FBlock.getNx() + ix * 2 + startFx_;
        FArray[Fid] = CArray[Cid0] * FloatType(0.5625) +
                      CArray[Cid1] * FloatType(0.1875) +
                      CArray[Cid2] * FloatType(0.1875) + CArray[Cid3] * FloatType(0.0625);
      }
    }
  }
}

// field data communication: average from fine to coarse
template <typename FFIELD, typename CFIELD, typename FloatType>
void FieldAverage2D(const FFIELD& FField, CFIELD& CField,
                    const BasicBlock<FloatType, 2>& FBlock,
                    const BasicBlock<FloatType, 2>& FBaseBlock,
                    const BasicBlock<FloatType, 2>& CBlock,
                    const BasicBlock<FloatType, 2>& CBaseBlock) {
  const FloatType Cvoxsize = CBlock.getVoxelSize();
  const FloatType Fvoxsize = FBlock.getVoxelSize();
  // get intersection
  const AABB<FloatType, 2> intsec = getIntersection(CBaseBlock, FBaseBlock);
  int CNx = static_cast<int>(std::round(intsec.getExtension()[0] / Cvoxsize));
  int CNy = static_cast<int>(std::round(intsec.getExtension()[1] / Cvoxsize));
  // get start index of intsec in CBlock
  Vector<FloatType, 2> startC = intsec.getMin() - CBlock.getMin();
  int startCx = static_cast<int>(std::round(startC[0] / Cvoxsize));
  int startCy = static_cast<int>(std::round(startC[1] / Cvoxsize));
  // start index of intsec in FBlock
  Vector<FloatType, 2> startF = intsec.getMin() - FBlock.getMin();
  int startFx = static_cast<int>(std::round(startF[0] / Fvoxsize));
  int startFy = static_cast<int>(std::round(startF[1] / Fvoxsize));

  for (unsigned int iArr = 0; iArr < FFIELD::array_dim; ++iArr) {
    auto& CArray = CField.getField(iArr);
    const auto& FArray = FField.getField(iArr);

    for (int iy = 0; iy < CNy; ++iy) {
      for (int ix = 0; ix < CNx; ++ix) {
        std::size_t Cid = (iy + startCy) * CBlock.getNx() + ix + startCx;
        std::size_t Fid0 = (iy * 2 + startFy) * FBlock.getNx() + ix * 2 + startFx;
        std::size_t Fid1 = Fid0 + 1;
        std::size_t Fid2 = Fid0 + FBlock.getNx();
        std::size_t Fid3 = Fid2 + 1;
        CArray[Cid] =
          (FArray[Fid0] + FArray[Fid1] + FArray[Fid2] + FArray[Fid3]) * FloatType(0.25);
      }
    }
  }
}

// field data communication: simple copy
template <typename CFIELD, typename FFIELD, typename FloatType>
void FieldCopy2D(const CFIELD& FromField, FFIELD& ToField,
                 const BasicBlock<FloatType, 2>& FromBlock,
                 const BasicBlock<FloatType, 2>& FromBaseBlock,
                 const BasicBlock<FloatType, 2>& ToBlock,
                 const BasicBlock<FloatType, 2>& ToBaseBlock) {
  const FloatType voxsize = FromBlock.getVoxelSize();
  // get intersection
  const AABB<FloatType, 2> intsec = getIntersection(FromBaseBlock, ToBaseBlock);
  int Nx = static_cast<int>(std::round(intsec.getExtension()[0] / voxsize));
  int Ny = static_cast<int>(std::round(intsec.getExtension()[1] / voxsize));
  // get start index of intsec in FromBlock
  Vector<FloatType, 2> startFrom = intsec.getMin() - FromBlock.getMin();
  int startFromx = static_cast<int>(std::round(startFrom[0] / voxsize));
  int startFromy = static_cast<int>(std::round(startFrom[1] / voxsize));
  // start index of intsec in ToBlock
  Vector<FloatType, 2> startTo = intsec.getMin() - ToBlock.getMin();
  int startTox = static_cast<int>(std::round(startTo[0] / voxsize));
  int startToy = static_cast<int>(std::round(startTo[1] / voxsize));

  for (unsigned int iArr = 0; iArr < CFIELD::array_dim; ++iArr) {
    auto& ToArray = ToField.getField(iArr);
    const auto& FromArray = FromField.getField(iArr);

    for (int iy = 0; iy < Ny; ++iy) {
      for (int ix = 0; ix < Nx; ++ix) {
        std::size_t Fromid = (iy + startFromy) * FromBlock.getNx() + ix + startFromx;
        std::size_t Toid = (iy + startToy) * ToBlock.getNx() + ix + startTox;
        ToArray[Toid] = FromArray[Fromid];
      }
    }
  }
}

// average / interpolation kernels + weight tables live in
// data_struct/interpolation.h (shared with parallel/communicator.h).

template <typename FloatType, unsigned int Dim, typename ArrayType>
void Interpolation(const ArrayType& Arr, const std::vector<IntpSource<Dim>>& srcs,
                   std::size_t& srcidx,
                   std::vector<typename ArrayType::value_type>& Buffer,
                   std::size_t& Bufferidx) {
  if constexpr (Dim == 2) {
    Buffer[Bufferidx++] = getInterpolation<0, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<1, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<2, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<3, FloatType, Dim>(Arr, srcs[srcidx++]);
  } else if constexpr (Dim == 3) {
    Buffer[Bufferidx++] = getInterpolation<0, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<1, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<2, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<3, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<4, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<5, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<6, FloatType, Dim>(Arr, srcs[srcidx++]);
    Buffer[Bufferidx++] = getInterpolation<7, FloatType, Dim>(Arr, srcs[srcidx++]);
  }
}

template <typename FloatType, unsigned int Dim, typename ArrayType>
void Interpolation(ArrayType& Arr, const ArrayType& nArr,
                   const std::vector<IntpSource<Dim>>& sends,
                   const std::vector<std::size_t>& recvs, std::size_t& sendidx,
                   std::size_t& recvidx) {
  if constexpr (Dim == 2) {
    Arr.set(recvs[recvidx++],
            getInterpolation<0, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<1, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<2, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<3, FloatType, Dim>(nArr, sends[sendidx++]));
  } else if constexpr (Dim == 3) {
    Arr.set(recvs[recvidx++],
            getInterpolation<0, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<1, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<2, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<3, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<4, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<5, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<6, FloatType, Dim>(nArr, sends[sendidx++]));
    Arr.set(recvs[recvidx++],
            getInterpolation<7, FloatType, Dim>(nArr, sends[sendidx++]));
  }
}
