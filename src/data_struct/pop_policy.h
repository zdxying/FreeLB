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
 * FreeLB is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the
 * implied warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the GNU General Public
 * License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If not, see
 * <https://www.gnu.org/licenses/>.
 *
 */

// pop_policy.h

#pragma once
// POP storage strategy tags for cudev::Cell and the forward declaration that
// carries the default strategy.  The declaration lives here so data_struct/cell.h
// can define the class without a default argument and lbm headers can name
// cudev::Cell<T, LatSet, TypePack> without depending on include order or on lbm.
// The tags are outside __CUDACC__ so host and device builds see the same type.

namespace cudev {

// Direct access to the POP container; nothing is cached on the cell.
//
// block_size must stay in step with THREADS_PER_BLOCK in utils/cuda_device.h,
// which is why it is spelled out rather than referenced: that macro only exists
// on CUDA builds and this header has to be visible to the host compiler too.
struct DirectPop {
  static constexpr unsigned int block_size = 32;
};

// Keep the q populations in registers for the duration of the cell dynamics.
// Resolves the q element addresses once in the constructor and writes them back
// in flush().  The register footprint (96 regs for D3Q19) wants a multiple of the
// warp size rather than the streaming baseline's block size, hence 128.
struct RegPop {
  static constexpr unsigned int block_size = 128;
};

// Same register cache as RegPop, but loaded only after the task selector matches
// a task (tmp::TaskCellAccess / Cell::activate); void/ghost cells do no POP
// traffic.  Dispatch through a selector: a direct CELLDYNAMICS::apply on a
// LazyRegPop cell is not activated automatically.  csegen forwards POPPOLICY
// generically, so one .ur.h specialisation serves all three strategies.
struct LazyRegPop {
  static constexpr unsigned int block_size = 128;
};

// Forward declaration of the GPU cell with its default storage policy; the
// definition in data_struct/cell.h must not re-state the default.
template <typename T, typename LatSet, typename TypePack,
          typename POPPOLICY = DirectPop>
class Cell;

}  // namespace cudev

// Host cell: unused POPPOLICY keeps the four-parameter shape CSE specialises on;
// the default lives here so the definition in cell.h does not repeat it.
template <typename T, typename LatSet, typename TypePack,
          typename POPPOLICY = cudev::DirectPop>
class Cell;
