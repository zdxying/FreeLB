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
// ---------------------------------------------------------------------------
// POP storage strategy tags for cudev::Cell, and the cell's forward
// declaration carrying the default strategy.
//
// The declaration lives here, next to the tags, because it is the shared
// contract between two unrelated layers:
//   * data_struct/cell.h defines the class (with no default of its own: a
//     default argument may be given only once);
//   * lbm headers that name cudev::Cell<T, LatSet, TypePack> get the default
//     from here, so they never have to depend on an include order where
//     lbm/equilibrium.h happens to come first.
//
// Keeping the declaration here also means data_struct/cuda_block_lattice.h
// (which names the 3-argument form) is satisfied by cell.h -> pop_policy.h
// alone, with no data_struct -> lbm edge.
//
// The tags live outside __CUDACC__ deliberately: they are empty tag structs,
// so a host build seeing them costs nothing, and keeping the declaration and
// the default argument on the same side of the preprocessor boundary means a
// CPU-visible mention of cudev::Cell<T, LatSet, TypePack> resolves to the same
// type in a host build as in a device build.
// ---------------------------------------------------------------------------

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

// Same register cache as RegPop, but populated only after the task selector
// has matched a task (see tmp::TaskCellAccess / Cell::activate).  Cells whose
// flag matches no task -- void/ghost cells -- never load or store populations.
// The task type must be dispatched through a selector: a direct
// CELLDYNAMICS::apply on a LazyRegPop cell is not activated automatically.
struct LazyRegPop {
  static constexpr unsigned int block_size = 128;
};

// Forward declaration of the GPU cell with its default storage policy.  The
// definition is in data_struct/cell.h (under __CUDACC__), which must not
// re-state the default.  Declared after DirectPop because the default names it.
template <typename T, typename LatSet, typename TypePack,
          typename POPPOLICY = DirectPop>
class Cell;

// ---------------------------------------------------------------------------
// LazyRegPop is the third strategy: it does not move the q populations in the
// constructor but only after the flag dispatch has ruled the cell active.
//
// Eager RegPop loads *before* the flag is inspected, so a void cell pays the
// full q loads and q stores -- 152 B/cell for D3Q19 at FP32 -- for dynamics
// that then do nothing with them.  LazyRegPop adds no new PopCache arithmetic:
// csegen forwards POPPOLICY generically, so the same .ur.h specialisation
// serves all three strategies.  The task collection still has to be rebuilt
// for the cell type with tmp::RebindSelector.
// ---------------------------------------------------------------------------

}  // namespace cudev
