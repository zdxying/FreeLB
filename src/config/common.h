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
 * without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
 * PARTICULAR PURPOSE. See the GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License along with FreeLB. If
 * not, see <https://www.gnu.org/licenses/>.
 *
 */

// config/common.h

#pragma once

#include <iostream>
#include <string>
#include <vector>

#include "config/detail.h"

// The block every case shares, independent of the physics: grid, thread
// count, run length, checkpointing and the work directory.  It does not know
// about velocity, density, temperature or a relaxation time.  A physics block
// (config/flow.h, or a user-defined struct) is composed beside it; `tol` is
// deliberately not here, because each population field may need its own
// convergence criterion.
//
// `Source` is any key/value reader with the methods used below --
// hasAny, getValue<T>, getValueAny<T>, getValueOr<T>, getValueOrAny<T>.
// io/ini_reader.h is one such source; this header does not include it.

namespace flbcfg {

template <typename T>
struct GridConfig {
  int N[3] = {0, 0, 0};    // N[2] is 1 in 2D
  T cell_len = T(1);
  bool from_file = false;  // [Mesh] supplied Ni/Nj/Nk/Cell_Len
  int block_cell_len = 0;  // cells per block edge, 0 if not given
  int block_cell_nx = 0;   // blocks per edge (legacy cavref semantic)
};

struct RunConfig {
  int max_step = 0;
  int output_step = 1;
};

struct CheckpointConfig {
  int restart = 0;
  int checkpoint_step = 0;
  std::string restart_dir = "./ckpt";
};

template <typename T>
struct CommonConfig {
  int dim = 2;
  int thread_num = 1;
  GridConfig<T> grid;
  RunConfig run;
  CheckpointConfig checkpoint;
  std::string work_dir;  // empty when [workdir] is absent
};

namespace detail {

template <typename T, typename Source>
void readGrid(const Source& src, CommonConfig<T>& cfg,
              const std::vector<std::string>& mesh, bool required) {
  const bool has_nx = src.hasAny(mesh, {"Ni", "Nx"});
  const bool has_len = src.hasAny(mesh, {"Cell_Len"});
  cfg.grid.from_file = has_nx || has_len;

  if (!cfg.grid.from_file) {
    if (required)
      detail::fail("no grid: add [Mesh] Ni/Nj/Cell_Len or supply a geometry file");
    return;
  }

  cfg.grid.N[0] = src.template getValueAny<int>(mesh, {"Ni", "Nx"});
  cfg.grid.N[1] = src.template getValueAny<int>(mesh, {"Nj", "Ny"});
  cfg.grid.N[2] = cfg.dim == 3
                    ? src.template getValueAny<int>(mesh, {"Nk", "Nz"})
                    : 1;
  cfg.grid.cell_len = src.template getValueAny<T>(mesh, {"Cell_Len"});
}

}  // namespace detail

// grid_required = false allows [Mesh] to omit Ni/Nj/Nk/Cell_Len; the caller
// then calls reconcileGrid() once the geometry record has been read.
template <typename T, typename Source>
CommonConfig<T> readCommon(const Source& src, int dim, bool grid_required = true) {
  if (dim != 2 && dim != 3)
    detail::fail("dimension must be 2 or 3, got " + std::to_string(dim));

  CommonConfig<T> cfg;
  cfg.dim = dim;

  const std::vector<std::string> mesh = {"Mesh"};
  const std::vector<std::string> parallel = {"parallel"};
  const std::vector<std::string> sim = {"Simulation_Settings"};
  const std::vector<std::string> work = {"workdir"};

  cfg.thread_num =
    src.template getValueOrAny<int>(parallel, {"thread_num"}, 1);
  detail::readGrid<T>(src, cfg, mesh, grid_required);

  cfg.grid.block_cell_len =
    src.template getValueOrAny<int>(mesh, {"BlockCellLen"}, 0);
  cfg.grid.block_cell_nx =
    src.template getValueOrAny<int>(mesh, {"BlockCellNx"}, 0);
  // BlockCellLen counts cells per block edge, BlockCellNx counts blocks per
  // edge: one name for both would silently change the decomposition.
  if (cfg.grid.block_cell_len > 0 && cfg.grid.block_cell_nx > 0)
    detail::fail("[Mesh] give BlockCellLen (cells per block) or BlockCellNx "
                 "(blocks per edge), not both");
  if (src.hasAny(mesh, {"BlockCellLen"}) && cfg.grid.block_cell_len <= 0)
    detail::fail("[Mesh] BlockCellLen must be positive");
  if (src.hasAny(mesh, {"BlockCellNx"}) && cfg.grid.block_cell_nx <= 0)
    detail::fail("[Mesh] BlockCellNx must be positive");

  cfg.run.max_step = src.template getValueAny<int>(sim, {"TotalStep"});
  cfg.run.output_step = src.template getValueOrAny<int>(sim, {"OutputStep"}, 1);
  cfg.checkpoint.restart = src.template getValueOrAny<int>(sim, {"Restart"}, 0);
  cfg.checkpoint.checkpoint_step =
    src.template getValueOrAny<int>(sim, {"CheckpointStep"}, 0);
  cfg.checkpoint.restart_dir = src.template getValueOrAny<std::string>(
    sim, {"RestartDir"}, std::string("./ckpt"));
  cfg.work_dir = src.template getValueOrAny<std::string>(
    work, {"workdir_", "workdir"}, std::string());

  // A grid of zero or a non-positive cell size, thread count or step count is
  // a typo in the input, not a case to run.
  if (cfg.grid.from_file || grid_required) {
    for (int d = 0; d < dim; ++d)
      if (cfg.grid.N[d] <= 0)
        detail::fail("[Mesh] N[" + std::to_string(d) + "] must be positive");
    if (!(cfg.grid.cell_len > T(0)))
      detail::fail("[Mesh] Cell_Len must be positive");
  }
  if (cfg.thread_num < 1) detail::fail("[parallel] thread_num must be positive");
  if (cfg.run.max_step < 0) detail::fail("TotalStep must not be negative");
  if (cfg.run.output_step < 1) detail::fail("OutputStep must be positive");

  return cfg;
}

// Use the geometry record as the grid when [Mesh] omitted it.  When [Mesh] did
// supply the grid, this only cross-checks the two descriptions.
template <typename T>
bool reconcileGrid(CommonConfig<T>& cfg, int nx, int ny, int nz, T cell_len) {
  if (!cfg.grid.from_file) {
    cfg.grid.N[0] = nx;
    cfg.grid.N[1] = ny;
    cfg.grid.N[2] = cfg.dim == 3 ? nz : 1;
    cfg.grid.cell_len = cell_len;
    return true;
  }
  const int want_k = cfg.dim == 3 ? nz : 1;
  return cfg.grid.N[0] == nx && cfg.grid.N[1] == ny && cfg.grid.N[2] == want_k &&
         cfg.grid.cell_len == cell_len;
}

template <typename T>
void printCommon(const CommonConfig<T>& cfg) {
  std::cout << "[Mesh] " << cfg.grid.N[0] << " x " << cfg.grid.N[1];
  if (cfg.dim == 3) std::cout << " x " << cfg.grid.N[2];
  std::cout << ", Cell_Len " << cfg.grid.cell_len;
  if (cfg.grid.block_cell_len > 0)
    std::cout << ", BlockCellLen " << cfg.grid.block_cell_len;
  if (cfg.grid.block_cell_nx > 0)
    std::cout << ", BlockCellNx " << cfg.grid.block_cell_nx;
  std::cout << "\n[Simulation_Settings] TotalStep " << cfg.run.max_step
            << ", OutputStep " << cfg.run.output_step << "\nRestart "
            << (cfg.checkpoint.restart ? "on" : "off") << ", CheckpointStep "
            << cfg.checkpoint.checkpoint_step << ", RestartDir "
            << cfg.checkpoint.restart_dir << "\n";
  if (!cfg.work_dir.empty()) std::cout << "workdir " << cfg.work_dir << "\n";
#ifdef _OPENMP
  std::cout << "Running on " << cfg.thread_num << " threads\n";
#endif
}

}  // namespace flbcfg
