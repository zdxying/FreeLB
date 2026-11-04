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

// voxel_map.h
// map between active voxels and cells of the AABB
// this is useful for complex geometry

#pragma once

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <utility>

#ifdef _VOX_ENABLED

class VoxelMap {
 private:
  // active voxel number
  std::size_t VoxNum;

  // voxel to AABB cell: size = VoxNum
  std::size_t* Vox_to_AABB;

  // distinguishes "not built yet" from "built and empty"
  bool _initialized;

 public:
  VoxelMap() : VoxNum(0), Vox_to_AABB(nullptr), _initialized(false) {}
  explicit VoxelMap(std::size_t voxnum)
      : VoxNum(0), Vox_to_AABB(nullptr), _initialized(false) {
    Init(voxnum);
  }

  VoxelMap(const VoxelMap& other)
      : VoxNum(other.VoxNum), Vox_to_AABB(nullptr), _initialized(other._initialized) {
    if (VoxNum > 0) {
      Vox_to_AABB = new std::size_t[VoxNum];
      std::copy(other.Vox_to_AABB, other.Vox_to_AABB + VoxNum, Vox_to_AABB);
    }
  }

  VoxelMap& operator=(const VoxelMap& other) {
    if (this == &other) return *this;
    delete[] Vox_to_AABB;
    VoxNum = other.VoxNum;
    Vox_to_AABB = nullptr;
    _initialized = other._initialized;
    if (VoxNum > 0) {
      Vox_to_AABB = new std::size_t[VoxNum];
      std::copy(other.Vox_to_AABB, other.Vox_to_AABB + VoxNum, Vox_to_AABB);
    }
    return *this;
  }

  VoxelMap(VoxelMap&& other) noexcept
      : VoxNum(other.VoxNum), Vox_to_AABB(other.Vox_to_AABB),
        _initialized(other._initialized) {
    other.VoxNum = 0;
    other.Vox_to_AABB = nullptr;
    other._initialized = false;
  }

  VoxelMap& operator=(VoxelMap&& other) noexcept {
    if (this == &other) return *this;
    delete[] Vox_to_AABB;
    VoxNum = other.VoxNum;
    Vox_to_AABB = other.Vox_to_AABB;
    _initialized = other._initialized;
    other.VoxNum = 0;
    other.Vox_to_AABB = nullptr;
    other._initialized = false;
    return *this;
  }

  ~VoxelMap() { delete[] Vox_to_AABB; }

  // Rebuild the map.  Calling Init again releases the previous buffer; an empty
  // (fully void) block is a valid built state, not the "not built" state.
  void Init(std::size_t voxnum) {
    delete[] Vox_to_AABB;
    VoxNum = voxnum;
    Vox_to_AABB = (VoxNum > 0) ? new std::size_t[VoxNum]{} : nullptr;
    _initialized = true;
  }

  void reset() {
    delete[] Vox_to_AABB;
    VoxNum = 0;
    Vox_to_AABB = nullptr;
    _initialized = false;
  }

  bool isInitialized() const { return _initialized; }
  bool empty() const { return VoxNum == 0; }

  // get idx with a bounds check in debug builds
  std::size_t operator[](std::size_t VoxId) const {
    assert(VoxId < VoxNum);
    return Vox_to_AABB[VoxId];
  }

  std::size_t* getVox_to_AABB() { return Vox_to_AABB; }
  const std::size_t* getVox_to_AABB() const { return Vox_to_AABB; }

  std::size_t getVoxNum() const { return VoxNum; }
};

#endif
