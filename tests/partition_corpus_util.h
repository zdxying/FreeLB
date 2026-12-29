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

// partition_corpus_util.h
#pragma once

// Deterministic active masks shared by the partition_planner unit test and
// offline benchmark. Families: 0 random box union, 1 slanted tube, 2 hollow
// shell, 3 L shape, 4 periodic slabs, 5 sparse speckles, 6 U shape, 7 thin slab.

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <random>
#include <vector>

inline std::vector<std::uint8_t> makeCorpusMask(int shape, int trial, int nx, int ny,
                                              int nz) {
  std::mt19937 rng(7777u + static_cast<std::uint32_t>(shape * 1009) +
                   static_cast<std::uint32_t>(trial * 97));
  std::vector<std::uint8_t> a(static_cast<std::size_t>(nx) * ny * nz, 0);
  auto idx = [&](int x, int y, int z) {
    return static_cast<std::size_t>(x) +
           (static_cast<std::size_t>(y) + static_cast<std::size_t>(z) * ny) *
               nx;
  };
  if (shape == 0) {
    const int nb = 2 + static_cast<int>(rng() % 5);
    for (int b = 0; b < nb; ++b) {
      const int x0 = static_cast<int>(rng() % (nx - 20));
      const int y0 = static_cast<int>(rng() % (ny - 20));
      const int z0 = static_cast<int>(rng() % (nz - 20));
      const int sx = 8 + static_cast<int>(rng() % 70);
      const int sy = 8 + static_cast<int>(rng() % 50);
      const int sz = 8 + static_cast<int>(rng() % 40);
      for (int z = z0; z < std::min(nz, z0 + sz); ++z)
        for (int y = y0; y < std::min(ny, y0 + sy); ++y)
          for (int x = x0; x < std::min(nx, x0 + sx); ++x) a[idx(x, y, z)] = 1;
    }
  } else if (shape == 1) {
    const double cy = static_cast<double>(rng() % 40);
    const double sy = 0.3 + 0.5 * (rng() % 100) / 100.0;
    const double sz = 0.2 + 0.4 * (rng() % 100) / 100.0;
    for (int z = 0; z < nz; ++z)
      for (int y = 0; y < ny; ++y)
        for (int x = 0; x < nx; ++x) {
          const double dy = y - (cy + sy * x);
          const double dz = z - (20 + sz * x);
          if (dy * dy + dz * dz < 18 * 18) a[idx(x, y, z)] = 1;
        }
  } else if (shape == 2) {
    for (int z = 0; z < nz; ++z)
      for (int y = 0; y < ny; ++y)
        for (int x = 0; x < nx; ++x) {
          const double d =
              std::pow((x - nx / 2) / 70.0, 2) +
              std::pow((y - ny / 2) / 45.0, 2) +
              std::pow((z - nz / 2) / 35.0, 2);
          if (d < 1.0 && d > 0.65) a[idx(x, y, z)] = 1;
        }
  } else if (shape == 3) {
    for (int z = 10; z < 50; ++z)
      for (int y = 10; y < 110; ++y)
        for (int x = 10; x < 40; ++x) a[idx(x, y, z)] = 1;
    for (int z = 10; z < 50; ++z)
      for (int y = 10; y < 35; ++y)
        for (int x = 10; x < 180; ++x) a[idx(x, y, z)] = 1;
  } else if (shape == 4) {
    for (int z = 0; z < nz; ++z)
      for (int y = 0; y < ny; ++y)
        for (int x = 20; x < 170; ++x)
          if (x % 17 < 3) a[idx(x, y, z)] = 1;
  } else if (shape == 5) {
    for (int z = 20; z < 76; ++z)
      for (int y = 20; y < 108; ++y)
        for (int x = 20; x < 172; ++x)
          if (rng() % 100 < 15) a[idx(x, y, z)] = 1;
  } else if (shape == 6) {
    for (int z = 20; z < 80; ++z)
      for (int y = 15; y < 115; ++y)
        for (int x = 20; x < 175; ++x)
          if (x < 50 || x >= 145 || y < 40) a[idx(x, y, z)] = 1;
  } else {
    for (int z = 0; z < nz; ++z)
      for (int y = 30; y < std::min(ny, 230); ++y)
        for (int x = 30; x < std::min(nx, 230); ++x)
          if ((x + y + z) % 5 != 0) a[idx(x, y, z)] = 1;
  }
  return a;
}
