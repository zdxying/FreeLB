/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 */

// config/detail.h

#pragma once

#include <cstdlib>
#include <iostream>
#include <string>
#include <vector>

// Small helpers shared by the parameter blocks.  This header carries no
// physics and no file-format knowledge.

namespace flbcfg {
namespace detail {

[[noreturn]] inline void fail(const std::string& what) {
  std::cerr << "[case_config] " << what << std::endl;
  std::exit(1);
}

inline std::string key(const char* stem, int i) {
  return std::string(stem) + std::to_string(i);
}

// Fill up to three components from a comma-separated list; a missing tail is
// zero.  A list longer than three is a typo, not a fourth dimension.
template <typename T>
void fillVector(T (&out)[3], const std::vector<T>& list, const std::string& what) {
  const std::size_t n = list.size() < std::size_t(3) ? list.size() : std::size_t(3);
  if (list.size() > std::size_t(3))
    fail(what + ": expected at most 3 components, got " +
         std::to_string(list.size()));
  for (std::size_t i = 0; i < n; ++i) out[i] = list[i];
  for (std::size_t i = n; i < std::size_t(3); ++i) out[i] = T(0);
}

}  // namespace detail

// A case-specific requirement the shared readers cannot express (for example
// "this example needs BlockCellNx").
inline void require(bool ok, const std::string& what) {
  if (!ok) detail::fail(what);
}

}  // namespace flbcfg
