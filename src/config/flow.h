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

// config/flow.h

#pragma once

#include <iostream>
#include <string>
#include <vector>

#include "config/detail.h"
#include "data_struct/Vector.h"

// Flow-specific parameters, read only by cases that solve a flow.  A
// thermal-only case does not include this header and does not need any of its
// keys.  `tol` lives here because it is the convergence criterion of this
// population field; another field reads its own tolerance key.
//
// This is an optional convenience block: a user may replace it with a struct
// of their own, and the core library never requires it.

namespace flbcfg {

template <typename T>
struct FlowConfig {
  T rho_ref = T(1);
  T kine_visc = T(0);
  T u_ini[3] = {T(0), T(0), T(0)};
  T u_max = T(0);
  T u_wall[3] = {T(0), T(0), T(0)};
  T rt = T(0);
  T tol = T(0);
};

template <typename T, typename Source>
FlowConfig<T> readFlow(const Source& src, int dim) {
  if (dim != 2 && dim != 3)
    detail::fail("dimension must be 2 or 3, got " + std::to_string(dim));

  FlowConfig<T> cfg;
  const std::vector<std::string> phys = {"Physical_Property", "Phys_Prop"};
  const std::vector<std::string> init = {"Init_Conditions", "ICs"};
  const std::vector<std::string> bc = {"Boundary_Conditions", "BCs"};
  const std::vector<std::string> lb = {"LB"};
  const std::vector<std::string> tol = {"tolerance"};

  cfg.rho_ref = src.template getValueAny<T>(phys, {"rho_ref"});
  cfg.kine_visc = src.template getValueAny<T>(phys, {"Kine_Visc"});

  // U = a, b[, c] is the canonical velocity vector; U_Ini0..2 stay accepted.
  std::vector<T> list;
  if (src.template getListAny<T>(init, {"U"}, list)) {
    detail::fillVector(cfg.u_ini, list, "[Init_Conditions] U");
  } else {
    for (int i = 0; i < dim; ++i)
      cfg.u_ini[i] =
        src.template getValueOrAny<T>(init, {detail::key("U_Ini", i)}, T(0));
  }

  // U_Max is the characteristic speed; casegen writes it as CharU under [LB].
  // Required: a missing characteristic speed would turn into a silent zero.
  cfg.u_max = src.template getValueAny<T>(
    {"Init_Conditions", "ICs", "LB"}, {"U_Max", "CharU"});

  // U_Wall = a, b[, c] (or a single value) covers the scalar legacy form and
  // the per-component Velo_Wall0..2 spelling.
  if (src.template getListAny<T>(bc, {"U_Wall"}, list)) {
    detail::fillVector(cfg.u_wall, list, "[Boundary_Conditions] U_Wall");
  } else {
    for (int i = 0; i < dim; ++i)
      cfg.u_wall[i] =
        src.template getValueOrAny<T>(bc, {detail::key("Velo_Wall", i)}, T(0));
  }

  cfg.rt = src.template getValueAny<T>(lb, {"RT"});
  cfg.tol = src.template getValueOrAny<T>(tol, {"tol"}, T(0));

  if (!(cfg.rho_ref > T(0))) detail::fail("rho_ref must be positive");
  if (!(cfg.kine_visc > T(0))) detail::fail("Kine_Visc must be positive");

  return cfg;
}

// Build a D-dimensional vector from the three components read above.  D is
// the lattice dimension (LatSet::d).
template <unsigned int D, typename T>
Vector<T, D> toVector(const T (&v)[3]) {
  Vector<T, D> out{};
  for (unsigned int i = 0; i < D; ++i) out[i] = v[i];
  return out;
}

template <typename T>
void printFlow(const FlowConfig<T>& cfg) {
  std::cout << "[Physical_Property] rho_ref " << cfg.rho_ref << ", Kine_Visc "
            << cfg.kine_visc << "\n[LB] RT " << cfg.rt << ", tol " << cfg.tol
            << "\n";
}

}  // namespace flbcfg
