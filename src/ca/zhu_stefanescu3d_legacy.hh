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

// Zhu-Stefanescu (Z-S) model for dendrite growth, implementations
// (legacy PopLattice path)

#pragma once

#include "ca/zhu_stefanescu3d_legacy.h"

namespace CA {

template <typename T, typename LatSet, typename RhoLatSet>
ZhuStefanescu3D<T, LatSet, RhoLatSet>::ZhuStefanescu3D(
    ZSConverter<T>& convca, RhoLattice<T>& lbmso, RhoLattice<T>& lbmth,
    PopLattice<T, LatSet>& lbmns, T psi, T theta, T phi, T epsilon,
    int siteid, int num)
    : Geo(lbmns.getGeo()),
      ConvCA(convca),
      lbmSO(lbmso),
      lbmTH(lbmth),
      Psi(psi),
      Theta(theta),
      Phi(phi),
      Epsilon(epsilon),
      SiteId(siteid),
      GT(convca.Lattice_GT_Coef),
      C0(lbmso.getLatRhoInit()),
      Tl_eq(convca.get_LatTliq(lbmso.getLatRhoInit())),
      m_l(convca.Lattice_m_Liq),
      Part_Coef(convca.Part_Coef),
      _Part_Coef(T(1) - convca.Part_Coef),
      Velocity(lbmns.getVelocityField()),
      Ni(lbmns.getGeo().getNx()),
      Nj(lbmns.getGeo().getNy()),
      Nk(lbmns.getGeo().getNz()),
      N(lbmns.getGeo().getVoxelsNum()),
      State(lbmns.getGeo().getVoxelsNum(), CAType::Fluid),
      Flag(lbmns.getGeo().getVoxelsNum(), CAFlag::None),
      Fs(lbmns.getGeo().getVoxelsNum(), T(0)),
      Delta_Fs(lbmns.getGeo().getVoxelsNum(), T(0)),
      WMC(lbmns.getGeo().getVoxels().size(), T(0)),
      Q(lbmns.getGeo().getVoxels().size(), T(0)),
      NGradFs(lbmns.getGeo().getVoxels().size(), T(0)),
      C_Solids(lbmns.getGeo().getVoxelsNum(), T(0)),
      ExcessC_(lbmns.getGeo().getVoxelsNum(), T(0)),
      ExcessC(lbmns.getGeo().getVoxelsNum(), Vector<T, RhoLatSet::q>{}) {
  Delta_Index = make_Array<int, LatSet::q>(
        [&](int i) { return latset::c<LatSet>(i) * Geo.getProjection(); });
        
  Interface.reserve(Ni * Nj * 2 + Ni * Nk * 2 + Nj * Nk * 2);
  // (cos(Ѱ) cos(Φ) - sin(Ѱ) cos(θ) sin(Φ) | sin(Ѱ) cos(θ) cos(Φ)
  // + cos(Ѱ) sin(Φ) | sin(Ѱ) sin(θ)
  // -cos(Ѱ) cos(θ) sin(Φ) - sin(Ѱ) cos(Φ) |
  // cos(Ѱ) cos(θ) cos(Φ) - sin(Ѱ) sin(Φ) | cos(Ѱ) sin(θ)
  // sin(θ) sin(Φ) | sin(θ)(-cos(Φ)) | cos(θ))
  S[0] = Vector<T, 3>(std::cos(Psi) * std::cos(Phi) - std::sin(Psi) * std::cos(Theta) * std::sin(Phi),
                      std::sin(Psi) * std::cos(Theta) * std::cos(Phi) + std::cos(Psi) * std::sin(Phi),
                      std::sin(Psi) * std::sin(Theta));
  S[1] = Vector<T, 3>(-std::cos(Psi) * std::cos(Theta) * std::sin(Phi) - std::sin(Psi) * std::cos(Phi),
                      std::cos(Psi) * std::cos(Theta) * std::cos(Phi) - std::sin(Psi) * std::sin(Phi),
                      std::cos(Psi) * std::sin(Theta));
  S[2] = Vector<T, 3>(std::sin(Theta) * std::sin(Phi), -std::sin(Theta) * std::cos(Phi), std::cos(Theta));

  S_transpose[0] = Vector<T, 3>(S[0][0], S[1][0], S[2][0]);
  S_transpose[1] = Vector<T, 3>(S[0][1], S[1][1], S[2][1]);
  S_transpose[2] = Vector<T, 3>(S[0][2], S[1][2], S[2][2]);

  // setup
  Setup(SiteId, num);
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::Setup(int id, int num) {
  // set state field from geometry flag
  Geo.forEachVoxel(Geo.getVoidflag(),
                   [&](int id) { State.SetField(id, CAType::Boundary); });
  std::cout << "[Zhu-Stefanescu CA 3D]"
            << "\n";
  // get preferred growth angle to x-axis
  std::cout << "Preferred growth angle: Pi(" << Psi / M_PI << ","
            << Theta / M_PI << "," << Phi / M_PI << ") (Z-X-Z)"
            << "\n"
            << "Part_Coef: " << Part_Coef << "\n";
  // get initial undercooling
  T Tl = lbmTH.getLatRhoInit();
  T deltaT = Tl_eq - Tl;
  std::cout << "Initial undercooling: " << deltaT << " | "
            << ConvCA.TempConv.getPhysDTemp(deltaT) << std::endl;
  const Vector<T, 3>& vox = Geo.getVoxel(id);
  // set to solid phase
  if (isType(id, CAType::Boundary)) {
    std::cout << "Warning: Setup at (" << vox[0] << ", " << vox[1] << ", "
              << vox[2] << "), CAType = Boundary" << std::endl;
  } else {
    State.SetField(id, CAType::Solid);
    Fs.SetField(id, T(1));
    Velocity.SetField(id, Vector<T, LatSet::d>{});
    lbmSO.getRhoField().SetField(id, lbmSO.getRho(id) * Part_Coef);
    std::cout << "Setup at (" << vox[0] << ", " << vox[1] << ", " << vox[2]
              << "), id = " << id << " succeeded" << std::endl;
  }
  // num neighbors
  int count = 0;
  for (int i = 1; i < num; i++) {
    int idn = Geo.template getNeighborId<LatSet>(id, i);
    if (isType(idn, CAType::Fluid)) {
      State.SetField(idn, CAType::Interface);
      Velocity.SetField(idn, Vector<T, LatSet::d>{});
      Interface.push_back(idn);
      count++;
    }
  }
  if (count != num - 1) {
    std::cout << "Warning: Incomplete neighbors setup: " << count << "/" << num
              << std::endl;
  }
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::UpdateInterface() {
  Interface.clear();
  for (int id = 0; id < N; ++id) {
    if (isType(id, CAType::Interface)) Interface.push_back(id);
  }
  // clear excessC_
  ExcessC_.getField(0).Init(T(0));
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::UpdateDeltaFs() {
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
  for (int id : Interface) {
    // deltaf is the increased solid fraction during one time step, given by:
    // deltaf = (C_eq - Cl)/(C_eq*(1-k))
    T C_eq = getC_eq(id);
    T deltaf = (C_eq - lbmSO.getRho(id)) / (C_eq * _Part_Coef);
    if (deltaf > 1) {
      const Vector<T, 3>& vox = Geo.getVoxel(id);
      std::cout << "error: at (" << vox[0] << "," << vox[1] << "," << vox[2]
                << "), id = " << id << " ,deltaf = " << deltaf << ",\t"
                << "Ceq = " << C_eq << ",\t"
                << "Cl = " << lbmSO.getRho(id) << std::endl;
      exit(-1);
    }
    deltaf = deltaf < 0 ? 0 : deltaf;
    Delta_Fs.SetField(id, deltaf);
  }
}
template <typename T, typename LatSet, typename RhoLatSet>
inline T ZhuStefanescu3D<T, LatSet, RhoLatSet>::getC_eq(int id) {
  // NOTE that m_l > 0
  T Ceq = C0 + ((Tl_eq - lbmTH.getRho(id)) - GT * WMC.get(id)) / m_l;
  if (Ceq > 1 || Ceq < 0) {
    const Vector<T, 3>& vox = Geo.getVoxel(id);
    std::cout << "error: at (" << vox[0] << "," << vox[1] << "," << vox[2]
              << "), id = " << id << " ,Ceq = " << Ceq << ",\t"
              << "Tl_eq - Tl = " << Tl_eq - lbmTH.getRho(id) << ",\t"
              << "WMC = " << WMC.get(id) << ",\t"
              << "GT * WMC.get(id) = " << GT * WMC.get(id) << std::endl;
    exit(-1);
  }
  return Ceq;
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::Grow() {
#pragma omp parallel for num_threads(Thread_Num)
  for (int id : Interface) {
    T delta_Fs = Delta_Fs.get(id);
    T Fs_temp = Fs.get(id) + delta_Fs;
    if (Fs_temp >= T(1) ||
        !hasNeighborType(
            id, static_cast<std::uint8_t>(CAType::Fluid | CAType::Interface))) {
      // get modified delta_Fs
      delta_Fs = T(1) - Fs.get(id);
      Fs.SetField(id, T(1));
      Delta_Fs.SetField(id, T(0));
      C_Solids.get(id) += Part_Coef * delta_Fs * lbmSO.getRho(id);
      // distribute excess solute to neighbors
      DistributeExcessC(id, _Part_Coef * delta_Fs * lbmSO.getRho(id));
      lbmSO.getRho(id) = C_Solids.get(id);
      Flag.SetField(id, CAFlag::toSolid);
    } else {
      Fs.SetField(id, Fs_temp);
      C_Solids.get(id) += Part_Coef * delta_Fs * lbmSO.getRho(id);
      ExcessC_.SetField(id, _Part_Coef * delta_Fs * lbmSO.getRho(id));
    }
  }
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::DistributeExcessC(int id,
                                                              T excessC) {
  std::vector<int> nbrs;
  std::vector<int> dirs;
  nbrs.reserve(RhoLatSet::q);
  dirs.reserve(RhoLatSet::q);
  T sum = T(0);
  for (int i = 1; i < RhoLatSet::q; i++) {
    int idn = id + Delta_Index[i];
    if (isType(idn, CAType::Fluid)) {
      nbrs.push_back(idn);
      dirs.push_back(i);
      sum += RhoLatSet::w[i];
    }
  }
  T inv_sum = T(1) / sum;
  if (nbrs.size() == 0) return;
  for (int i = 0; i < nbrs.size(); i++) {
    ExcessC.get(nbrs[i])[dirs[i]] = excessC * RhoLatSet::w[dirs[i]] * inv_sum;
  }
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::CollectExcessC() {
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
  for (int id = 0; id < N; ++id) {
    for (int i = 1; i < RhoLatSet::q; i++) {
      ExcessC_.get(id) += ExcessC.get(id)[i];
    }
  }
  // clear ExcessC
  ExcessC.getField(0).Init(Vector<T, RhoLatSet::q>{});
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::SimpleCapture() {
#pragma omp parallel for num_threads(Thread_Num)
  for (int id = 0; id < N; ++id) {
    if (isType(id, CAType::Fluid) && hasNeighborFlag(id, CAFlag::toSolid)) {
      Flag.SetField(id, CAFlag::toInterface);
      Velocity.SetField(id, Vector<T, LatSet::d>{});
    }
  }
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::TypeConversion() {
#pragma omp parallel for num_threads(Thread_Num)
  for (int id = 0; id < N; ++id) {
    if (isFlag(id, CAFlag::toInterface)) {
      State.SetField(id, CAType::Interface);
    } else if (isFlag(id, CAFlag::toSolid)) {
      State.SetField(id, CAType::Solid);
    }
    // clear flag
    Flag.SetField(id, CAFlag::None);
  }
}

// get wmc based on neighbor solid fraction gradient
template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::UpdateNGradFs() {
  FDM3D<T> FDM3D_gradFs(Geo, Fs.getField());
  constexpr T lim = std::numeric_limits<T>::epsilon() * 1e3;
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
  for (int id = 0; id < N; ++id) {
    // gradient of solid fraction
    Vector<T, 3> gradFs = FDM3D_gradFs.grad(id);
    T normgradFs = gradFs.getnorm();
    // if (normgradFs < std::numeric_limits<T>::epsilon())
    if (normgradFs < lim) {
      NGradFs.template SetField<0>(id, T(0));
      NGradFs.template SetField<1>(id, T(0));
      NGradFs.template SetField<2>(id, T(0));
      Q.SetField(id, T(0));
    } else {
      NGradFs.template SetField<0>(id, gradFs[0] / normgradFs);
      NGradFs.template SetField<1>(id, gradFs[1] / normgradFs);
      NGradFs.template SetField<2>(id, gradFs[2] / normgradFs);
      Q.SetField(id, std::pow(NGradFs.getField(0)[id], 4) +
                         std::pow(NGradFs.getField(1)[id], 4) +
                         std::pow(NGradFs.getField(2)[id], 4));
    }
  }
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::UpdateWMC() {
  // Curvature in the crystal frame: H' = S^T H S; see header for the formula.
  UpdateNGradFs();

  FDM3D<T> FDM3D_nx(Geo, NGradFs.getField(0));
  FDM3D<T> FDM3D_ny(Geo, NGradFs.getField(1));
  FDM3D<T> FDM3D_nz(Geo, NGradFs.getField(2));
  FDM3D<T> FDM3D_Q(Geo, Q.getField());

  // ny_x = nx_y, nz_x = nx_z, nz_y = ny_z;
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
  for (int id : Interface) {
    // get transformed n
    Vector<T, 3> n =
        Vector<T, 3>(NGradFs.getField(0)[id], NGradFs.getField(1)[id],
                     NGradFs.getField(2)[id]);
    Vector<T, 3> ntrans = Vector<T, 3>(S_transpose[0] * n, S_transpose[1] * n,
                                       S_transpose[2] * n);
    // get partial derivatives of n
    T nx_x = FDM3D_nx.p_x(id);
    T ny_y = FDM3D_ny.p_y(id);
    T nz_z = FDM3D_nz.p_z(id);
    T nx_y = FDM3D_nx.p_y(id);
    T nx_z = FDM3D_nx.p_z(id);
    T ny_z = FDM3D_ny.p_z(id);
    // Hessian matrix
    Vector<T, 3> Hcolumn1 = Vector<T, 3>(nx_x, nx_y, nx_z);
    Vector<T, 3> Hcolumn2 = Vector<T, 3>(nx_y, ny_y, ny_z);
    Vector<T, 3> Hcolumn3 = Vector<T, 3>(nx_z, ny_z, nz_z);

    T nx_xtrans = S_transpose[0] * Hcolumn1 * S[0][0] +
                  S_transpose[0] * Hcolumn2 * S[1][0] +
                  S_transpose[0] * Hcolumn3 * S[2][0];
    T ny_ytrans = S_transpose[1] * Hcolumn1 * S[0][1] +
                  S_transpose[1] * Hcolumn2 * S[1][1] +
                  S_transpose[1] * Hcolumn3 * S[2][1];
    T nz_ztrans = S_transpose[2] * Hcolumn1 * S[0][2] +
                  S_transpose[2] * Hcolumn2 * S[1][2] +
                  S_transpose[2] * Hcolumn3 * S[2][2];
    T nx_ytrans = S_transpose[0] * Hcolumn1 * S[0][1] +
                  S_transpose[0] * Hcolumn2 * S[1][1] +
                  S_transpose[0] * Hcolumn3 * S[2][1];
    T nx_ztrans = S_transpose[0] * Hcolumn1 * S[0][2] +
                  S_transpose[0] * Hcolumn2 * S[1][2] +
                  S_transpose[0] * Hcolumn3 * S[2][2];
    T ny_ztrans = S_transpose[1] * Hcolumn1 * S[0][2] +
                  S_transpose[1] * Hcolumn2 * S[1][2] +
                  S_transpose[1] * Hcolumn3 * S[2][2];

    T nx3 = 4 * std::pow(ntrans[0], 3);
    T ny3 = 4 * std::pow(ntrans[1], 3);
    T nz3 = 4 * std::pow(ntrans[2], 3);

    T wmc_ =
        (3 * Epsilon - 1) * (nx_xtrans + ny_ytrans + nz_ztrans) -
        48 * Epsilon *
            (std::pow(ntrans[0], 2) * nx_xtrans + std::pow(ntrans[1], 2) * ny_ytrans +
             std::pow(ntrans[2], 2) * nz_ztrans) +
        12 * Epsilon * Q.get(id) * (nx_xtrans + ny_ytrans + nz_ztrans) +
        12 * Epsilon *
            (ntrans[0] * FDM3D_Q.p_x(id) + ntrans[1] * FDM3D_Q.p_y(id) +
             ntrans[2] * FDM3D_Q.p_z(id));
    WMC.SetField(id, wmc_);
  }
}

template <typename T, typename LatSet, typename RhoLatSet>
void ZhuStefanescu3D<T, LatSet, RhoLatSet>::UpdateWMC_() {
  UpdateNGradFs();

  FDM3D<T> FDM3D_nx(Geo, NGradFs.getField(0));
  FDM3D<T> FDM3D_ny(Geo, NGradFs.getField(1));
  FDM3D<T> FDM3D_nz(Geo, NGradFs.getField(2));
  FDM3D<T> FDM3D_Q(Geo, Q.getField());
  // ny_x = nx_y, nz_x = nx_z, nz_y = ny_z;
#pragma omp parallel for num_threads(Thread_Num) schedule(static)
  for (int id : Interface) {
    T nx = NGradFs.getField(0)[id];
    T ny = NGradFs.getField(1)[id];
    T nz = NGradFs.getField(2)[id];
    // get partial derivatives of n
    T nx_x = FDM3D_nx.p_x(id);
    T ny_y = FDM3D_ny.p_y(id);
    T nz_z = FDM3D_nz.p_z(id);

    T wmc_ = (3 * Epsilon - 1) * (nx_x + ny_y + nz_z) -
             48 * Epsilon * (nx * nx * nx_x + ny * ny * ny_y + nz * nz * nz_z) +
             12 * Epsilon * Q.get(id) * (nx_x + ny_y + nz_z) +
             12 * Epsilon *
                 (nx * FDM3D_Q.p_x(id) + ny * FDM3D_Q.p_y(id) +
                  nz * FDM3D_Q.p_z(id));
    WMC.SetField(id, wmc_);
  }
}

}  // namespace CA