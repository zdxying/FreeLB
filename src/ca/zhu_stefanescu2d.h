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

// Zhu-Stefanescu (Z-S) model for dendrite growth
// Virtual front tracking model for the quantitative modeling
// of dendritic growth in solidification of alloys 2007
#pragma once

#include <atomic>

#include "ca/cazs.h"
#include "data_struct/block_lattice.h"
#include "lbm/lattice_set.h"
#include "data_struct/fdm_solver.h"
#include "utils/util.h"

// curvature of Solid-Liquid interface, K is calculated by:
//  K = ((df/dx)^2 + (df/dy)^2)^(-3/2) *
// (2*df/dx*df/dy*d^2f/dxdy - (df/dx)^2*d^2f/dy^2 - (df/dy)^2*d^2f/dx^2)
// f(x,y) is the solid fraction

// function accounting for the anisotropy of the surface tension
// g(phi, theta) = 1 - delta * cos(4*(phi - theta))
// where: delta is the anisotropy coefficient, manually chosen
// phi is growth angle to x-axis, which can be calculated by solid fraction:
// phi = arctan(df/dy / df/dx), i.e., tan(phi) = df/dy / df/dx
// theta is the preferred growth angle to x-axis
// then: g(theta) = 1 - delta * cos(4*arctan(df/dy / df/dx) - 4*theta)

// the driving force for dendritic growth is considered to be controlled by
// the difference between local interface equilibrium composition and
// local actual liquid composition
// deltaf is the increased solid fraction during one time step, given by:
// deltaf = (C_eq - Cl)/(C_eq*(1-k)), where:
// C_eq is the interface equilibrium composition, given by:
// C_eq = C0 + [(T_interface - Tl_eq) + GT*K*g(theta)] / m
// C0 is the initial composition,
// Cl is the actual liquid composition
// k is the partition coefficient

// rejected solute in an interface cell at each timestep
// deltaC = C_l(1-k)*deltaf

// virtual interface tracking scheme:
// Lphi = cellsize/max(|cos(phi)|, |sin(phi)|), where cellsize = 1
// Lphi is measured from cell center along the direction normal to local SL
// interface, position of the sharp SL interface Ip is given by:
// Ip = Lphi * fs, by connecting the point Ip of all interface cells,
// the sharp interface can thus be obtained

// nucleation: use single nucleation
// capture: virtual interface tracking scheme


namespace CA {

namespace latsetdata {
// lattice set for discrete velocity
template <unsigned int D, unsigned int Q>
__constexpr__ Vector<int, D> c[Q] = {};

// lattice set for weight
// we have to use Fraction here not template typename T
// cause partial specialization of variable template is not allowed
template <unsigned int D, unsigned int Q>
__constexpr__ Fraction<> w[Q] = {};

// lattice set for opposite direction
template <unsigned int D, unsigned int Q>
__constexpr__ int opp[Q] = {};


// D2Q4
template <>
__constexpr__ Vector<int, 2> c<2, 4>[4] = {{0, -1}, {-1, 0}, {1, 0}, {0, 1}};

template <>
__constexpr__ Fraction<> w<2, 4>[4] = {{1, 4}, {1, 4}, {1, 4}, {1, 4}};

template <>
__constexpr__ int opp<2, 4>[4] = {3, 2, 1, 0};

// D2Q8
template <>
__constexpr__ Vector<int, 2> c<2, 8>[8] = {{-1, -1}, {0, -1}, {1, -1}, {-1, 0},
                                          {1, 0},   {-1, 1}, {0, 1},  {1, 1}};

template <>
__constexpr__ Fraction<> w<2, 8>[8] = {{1, 20}, {1, 5},  {1, 20}, {1, 5},
                                     {1, 5},  {1, 20}, {1, 5},  {1, 20}};

template <>
__constexpr__ int opp<2, 8>[8] = {7, 6, 5, 4, 3, 2, 1, 0};


}  // namespace latsetdata

namespace latset{

// lattice set functions
template <unsigned int D, unsigned int Q>
constexpr const Vector<int, D>& c(unsigned int i) {
  return latsetdata::c<D, Q>[i];
}

template <typename T, unsigned int D, unsigned int Q>
constexpr T w(unsigned int i) {
  return latsetdata::w<D, Q>[i].template operator()<T>();
}

template <unsigned int D, unsigned int Q>
constexpr int opp(unsigned int i) {
  return latsetdata::opp<D, Q>[i];
}

// lattice set functions using LatSet template
template <typename LatSet>
constexpr const Vector<int, LatSet::d>& c(unsigned int i) {
#ifdef __CUDA_ARCH__
  return c<LatSet::d, LatSet::q>(i);
#else
  return LatSet::c[i];
#endif
}

template <typename LatSet>
constexpr typename LatSet::FloatType w(unsigned int i) {
#ifdef __CUDA_ARCH__
  return w<typename LatSet::FloatType, LatSet::d, LatSet::q>(i);
#else
  return LatSet::w[i];
#endif
}

template <typename LatSet>
constexpr int opp(unsigned int i) {
#ifdef __CUDA_ARCH__
  return opp<LatSet::d, LatSet::q>(i);
#else
  return LatSet::opp[i];
#endif
}

}

// D2Q4
template <typename T>
struct D2Q4 : public Basic_Lattice_Set<2, 4> {
  static constexpr unsigned int d = 2;
  static constexpr unsigned int q = 4;
  using FloatType = T;
  static constexpr Vector<int, 2> c[q] = {{0, -1}, {-1, 0}, {1, 0}, {0, 1}};
  static constexpr T w[q] = {T(1) / T(4), T(1) / T(4), T(1) / T(4), T(1) / T(4)};
  static constexpr int opp[q] = {3, 2, 1, 0};
};

// D2Q8
template <typename T>
struct D2Q8 : public Basic_Lattice_Set<2, 8> {
  static constexpr unsigned int d = 2;
  static constexpr unsigned int q = 8;
  using FloatType = T;
  static constexpr Vector<int, 2> c[q] = {{-1, -1}, {0, -1}, {1, -1}, {-1, 0},
                                          {1, 0},   {-1, 1}, {0, 1},  {1, 1}};
  static constexpr T w[q] = {T(1) / T(20), T(1) / T(5),  T(1) / T(20), T(1) / T(5),
                             T(1) / T(5),  T(1) / T(20), T(1) / T(5),  T(1) / T(20)};
  static constexpr int opp[q] = {7, 6, 5, 4, 3, 2, 1, 0};
};

// define unique CA Field
struct STATEBase : public FieldBase<1> {};
struct FSBase : public FieldBase<1> {};
struct DELTAFSBase : public FieldBase<1> {};
struct CURVATUREBase : public FieldBase<1> {};
struct CSOLIDSBase : public FieldBase<1> {};
struct PREEXCESSCBase : public FieldBase<1> {};
struct EXCESSCBase : public FieldBase<1> {};


using STATE = GenericField<GenericArray<CAType>, STATEBase>;
template <typename T>
using FS = GenericField<GenericArray<T>, FSBase>;
template <typename T>
using DELTAFS = GenericField<GenericArray<T>, DELTAFSBase>;
template <typename T>
using CURVATURE = GenericField<GenericArray<T>, CURVATUREBase>;
template <typename T>
using CSOLIDS = GenericField<GenericArray<T>, CSOLIDSBase>;
template <typename T>
using PREEXCESSC = GenericField<GenericArray<T>, PREEXCESSCBase>;
template <typename T>
using EXCESSC = GenericField<GenericArray<T>, EXCESSCBase>;

template <typename T>
using CAFIELDS = TypePack<STATE, FS<T>, DELTAFS<T>, CURVATURE<T>, CSOLIDS<T>,
                          PREEXCESSC<T>, EXCESSC<T>, TEMPINIT<T>, CONCINIT<T>>;
template <typename T>
using REFFIELDS = TypePack<VELOCITY<T, 2>, CONC<T>, TEMP<T>>;
template <typename T>
using FIELDPACK = TypePack<CAFIELDS<T>, REFFIELDS<T>>;
template <typename T>
using ALLFIELDS = typename ExtractFieldPack<FIELDPACK<T>>::mergedpack;

template <typename T, typename LatSet>
class BlockZhuStefanescu2D : public BlockLatticeBase<T, LatSet, ALLFIELDS<T>> {
 private:

  ZSConverter<T>& ConvCA;
  // preferred growth angle to x-axis, manually chosen
  T Theta;
  // anisotropy coefficient, manually chosen
  T delta;
  // Gibbs-Thomson coefficient
  T GT;
  // initial composition C0
  // low limit of temperature
  // slope of liquidus line
  T m_l;
  // partition coefficient
  T Part_Coef;
  // (1 - partition coefficient)
  T _Part_Coef;
  // equilibrium liquidus temperature at the initial composition C0
  T Tl_eq;

  // interface cells
  std::vector<std::size_t> Interface;
  // solid count
  // std::size_t SolidCount;



 public:
  template <typename... FIELDPTRS>
  BlockZhuStefanescu2D(Block2D<T>& geo, ZSConverter<T>& convca,
                       std::tuple<FIELDPTRS...> fieldptrs, T delta, T theta);
  ~BlockZhuStefanescu2D() {}

  std::uint8_t getLevel() const { return this->BlockGeo.getLevel(); }
  std::size_t getSolidCount() const { 
    std::size_t SolidCount{};
    for (int j = this->getOverlap(); j < this->getNy() - this->getOverlap(); ++j) {
      for (int i = this->getOverlap(); i < this->getNx() - this->getOverlap(); ++i) {
        std::size_t id = i + j * this->getNx();
        if (util::isFlag(this->template getField<STATE>().get(id), CAType::Solid)) {
          ++SolidCount;
        }
      }
    }
    return SolidCount; 
  }

  // get field data
  std::vector<std::size_t>& getInterface() { return Interface; }
  const std::vector<std::size_t>& getInterfaceConst() const { return Interface; }
  // setup
  void Setup(std::size_t id, int num);
  void UpdateInterface();
  void UpdateCurvature(T limit = 4);
  // get C_eq, interface equilibrium composition
  T getC_eq(std::size_t id);
  // get anisotropy function g(theta)
  T getanisotropy(std::size_t id);
  // get interface normal to x-axis
  T getPhi(std::size_t id);

  void UpdateDeltaFs();

  void Grow();

  void DistributeExcessC();
  void SimpleCapture();

  void apply_grow() {
    UpdateInterface();
    UpdateCurvature();
    UpdateDeltaFs();
    Grow();
    DistributeExcessC();
  }

  bool hasNeighborType(std::size_t id, std::uint8_t type) const;
};

template <typename T, typename CALatSet>
class BlockZhuStefanescu2DManager
    : public BlockLatticeManagerBase<T, CALatSet, FIELDPACK<T>> {
 public:
      
 private:
  std::vector<BlockZhuStefanescu2D<T, CALatSet>> BlockZS;

  std::vector<std::vector<std::size_t>*> Interfaces;

  ZSConverter<T>& ConvCA;

  // preferred growth angle to x-axis, manually chosen
  T Theta;
  // anisotropy coefficient, manually chosen
  T delta;

  // --- CA Field ---
  // communication needed:
  // state field, solid fraction field, collected excess C field

  // block-local field:
  // delta solid fraction field, curvature of Solid-Liquid interface, Solid phase
  // composition, pre streamed excess C field

  // total solid count
  // std::size_t SolidCount;

 public:
  template <typename INITVALUEPACK, typename... FIELDPTRTYPES>
  BlockZhuStefanescu2DManager(BlockGeometry2D<T>& blockgeo, ZSConverter<T>& convca, T delta_,
                              T theta, INITVALUEPACK& initvalues,
                              FIELDPTRTYPES*... fieldptrs)
      : BlockLatticeManagerBase<T, CALatSet, FIELDPACK<T>>(blockgeo, initvalues, fieldptrs...),
        ConvCA(convca), Theta(theta), delta(delta_){
    // create BlockZhuStefanescu2D
    for (int i = 0; i < this->BlockGeo.getBlockNum(); ++i) {
      BlockZS.emplace_back(this->BlockGeo.getBlock(i), ConvCA,
                           ExtractFieldPtrs<T, CALatSet, FIELDPACK<T>>::getFieldPtrTuple(
                             i, this->Fields, this->FieldPtrs),
                           delta, Theta);
    }
    // init Interfaces
    for (auto& zs : BlockZS) {
      Interfaces.push_back(&(zs.getInterface()));
    }
  }

  void CAFieldDataInit(BlockGeometryHelper2D<T>& GeoHelper) {
    // data transfer
    // StateFM.InitCopy(GeoHelper, CAType::Boundary);
    this->template getField<FS<T>>().InitAndComm(GeoHelper);
    this->template getField<CSOLIDS<T>>().InitAndComm(GeoHelper);
    this->template getField<EXCESSC<T>>().InitAndComm(GeoHelper);

    // field init without data transfer
    this->template getField<DELTAFS<T>>().Init(T(0));
    this->template getField<CURVATURE<T>>().Init(T(0));
    this->template getField<PREEXCESSC<T>>().Init(T(0));

    // init non-field data:  TEMPINIT<T>, CONCINIT<T>
    auto tempinit = this->template getField<TEMPINIT<T>>().getBlockField(0).get();
    this->template getField<DELTAFS<T>>().NonFieldInit(tempinit);
    auto concinit = this->template getField<CONCINIT<T>>().getBlockField(0).get();
    this->template getField<CURVATURE<T>>().NonFieldInit(concinit);
  }

  void Init() {
    BlockZS.clear();
    for (int i = 0; i < this->BlockGeo.getBlockNum(); ++i) {
      BlockZS.emplace_back(this->BlockGeo.getBlock(i), ConvCA,
                           ExtractFieldPtrs<T, CALatSet, FIELDPACK<T>>::getFieldPtrTuple(
                             i, this->Fields, this->FieldPtrs),
                           delta, Theta);
    }
    // init Interfaces
    Interfaces.clear();
    for (auto& zs : BlockZS) {
      Interfaces.push_back(&(zs.getInterface()));
    }
  }

  void Setup(std::size_t SiteId, int num = CALatSet::q) {
    // find block to setup
    std::size_t blockid{};
    std::vector<int> nums;
    nums.resize(this->BlockGeo.getBlockNum(), 0);

    Vector<T, 2> loc_t = this->BlockGeo.getLoc_t(SiteId);
    for (int i = 0; i < this->BlockGeo.getBlockNum(); ++i) {
      if (this->BlockGeo.getBlock(i).getBaseBlock().isInside(loc_t)) {
        blockid = this->BlockGeo.getBlock(i).getIndex_t(loc_t);
        nums[i] = num;
        break;
      }
    }

    std::cout << "[Zhu-Stefanescu 2D CA]" << std::endl;
    // get preferred growth angle to x-axis
    std::cout << "preferred growth angle: " << Theta / M_PI << " Pi" << std::endl;
    // get initial undercooling
    // Tl(latth.getLatRhoInit()), Tl_eq(convca.get_LatTliq(latso.getLatRhoInit()))
    T Tl_eq = ConvCA.get_LatTliq(this->template getField<CONCINIT<T>>().getBlockField(0).get());
    T deltaT = Tl_eq - this->template getField<TEMPINIT<T>>().getBlockField(0).get();
    std::cout << "Initial undercooling: " << deltaT << " | "
              << ConvCA.TempConv.getPhysDTemp(deltaT) << std::endl;

    for (int i = 0; i < this->BlockGeo.getBlockNum(); ++i) {
      BlockZS[i].Setup(blockid, nums[i]);
    }

    Communicate();
    for (auto& zs : BlockZS) {
      zs.SimpleCapture();
    }
    Communicate();
  }

  std::vector<std::vector<std::size_t>*>& getInterfaces() { return Interfaces; }


  void Apply_SimpleCapture() {
#pragma omp parallel for num_threads(Thread_Num)
    for (auto& zs : BlockZS) {
      zs.apply_grow();
    }
    Communicate();
#pragma omp parallel for num_threads(Thread_Num)
    for (auto& zs : BlockZS) {
      zs.SimpleCapture();
    }
  }

  void Communicate() {
    // State field
    this->template getField<STATE>().NormalCommunicate();
    // Fs field
    this->template getField<FS<T>>().NormalCommunicate();
    // ExcessC produced in this block's halo must be added to the neighbour's
    // owned cell; the scatter clears the halo so repeated calls are harmless.
    this->template getField<EXCESSC<T>>().NormalScatterAddCommunicate();
  }

  std::size_t getInterfaceNum() {
    std::size_t num = 0;
    for (auto& vec : Interfaces) {
      num += vec->size();
    }
    return num;
  }
  std::size_t getSolidCount() {
    std::size_t SolidCount{};
    for (auto& zs : BlockZS) {
      SolidCount += zs.getSolidCount();
    }
    return SolidCount;
  }

  T getSolidFraction() const {
    std::size_t SolidCount{};
    std::size_t EqCellCount{};
  #pragma omp parallel for num_threads(Thread_Num) reduction(+ : SolidCount, EqCellCount)
    for (auto& zs : BlockZS) {
      unsigned int level = static_cast<unsigned int>(zs.getLevel());
      unsigned int denominator = std::pow(2, level);
      EqCellCount += static_cast<std::size_t>((zs.getNx()-2*zs.getOverlap())*(zs.getNy()-2*zs.getOverlap()) / denominator);
      SolidCount += static_cast<std::size_t>(zs.getSolidCount() / denominator);
    }
    return static_cast<T>(SolidCount) / static_cast<T>(EqCellCount);
  }

  // True when any interface cell is within `margin` cells of its block base
  // boundary.  The example uses it to trigger a refinement check between the
  // periodic RefineCheckStep samples; MPI ranks reduce it because the geometry
  // rebuild and its collectives must be entered by every rank.
  bool HasInterfaceNearBlockBoundary(int margin = 2) const {
    bool local = false;
    for (const BlockZhuStefanescu2D<T, CALatSet>& zs : BlockZS) {
      const int overlap = zs.getOverlap();
      const int Nx = zs.getNx();
      const int Ny = zs.getNy();
      const int baseNx = Nx - 2 * overlap;
      const int baseNy = Ny - 2 * overlap;
      for (std::size_t id : zs.getInterfaceConst()) {
        const int i = static_cast<int>(id % static_cast<std::size_t>(Nx));
        const int j = static_cast<int>(id / static_cast<std::size_t>(Nx));
        if (i - overlap < margin || (overlap + baseNx - 1) - i < margin ||
            j - overlap < margin || (overlap + baseNy - 1) - j < margin) {
          local = true;
          break;
        }
      }
      if (local) break;
    }
#ifdef MPI_ENABLED
    if (mpi().getSize() > 1) {
      int l = local ? 1 : 0;
      int g = 0;
      MPI_Allreduce(&l, &g, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
      local = (g != 0);
    }
#endif
    return local;
  }

  bool WillRefineBlockCells(BlockGeometryHelper2D<T>& GeoHelper) {
    const std::uint8_t LevelLimit = GeoHelper.getLevelLimit();
    bool willrefine = false;
    std::vector<std::uint8_t> hasSolid(GeoHelper.getBlockCells().size(), std::uint8_t{});
#pragma omp parallel for num_threads(Thread_Num)
    for (std::size_t icell = 0; icell < GeoHelper.getBlockCells().size(); ++icell) {
      // cell block
      const BasicBlock<T, 2>& cellblock = GeoHelper.getBlockCell(icell);
      if (cellblock.getLevel() <= LevelLimit) {
        T voxsize = cellblock.getVoxelSize();
        // find corresponding block
        for (int iblock = 0; iblock < this->BlockGeo.getBlockNum(); ++iblock) {
          const BasicBlock<T, 2>& block = this->BlockGeo.getBlock(iblock);
          const BasicBlock<T, 2>& baseblock =
            this->BlockGeo.getBlock(iblock).getBaseBlock();
          if (isOverlapped(cellblock, baseblock)) {
            // get CA State field
            const GenericArray<CAType>& StateF =
              this->template getField<STATE>().getBlockField(iblock).getField(0);
            const AABB<T, 2> intsec = getIntersection(cellblock, baseblock);
            int Nx = static_cast<int>(std::round(intsec.getExtension()[0] / voxsize));
            int Ny = static_cast<int>(std::round(intsec.getExtension()[1] / voxsize));
            // block start
            Vector<T, 2> blockstart = intsec.getMin() - block.getMin();
            int blockstartx = static_cast<int>(std::round(blockstart[0] / voxsize));
            int blockstarty = static_cast<int>(std::round(blockstart[1] / voxsize));

            for (int iy = 0; iy < Ny; ++iy) {
              for (int ix = 0; ix < Nx; ++ix) {
                std::size_t idblock =
                  (iy + blockstarty) * block.getNx() + ix + blockstartx;
                if (util::isFlag(StateF[idblock], CAType::Solid | CAType::Interface)) {
                  hasSolid[icell] = std::uint8_t(1);
                  // exit for loop
                  ix = Nx;
                  iy = Ny;
                }
              }
            }
          }
        }
      }
    }
#ifdef MPI_ENABLED
    // Every rank runs the same block-cell tagging; a rank-local solid mask
    // would make the geometry rebuild diverge between ranks.
    if (mpi().getSize() > 1) {
      MPI_Allreduce(MPI_IN_PLACE, hasSolid.data(),
                    static_cast<int>(hasSolid.size()), MPI_UNSIGNED_CHAR, MPI_MAX,
                    MPI_COMM_WORLD);
    }
#endif
    GeoHelper.TagRefineLayer(hasSolid, willrefine);

    return willrefine;
  }
};
}  // namespace CA
