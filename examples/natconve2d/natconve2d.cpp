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

// natconve2d.cpp

// Natural convection in a 2D square cavity.
//
// The left wall is held at Th and the right wall at Tl; the top and bottom
// walls are adiabatic.  The flow is driven by the Boussinesq buoyancy force
// computed from the temperature field (D2Q5) and added to the D2Q9 flow
// lattice as a Guo force term.

#include <functional>

#include "freelb.h"
#include "freelb.hh"
#include "config/common.h"
#include "config/flow.h"

using T = FLOAT;
using LatSet0 = D2Q9<T>;
using LatSet1 = D2Q5<T>;

/*----------------------------------------------
                Simulation Parameters
-----------------------------------------------*/
// geometry
int Ni;
int Nj;
T Cell_Len;
int BlockCellLen;
int Thread_Num;
// physical properties
T rho_ref;    // g/mm^3
T Kine_Visc;  // mm^2/s kinematic viscosity
T TDiff;      // mm^2/s thermal diffusivity
T Ra;         // Rayleigh number
// init conditions
T Temp_Ini;                    // K
Vector<T, 2> U_Ini;            // mm/s
T U_Max;                       // mm/s
// bcs
T Th;                          // K hot wall
T Tl;                          // K cold wall
// simulation settings
T RT;
int MaxStep;
int OutputStep;
T tol;

// Thermal collision: temperature is the computed moment of the thermal
// populations, while the advecting velocity belongs to the coupled flow
// lattice.  moment::rhoU would write both moments back into its own fields and
// overwrite the flow velocity.
template <typename CELL>
struct ThermalMomentum {
  using T = typename CELL::FloatType;
  using LatSet = typename CELL::LatticeSet;

  __any__ static inline void apply(CELL& cell, T& rho, Vector<T, LatSet::d>& u) {
    rho = T{};
    for (unsigned int i = 0; i < LatSet::q; ++i) rho += cell[i];
    cell.template get<typename CELL::GenericRho>() = rho;
    u = cell.template get<VELOCITY<T, LatSet::d>>();
  }
};

void readParam() {
  iniReader reader("natconve2d.ini");
  flbcfg::CommonConfig<T> common = flbcfg::readCommon<T>(reader, 2);
  flbcfg::FlowConfig<T> flow = flbcfg::readFlow<T>(reader, 2);

  Thread_Num = common.thread_num;
  Ni = common.grid.N[0];
  Nj = common.grid.N[1];
  Cell_Len = common.grid.cell_len;
  BlockCellLen = common.grid.block_cell_len;
  flbcfg::require(BlockCellLen > 0, "[Mesh] BlockCellLen is required");

  rho_ref = flow.rho_ref;
  Kine_Visc = flow.kine_visc;
  U_Ini = flbcfg::toVector<2>(flow.u_ini);
  U_Max = flow.u_max;
  RT = flow.rt;
  MaxStep = common.run.max_step;
  OutputStep = common.run.output_step;
  tol = flow.tol;

  TDiff = reader.getValue<T>("Physical_Property", "TDiff");
  Ra = reader.getValue<T>("Physical_Property", "Ra");
  Temp_Ini = reader.getValue<T>("Init_Conditions", "Temp_Ini");
  Th = reader.getValue<T>("Init_Conditions", "Th");
  Tl = reader.getValue<T>("Init_Conditions", "Tl");

  flbcfg::require(TDiff > T(0), "[Physical_Property] TDiff must be positive");
  flbcfg::require(Ra > T(0), "[Physical_Property] Ra must be positive");
  flbcfg::require(Th > Tl, "[Init_Conditions] Th must be greater than Tl");
  flbcfg::require(Temp_Ini >= Tl && Temp_Ini <= Th,
                  "[Init_Conditions] Temp_Ini must lie between Tl and Th");

  IF_MPI_RANK(0) {
    std::cout << "------------Simulation Parameters:-------------\n" << std::endl;
    flbcfg::printCommon(common);
    flbcfg::printFlow(flow);
    std::cout << "[Thermal] TDiff " << TDiff << ", Ra " << Ra << ", Th " << Th
              << ", Tl " << Tl << ", Temp_Ini " << Temp_Ini << "\n";
    std::cout << "----------------------------------------------" << std::endl;
    reader.reportUnused();
  }
}

int main(int argc, char* argv[]) {
  constexpr std::uint8_t VoidFlag = std::uint8_t(1);
  constexpr std::uint8_t AABBFlag = std::uint8_t(2);
  constexpr std::uint8_t BouncebackFlag = std::uint8_t(4);
  constexpr std::uint8_t HotWallFlag = std::uint8_t(8);
  constexpr std::uint8_t ColdWallFlag = std::uint8_t(16);

  mpi().init(&argc, &argv);

  MPI_DEBUG_WAIT;

  Printer::Print_BigBanner(std::string("Initializing..."));

  readParam();

  // ------------------ define converters ------------------
  BaseConverter<T> BaseConv(LatSet0::cs2);
  BaseConv.ConvertFromRT(Cell_Len, RT, rho_ref, Ni * Cell_Len, U_Max, Kine_Visc);

  TempConverter<T> TempConv(LatSet1::cs2, BaseConv, Temp_Ini);
  TempConv.ConvertTempFromTDiff_with_Ra(Tl, Th, TDiff, Ra);

  UnitConvManager<T> ConvManager(&BaseConv, &TempConv);
  ConvManager.Check_and_Print();

  // ------------------ define geometry ------------------
  AABB<T, 2> cavity(Vector<T, 2>{}, Vector<T, 2>{T(Ni) * Cell_Len, T(Nj) * Cell_Len});
  AABB<T, 2> leftwall(Vector<T, 2>{}, Vector<T, 2>{Cell_Len, T(Nj) * Cell_Len});
  AABB<T, 2> rightwall(Vector<T, 2>{T(Ni - 1) * Cell_Len, T(0)},
                       Vector<T, 2>{T(Ni) * Cell_Len, T(Nj) * Cell_Len});

  BlockGeometryHelper2D<T> GeoHelper(Ni, Nj, cavity, Cell_Len, BlockCellLen);
  GeoHelper.CreateBlocks();
  GeoHelper.AdaptiveOptimization(mpi().getSize());
  GeoHelper.LoadBalancing(mpi().getSize());
  BlockGeometry2D<T> Geo(GeoHelper);

  // ------------------ define flag field ------------------
  // One flag field describes both lattices: the left and right wall cells are
  // recoloured so the thermal boundaries can hold different temperatures,
  // while the flow boundary covers the union of all wall flags.
  BlockFieldManager<FLAG, T, 2> FlagFM(Geo, VoidFlag);
  FlagFM.forEach(cavity,
                 [&](FLAG& field, std::size_t id) { field.SetField(id, AABBFlag); });
  FlagFM.template SetupBoundary<LatSet0>(cavity, BouncebackFlag);
  FlagFM.forEach(leftwall, [&](FLAG& field, std::size_t id) {
    if (util::isFlag(field.get(id), BouncebackFlag)) field.SetField(id, HotWallFlag);
  });
  FlagFM.forEach(rightwall, [&](FLAG& field, std::size_t id) {
    if (util::isFlag(field.get(id), BouncebackFlag)) field.SetField(id, ColdWallFlag);
  });

  vtmo::ScalarWriter FlagWriter("flag", FlagFM);
  vtmo::vtmWriter<T, 2> GeoWriter("GeoFlag", Geo, 1);
  GeoWriter.addWriterSet(FlagWriter);
  GeoWriter.WriteBinary();

  // ------------------ define lattice ------------------
  // flow
  using NSFIELDS = TypePack<RHO<T>, VELOCITY<T, 2>, POP<T, LatSet0::q>, SCALARFORCE<T>>;
  using NSCELL = Cell<T, LatSet0, NSFIELDS>;
  Vector<T, 2> LatU_Ini = BaseConv.getLatticeU(U_Ini);
  ValuePack NSInitValues(BaseConv.getLatRhoInit(), LatU_Ini, T{}, T{});
  BlockLatticeManager<T, LatSet0, NSFIELDS> NSLattice(Geo, NSInitValues, BaseConv);

  // temperature: it reads the flow velocity and owns no velocity field
  using TEMPFIELDS = TypePack<TEMP<T>, POP<T, LatSet1::q>, RHOINIT<T>, GBETA<T>>;
  using TEMPFIELDREFS = TypePack<VELOCITY<T, 2>>;
  using TEMPFIELDPACK = TypePack<TEMPFIELDS, TEMPFIELDREFS>;
  using TEMPCELL = Cell<T, LatSet1, ExtractFieldPack<TEMPFIELDPACK>::mergedpack>;
  ValuePack TEMPInitValues(TempConv.getLatRhoInit(), T{}, TempConv.getLatRhoInit(),
                           TempConv.getLattice_gbeta());
  BlockLatticeManager<T, LatSet1, TEMPFIELDPACK> THLattice(
    Geo, TEMPInitValues, TempConv, &NSLattice.getField<VELOCITY<T, 2>>());

  // fixed wall temperatures: the anti-bounce-back boundary reads this field
  const T LatT_Hot = TempConv.getLatticeRho(Th);
  const T LatT_Cold = TempConv.getLatticeRho(Tl);
  THLattice.getField<TEMP<T>>().forEach(
    leftwall, [&](auto& field, std::size_t id) { field.SetField(id, LatT_Hot); });
  THLattice.getField<TEMP<T>>().forEach(
    rightwall, [&](auto& field, std::size_t id) { field.SetField(id, LatT_Cold); });

  // ------------------ define bcs ------------------
  // flow: no-slip on every wall (the left/right walls are also fixed-temperature
  // cells for the thermal lattice)
  using NSBoundary =
    BBLikeFixedBlockBdManager<bounceback::normal<NSCELL>,
                              BlockLatticeManager<T, LatSet0, NSFIELDS>,
                              BlockFieldManager<FLAG, T, 2>>;
  NSBoundary NS_BB("NS_BB", NSLattice, FlagFM,
                   BouncebackFlag | HotWallFlag | ColdWallFlag, VoidFlag);

  // temperature: adiabatic top/bottom, fixed value left/right
  using THBoundary =
    BBLikeFixedBlockBdManager<bounceback::normal<TEMPCELL>,
                              BlockLatticeManager<T, LatSet1, TEMPFIELDPACK>,
                              BlockFieldManager<FLAG, T, 2>>;
  THBoundary TH_BB("TH_BB", THLattice, FlagFM, BouncebackFlag, VoidFlag);
  using THFixedBoundary =
    BBLikeFixedBlockBdManager<bounceback::anti_O2<TEMPCELL>,
                              BlockLatticeManager<T, LatSet1, TEMPFIELDPACK>,
                              BlockFieldManager<FLAG, T, 2>>;
  THFixedBoundary TH_HOT("TH_HOT", THLattice, FlagFM, HotWallFlag, VoidFlag);
  THFixedBoundary TH_COLD("TH_COLD", THLattice, FlagFM, ColdWallFlag, VoidFlag);

  // ------------------ define task / dynamics ------------------
  using NSBulkTask =
    tmp::Key_TypePair<AABBFlag,
                      collision::BGKForce<
                        moment::forcerhoU<NSCELL, force::ScalarForce<NSCELL>, true>,
                        equilibrium::SecondOrder<NSCELL>, force::ScalarForce<NSCELL>>>;
  using NSTaskSelector = TaskSelector<std::uint8_t, NSCELL, NSBulkTask>;

  using THBulkTask =
    tmp::Key_TypePair<AABBFlag,
                      collision::BGK<ThermalMomentum<TEMPCELL>,
                                     equilibrium::SecondOrder<TEMPCELL>>>;
  using THTaskSelector = TaskSelector<std::uint8_t, TEMPCELL, THBulkTask>;

  // buoyancy: add g*beta*(T - T_init) to the vertical force on flow cells
  using THBuoyancyTask = tmp::Key_TypePair<AABBFlag, force::Buoyancy<NSCELL, TEMPCELL>>;
  using THBuoyancySelector =
    CoupledTaskSelector<std::uint8_t, NSCELL, TEMPCELL, THBuoyancyTask>;
  BlockLatManagerCoupling THBuoyancy(NSLattice, THLattice);

  // ------------------ define writers ------------------
  vtmo::PhysScalarWriter TWriter(
    "Temperature", THLattice.getField<TEMP<T>>(),
    std::bind(&TempConverter<T>::getPhysRho, &TempConv, std::placeholders::_1));
  vtmo::PhysVectorWriter VWriter(
    "Velocity", NSLattice.getField<VELOCITY<T, 2>>(),
    std::bind(&BaseConverter<T>::template getPhysU<LatSet0::d>, &BaseConv,
              std::placeholders::_1));
  vtmo::vtmWriter<T, 2> Writer("natconve2d", Geo, 1);
  Writer.addWriterSet(TWriter, VWriter);

  // ------------------ run ------------------
  THLattice.EnableToleranceRho();
  T res = T(1);

  Timer MainLoopTimer;
  Timer OutputTimer;

  Writer.WriteBinary(MainLoopTimer());

  Printer::Print_BigBanner(std::string("Start Calculation..."));

  while (MainLoopTimer() < MaxStep && res > tol) {
    // force from the temperature of the previous step
    NSLattice.getField<SCALARFORCE<T>>().InitValue(T{});
    THBuoyancy.ApplyCellDynamics<THBuoyancySelector>(MainLoopTimer(), FlagFM);

    // flow
    NSLattice.ApplyCellDynamics<NSTaskSelector>(FlagFM);
    NSLattice.Stream();
    NS_BB.Apply(MainLoopTimer());
    NSLattice.getField<POP<T, LatSet0::q>>().Communicate(MainLoopTimer());

    // temperature
    THLattice.ApplyCellDynamics<THTaskSelector>(FlagFM);
    THLattice.Stream();
    TH_BB.Apply(MainLoopTimer());
    TH_HOT.Apply(MainLoopTimer());
    TH_COLD.Apply(MainLoopTimer());
    THLattice.getField<POP<T, LatSet1::q>>().Communicate(MainLoopTimer());

    ++MainLoopTimer;
    ++OutputTimer;

    if (MainLoopTimer() % OutputStep == 0) {
      NSLattice.getField<VELOCITY<T, 2>>().Communicate();
      THLattice.getField<TEMP<T>>().Communicate();

      res = THLattice.getToleranceRho(-1);
      OutputTimer.Print_InnerLoopPerformance(Geo.getOwnedCellNum(), OutputStep);
      Printer::Print_Res<T>(res);
      Printer::Endl();
      Writer.WriteBinary(MainLoopTimer());
    }
  }

  NSLattice.getField<VELOCITY<T, 2>>().Communicate();
  THLattice.getField<TEMP<T>>().Communicate();
  Writer.WriteBinary(MainLoopTimer());

  Printer::Print_BigBanner(std::string("Calculation Complete!"));
  MainLoopTimer.Print_MainLoopPerformance(Geo.getOwnedCellNum(), Geo.getTotalCellNum());
  Printer::Print("Total PhysTime", BaseConv.getPhysTime(MainLoopTimer()));
  Printer::Endl();

  return 0;
}
