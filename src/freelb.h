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

#pragma once

// freelb.h -- umbrella headers for LBM.
// NOTE: the legacy PopLattice path is not wrapped here: data_struct/lattice.h(hh),
// lbm/buoyancy.h, lbm/legacy_collision.h and CA::ZhuStefanescu3D in
// ca/zhu_stefanescu3d_legacy.h(hh) must be included directly (examples/legacy/cazs3d).

// timer
#include "utils/timer.h"
// geometry
#include "geometry/geometry.h"
#include "geometry/voxel_geometry.h"
// boundary
#include "boundary/boundary.h"
#include "boundary/boundary_spec.h"
#include "boundary/patch_binding.h"
// surface-link interpolated bounce-back (host-only manager)
#include "boundary/link_bc.h"

// io
#include "io/vtkWriter.h"
#include "io/vtm_writer.h"
#include "io/ini_reader.h"
#include "io/vtu_writer.h"
// checkpoint / restart; implementation follows in freelb.hh
#include "io/checkpoint.h"
// binary voxel geometry persistence; implementation follows in freelb.hh
#include "io/geometry_file.h"
// voxel geometry construction from STL meshes and primitives
#include "io/voxel_geometry_builder.h"

#include "lbm/lattice_set.h"
// block-field statistics (FieldStatistics; used by examples/dambreak*)
#include "data_struct/field_statistics.h"
// read-only field snapshots (Snapshotter / PackedSink)
#include "data_struct/snapshot.h"
// lbm dynamics
#include "lbm/lbm.h"
// metadata adapters for the boundary tasks and managers
#include "boundary/boundary_adapters.h"
// boundary schedule validation and phase callbacks
#include "boundary/boundary_pipeline.h"

// ----------------- extended models -----------------
// (kept outside the core single-phase path but wrapped here, so examples only
// need freelb.h + freelb.hh)
// free-surface model
#include "lbm/freeSurface.h"
// STL geometry to field conversion
#include "offLattice/marchingCube.h"
// step-wise 2D data writer
#include "io/plot_writer.h"
// field checksum (regression validation)
#include "utils/field_checksum.h"

