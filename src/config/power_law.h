/* This file is part of FreeLB
 *
 * Copyright (C) 2024 Yuan Man
 *
 * FreeLB is free software: you can redistribute it and/or modify it under the terms of
 * the GNU General Public License as published by the Free Software Foundation, either
 * version 3 of the License, or (at your option) any later version.
 */

// config/power_law.h

#pragma once

// Power-law (non-Newtonian) parameters.  A separate block from the free
// surface: a channel case may use the power law without a free surface, and a
// dambreak case composes both.

namespace flbcfg {

template <typename T>
struct PowerLawConfig {
  T behavior_index = T(0);
  T min_visc_coef = T(0);
  T max_visc_coef = T(0);
};

template <typename T, typename Source>
PowerLawConfig<T> readPowerLaw(const Source& src) {
  PowerLawConfig<T> cfg;
  cfg.behavior_index = src.template getValue<T>("PowerLaw", "BehaviorIndex");
  cfg.min_visc_coef = src.template getValue<T>("PowerLaw", "MInViscCoef");
  cfg.max_visc_coef = src.template getValue<T>("PowerLaw", "MaxViscCoef");
  return cfg;
}

}  // namespace flbcfg
