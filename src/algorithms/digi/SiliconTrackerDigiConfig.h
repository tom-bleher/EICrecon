// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2022 Whitney Armstrong, Wouter Deconinck, Sylvester Joosten, Dmitry Romanov

#pragma once

#include <edm4eic/unit_system.h>

namespace eicrecon {

struct SiliconTrackerDigiConfig {
  // sub-systems should overwrite their own
  // NB: be aware of thresholds in npsim! E.g. https://github.com/eic/npsim/pull/9/files
  double threshold = 0 * edm4eic::unit::keV;
  // Gaussian sigma of the hit time smearing
  double timeResolution = 8 * edm4eic::unit::ns;
  // if > 0, drop cells whose summed energy deposit is below this value
  double cellThreshold = 0 * edm4eic::unit::keV;
  // Gaussian sigma of the electronic noise, added to the summed energy deposit of each cell with a
  // hit before cellThreshold. Cells without a hit get no noise.
  double noise = 0 * edm4eic::unit::keV;
  // Charge counts per keV; the hit reconstruction needs the same value
  double countsPerKeV = 1;
};

} // namespace eicrecon
