// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Tom Bleher

#pragma once

#include <edm4eic/unit_system.h>
#include <string>

namespace eicrecon {

struct SiliconPadClusteringConfig {
  std::string readout;
  // Pads that touch, including diagonally, form a cluster if their times are closer than deltaT
  double deltaT = 1 * edm4eic::unit::ns;
  // Decay length of the pad signal away from its metal, as in SiliconChargeSharing. If > 0, the
  // position between two pads comes from the ratio of their signals, otherwise from the
  // energy-weighted mean.
  double lambda = 0 * edm4eic::unit::mm;
  // Position resolution along an axis for clusters one pad wide, and for clusters two or three pads
  // wide. Wider clusters, and a value of 0, get pitch/sqrt(12).
  double onePadResolution = 0 * edm4eic::unit::mm;
  double sharedResolution = 0 * edm4eic::unit::mm;
};

} // namespace eicrecon
