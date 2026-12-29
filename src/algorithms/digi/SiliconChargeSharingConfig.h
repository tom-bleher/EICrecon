// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2024 Souvik Paul

#pragma once

#include <iostream>
#include <string>

namespace eicrecon {

struct SiliconChargeSharingConfig {
  // Parameters of Silicon signal generation
  // determines the meaning of sigma_sharingx and y.
  // rel means relative, so charge sharing range = sigma_sharingx * cell_width_x, etc for y
  // abs means absolute, charge sharing range = sigma_shargeingx directly
  enum class ESigmaMode { abs = 0, rel = 1 } sigma_mode = ESigmaMode::abs;
  float sigma_sharingx;
  float sigma_sharingy;
  float min_edep;
  // If lambda > 0, the response of an AC-LGAD pad is used instead of the Gaussian: the full signal on
  // the metal of the pad, and exp(-d/lambda) at a distance d from its edge. The signals of the pads
  // do not add up to the deposited energy. DD4hep length units.
  float lambda  = 0;
  float metal_x = 0;
  float metal_y = 0;
  std::string readout;
};

inline std::istream& operator>>(std::istream& in,
                                SiliconChargeSharingConfig::ESigmaMode& sigmaMode) {
  std::string s;
  in >> s;
  // stringifying the enums causes them to be converted to integers before conversion to strings
  if (s == "abs" or s == "0") {
    sigmaMode = SiliconChargeSharingConfig::ESigmaMode::abs;
  } else if (s == "rel" or s == "1") {
    sigmaMode = SiliconChargeSharingConfig::ESigmaMode::rel;
  } else {
    in.setstate(std::ios::failbit); // Set the fail bit if the input is not valid
  }

  return in;
}
inline std::ostream& operator<<(std::ostream& out,
                                const SiliconChargeSharingConfig::ESigmaMode& sigmaMode) {
  switch (sigmaMode) {
  case SiliconChargeSharingConfig::ESigmaMode::abs:
    out << "abs";
    break;
  case SiliconChargeSharingConfig::ESigmaMode::rel:
    out << "rel";
    break;
  default:
    out.setstate(std::ios::failbit);
  }
  return out;
}

} // namespace eicrecon
