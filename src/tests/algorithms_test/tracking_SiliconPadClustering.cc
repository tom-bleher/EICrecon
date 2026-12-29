// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Tom Bleher

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>

#include "algorithms/digi/SiliconChargeSharing.h"
#include "algorithms/tracking/SiliconPadClustering.h"

using eicrecon::SiliconChargeSharing;
using eicrecon::SiliconPadClustering;

TEST_CASE("SiliconPadClustering::sharedOffset", "[SiliconPadClustering]") {
  const double pitch = 0.5;
  const double metal = 0.15;

  SECTION("inverts the exponential response between the metal of two pads") {
    const double lambda = 0.16;
    for (const double x : {0.08, 0.15, 0.2, 0.25}) {
      const double leading = SiliconChargeSharing::exponentialResponse(x, 0, metal, metal, lambda);
      const double neighbour =
          SiliconChargeSharing::exponentialResponse(pitch - x, 0, metal, metal, lambda);
      REQUIRE(SiliconPadClustering::sharedOffset(leading, neighbour, pitch, lambda) ==
              Catch::Approx(x).margin(1e-5));
    }
    // It does not go past the centre of the leading pad
    REQUIRE(SiliconPadClustering::sharedOffset(1., 1e-9, pitch, lambda) == 0.);
  }

  SECTION("is the energy-weighted mean without lambda") {
    REQUIRE(SiliconPadClustering::sharedOffset(3., 1., pitch, 0.) == Catch::Approx(0.125));
    REQUIRE(SiliconPadClustering::sharedOffset(1., 1., pitch, 0.) == Catch::Approx(0.25));
  }
}
