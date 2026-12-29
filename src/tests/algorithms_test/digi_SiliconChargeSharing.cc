// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 ePIC Collaboration

#include <catch2/catch_approx.hpp>
#include <catch2/catch_test_macros.hpp>
#include <cmath>

#include "algorithms/digi/SiliconChargeSharing.h"

using eicrecon::SiliconChargeSharing;

TEST_CASE("SiliconChargeSharing::integralGaus integrates a normal distribution",
          "[SiliconChargeSharing]") {
  // Standard normal coverage: +-1 sigma, +-2 sigma, +-3 sigma
  REQUIRE(SiliconChargeSharing::integralGaus(0.F, 1.F, -1.F, 1.F) ==
          Catch::Approx(0.682689).epsilon(1e-5));
  REQUIRE(SiliconChargeSharing::integralGaus(0.F, 1.F, -2.F, 2.F) ==
          Catch::Approx(0.954500).epsilon(1e-5));
  REQUIRE(SiliconChargeSharing::integralGaus(0.F, 1.F, -3.F, 3.F) ==
          Catch::Approx(0.997300).epsilon(1e-5));

  // Half of the distribution on either side of the mean
  REQUIRE(SiliconChargeSharing::integralGaus(0.F, 1.F, 0.F, 100.F) ==
          Catch::Approx(0.5).epsilon(1e-6));
  REQUIRE(SiliconChargeSharing::integralGaus(0.F, 1.F, -100.F, 0.F) ==
          Catch::Approx(0.5).epsilon(1e-6));

  // Scale and shift invariance: the result depends only on (lim - mean) / sd
  REQUIRE(SiliconChargeSharing::integralGaus(5.F, 2.F, 3.F, 7.F) ==
          Catch::Approx(SiliconChargeSharing::integralGaus(0.F, 1.F, -1.F, 1.F)).epsilon(1e-6));

  // Adjacent intervals add up and the whole line integrates to one
  const float left  = SiliconChargeSharing::integralGaus(0.3F, 0.5F, -10.F, 0.F);
  const float right = SiliconChargeSharing::integralGaus(0.3F, 0.5F, 0.F, 10.F);
  REQUIRE(left + right == Catch::Approx(1.0).epsilon(1e-6));

  // sd <= 0 is a point at the mean, counted in the half-open interval (low_lim, up_lim]
  REQUIRE(SiliconChargeSharing::integralGaus(0.F, 0.F, -1.F, 1.F) == 1.F);
  REQUIRE(SiliconChargeSharing::integralGaus(2.F, 0.F, -1.F, 1.F) == 0.F);
  REQUIRE(SiliconChargeSharing::integralGaus(-1.F, 0.F, -1.F, 1.F) == 0.F); // mean == low_lim
  REQUIRE(SiliconChargeSharing::integralGaus(1.F, 0.F, -1.F, 1.F) == 1.F);  // mean == up_lim
  REQUIRE(SiliconChargeSharing::integralGaus(0.F, -1.F, -1.F, 1.F) == 1.F); // negative sd
  // Splitting at the mean assigns the point to exactly one side
  REQUIRE(SiliconChargeSharing::integralGaus(0.F, 0.F, -1.F, 0.F) +
              SiliconChargeSharing::integralGaus(0.F, 0.F, 0.F, 1.F) ==
          1.F);
}

TEST_CASE("SiliconChargeSharing::exponentialResponse falls off from the edge of the metal",
          "[SiliconChargeSharing]") {
  // 150 um metal, lambda = 160 um, in mm
  const auto response = [](float dx, float dy) {
    return SiliconChargeSharing::exponentialResponse(dx, dy, 0.15F, 0.15F, 0.16F);
  };
  REQUIRE(response(0.F, 0.F) == 1.F);
  REQUIRE(response(0.07F, -0.07F) == 1.F);
  // Halfway between two pads of 500 um pitch both see the same signal
  REQUIRE(response(0.25F, 0.F) == Catch::Approx(std::exp(-0.175F / 0.16F)));
  REQUIRE(response(-0.25F, 0.F) == response(0.25F, 0.F));
  REQUIRE(response(0.F, 0.25F) == response(0.25F, 0.F));
  // At a corner the distance is measured diagonally
  REQUIRE(response(0.25F, 0.25F) == Catch::Approx(std::exp(-std::hypot(0.175F, 0.175F) / 0.16F)));
}
