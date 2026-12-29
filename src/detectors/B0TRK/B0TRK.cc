// Copyright 2022, Dmitry Romanov
// Subject to the terms in the LICENSE file found in the top-level directory.
//
//

#include <Evaluator/DD4hepUnits.h>
#include <JANA/JApplicationFwd.h>
#include <JANA/Utils/JTypeInfo.h>
#include <string>
#include <vector>
#include <edm4eic/unit_system.h>

#include "extensions/jana/JOmniFactoryGeneratorT.h"
#include "factories/digi/SiliconChargeSharing_factory.h"
#include "factories/digi/SiliconTrackerDigi_factory.h"
#include "factories/tracking/SiliconPadClustering_factory.h"
#include "factories/tracking/TrackerHitReconstruction_factory.h"

extern "C" {
void InitPlugin(JApplication* app) {
  InitJANAPlugin(app);

  using namespace eicrecon;

  // The pads of the AC-LGAD sensors share the signal: 150 um metal on a 500 um pitch. lambda is
  // tuned to the test beam of 20 um thick HPK sensors, https://arxiv.org/abs/2407.09928
  const double lambda = 0.16 * dd4hep::mm;
  app->Add(new JOmniFactoryGeneratorT<SiliconChargeSharing_factory>(
      "B0TrackerSharedHits", {"B0TrackerHits"}, {"B0TrackerSharedHits"},
      {
          .min_edep = 0.1 * edm4eic::unit::keV,
          .lambda   = static_cast<float>(lambda),
          .metal_x  = 0.15 * dd4hep::mm,
          .metal_y  = 0.15 * dd4hep::mm,
          .readout  = "B0TrackerHits",
      },
      app));

  // Digitization. In charge, for 22 fC at the MIP peak (12.3 keV in 50 um of silicon), the threshold
  // is 4 fC and the noise 0.5 fC.
  const double countsPerKeV = 10;
  app->Add(new JOmniFactoryGeneratorT<SiliconTrackerDigi_factory>(
      "B0TrackerRawHits", {"EventHeader", "B0TrackerSharedHits"},
      {"B0TrackerRawHits", "B0TrackerRawHitLinks", "B0TrackerRawHitAssociations"},
      {
          .timeResolution = 30 * edm4eic::unit::ps,
          .cellThreshold  = 2.2 * edm4eic::unit::keV,
          .noise          = 0.28 * edm4eic::unit::keV,
          .countsPerKeV   = countsPerKeV,
      },
      app));

  // Convert raw digitized hits into hits with geometry info (ready for tracking)
  app->Add(new JOmniFactoryGeneratorT<TrackerHitReconstruction_factory>(
      "B0TrackerRecHits", {"B0TrackerRawHits"}, {"B0TrackerRecHits"},
      {
          .timeResolution = 30 * edm4eic::unit::ps,
          .countsPerKeV   = countsPerKeV,
      },
      app));

  // Merge the pads of each particle into one hit for the tracking
  app->Add(new JOmniFactoryGeneratorT<SiliconPadClustering_factory>(
      "B0TrackerClusterHits", {"B0TrackerRecHits"}, {"B0TrackerClusterHits"},
      {
          .readout          = "B0TrackerHits",
          .lambda           = lambda / dd4hep::mm * edm4eic::unit::mm,
          .onePadResolution = 0.085 * edm4eic::unit::mm,
          .sharedResolution = 0.026 * edm4eic::unit::mm,
      },
      app));
}
} // extern "C"
