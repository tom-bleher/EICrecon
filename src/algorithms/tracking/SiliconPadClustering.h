// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Tom Bleher

#pragma once

#include <DD4hep/Segmentations.h>
#include <DDRec/CellIDPositionConverter.h>
#include <DDSegmentation/CartesianGridXY.h>
#include <algorithms/algorithm.h>
#include <edm4eic/TrackerHitCollection.h>
#include <string>
#include <string_view>

#include "algorithms/interfaces/WithPodConfig.h"
#include "algorithms/tracking/SiliconPadClusteringConfig.h"

namespace eicrecon {

using SiliconPadClusteringAlgorithm =
    algorithms::Algorithm<algorithms::Input<edm4eic::TrackerHitCollection>,
                          algorithms::Output<edm4eic::TrackerHitCollection>>;

/// Merges touching pads into one hit. Along each axis, the position is taken between the column of
/// pads with the largest signal and its larger neighbour. The output are tracker hits, so that the
/// track seeding and the track finding can both use them. The cell ID, the time and the raw hit are
/// those of the pad with the largest signal.
class SiliconPadClustering : public SiliconPadClusteringAlgorithm,
                             public WithPodConfig<SiliconPadClusteringConfig> {

public:
  SiliconPadClustering(std::string_view name)
      : SiliconPadClusteringAlgorithm{
            name, {"inputPadHits"}, {"outputClusterHits"}, "merge touching pads into one hit"} {}

  void init() final;
  void process(const Input&, const Output&) const final;

  /// Distance of a hit from the centre of the leading pad towards its neighbour, for their signals
  /// leading >= neighbour > 0. For signals that fall as exp(-d/lambda) with the distance d to the
  /// metal, this does not depend on the size of the metal.
  static double sharedOffset(double leading, double neighbour, double pitch, double lambda);

private:
  const dd4hep::rec::CellIDPositionConverter* m_converter = nullptr;
  dd4hep::Segmentation m_seg;
  const dd4hep::DDSegmentation::CartesianGridXY* m_grid = nullptr;
};

} // namespace eicrecon
