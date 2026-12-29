// SPDX-License-Identifier: LGPL-3.0-or-later
// Copyright (C) 2026 Tom Bleher

#include "SiliconPadClustering.h"

#include <DD4hep/Detector.h>
#include <DD4hep/Objects.h>
#include <DD4hep/Readout.h>
#include <DD4hep/VolumeManager.h>
#include <DDSegmentation/BitFieldCoder.h>
#include <Evaluator/DD4hepUnits.h>
#include <algorithms/geo.h>
#include <edm4eic/CovDiag3f.h>
#include <edm4hep/Vector3f.h>
#include <algorithm>
#include <cmath>
#include <cstddef>
#include <gsl/pointers>
#include <map>
#include <stdexcept>
#include <tuple>
#include <utility>
#include <vector>

namespace eicrecon {

void SiliconPadClustering::init() {
  m_converter = algorithms::GeoSvc::instance().cellIDPositionConverter();
  m_seg       = algorithms::GeoSvc::instance().detector()->readout(m_cfg.readout).segmentation();
  m_grid      = dynamic_cast<const dd4hep::DDSegmentation::CartesianGridXY*>(m_seg.segmentation());
  if (m_grid == nullptr) {
    throw std::runtime_error("SiliconPadClustering needs a CartesianGridXY segmentation");
  }
}

double SiliconPadClustering::sharedOffset(double leading, double neighbour, double pitch,
                                          double lambda) {
  if (lambda > 0) {
    return std::max(0.5 * (pitch - lambda * std::log(leading / neighbour)), 0.);
  }
  return pitch * neighbour / (leading + neighbour);
}

void SiliconPadClustering::process(const Input& input, const Output& output) const {
  using dd4hep::mm;
  const auto [pads] = input;
  auto [clusters]   = output;

  const auto& decoder = *m_grid->decoder();
  const auto& field_x = m_grid->fieldNameX();
  const auto& field_y = m_grid->fieldNameY();

  std::multimap<dd4hep::CellID, std::size_t> pads_in_cell;
  for (std::size_t i = 0; i < pads->size(); ++i) {
    pads_in_cell.emplace((*pads)[i].getCellID(), i);
  }

  // Position along an axis (DD4hep units) and its variance (mm^2), from the signal per column. The
  // column of the leading pad has the index and the centre given.
  const auto position = [this](const std::map<long, double>& signals, long index, double centre,
                               double pitch) {
    const auto lead = std::ranges::max_element(signals, {}, [](const auto& s) { return s.second; });
    double neighbour = 0;
    int side         = 0;
    for (const int d : {-1, 1}) {
      const auto it = signals.find(lead->first + d);
      if (it != signals.end() && it->second > neighbour) {
        neighbour = it->second;
        side      = d;
      }
    }
    double x = centre + static_cast<double>(lead->first - index) * pitch;
    if (side != 0) {
      x += side * sharedOffset(lead->second, neighbour, pitch, m_cfg.lambda * mm);
    }
    const double resolution = signals.size() == 1  ? m_cfg.onePadResolution
                              : signals.size() < 4 ? m_cfg.sharedResolution
                                                   : 0.;
    return std::pair{x, static_cast<float>(resolution > 0 ? resolution * resolution
                                                          : pitch * pitch / (12. * mm * mm))};
  };

  std::vector<bool> used(pads->size(), false);
  for (std::size_t first = 0; first < pads->size(); ++first) {
    if (used[first]) {
      continue;
    }

    // Collect the pads that are connected to this one
    std::vector<std::size_t> cluster{first};
    used[first] = true;
    for (std::size_t next = 0; next < cluster.size(); ++next) {
      const auto pad = (*pads)[cluster[next]];
      const auto ix  = decoder.get(pad.getCellID(), field_x);
      const auto iy  = decoder.get(pad.getCellID(), field_y);
      for (int dx = -1; dx <= 1; ++dx) {
        for (int dy = -1; dy <= 1; ++dy) {
          dd4hep::CellID neighbour = pad.getCellID();
          decoder.set(neighbour, field_x, ix + dx);
          decoder.set(neighbour, field_y, iy + dy);
          const auto [begin, end] = pads_in_cell.equal_range(neighbour);
          for (auto it = begin; it != end; ++it) {
            if (!used[it->second] &&
                std::abs((*pads)[it->second].getTime() - pad.getTime()) < m_cfg.deltaT) {
              used[it->second] = true;
              cluster.push_back(it->second);
            }
          }
        }
      }
    }

    // Signal per column and per row of pads
    double edep     = 0;
    std::size_t top = first;
    std::map<long, double> columns;
    std::map<long, double> rows;
    for (const auto i : cluster) {
      const auto pad = (*pads)[i];
      edep += pad.getEdep();
      columns[decoder.get(pad.getCellID(), field_x)] += pad.getEdep();
      rows[decoder.get(pad.getCellID(), field_y)] += pad.getEdep();
      if (pad.getEdep() > (*pads)[top].getEdep()) {
        top = i;
      }
    }
    const auto pad   = (*pads)[top];
    const auto local = m_seg.position(pad.getCellID());
    const auto [x, var_x] =
        position(columns, decoder.get(pad.getCellID(), field_x), local.x(), m_grid->gridSizeX());
    const auto [y, var_y] =
        position(rows, decoder.get(pad.getCellID(), field_y), local.y(), m_grid->gridSizeY());

    const auto global =
        m_converter->findContext(pad.getCellID())->localToWorld(dd4hep::Position(x, y, local.z()));
    auto hit = clusters->create(pad.getCellID(),
                                edm4hep::Vector3f{static_cast<float>(global.x() / mm),
                                                  static_cast<float>(global.y() / mm),
                                                  static_cast<float>(global.z() / mm)},
                                // in the frame of the sensor, as in TrackerHitReconstruction
                                edm4eic::CovDiag3f{var_x, var_y, 0.F}, pad.getTime(),
                                pad.getTimeError(), static_cast<float>(edep), 0.F);
    hit.setRawHit(pad.getRawHit());
  }
  debug("Merged {} pads into {} hits", pads->size(), clusters->size());
}

} // namespace eicrecon
