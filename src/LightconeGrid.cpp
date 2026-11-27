// SPDX-License-Identifier: GPL-2.0-or-later
/********************************************************************
 * Copyright (C) 2026 by Simone Sartori, simone.sartori@inaf.it     *
 *                                                                  *
 * This program is free software; you can redistribute it and/or    *
 * modify it under the terms of the GNU General Public License as   *
 * published by the Free Software Foundation; either version 2 of   *
 * the License, or (at your option) any later version.              *
 *                                                                  *
 * This program is distributed in the hope that it will be useful,  *
 * but WITHOUT ANY WARRANTY; without even the implied warranty of   *
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the    *
 * GNU General Public License for more details.                     *
 *                                                                  *
 * You should have received a copy of the GNU General Public        *
 * License along with this program; if not, write to the Free       *
 * Software Foundation, Inc., 51 Franklin Street, Fifth Floor,      *
 * Boston, MA 02110-1301 USA.                                       *
 ********************************************************************/

#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <exception>
#include <iterator>
#include <limits>
#include <memory>
#include <sstream>
#include <string>
#include <vector>

#include "meshsearch/MeshGrid.h"
#include "otswap/Maths.h"

#include "internal.h"

namespace {

  constexpr double kPi = 3.14159265358979323846;
  constexpr double kTwoPi = 2. * kPi;
  constexpr double kHalfPi = kPi / 2.;
  constexpr std::int64_t kMaxBins = std::int64_t(1) << 20;
  constexpr std::uint64_t kEmpty = std::numeric_limits<std::uint64_t>::max();

  std::string num (const double x)
  {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out.precision(17);
    out << x;
    return out.str();
  }

  double fold (const double ra)
  {
    double folded = std::fmod(ra, kTwoPi);
    if (folded < 0.) folded += kTwoPi;
    if (folded >= kTwoPi) folded = 0.;
    return folded + 0.;
  }

  std::uint64_t bits (const double x)
  {
    std::uint64_t b;
    std::memcpy(&b, &x, sizeof b);
    return b;
  }

  double value (const std::uint64_t b)
  {
    double x;
    std::memcpy(&x, &b, sizeof x);
    return x;
  }

  void atomic_min (std::atomic<std::uint64_t>& a, const std::uint64_t v)
  {
    std::uint64_t current = a.load(std::memory_order_relaxed);
    while (v < current && !a.compare_exchange_weak(current, v, std::memory_order_relaxed)) {}
  }

  void atomic_max (std::atomic<std::uint64_t>& a, const std::uint64_t v)
  {
    std::uint64_t current = a.load(std::memory_order_relaxed);
    while (v > current && !a.compare_exchange_weak(current, v, std::memory_order_relaxed)) {}
  }

  std::string limit_message (const std::string& grid, const std::string& what)
  {
    return grid + " would need more than " + std::to_string(bitvf::internal::kMaxCellsAxis) + " " + what +
           "; increase the divergence cell size";
  }

}


// ============================================================================


bitvf::internal::LightconeExtent bitvf::internal::lightcone_extent (const std::vector<double>& tracersSky,
                                                                    const std::vector<std::uint8_t>& inMask,
                                                                    const std::vector<std::uint8_t>& inCut,
                                                                    const std::vector<double>& randomsSky,
                                                                    const otswap::DistanceTable* distances)
{
  const std::int64_t nTracers = (std::int64_t)(tracersSky.size() / 3);
  const std::int64_t nRandoms = (std::int64_t)(randomsSky.size() / 3);
  auto kept = [&] (const std::int64_t i) {
    return (inMask.empty() || inMask[(std::size_t)i]) && (inCut.empty() || inCut[(std::size_t)i]);
  };

  std::int64_t n = 0;
  double zMin = std::numeric_limits<double>::infinity(), zMax = -zMin;
  double decMin = zMin, decMax = zMax;
#pragma omp parallel for schedule(static) reduction(+:n) reduction(min:zMin, decMin) reduction(max:zMax, decMax)
  for (std::int64_t i = 0; i < nTracers + nRandoms; ++i) {
    const double* p = i < nTracers ? &tracersSky[3*(std::size_t)i] : &randomsSky[3*(std::size_t)(i - nTracers)];
    if (i < nTracers && !kept(i)) continue;
    ++n;
    zMin = std::min(zMin, p[2]);
    zMax = std::max(zMax, p[2]);
    decMin = std::min(decMin, p[1]);
    decMax = std::max(decMax, p[1]);
  }
  if (n == 0) throw Error("lightcone_extent: no object to measure");

  const std::int64_t k = std::min(n, kMaxBins);
  const std::unique_ptr<std::atomic<std::uint64_t>[]> lo(new std::atomic<std::uint64_t>[(std::size_t)k]);
  const std::unique_ptr<std::atomic<std::uint64_t>[]> hi(new std::atomic<std::uint64_t>[(std::size_t)k]);
  for (std::int64_t b = 0; b < k; ++b) {
    lo[(std::size_t)b].store(kEmpty, std::memory_order_relaxed);
    hi[(std::size_t)b].store(0, std::memory_order_relaxed);
  }
  const double scale = (double)k / kTwoPi;
#pragma omp parallel for schedule(static)
  for (std::int64_t i = 0; i < nTracers + nRandoms; ++i) {
    const double* p = i < nTracers ? &tracersSky[3*(std::size_t)i] : &randomsSky[3*(std::size_t)(i - nTracers)];
    if (i < nTracers && !kept(i)) continue;
    const double ra = p[0] + 0.;
    const std::int64_t b = std::min(k - 1, (std::int64_t)(ra * scale));
    atomic_min(lo[(std::size_t)b], bits(ra));
    atomic_max(hi[(std::size_t)b], bits(ra));
  }

  std::int64_t first = -1, last = -1;
  for (std::int64_t b = 0; b < k; ++b)
    if (lo[(std::size_t)b].load(std::memory_order_relaxed) != kEmpty) {
      if (first < 0) first = b;
      last = b;
    }
  const double firstValue = value(lo[(std::size_t)first].load(std::memory_order_relaxed));
  const double lastValue = value(hi[(std::size_t)last].load(std::memory_order_relaxed));

  LightconeExtent extent;
  extent.raMin = firstValue;
  extent.raMax = lastValue;
  double largest = firstValue + kTwoPi - lastValue;
  std::int64_t previous = first;
  for (std::int64_t b = first + 1; b <= last; ++b) {
    const std::uint64_t low = lo[(std::size_t)b].load(std::memory_order_relaxed);
    if (low == kEmpty) continue;
    const double before = value(hi[(std::size_t)previous].load(std::memory_order_relaxed));
    const double after = value(low);
    if (after - before > largest) {
      largest = after - before;
      extent.raMin = after;
      extent.raMax = before + kTwoPi;
    }
    previous = b;
  }

  extent.decMin = decMin;
  extent.decMax = decMax;
  if (distances == nullptr) {
    extent.redshiftMin = std::numeric_limits<double>::quiet_NaN();
    extent.redshiftMax = std::numeric_limits<double>::quiet_NaN();
    extent.distanceMin = zMin;
    extent.distanceMax = zMax;
    return extent;
  }
  extent.redshiftMin = zMin;
  extent.redshiftMax = zMax;
  extent.distanceMin = call_otswap([&] { return distances->distanceAt(zMin); });
  extent.distanceMax = call_otswap([&] { return distances->distanceAt(zMax); });
  return extent;
}


// ============================================================================


double bitvf::internal::mps_at_distance (const otswap::MpsProfile& profile, const otswap::DistanceTable* distances,
                                         const double distance)
{
  if (!profile.distance.empty()) return profile.at(distance);
  if (distances == nullptr) throw Error("internal error: an mps profile in redshift without a distance table");
  return profile.at(distances->redshiftAt(distance));
}


// ============================================================================


bitvf::internal::LightconeGrid bitvf::internal::lightcone_grid (const DivergenceGrid& record,
                                                                const otswap::DistanceTable* distances,
                                                                const otswap::Mask& mask, const bool reused)
{
  return lightcone_grid(record, distances, &mask, reused ? "the grid to reuse" : "the grid");
}


// ============================================================================


bitvf::internal::LightconeGrid bitvf::internal::lightcone_grid (const DivergenceGrid& record,
                                                                const otswap::DistanceTable* distances,
                                                                const otswap::Mask* mask, const std::string& name)
{
  const std::string of = name == "the grid" ? "" : " of " + name;
  const otswap::MpsProfile& profile = record.mpsProfile;
  const bool byDistance = !profile.distance.empty();
  if (!byDistance && distances == nullptr)
    throw Error("internal error: " + name + " has an mps profile in redshift without a distance table");
  const double s = record.cellSizeMps;
  const double d0 = distances != nullptr ? distances->distance().front() : 0.;
  const double d1 = distances != nullptr ? distances->distance().back() : 0.;

  auto redshift = [&] (const double d) {
    if (distances == nullptr) return std::numeric_limits<double>::quiet_NaN();
    if (!(d >= d0 && d <= d1)) {
      if (byDistance) return std::numeric_limits<double>::quiet_NaN();
      throw Error(name + " reaches distance " + num(d) + ", outside the distance table [" + num(d0) + ", " +
                  num(d1) + "]; extend the table");
    }
    return call_otswap([&] { return distances->redshiftAt(d); });
  };
  auto coordinate = [&] (const double d) { return byDistance ? d : redshift(d); };

  double rangeLo = 0., rangeHi = 0.;
  auto mps = [&] (const double v) {
    try {
      return profile.at(v);
    }
    catch (const otswap::Error&) {
      throw Error("the mps profile" + of + " is not positive at " + (byDistance ? "distance " : "redshift ") + num(v) +
                  ", inside the grid's range [" + num(std::min(rangeLo, v)) + ", " + num(std::max(rangeHi, v)) + "]");
    }
  };

  LightconeGrid g;
  const double zMin = coordinate(record.distanceMin);
  const double zMax = coordinate(record.distanceMax);
  rangeLo = zMin;
  rangeHi = zMax;
  const double mpsIn = mps(zMin);
  const double mpsOut = mps(zMax);
  const double marginIn = 0.1 * s * mpsIn;
  const double marginOut = 0.1 * s * mpsOut;
  const double sphere = otswap::maths::cbrt(3. / (4. * kPi)) * s * mpsIn;

  std::vector<double>& edge = g.shellEdge;
  if (record.distanceMin > sphere) edge.push_back(record.distanceMin - marginIn);
  else {
    g.centralSphere = true;
    edge.push_back(0.);
    g.shellCentre.push_back(0.);
    g.shellRedshift.push_back(redshift(0.));
    edge.push_back(sphere);
  }
  g.redshiftFirstEdge = redshift(edge.front());
  const double vFirst = byDistance ? edge.front() : g.redshiftFirstEdge;
  rangeLo = std::min(rangeLo, vFirst);

  double width = s * mps(coordinate(edge.back()));
  const double outer = record.distanceMax + marginOut;
  while (edge.back() < outer) {
    if (g.shellCentre.size() == kMaxCellsAxis) throw Error(limit_message(name, "shells"));
    const double previous = edge.back();
    const double zStep = coordinate(previous + width / 2.);
    rangeHi = std::max(rangeHi, zStep);
    const double next = previous + s * mps(zStep);
    redshift(next);
    width = next - previous;
    const double centre = (next + previous) / 2.;
    edge.push_back(next);
    g.shellCentre.push_back(centre);
    g.shellRedshift.push_back(redshift(centre));
  }
  g.redshiftLastEdge = redshift(edge.back());
  const double vLast = byDistance ? edge.back() : g.redshiftLastEdge;

  rangeLo = vFirst;
  rangeHi = vLast;
  g.mpsMin = std::min(mps(vFirst), mps(vLast));
  const std::vector<double>& nodes = byDistance ? profile.distance : profile.redshift;
  for (std::size_t i = 0; i < nodes.size(); ++i)
    if (nodes[i] > vFirst && nodes[i] < vLast) g.mpsMin = std::min(g.mpsMin, mps(nodes[i]));

  const std::size_t nShells = g.shellCentre.size();
  for (std::size_t i = 0; i < nShells; ++i)
    g.shellMps.push_back(mps(byDistance ? g.shellCentre[i] : g.shellRedshift[i]));

  std::vector<double> ringCentre, ringRaStart, ringRaStep;
  std::vector<std::int64_t> ringSectors;
  auto add_ring = [&] (const double decLo, const double decHi, const double centre, const bool pole, const bool full,
                       const double raStart, const double raStep, const std::int64_t sectors) {
    g.ringDecMin.push_back(decLo);
    ringCentre.push_back(centre);
    g.ringDecMax.push_back(decHi);
    g.ringPole.push_back(pole ? 1 : 0);
    g.ringFull.push_back(full ? 1 : 0);
    ringRaStart.push_back(raStart);
    ringRaStep.push_back(raStep);
    ringSectors.push_back(sectors);
  };

  const double decMin = record.decMin, decMax = record.decMax;
  const double raMin = record.raMin, raMax = record.raMax;
  for (std::size_t i = 0; i < nShells; ++i) {
    g.shellFirstRing.push_back((std::int64_t)g.ringDecMin.size());
    if (i == 0 && g.centralSphere) {
      add_ring(-kHalfPi, kHalfPi, 0., false, true, 0., kTwoPi, 1);
      continue;
    }
    const double cell = s * g.shellMps[i];
    const double R = g.shellCentre[i];
    const double axisCell = cell / std::sqrt(kPi);
    const double capWidth = axisCell / R;
    double decLo = decMin - 0.1 * cell / R;
    double decHi = decMax + 0.1 * cell / R;
    const bool down = decMin < -kHalfPi + capWidth;
    const bool up = decMax > kHalfPi - capWidth;
    if (down) decLo = -kHalfPi;
    if (up) decHi = kHalfPi;
    const int caps = (down ? 1 : 0) + (up ? 1 : 0);
    const double middle = std::round(((decHi - decLo) * R - caps * axisCell) / cell);
    if (!(middle >= 0.) || middle + caps == 0.)
      throw Error("shell " + std::to_string(i) + " (from 0)" + of +
                  " holds no declination ring; use a smaller cell or a central sphere");
    if (middle + caps > (double)kMaxCellsAxis)
      throw Error(limit_message(name, "rings in shell " + std::to_string(i) + " (from 0)"));
    const std::int64_t nMiddle = (std::int64_t)middle;
    const std::int64_t nRings = nMiddle + caps;
    const double step = ((decHi - decLo) - caps * capWidth) / (double)std::max<std::int64_t>(1, nMiddle);

    double lower = std::fabs(decLo) < 1e-12 ? 0. : decLo;
    for (std::int64_t j = 0; j < nRings; ++j) {
      const bool capDown = j == 0 && down;
      const bool capUp = j == nRings - 1 && up;
      double upper = j == nRings - 1 ? decHi : lower + (capDown || capUp ? capWidth : step);
      if (std::fabs(upper) < 1e-12) upper = 0.;
      double centre = (upper + lower) / 2.;
      if (capDown) centre = -kHalfPi;
      if (capUp) centre = kHalfPi;

      if (std::fabs(centre) >= kHalfPi - 1e-5)
        add_ring(lower, upper, centre, true, true, 0., kTwoPi, 1);
      else {
        const double RcosDec = R * otswap::maths::cos(centre);
        const double pad = 0.1 * cell / RcosDec;
        const double arc = (raMax - raMin) + 2. * pad;
        if (RcosDec * arc > RcosDec * 2. * kPi - 2. * cell) {
          const double sectors = std::round((RcosDec * kTwoPi) / cell);
          if (sectors == 0.)
            throw Error("ring " + std::to_string(j) + " (from 0) of shell " + std::to_string(i) +
                        " (from 0)" + of + " is a full circle with no right-ascension sector; use a smaller cell "
                        "or a central sphere");
          if (sectors > (double)kMaxCellsAxis)
            throw Error(limit_message(name, "sectors in ring " + std::to_string(j) + " (from 0) of shell " +
                                      std::to_string(i) + " (from 0)"));
          add_ring(lower, upper, centre, false, true, 0., kTwoPi / sectors, (std::int64_t)sectors);
        }
        else {
          const double ratio = (RcosDec * arc) / cell;
          const double sectors = std::ceil(ratio);
          if (sectors > (double)kMaxCellsAxis)
            throw Error(limit_message(name, "sectors in ring " + std::to_string(j) + " (from 0) of shell " +
                                      std::to_string(i) + " (from 0)"));
          const double raStep = arc / sectors;
          add_ring(lower, upper, centre, false, false, (raMin - pad) - (sectors * raStep - arc) / 2., raStep,
                   (std::int64_t)sectors);
        }
      }
      lower = upper;
    }
  }
  g.shellFirstRing.push_back((std::int64_t)g.ringDecMin.size());

  const std::int64_t nRings = (std::int64_t)g.ringDecMin.size();
  g.ringFirstCell.assign((std::size_t)nRings + 1, 0);
  for (std::int64_t r = 0; r < nRings; ++r)
    g.ringFirstCell[(std::size_t)r + 1] = g.ringFirstCell[(std::size_t)r] + ringSectors[(std::size_t)r];
  const std::int64_t nCells = g.ringFirstCell.back();

  std::vector<std::int64_t> ringShell((std::size_t)nRings);
  for (std::size_t i = 0; i < nShells; ++i)
    for (std::int64_t r = g.shellFirstRing[i]; r < g.shellFirstRing[i + 1]; ++r) ringShell[(std::size_t)r] = (std::int64_t)i;

  DivergenceGrid& cells = g.cells;
  cells.geometry = otswap::Geometry::Lightcone;
  cells.nCells = (std::size_t)nCells;
  cells.distanceMin = record.distanceMin;
  cells.distanceMax = record.distanceMax;
  cells.raMin = record.raMin;
  cells.raMax = record.raMax;
  cells.decMin = record.decMin;
  cells.decMax = record.decMax;
  cells.cellSizeMps = record.cellSizeMps;
  cells.mpsProfile = record.mpsProfile;
  const std::size_t n = (std::size_t)nCells;
  cells.cellRaMin.resize(n);
  cells.cellRaMax.resize(n);
  cells.cellDecMin.resize(n);
  cells.cellDecMax.resize(n);
  cells.cellDistanceMin.resize(n);
  cells.cellDistanceMax.resize(n);
  cells.centre.resize(3 * n);
  cells.centreSky.resize(3 * n);
  cells.volume.resize(n);
  cells.masked.resize(n);

  std::exception_ptr failure;
#pragma omp parallel for schedule(dynamic, 16)
  for (std::int64_t r = 0; r < nRings; ++r) {
    try {
      const std::size_t ring = (std::size_t)r;
      const std::size_t i = (std::size_t)ringShell[ring];
      const double rIn = g.shellEdge[i], rOut = g.shellEdge[i + 1];
      const double decLo = g.ringDecMin[ring], decHi = g.ringDecMax[ring];
      const bool sphereCell = i == 0 && g.centralSphere;
      const double shellVolume = sphereCell ? 4. * kPi * rOut * rOut * rOut / 3.
                                            : 4. * kPi * (rOut * rOut * rOut - rIn * rIn * rIn) / 3.;
      const double ringFraction = sphereCell ? 1.
        : (otswap::maths::sin(decHi) - otswap::maths::sin(decLo)) / 2.;
      const double decCentre = ringCentre[ring];
      const double distance = g.shellCentre[i];
      const double cosDec = otswap::maths::cos(decCentre), sinDec = otswap::maths::sin(decCentre);
      const std::int64_t sectors = ringSectors[ring];
      for (std::int64_t k = 0; k < sectors; ++k) {
        const std::size_t c = (std::size_t)(g.ringFirstCell[ring] + k);
        const double raLo = ringRaStart[ring] + (double)k * ringRaStep[ring];
        const double raHi = g.ringFull[ring] && k == sectors - 1 ? kTwoPi
                                                                  : ringRaStart[ring] + (double)(k + 1) * ringRaStep[ring];
        cells.cellRaMin[c] = raLo;
        cells.cellRaMax[c] = raHi;
        cells.cellDecMin[c] = decLo;
        cells.cellDecMax[c] = decHi;
        cells.cellDistanceMin[c] = rIn;
        cells.cellDistanceMax[c] = rOut;
        cells.volume[c] = shellVolume * ringFraction * (ringRaStep[ring] / kTwoPi);
        const double ra = fold((raLo + raHi) / 2.);
        cells.centreSky[3*c] = ra;
        cells.centreSky[3*c+1] = decCentre;
        cells.centreSky[3*c+2] = g.shellRedshift[i];
        cells.centre[3*c] = distance * cosDec * otswap::maths::cos(ra);
        cells.centre[3*c+1] = distance * cosDec * otswap::maths::sin(ra);
        cells.centre[3*c+2] = distance * sinDec;
        cells.masked[c] = mask != nullptr && !mask->allows(ra, decCentre) ? 1 : 0;
      }
    }
    catch (...) {
#pragma omp critical(bitvf_lightcone_grid)
      if (!failure) failure = std::current_exception();
    }
  }
  if (failure) {
    try {
      std::rethrow_exception(failure);
    }
    catch (const otswap::Error& e) {
      std::throw_with_nested(Error(std::string("otswap: ") + e.what()));
    }
  }
  return g;
}


// ============================================================================


std::int64_t bitvf::internal::lightcone_cell (const LightconeGrid& grid, const double distance, const double ra,
                                              const double dec)
{
  const std::vector<double>& edge = grid.shellEdge;
  const std::int64_t shell = (std::int64_t)(std::upper_bound(edge.begin(), edge.end(), distance) - edge.begin()) - 1;
  if (shell < 0 || shell >= (std::int64_t)edge.size() - 1) return -1;

  const std::int64_t firstRing = grid.shellFirstRing[(std::size_t)shell];
  const std::int64_t endRing = grid.shellFirstRing[(std::size_t)shell + 1];
  const auto decBegin = grid.ringDecMin.begin() + firstRing;
  const std::int64_t ring = firstRing + (std::int64_t)(std::upper_bound(decBegin, grid.ringDecMin.begin() + endRing, dec) -
                                                 decBegin) - 1;
  if (ring < firstRing) return -1;
  if (!(dec < grid.ringDecMax[(std::size_t)ring]) && !(dec == kHalfPi && grid.ringDecMax[(std::size_t)ring] == kHalfPi))
    return -1;

  const std::int64_t firstCell = grid.ringFirstCell[(std::size_t)ring];
  const std::int64_t endCell = grid.ringFirstCell[(std::size_t)ring + 1];
  const std::vector<double>& raLo = grid.cells.cellRaMin;
  double a = fold(ra);
  if (!grid.ringFull[(std::size_t)ring]) {
    const double centre = (raLo[(std::size_t)firstCell] + grid.cells.cellRaMax[(std::size_t)endCell - 1]) / 2.;
    a += kTwoPi * std::round((centre - a) / kTwoPi);
  }
  const auto raBegin = raLo.begin() + firstCell;
  const std::int64_t cell = firstCell + (std::int64_t)(std::upper_bound(raBegin, raLo.begin() + endCell, a) -
                                                       raBegin) - 1;
  if (cell < firstCell || !(a < grid.cells.cellRaMax[(std::size_t)cell])) return -1;
  return cell;
}


// ============================================================================


bitvf::internal::LightconeOutside bitvf::internal::lightcone_outside (const LightconeGrid& grid,
                                                                       const std::int64_t cell, const double distance,
                                                                       const double ra, const double dec)
{
  const std::vector<std::int64_t>& firstCell = grid.ringFirstCell;
  const std::size_t ring = (std::size_t)(std::upper_bound(firstCell.begin(), firstCell.end(), cell) -
                                         firstCell.begin()) - 1;
  const std::vector<std::int64_t>& firstRing = grid.shellFirstRing;
  const std::size_t shell = (std::size_t)(std::upper_bound(firstRing.begin(), firstRing.end(), (std::int64_t)ring) -
                                          firstRing.begin()) - 1;
  const std::size_t c = (std::size_t)cell;

  LightconeOutside out;
  if (distance < grid.shellEdge[shell]) out.side[0] = -1;
  else if (!(distance < grid.shellEdge[shell + 1])) out.side[0] = 1;

  const double decHi = grid.ringDecMax[ring];
  if (dec < grid.ringDecMin[ring]) out.side[1] = -1;
  else if (!(dec < decHi) && !(dec == kHalfPi && decHi == kHalfPi)) out.side[1] = 1;

  const std::vector<double>& raLo = grid.cells.cellRaMin;
  const std::vector<double>& raHi = grid.cells.cellRaMax;
  double a = fold(ra);
  if (!grid.ringFull[ring]) {
    const double centre = (raLo[(std::size_t)firstCell[ring]] + raHi[(std::size_t)firstCell[ring + 1] - 1]) / 2.;
    a += kTwoPi * std::round((centre - a) / kTwoPi);
  }
  if (!(a >= raLo[c] && a < raHi[c])) {
    double b = fold(ra);
    b += kTwoPi * std::round(((raLo[c] + raHi[c]) / 2. - b) / kTwoPi);
    out.side[2] = b < raLo[c] ? -1 : 1;
  }
  return out;
}


// ============================================================================


std::int64_t bitvf::internal::lightcone_cell_at (const LightconeGrid& grid, const double* x)
{
  double distance = 0., ra = 0., dec = 0.;
  otswap::pointToSky(x[0], x[1], x[2], distance, ra, dec);
  return lightcone_cell(grid, distance, ra, dec);
}


// ============================================================================


namespace {

  void radius_lists (const bitvf::internal::LightconeGrid& grid, std::vector<std::int64_t>& first,
                     std::vector<std::int64_t>& neighbour)
  {
    const bitvf::DivergenceGrid& cells = grid.cells;
    first.assign(cells.nCells + 1, 0);
    neighbour.clear();

    std::vector<std::int64_t> unmasked;
    for (std::size_t c = 0; c < cells.nCells; ++c)
      if (!cells.masked[c]) unmasked.push_back((std::int64_t)c);
    if (unmasked.empty()) return;

    const std::size_t M = unmasked.size();
    std::vector<double> X(M), Y(M), Z(M), side(M);
    double sideMax = 0.;
    std::array<std::array<double, 2>, 3> limits {};
    for (std::size_t m = 0; m < M; ++m) {
      const std::size_t c = (std::size_t)unmasked[m];
      X[m] = cells.centre[3*c];
      Y[m] = cells.centre[3*c+1];
      Z[m] = cells.centre[3*c+2];
      side[m] = otswap::maths::cbrt(cells.volume[c]);
      sideMax = std::max(sideMax, side[m]);
      const double* x = &cells.centre[3*c];
      for (std::size_t a = 0; a < 3; ++a) {
        limits[a][0] = m == 0 ? x[a] : std::min(limits[a][0], x[a]);
        limits[a][1] = m == 0 ? x[a] : std::max(limits[a][1], x[a]);
      }
    }
    if (!(sideMax > 0.)) return;

    const double rNeigh = 0.5 * (std::sqrt(3.) + 2.);
    meshsearch::MeshGrid::Options options;
    options.limits = limits;
    std::unique_ptr<meshsearch::MeshGrid> mesh;
    try {
      mesh.reset(new meshsearch::MeshGrid(X, Y, Z, rNeigh * sideMax, options));
    }
    catch (const meshsearch::Error& e) {
      std::throw_with_nested(bitvf::Error(std::string("lightcone_adjacency: meshsearch: ") + e.what()));
    }

    std::vector<std::vector<std::int64_t>> list(cells.nCells);
    constexpr std::int64_t none = std::numeric_limits<std::int64_t>::max();
    std::int64_t failed = none;

#pragma omp parallel for schedule(dynamic, 64) reduction(min:failed)
    for (std::int64_t m = 0; m < (std::int64_t)M; ++m) {
      const std::size_t mm = (std::size_t)m;
      try {
        const double reach = rNeigh * 0.5 * (side[mm] + sideMax) * (1. + 1e-9);
        std::vector<std::int64_t>& out = list[(std::size_t)unmasked[mm]];
        for (const unsigned int n : mesh->closeObjects((unsigned int)m, reach)) {
          const double dx = X[mm] - X[n], dy = Y[mm] - Y[n], dz = Z[mm] - Z[n];
          const double limit = rNeigh * 0.5 * (side[mm] + side[n]);
          if (dx*dx + dy*dy + dz*dz < limit * limit) out.push_back(unmasked[n]);
        }
        std::sort(out.begin(), out.end());
      }
      catch (...) {
        failed = std::min(failed, m);
      }
    }

    if (failed != none) {
      const std::string what = "lightcone_adjacency: the radius search of cell " +
        std::to_string(unmasked[(std::size_t)failed]) + " (from 0)";
      try {
        mesh->closeObjects((unsigned int)failed, rNeigh * sideMax * (1. + 1e-9));
      }
      catch (const meshsearch::Error& e) {
        std::throw_with_nested(bitvf::Error(what + ": meshsearch: " + e.what()));
      }
      throw bitvf::Error("internal error: " + what + " failed inside the parallel region");
    }

    for (std::size_t c = 0; c < cells.nCells; ++c) {
      first[c + 1] = first[c] + (std::int64_t)list[c].size();
      neighbour.insert(neighbour.end(), list[c].begin(), list[c].end());
      std::vector<std::int64_t>().swap(list[c]);
    }
  }

}


// ============================================================================


bitvf::internal::LightconeAdjacency bitvf::internal::lightcone_adjacency (const LightconeGrid& grid)
{
  const DivergenceGrid& cells = grid.cells;
  const std::int64_t nCells = (std::int64_t)cells.nCells;
  const std::int64_t nShells = (std::int64_t)grid.shellFirstRing.size() - 1;
  const std::int64_t nRings = (std::int64_t)grid.ringDecMin.size();

  std::vector<std::int64_t> ringShell((std::size_t)nRings), cellRing((std::size_t)nCells);
  for (std::int64_t i = 0; i < nShells; ++i)
    for (std::int64_t r = grid.shellFirstRing[(std::size_t)i]; r < grid.shellFirstRing[(std::size_t)i + 1]; ++r)
      ringShell[(std::size_t)r] = i;
  for (std::int64_t r = 0; r < nRings; ++r)
    for (std::int64_t c = grid.ringFirstCell[(std::size_t)r]; c < grid.ringFirstCell[(std::size_t)r + 1]; ++c)
      cellRing[(std::size_t)c] = r;

  std::vector<std::vector<std::int64_t>> list((std::size_t)nCells);

#pragma omp parallel for schedule(dynamic, 64)
  for (std::int64_t c = 0; c < nCells; ++c) {
    const std::size_t cc = (std::size_t)c;
    const std::size_t r = (std::size_t)cellRing[cc];
    const std::int64_t i = ringShell[r];
    const double tolDec = 0.01 * (grid.ringDecMax[r] - grid.ringDecMin[r]);
    const double decLo = grid.ringDecMin[r] - tolDec, decHi = grid.ringDecMax[r] + tolDec;
    const double tolRa = 0.01 * (cells.cellRaMax[cc] - cells.cellRaMin[cc]);
    const double raLo = cells.cellRaMin[cc] - tolRa, raHi = cells.cellRaMax[cc] + tolRa;
    std::vector<std::int64_t>& out = list[cc];

    auto scan = [&] (const std::int64_t ring, const double lo, const double hi) {
      const auto begin = cells.cellRaMax.begin() + grid.ringFirstCell[(std::size_t)ring];
      const auto end = cells.cellRaMax.begin() + grid.ringFirstCell[(std::size_t)ring + 1];
      for (std::int64_t n = std::lower_bound(begin, end, lo) - cells.cellRaMax.begin();
           n < grid.ringFirstCell[(std::size_t)ring + 1] && cells.cellRaMin[(std::size_t)n] <= hi; ++n)
        if (n != c) out.push_back(n);
    };

    for (std::int64_t ni = std::max<std::int64_t>(0, i - 1); ni <= std::min(nShells - 1, i + 1); ++ni) {
      const auto begin = grid.ringDecMax.begin() + grid.shellFirstRing[(std::size_t)ni];
      const std::int64_t last = grid.shellFirstRing[(std::size_t)ni + 1];
      for (std::int64_t nr = std::lower_bound(begin, grid.ringDecMax.begin() + last, decLo) - grid.ringDecMax.begin();
           nr < last && grid.ringDecMin[(std::size_t)nr] <= decHi; ++nr) {
        scan(nr, raLo, raHi);
        if (grid.ringFull[(std::size_t)nr]) {
          const double front = cells.cellRaMin[(std::size_t)grid.ringFirstCell[(std::size_t)nr]];
          const double back = cells.cellRaMax[(std::size_t)grid.ringFirstCell[(std::size_t)nr + 1] - 1];
          if (raLo < front) scan(nr, raLo + kTwoPi, raHi + kTwoPi);
          if (raHi > back) scan(nr, raLo - kTwoPi, raHi - kTwoPi);
        }
      }
    }
    std::sort(out.begin(), out.end());
    out.erase(std::unique(out.begin(), out.end()), out.end());
  }

  std::vector<std::int64_t> reverseFirst((std::size_t)nCells + 1, 0);
  for (std::int64_t c = 0; c < nCells; ++c)
    for (const std::int64_t n : list[(std::size_t)c]) ++reverseFirst[(std::size_t)n + 1];
  for (std::int64_t c = 0; c < nCells; ++c) reverseFirst[(std::size_t)c + 1] += reverseFirst[(std::size_t)c];
  std::vector<std::int64_t> reverse((std::size_t)reverseFirst.back());
  {
    std::vector<std::int64_t> next(reverseFirst.begin(), reverseFirst.end() - 1);
    for (std::int64_t c = 0; c < nCells; ++c)
      for (const std::int64_t n : list[(std::size_t)c]) reverse[(std::size_t)next[(std::size_t)n]++] = c;
  }

#pragma omp parallel for schedule(dynamic, 64)
  for (std::int64_t c = 0; c < nCells; ++c) {
    const std::size_t cc = (std::size_t)c;
    std::vector<std::int64_t> joined;
    if (!cells.masked[cc]) {
      joined.reserve(list[cc].size() + (std::size_t)(reverseFirst[cc + 1] - reverseFirst[cc]));
      std::set_union(list[cc].begin(), list[cc].end(), reverse.begin() + reverseFirst[cc],
                     reverse.begin() + reverseFirst[cc + 1], std::back_inserter(joined));
    }
    list[cc].swap(joined);
  }

  LightconeAdjacency adjacency;
  adjacency.contactFirst.assign((std::size_t)nCells + 1, 0);
  for (std::int64_t c = 0; c < nCells; ++c)
    adjacency.contactFirst[(std::size_t)c + 1] =
      adjacency.contactFirst[(std::size_t)c] + (std::int64_t)list[(std::size_t)c].size();
  adjacency.contactNeighbour.reserve((std::size_t)adjacency.contactFirst.back());
  for (std::int64_t c = 0; c < nCells; ++c) {
    adjacency.contactNeighbour.insert(adjacency.contactNeighbour.end(), list[(std::size_t)c].begin(),
                                      list[(std::size_t)c].end());
    std::vector<std::int64_t>().swap(list[(std::size_t)c]);
  }
  radius_lists(grid, adjacency.radiusFirst, adjacency.radiusNeighbour);
  return adjacency;
}
