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
#include <cmath>
#include <cstring>
#include <cstdint>
#include <exception>
#include <limits>
#include <memory>
#include <optional>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "otswap/Maths.h"

#include "internal.h"

namespace {

  constexpr double kPi = 3.14159265358979323846;
  constexpr double kTwoPi = 2. * kPi;
  constexpr std::size_t kNone = std::numeric_limits<std::size_t>::max();

  std::string num (const double x)
  {
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out.precision(17);
    out << x;
    return out.str();
  }

  struct Selection {
    std::vector<std::uint8_t> inMask;
    std::vector<std::uint8_t> inCut;
    std::size_t outsideMask = 0;
    std::size_t outsideCut = 0;
  };

  struct Entry {
    bool cartesian = false;
    std::string cutName = "redshift cut";
    std::size_t nTracers = 0;
    unsigned nRealizations = 0;
    std::vector<double> tracersSky;
    std::vector<double> tracers;
    std::vector<double> randomsSky;
    std::vector<double> randoms;
    Selection tracerSelection;
    Selection randomSelection;
    std::size_t nRandoms = 0;
    std::size_t nRandomsGiven = 0;
    bitvf::Counts counts;
  };

  std::size_t check_sky (const std::vector<double>& sky, const std::string& name, const std::string& fn)
  {
    if (sky.empty()) throw bitvf::Error(fn + ": " + name + " is empty");
    if (sky.size() % 3 != 0)
      throw bitvf::Error(fn + ": " + name + " holds " + std::to_string(sky.size()) +
                         " entries; it must hold 3 per object");
    return sky.size() / 3;
  }

  void check_sky_rows (const std::vector<double>& sky, const std::string& plural,
                       const std::string& fromResult)
  {
    for (std::size_t i = 0; i < sky.size() / 3; ++i) {
      for (std::size_t k = 0; k < 3; ++k)
        if (!std::isfinite(sky[3*i+k]))
          throw bitvf::Error(fromResult.empty()
                             ? "the sky positions of the " + plural + " hold a non-finite value for object " +
                               std::to_string(i) + " (from 0), component " + std::to_string(k)
                             : fromResult + ": the reconstruction's tracersSky holds a non-finite value for object " +
                               std::to_string(i) + " (from 0), component " + std::to_string(k));
      if (!(sky[3*i+1] >= -kPi/2 && sky[3*i+1] <= kPi/2))
        throw bitvf::Error(fromResult.empty()
                           ? "the sky positions of the " + plural + " hold a declination of " + num(sky[3*i+1]) +
                             " radians for object " + std::to_string(i) + " (from 0); it must lie in [-pi/2, pi/2]"
                           : fromResult + ": the reconstruction's tracersSky holds a declination of " +
                             num(sky[3*i+1]) + " radians for object " + std::to_string(i) +
                             " (from 0); it must lie in [-pi/2, pi/2]");
    }
  }

  void check_finite_rows (const std::vector<double>& xyz, const std::string& plural)
  {
    for (std::size_t i = 0; i < xyz.size() / 3; ++i)
      for (std::size_t k = 0; k < 3; ++k)
        if (!std::isfinite(xyz[3*i+k]))
          throw bitvf::Error("the " + plural + " hold a non-finite value for object " + std::to_string(i) +
                             " (from 0), component " + std::to_string(k));
  }

  std::vector<double> polar_of (const std::vector<double>& xyz, const std::string& plural)
  {
    for (std::size_t i = 0; i < xyz.size() / 3; ++i)
      if (xyz[3*i] == 0. && xyz[3*i+1] == 0. && xyz[3*i+2] == 0.)
        throw bitvf::Error("the " + plural + " hold object " + std::to_string(i) +
                           " (from 0) at the origin, the observer's position, which has no sky position");
    std::vector<double> rows(xyz.size());
    const std::int64_t n = (std::int64_t)(xyz.size() / 3);
#pragma omp parallel for schedule(static)
    for (std::int64_t i = 0; i < n; ++i) {
      const std::size_t r = 3 * (std::size_t)i;
      otswap::pointToSky(xyz[r], xyz[r+1], xyz[r+2], rows[r+2], rows[r], rows[r+1]);
    }
    return rows;
  }

  void check_profile (const otswap::MpsProfile& profile, const std::string& fn, const bool ofGrid,
                      const std::string& gridName = "the grid to reuse")
  {
    const bool byDistance = !profile.distance.empty();
    const std::vector<double>& z = byDistance ? profile.distance : profile.redshift;
    const std::vector<double>& m = profile.mps;
    const std::string node = byDistance ? "distance" : "redshift";
    const std::string subject = ofGrid ? (fn.empty() ? "" : fn + ": ") + std::string("the mps profile of ") + gridName
                                       : "the mps profile";
    if (byDistance && !profile.redshift.empty())
      throw bitvf::Error((fn.empty() ? "" : fn + ": ") + (ofGrid ? "the profile of " + gridName : std::string("the profile")) +
                         " holds both redshift and distance nodes");
    if (z.empty() && m.empty())
      throw bitvf::Error(subject + " is empty; it must hold at least one entry");
    if (z.size() != m.size())
      throw bitvf::Error((fn.empty() ? "" : fn + ": ") + "the " + node + " and mps lists of " +
                         (ofGrid ? "the profile of " + gridName : std::string("the profile")) + " hold " +
                         std::to_string(z.size()) + " and " + std::to_string(m.size()) + " entries");
    for (std::size_t i = 0; i < z.size(); ++i) {
      if (!std::isfinite(z[i]))
        throw bitvf::Error(subject + " holds a " + node + " of " + num(z[i]) + " at entry " +
                           std::to_string(i) + " (from 0); it must be finite");
      if (!std::isfinite(m[i]))
        throw bitvf::Error(subject + " holds a mean particle separation of " + num(m[i]) + " at entry " +
                           std::to_string(i) + " (from 0); it must be finite");
    }
    for (std::size_t i = 1; i < z.size(); ++i)
      if (!(z[i] > z[i-1]))
        throw bitvf::Error(subject + " holds a " + node + " of " + num(z[i]) + " at entry " + std::to_string(i) +
                           " (from 0), not above the " + num(z[i-1]) + " before it; the " + node +
                           "s must increase strictly");
    for (std::size_t i = 0; i < m.size(); ++i)
      if (!(m[i] > 0.))
        throw bitvf::Error(subject + " holds a mean particle separation of " + num(m[i]) + " at entry " +
                           std::to_string(i) + " (from 0); it must be positive");
  }

  void check_grid (const bitvf::DivergenceGrid& grid, const std::string& fn, const std::string& name)
  {
    using bitvf::Error;
    const std::string bad = (fn.empty() ? "" : fn + ": ") + name + " ";
    if (grid.geometry == otswap::Geometry::Box) throw Error(bad + "is not a lightcone grid");
    if (!std::isfinite(grid.distanceMin) || !std::isfinite(grid.distanceMax) ||
        !(grid.distanceMin >= 0. && grid.distanceMin <= grid.distanceMax))
      throw Error(bad + "has a distance range [" + num(grid.distanceMin) + ", " + num(grid.distanceMax) +
                  "] in coordinate units; both bounds must be finite, with 0 <= min <= max");
    if (!std::isfinite(grid.raMin) || !std::isfinite(grid.raMax) ||
        !(grid.raMin <= grid.raMax && grid.raMax - grid.raMin <= kTwoPi))
      throw Error(bad + "has an RA range [" + num(grid.raMin) + ", " + num(grid.raMax) +
                  "] radians; both bounds must be finite, with min <= max and a width of at most 2 pi");
    if (!(grid.decMin >= -kPi/2 && grid.decMin <= kPi/2 && grid.decMax >= -kPi/2 && grid.decMax <= kPi/2 &&
          grid.decMin <= grid.decMax))
      throw Error(bad + "has a declination range [" + num(grid.decMin) + ", " + num(grid.decMax) +
                  "] radians; it must lie in [-pi/2, pi/2], with min <= max");
    if (!std::isfinite(grid.cellSizeMps) || grid.cellSizeMps <= 0.)
      throw Error(bad + "has a cell size of " + num(grid.cellSizeMps) +
                  " mps (cellSizeMps); it must be finite and positive");
    check_profile(grid.mpsProfile, fn, true, name);
    std::string boxField;
    if (!std::isnan(grid.cellSize)) boxField = "cellSize";
    else if (!std::isnan(grid.lower[0]) || !std::isnan(grid.lower[1]) || !std::isnan(grid.lower[2]))
      boxField = "lower";
    else if (!std::isnan(grid.upper[0]) || !std::isnan(grid.upper[1]) || !std::isnan(grid.upper[2]))
      boxField = "upper";
    else if (!std::isnan(grid.mps)) boxField = "mps";
    else if (grid.nCellsAxis[0] != 0 || grid.nCellsAxis[1] != 0 || grid.nCellsAxis[2] != 0)
      boxField = "nCellsAxis";
    if (!boxField.empty()) throw Error(bad + "is a lightcone grid but holds the box field " + boxField);
  }

  void compare_profiles (const otswap::MpsProfile& given, const otswap::MpsProfile& grid, const std::string& fn)
  {
    using bitvf::Error;
    const bool byDistance = !given.distance.empty();
    if (byDistance != !grid.distance.empty())
      throw Error(fn + std::string(": the mps profile given is in ") + (byDistance ? "distance" : "redshift") +
                  " and the grid's in " + (byDistance ? "redshift" : "distance") + "; pass the grid's profile");
    const std::vector<double>& givenNodes = byDistance ? given.distance : given.redshift;
    const std::vector<double>& gridNodes = byDistance ? grid.distance : grid.redshift;
    if (givenNodes.size() != gridNodes.size())
      throw Error(fn + ": the mps profile given holds " + std::to_string(givenNodes.size()) +
                  " entries and the grid's " + std::to_string(gridNodes.size()) + "; pass the grid's profile");
    for (std::size_t i = 0; i < givenNodes.size(); ++i)
      for (const bool node : {true, false}) {
        const double a = node ? givenNodes[i] : given.mps[i];
        const double b = node ? gridNodes[i] : grid.mps[i];
        if (std::memcmp(&a, &b, sizeof a) != 0)
          throw Error(fn + ": the mps profile given differs from the grid's at entry " + std::to_string(i) +
                      " (from 0): " + (node ? (byDistance ? "distance " : "redshift ") : "mps ") + num(a) +
                      " against " + num(b) + "; pass the grid's profile");
      }
  }

  void fold_right_ascension (std::vector<double>& sky)
  {
    for (std::size_t i = 0; i + 2 < sky.size(); i += 3) {
      double ra = std::fmod(sky[i], kTwoPi);
      if (ra < 0.) ra += kTwoPi;
      if (ra >= kTwoPi) ra = 0.;
      sky[i] = ra;
    }
  }

  Selection select_rows (const std::vector<double>& sky, const otswap::Mask& mask, const double lo, const double hi)
  {
    const std::int64_t n = (std::int64_t)(sky.size() / 3);
    Selection selection;
    selection.inMask.assign((std::size_t)n, 1);
    selection.inCut.assign((std::size_t)n, 1);
    std::size_t outsideMask = 0, outsideCut = 0;
    std::exception_ptr failure;
#pragma omp parallel for schedule(static) reduction(+:outsideMask, outsideCut)
    for (std::int64_t i = 0; i < n; ++i) {
      const std::size_t r = (std::size_t)i;
      try {
        const bool masked = !mask.allows(sky[3*r], sky[3*r+1]);
        const bool cutOut = !(sky[3*r+2] >= lo && sky[3*r+2] <= hi);
        if (masked) {
          selection.inMask[r] = 0;
          ++outsideMask;
        }
        if (cutOut) {
          selection.inCut[r] = 0;
          if (!masked) ++outsideCut;
        }
      }
      catch (...) {
#pragma omp critical(bitvf_lightcone_select)
        if (!failure) failure = std::current_exception();
      }
    }
    if (failure) {
      try {
        std::rethrow_exception(failure);
      }
      catch (const otswap::Error& e) {
        std::throw_with_nested(bitvf::Error(std::string("otswap: ") + e.what()));
      }
    }
    selection.outsideMask = outsideMask;
    selection.outsideCut = outsideCut;
    return selection;
  }

  void check_usable (const std::vector<double>& sky, const Selection& selection,
                     const otswap::DistanceTable& distances, const std::string& plural)
  {
    const double lo = distances.minRedshift(), hi = distances.maxRedshift();
    for (std::size_t i = 0; i < sky.size() / 3; ++i) {
      if (!selection.inMask[i] || !selection.inCut[i]) continue;
      const double z = sky[3*i+2];
      if (!(z >= lo && z <= hi))
        throw bitvf::Error("the sky positions of the " + plural + " hold a redshift of " + num(z) + " for object " +
                           std::to_string(i) + " (from 0), outside the distance table [" + num(lo) + ", " + num(hi) + "]");
    }
  }

  void keep_randoms (Entry& entry, const std::vector<double>& sky, const std::vector<double>* cartesian)
  {
    const Selection& selection = entry.randomSelection;
    for (std::size_t i = 0; i < sky.size() / 3; ++i) {
      if (!selection.inMask[i] || !selection.inCut[i]) continue;
      entry.randomsSky.insert(entry.randomsSky.end(), sky.begin() + 3*i, sky.begin() + 3*i + 3);
      if (cartesian != nullptr)
        entry.randoms.insert(entry.randoms.end(), cartesian->begin() + 3*i, cartesian->begin() + 3*i + 3);
    }
    entry.nRandoms = entry.randomsSky.size() / 3;
  }

  std::string left_out (const std::size_t outsideMask, const std::size_t outsideCut,
                        const std::string& cutName = "redshift cut")
  {
    return std::to_string(outsideMask) + " lie on unobserved pixels and " + std::to_string(outsideCut) +
           " outside the " + cutName;
  }

  void report_selection (const bitvf::internal::Report& report, const std::string& plural, const std::size_t total,
                         const Selection& selection, const bool boundedCut, const std::string& cutName)
  {
    if (!report.normal()) return;
    const std::size_t kept = total - selection.outsideMask - selection.outsideCut;
    std::ostringstream out = bitvf::internal::Report::line();
    out << "kept " << kept << " of " << total << (total == 1 ? " " + plural.substr(0, plural.size() - 1) + ": " : " " + plural + ": ")
        << selection.outsideMask << " on unobserved pixels";
    if (boundedCut) out << ", " << selection.outsideCut << " outside the " << cutName;
    report.write(out.str());
  }

  struct ResultCuts {
    otswap::RedshiftCut redshift;
    otswap::DistanceCut distance;
  };

  ResultCuts check_reconstruction (const otswap::Result& rec, const otswap::Mask& mask,
                                   const bitvf::DivergenceGrid* grid, const bool builder, const bool cartesian)
  {
    using bitvf::Error;
    const std::string fn = std::string(builder ? "lightconeGrid" : "findVoidsLightcone") +
                           (cartesian ? "FromCartesian" : "");

    if (rec.geometry == otswap::Geometry::Box)
      throw Error(fn + ": the reconstruction is a box result; use " + (builder ? "boxGrid" : "findVoidsBox"));
    if (!cartesian && rec.geometry == otswap::Geometry::LightconeCartesian)
      throw Error(fn + ": the reconstruction is a Cartesian lightcone result; use " +
                  (builder ? "lightconeGridFromCartesian" : "findVoidsLightconeFromCartesian") +
                  " with Cartesian randoms");
    if (cartesian && rec.geometry == otswap::Geometry::LightconeSky)
      throw Error(fn + ": the reconstruction is a sky lightcone result; use " +
                  (builder ? "lightconeGrid" : "findVoidsLightcone") + " with sky randoms");

    const bool noProfile = rec.mpsProfile.redshift.empty() && rec.mpsProfile.distance.empty() &&
                           rec.mpsProfile.mps.empty();
    std::vector<std::string> missing;
    if (cartesian && rec.tracers.empty()) missing.push_back("tracers");
    if (!cartesian && rec.tracersSky.empty()) missing.push_back("tracersSky");
    if (!cartesian && !rec.distances) missing.push_back("distances");
    if (grid == nullptr && noProfile) missing.push_back("mpsProfile");
    if (!missing.empty()) {
      std::string list = missing[0];
      for (std::size_t i = 1; i < missing.size(); ++i)
        list += (i + 1 == missing.size() ? " and " : ", ") + missing[i];
      throw Error(fn + ": the reconstruction has no " + list + ", which a lightcone search needs" +
                  (!builder && missing.size() == 1 && missing[0] == "mpsProfile"
                   ? "; give a grid to search without mpsProfile" : ""));
    }

    const std::size_t N = rec.nObjects;
    const std::size_t R = rec.nRealizations;
    const std::string malformed = fn + ": the reconstruction is malformed: ";
    bitvf::internal::check_reconstruction_shape(rec, fn);
    auto check_size = [&] (const std::size_t size, const std::size_t expected,
                           const std::string& name, const bool allowEmpty) {
      if (size != expected && !(allowEmpty && size == 0))
        throw Error(malformed + name + " holds " + std::to_string(size) + " entries for " +
                    std::to_string(R) + " realizations of " + std::to_string(N) + " objects");
    };
    if (cartesian) check_size(rec.tracers.size(), 3 * N, "tracers", false);
    else check_size(rec.tracersSky.size(), 3 * N, "tracersSky", false);
    check_size(rec.outsideMask.size(), N, "outsideMask", true);
    check_size(rec.outsideRedshiftCut.size(), N, "outsideRedshiftCut", true);
    check_size(rec.outsideDistanceCut.size(), N, "outsideDistanceCut", true);

    if (rec.filteredNside != 0 && rec.filteredNside != mask.nside())
      throw Error(fn + ": the reconstruction was filtered against a mask of NSIDE " +
                  std::to_string(rec.filteredNside) +
                  " (otswap::Result::filteredNside), and the mask given has NSIDE " + std::to_string(mask.nside()) +
                  "; the two must agree");

    ResultCuts cuts;
    if (!cartesian && rec.selection.redshiftCut) {
      const otswap::RedshiftCut& cut = cuts.redshift = *rec.selection.redshiftCut;
      if (std::isnan(cut.min) || std::isnan(cut.max) || cut.min > cut.max)
        throw Error(malformed + "its redshift cut (otswap::Result::selection) is [" + num(cut.min) + ", " +
                    num(cut.max) + "]");
    }
    if (cartesian && rec.selection.distanceCut) {
      const otswap::DistanceCut& cut = cuts.distance = *rec.selection.distanceCut;
      if (std::isnan(cut.min) || std::isnan(cut.max) || cut.min > cut.max)
        throw Error(malformed + "its distance cut (otswap::Result::selection) is [" + num(cut.min) + ", " +
                    num(cut.max) + "]");
    }
    return cuts;
  }

  Entry check_entry (const std::vector<double>* tracers, const std::vector<double>& tracersSky,
                     const std::vector<double>& displacement, const std::vector<std::uint8_t>& valid,
                     const std::vector<double>* randoms, const std::vector<double>& randomsSky,
                     const otswap::Mask& mask, const otswap::DistanceTable* distances,
                     const otswap::MpsProfile& mps, const bitvf::Config& config,
                     const otswap::RedshiftCut& redshiftCut, const otswap::DistanceCut& distanceCut,
                     const std::vector<std::int64_t>& ids,
                     const bitvf::DivergenceGrid* grid, const otswap::Result* rec, const std::string& fn,
                     const bool withDisplacement, const bitvf::internal::Report& report)
  {
    using bitvf::Error;

    const bool cartesian = randoms != nullptr;
    const std::string cutName = cartesian ? "distance cut" : "redshift cut";
    const double cutMin = cartesian ? distanceCut.min : redshiftCut.min;
    const double cutMax = cartesian ? distanceCut.max : redshiftCut.max;
    std::vector<double> tracersConverted, randomsConverted;
    if (cartesian) {
      check_sky(*tracers, "tracers", fn);
      check_sky(*randoms, "randoms", fn);
      check_finite_rows(*tracers, "tracers");
      check_finite_rows(*randoms, "randoms");
      tracersConverted = polar_of(*tracers, "tracers");
      randomsConverted = polar_of(*randoms, "randoms");
    }
    const std::vector<double>& tSky = cartesian ? tracersConverted : tracersSky;
    const std::vector<double>& rSky = cartesian ? randomsConverted : randomsSky;

    const std::size_t N = check_sky(tSky, "tracersSky", fn);
    const std::size_t M = check_sky(rSky, "randomsSky", fn);

    const std::size_t R = withDisplacement ? bitvf::internal::check_displacement_shape(displacement, valid, N, fn) : 0;

    if (std::isnan(cutMin) || std::isnan(cutMax) || cutMin > cutMax)
      throw Error("the " + cutName + " is [" + num(cutMin) + ", " + num(cutMax) +
                  "]; neither bound may be NaN and the lower bound must not exceed the upper one");

    const bool readProfile = rec == nullptr || grid == nullptr;
    if (readProfile) check_profile(mps, fn, false);
    if (rec == nullptr) bitvf::internal::check_ids(ids, N, fn, false);
    bitvf::internal::check_config(config, grid != nullptr);
    if (grid != nullptr) {
      check_grid(*grid, fn, "the grid to reuse");
      if (grid->geometry != (cartesian ? otswap::Geometry::LightconeCartesian : otswap::Geometry::LightconeSky))
        throw Error(fn + ": the grid to reuse is a " + (cartesian ? "sky" : "Cartesian") + " lightcone grid; a " +
                    (cartesian ? "Cartesian" : "sky") + " lightcone search needs a " +
                    (cartesian ? "Cartesian" : "sky") + " lightcone grid");
      if (rec == nullptr) compare_profiles(mps, grid->mpsProfile, fn);
    }
    if (distances == nullptr && (grid != nullptr ? grid->mpsProfile : mps).distance.empty())
      throw Error(std::string(grid != nullptr ? "the mps profile of the grid to reuse" : "the mps profile") +
                  " is in redshift and no distance table is given; a profile in redshift needs one");

    check_sky_rows(tSky, "tracers", rec == nullptr ? "" : fn);
    check_sky_rows(rSky, "randoms", "");

    Entry entry;
    entry.cartesian = cartesian;
    entry.cutName = cutName;
    entry.nTracers = N;
    entry.nRealizations = (unsigned)R;
    entry.nRandomsGiven = M;
    entry.tracersSky = tSky;
    fold_right_ascension(entry.tracersSky);
    std::vector<double> randomsFolded = rSky;
    fold_right_ascension(randomsFolded);

    if (rec == nullptr) entry.tracerSelection = select_rows(entry.tracersSky, mask, cutMin, cutMax);
    else {
      Selection& selection = entry.tracerSelection;
      constexpr double kInfinity = std::numeric_limits<double>::infinity();
      selection = select_rows(entry.tracersSky, mask, -kInfinity, kInfinity);
      for (std::size_t i = 0; i < rec->outsideMask.size(); ++i)
        if (rec->outsideMask[i] && selection.inMask[i])
          throw Error(fn + ": the mask given allows object " + std::to_string(i) +
                      " (from 0) of tracers, which the reconstruction excluded as outside its mask (Result::outsideMask); "
                      "the mask must not be more permissive than the reconstruction's");
      const std::vector<std::uint8_t>& outsideCut = cartesian ? rec->outsideDistanceCut : rec->outsideRedshiftCut;
      for (std::size_t i = 0; i < outsideCut.size(); ++i)
        if (outsideCut[i]) {
          selection.inCut[i] = 0;
          if (selection.inMask[i]) ++selection.outsideCut;
        }
    }
    entry.randomSelection = select_rows(randomsFolded, mask, cutMin, cutMax);

    const Selection& ts = entry.tracerSelection;
    if (!cartesian) check_usable(entry.tracersSky, ts, *distances, "tracers");
    if (rec != nullptr && !cartesian)
      for (std::size_t i = 0; i < N; ++i) {
        if (!ts.inMask[i] || !ts.inCut[i]) continue;
        for (std::size_t k = 0; k < 3; ++k)
          if (!std::isfinite((*tracers)[3*i+k]))
            throw Error(fn + ": the reconstruction's tracers hold a non-finite value for object " +
                        std::to_string(i) + " (from 0), component " + std::to_string(k));
      }
    if (!cartesian) check_usable(randomsFolded, entry.randomSelection, *distances, "randoms");

    const std::int64_t rows = (std::int64_t)(R * N);
    std::size_t nValid = 0, nRead = 0, firstNonFinite = kNone;
#pragma omp parallel for schedule(static) reduction(+:nValid, nRead) reduction(min:firstNonFinite)
    for (std::int64_t row = 0; row < rows; ++row) {
      const std::size_t r = (std::size_t)row;
      const std::size_t i = r % N;
      if (!valid.empty() && !valid[r]) continue;
      ++nValid;
      if (!ts.inMask[i] || !ts.inCut[i]) continue;
      if (grid != nullptr) {
        ++nRead;
        continue;
      }
      bool finite = true;
      for (std::size_t k = 0; k < 3; ++k)
        if (!std::isfinite(displacement[3*r+k])) {
          firstNonFinite = std::min(firstNonFinite, 3*r+k);
          finite = false;
        }
      if (finite) ++nRead;
    }
    if (firstNonFinite != kNone) {
      const std::size_t row = firstNonFinite / 3;
      throw Error("the displacements hold a non-finite value for realization " + std::to_string(row / N) +
                  " (from 0), object " + std::to_string(row % N) + " (from 0), component " +
                  std::to_string(firstNonFinite % 3) + ", a valid displacement of a tracer the search reads");
    }

    const std::size_t keptTracers = N - ts.outsideMask - ts.outsideCut;
    if (keptTracers == 0)
      throw Error("no tracer is left to read: of " + std::to_string(N) + " tracers, " +
                  left_out(ts.outsideMask, ts.outsideCut, cutName));
    if (withDisplacement && nRead == 0)
      throw Error("no valid displacement is left to read: of " + std::to_string(nValid) +
                  " valid displacements, none belongs to a tracer on an observed pixel inside the " + cutName + " (" +
                  left_out(ts.outsideMask, ts.outsideCut, cutName) + ")");

    const Selection& rs = entry.randomSelection;
    if (M - rs.outsideMask - rs.outsideCut == 0)
      throw Error("no random is left: of " + std::to_string(M) + " randoms, " +
                  left_out(rs.outsideMask, rs.outsideCut, cutName));

    keep_randoms(entry, randomsFolded, randoms);

    if (keptTracers > std::numeric_limits<unsigned>::max())
      throw Error("the search reads " + std::to_string(keptTracers) + " tracers, more than " +
                  std::to_string(std::numeric_limits<unsigned>::max()) +
                  ", the most that the density contrast within 2 mean particle separations of a centre supports");

    if (tracers != nullptr) entry.tracers = *tracers;
    else {
      std::vector<double> kept;
      kept.reserve(3 * keptTracers);
      for (std::size_t i = 0; i < N; ++i)
        if (ts.inMask[i] && ts.inCut[i]) kept.insert(kept.end(), entry.tracersSky.begin() + 3*i, entry.tracersSky.begin() + 3*i + 3);
      const std::vector<double> converted = bitvf::internal::call_otswap([&] { return otswap::toCartesian(kept, *distances); });
      entry.tracers.assign(3 * N, std::numeric_limits<double>::quiet_NaN());
      std::size_t j = 0;
      for (std::size_t i = 0; i < N; ++i)
        if (ts.inMask[i] && ts.inCut[i]) {
          for (std::size_t k = 0; k < 3; ++k) entry.tracers[3*i+k] = converted[3*j+k];
          ++j;
        }
    }
    if (randoms == nullptr)
      entry.randoms = bitvf::internal::call_otswap([&] { return otswap::toCartesian(entry.randomsSky, *distances); });

    entry.counts.tracers = N;
    entry.counts.tracersOutsideMask = ts.outsideMask;
    (cartesian ? entry.counts.tracersOutsideDistanceCut : entry.counts.tracersOutsideRedshiftCut) = ts.outsideCut;
    entry.counts.randoms = entry.nRandoms;
    entry.counts.randomsOutsideMask = rs.outsideMask;
    (cartesian ? entry.counts.randomsOutsideDistanceCut : entry.counts.randomsOutsideRedshiftCut) = rs.outsideCut;
    entry.counts.displacements = nValid;

    const bool boundedCut = std::isfinite(cutMin) || std::isfinite(cutMax);
    report_selection(report, "tracers", N, ts, boundedCut, cutName);
    report_selection(report, "randoms", M, rs, boundedCut, cutName);
    if (report.detailed()) {
      std::ostringstream out = bitvf::internal::Report::line();
      out << "checked " << N << (N == 1 ? " tracer, " : " tracers, ") << M << (M == 1 ? " random and " : " randoms and ")
          << nValid << (nValid == 1 ? " valid displacement" : " valid displacements");
      report.write(out.str());
    }
    if (report.detailed() && readProfile) {
      const std::vector<double>& nodes = mps.distance.empty() ? mps.redshift : mps.distance;
      std::ostringstream profile = bitvf::internal::Report::line();
      profile << "mps profile of " << nodes.size() << (nodes.size() == 1 ? " entry" : " entries")
              << (mps.distance.empty() ? " over redshifts [" : " over distances [") << nodes.front() << ", "
              << nodes.back() << (rec == nullptr ? "] (given)" : "] (from the reconstruction)");
      report.write(profile.str());
    }
    return entry;
  }

  bitvf::internal::LightconeGrid entry_grid (Entry& entry, const otswap::Mask& mask,
                                             const otswap::DistanceTable* distances, const otswap::MpsProfile& mps,
                                             const std::optional<double>& divergenceCellSize,
                                             const bitvf::DivergenceGrid* grid, const std::string& fn,
                                             bitvf::internal::Report& report)
  {
    using bitvf::Error;
    using bitvf::internal::LightconeGrid;
    using bitvf::internal::Report;

    bitvf::DivergenceGrid record;
    if (grid == nullptr) {
      const bitvf::internal::LightconeExtent extent =
        bitvf::internal::lightcone_extent(entry.tracersSky, entry.tracerSelection.inMask, entry.tracerSelection.inCut,
                                          entry.randomsSky, entry.cartesian ? nullptr : distances);
      const bool byDistance = !mps.distance.empty();
      double lo = byDistance ? extent.distanceMin : extent.redshiftMin;
      double hi = byDistance ? extent.distanceMax : extent.redshiftMax;
      if (!byDistance && entry.cartesian) {
        const std::vector<double>& table = distances->distance();
        for (const double d : {extent.distanceMin, extent.distanceMax})
          if (!(d >= table.front() && d <= table.back()))
            throw Error("the tracers and randoms reach a distance of " + num(d) + ", outside the distance table [" +
                        num(table.front()) + ", " + num(table.back()) + "]; a profile in redshift needs the table "
                        "to cover them");
        lo = bitvf::internal::call_otswap([&] { return distances->redshiftAt(extent.distanceMin); });
        hi = bitvf::internal::call_otswap([&] { return distances->redshiftAt(extent.distanceMax); });
      }
      for (const double v : {lo, hi}) {
        try {
          mps.at(v);
        }
        catch (const otswap::Error&) {
          throw Error(std::string("the mps profile is not positive at ") + (byDistance ? "distance " : "redshift ") +
                      num(v) + " (tracers and randoms span [" + num(lo) + ", " + num(hi) + "])");
        }
      }
      record.geometry = entry.cartesian ? otswap::Geometry::LightconeCartesian : otswap::Geometry::LightconeSky;
      record.distanceMin = extent.distanceMin;
      record.distanceMax = extent.distanceMax;
      record.raMin = extent.raMin;
      record.raMax = extent.raMax;
      record.decMin = extent.decMin;
      record.decMax = extent.decMax;
      record.cellSizeMps = divergenceCellSize ? *divergenceCellSize
                                              : std::min(1., otswap::maths::cbrt(20. / entry.nRealizations));
      record.mpsProfile = mps;
    }
    else {
      record.geometry = entry.cartesian ? otswap::Geometry::LightconeCartesian : otswap::Geometry::LightconeSky;
      record.distanceMin = grid->distanceMin;
      record.distanceMax = grid->distanceMax;
      record.raMin = grid->raMin;
      record.raMax = grid->raMax;
      record.decMin = grid->decMin;
      record.decMax = grid->decMax;
      record.cellSizeMps = grid->cellSizeMps;
      record.mpsProfile = grid->mpsProfile;
    }
    const LightconeGrid lc = bitvf::internal::lightcone_grid(record, distances, mask, grid != nullptr);
    if (grid != nullptr && grid->nCells != lc.cells.nCells)
      throw Error(fn + ": the grid to reuse holds " + std::to_string(grid->nCells) + " cells but the rebuild gives " +
                  std::to_string(lc.cells.nCells) + ": the record was modified or the distance table differs");

    const std::int64_t nRandoms = (std::int64_t)entry.nRandoms;
    std::vector<std::uint8_t> inGrid((std::size_t)nRandoms, 1);
    std::size_t outsideGrid = 0;
    std::exception_ptr failure;
#pragma omp parallel for schedule(static) reduction(+:outsideGrid)
    for (std::int64_t i = 0; i < nRandoms; ++i) {
      const std::size_t r = (std::size_t)i;
      try {
        const double d = entry.cartesian ? entry.randomsSky[3*r+2] : distances->distanceAt(entry.randomsSky[3*r+2]);
        if (bitvf::internal::lightcone_cell(lc, d, entry.randomsSky[3*r], entry.randomsSky[3*r+1]) < 0) {
          inGrid[r] = 0;
          ++outsideGrid;
        }
      }
      catch (...) {
#pragma omp critical(bitvf_lightcone_randoms_grid)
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
    if (outsideGrid > 0) {
      std::size_t j = 0;
      for (std::size_t i = 0; i < entry.nRandoms; ++i) {
        if (!inGrid[i]) continue;
        for (std::size_t k = 0; k < 3; ++k) {
          entry.randomsSky[3*j+k] = entry.randomsSky[3*i+k];
          entry.randoms[3*j+k] = entry.randoms[3*i+k];
        }
        ++j;
      }
      entry.nRandoms = j;
      entry.randomsSky.resize(3 * j);
      entry.randoms.resize(3 * j);
    }
    entry.counts.randoms = entry.nRandoms;
    entry.counts.randomsOutsideGrid = outsideGrid;
    const Selection& rs = entry.randomSelection;
    if (entry.nRandoms == 0)
      throw Error("no random is left: of " + std::to_string(entry.nRandomsGiven) + " randoms, " +
                  left_out(rs.outsideMask, rs.outsideCut, entry.cutName) + ", " + std::to_string(outsideGrid) +
                  (grid == nullptr ? " outside the grid" : " outside the reused grid"));
    if (entry.nRandoms > std::numeric_limits<unsigned>::max())
      throw Error("the search reads " + std::to_string(entry.nRandoms) + " randoms, more than " +
                  std::to_string(std::numeric_limits<unsigned>::max()) +
                  ", the most that the density contrast within 2 mean particle separations of a centre supports");

    if (report.normal()) {
      constexpr double kDegrees = 180. / kPi;
      const std::size_t nShells = lc.shellCentre.size();
      std::ostringstream out = Report::line();
      out << "grid of " << lc.cells.nCells << (lc.cells.nCells == 1 ? " cell in " : " cells in ") << nShells
          << (nShells == 1 ? " shell" : " shells") << (lc.centralSphere ? ", central sphere included" : "")
          << ", cell size " << record.cellSizeMps << " mps ("
          << (grid != nullptr ? "reused" : divergenceCellSize ? "given" : "default") << "), distances ["
          << record.distanceMin << ", " << record.distanceMax << "], RA [" << record.raMin * kDegrees << ", "
          << record.raMax * kDegrees << "] deg, Dec [" << record.decMin * kDegrees << ", " << record.decMax * kDegrees
          << (grid != nullptr ? "] deg (from the reused grid)" : "] deg (from the tracers and randoms)");
      report.step(out);
    }
    if (report.detailed()) {
      std::size_t masked = 0;
      for (const std::uint8_t m : lc.cells.masked) masked += m;
      std::ostringstream out = Report::line();
      out << "grid: " << masked << " of " << lc.cells.nCells << " cells masked, ";
      if (std::isnan(lc.redshiftFirstEdge) || std::isnan(lc.redshiftLastEdge))
        out << "distances [" << lc.shellEdge.front() << ", " << lc.shellEdge.back() << "]";
      else out << "redshifts [" << lc.redshiftFirstEdge << ", " << lc.redshiftLastEdge << "]";
      out << " from the first to the last edge, smallest mps " << lc.mpsMin;
      report.write(out.str());
    }
    return lc;
  }

  bitvf::DivergenceGrid defining_fields (const bitvf::DivergenceGrid& cells)
  {
    bitvf::DivergenceGrid grid;
    grid.geometry = cells.geometry;
    grid.nCells = cells.nCells;
    grid.distanceMin = cells.distanceMin;
    grid.distanceMax = cells.distanceMax;
    grid.raMin = cells.raMin;
    grid.raMax = cells.raMax;
    grid.decMin = cells.decMin;
    grid.decMax = cells.decMax;
    grid.cellSizeMps = cells.cellSizeMps;
    grid.mpsProfile = cells.mpsProfile;
    return grid;
  }

}

bitvf::Result bitvf::internal::runLightcone (const std::vector<double>* tracers, const std::vector<double>& tracersSky,
                                             const std::vector<double>& displacement,
                                             const std::vector<std::uint8_t>& valid,
                                             const std::vector<double>* randoms, const std::vector<double>& randomsSky,
                                             const otswap::Mask& mask, const otswap::DistanceTable* distances,
                                             const otswap::MpsProfile& mps, const Config& config,
                                             const otswap::RedshiftCut& redshiftCut,
                                             const otswap::DistanceCut& distanceCut,
                                             const std::vector<std::int64_t>& ids, const DivergenceGrid* grid,
                                             const otswap::Result* reconstruction)
{
  const std::string fn = randoms != nullptr && reconstruction != nullptr ? "findVoidsLightconeFromCartesian"
                                                                         : "findVoidsLightcone";
  Report report(config.verbosity, config.log);
  Entry entry = check_entry(tracers, tracersSky, displacement, valid, randoms, randomsSky, mask, distances,
                            mps, config, redshiftCut, distanceCut, ids, grid, reconstruction, fn, true, report);
  LightconeGrid lc = entry_grid(entry, mask, distances, mps, config.divergenceCellSize, grid, fn, report);
  const std::vector<double> sigmaShell = lightcone_sigma(config.smoothing, lc);

  LightconeSweep sweep;
  sweep.nTracers = entry.nTracers;
  sweep.nRealizations = entry.nRealizations;
  sweep.tracers = &entry.tracers;
  sweep.tracersSky = &entry.tracersSky;
  sweep.radialDistance = entry.cartesian;
  sweep.inMask = &entry.tracerSelection.inMask;
  sweep.inCut = &entry.tracerSelection.inCut;
  sweep.displacement = &displacement;
  sweep.valid = &valid;
  sweep.distances = distances;
  sweep.reusedGrid = grid != nullptr;
  const LightconeDivergence div = lightcone_divergence(sweep, lc);
  entry.counts.tracersOutsideGrid = div.nOutsideGrid;
  entry.counts.tracersUsed = div.nUsed;
  entry.counts.displacementsRejected = div.nRejected;
  for (std::size_t i = 0; i < entry.nTracers; ++i)
    if (div.cell[i] >= 0 && lc.cells.masked[(std::size_t)div.cell[i]]) ++entry.counts.tracersInMaskedCells;

  const std::size_t tracersOutsideCut = entry.counts.tracersOutsideRedshiftCut + entry.counts.tracersOutsideDistanceCut;
  if (grid != nullptr && report.normal()) {
    const std::size_t kept = entry.nTracers - entry.counts.tracersOutsideMask - tracersOutsideCut;
    std::ostringstream out = Report::line();
    out << "kept " << kept - div.nOutsideGrid << " of " << kept << (kept == 1 ? " tracer: " : " tracers: ")
        << div.nOutsideGrid << " outside the reused grid";
    report.write(out.str());
  }
  if (report.normal() && entry.counts.tracersInMaskedCells > 0) {
    const std::size_t n = entry.counts.tracersInMaskedCells;
    std::ostringstream out = Report::line();
    out << n << (n == 1 ? " tracer starts" : " tracers start") << " in a masked cell, in no basin";
    report.write(out.str());
  }
  if (report.detailed() || (report.normal() && div.nRejected > 0)) {
    std::ostringstream out = Report::line();
    out << "divergence of the valid displacements of " << div.nUsed << (div.nUsed == 1 ? " tracer, " : " tracers, ")
        << div.nRejected << (div.nRejected == 1 ? " displacement" : " displacements")
        << " rejected (masked cells, outside or below the grid)";
    report.step(out);
  }

  const LightconeAdjacency adjacency = lightcone_adjacency(lc);
  const LightconeFill fill = lightcone_fill(adjacency, lc.cells);
  if (report.detailed() || (report.normal() && fill.leftEmpty > 0)) {
    std::ostringstream out = Report::line();
    out << "filled " << fill.filled << (fill.filled == 1 ? " cell in " : " cells in ") << fill.passes
        << (fill.passes == 1 ? " pass, " : " passes, ") << fill.leftEmpty << " left empty";
    report.step(out);
  }

  double wMax = 0.;
  if (!sigmaShell.empty()) {
    const std::int64_t C = (std::int64_t)lc.cells.nCells;
#pragma omp parallel for schedule(static) reduction(max:wMax)
    for (std::int64_t c = 0; c < C; ++c) wMax = std::max(wMax, lc.cells.weight[(std::size_t)c]);
  }
  lightcone_smooth(lc, sigmaShell, 1e-12 * wMax);
  if (report.detailed()) {
    if (!sigmaShell.empty()) {
      std::ostringstream out = Report::line();
      if (config.smoothing.unit == LengthUnit::Mps)
        out << "smoothed with sigma " << config.smoothing.sigma << " mps ("
            << *std::min_element(sigmaShell.begin(), sigmaShell.end()) << " to "
            << *std::max_element(sigmaShell.begin(), sigmaShell.end()) << " in coordinate units)";
      else
        out << "smoothed with sigma " << sigmaShell.front() << " in coordinate units";
      report.step(out);
    }
    else {
      report.lap();
      report.write("not smoothed (sigma 0)");
    }
  }

  LightconeBasins basins = lightcone_watershed(adjacency, lc.cells);
  if (report.detailed()) {
    std::ostringstream out = Report::line();
    out << "watershed into ";
    Report::basins(out, basins.voids.seed.size(), basins.overdense.seed.size());
    report.step(out);
  }
  if (basins.voids.seed.empty())
    throw Error("no void found: the divergence is 0 or positive in every unmasked cell");
  BasinCatalog voids, overdense;
  lightcone_basins(lc, adjacency, basins, voids, overdense);
  lightcone_centres(lc, adjacency, basins, distances, voids, overdense);
  {
    std::vector<double> read;
    read.reserve(3 * (entry.nTracers - entry.counts.tracersOutsideMask -
                      tracersOutsideCut - div.nOutsideGrid));
    for (std::size_t i = 0; i < entry.nTracers; ++i)
      if (div.cell[i] >= 0) read.insert(read.end(), entry.tracers.begin() + 3*i, entry.tracers.begin() + 3*i + 3);
    lightcone_densities(lc, basins, read, entry.randoms, voids, overdense);
  }

  Result result;
  result.config = config;
  result.config.divergenceCellSize = lc.cells.cellSizeMps;
  result.nTracers = entry.nTracers;
  result.nRealizations = entry.nRealizations;
  result.geometry = entry.cartesian ? otswap::Geometry::LightconeCartesian : otswap::Geometry::LightconeSky;
  result.ids = ids;
  result.voids = std::move(voids);
  result.overdense = std::move(overdense);
  result.outsideGrid = div.outsideGrid;
  result.mpsProfile = lc.cells.mpsProfile;
  result.maskNside = mask.nside();
  if (entry.cartesian) result.distanceCut = distanceCut;
  else result.redshiftCut = redshiftCut;
  if (reconstruction != nullptr) result.distances = reconstruction->distances;
  else if (distances != nullptr) result.distances = std::make_shared<const otswap::DistanceTable>(*distances);
  result.counts = entry.counts;
  if (report.detailed()) {
    std::ostringstream out = Report::line();
    out << "catalogues of the basins";
    report.step(out);
  }

  if (config.keepAssignment) {
    TracerAssignment a;
    a.cellIndex = div.cell;
    a.used = div.used;
    a.inMask = entry.tracerSelection.inMask;
    a.inCut = entry.tracerSelection.inCut;
    a.voidIndex.assign(entry.nTracers, -1);
    a.overdenseIndex.assign(entry.nTracers, -1);
    a.distance.assign(entry.nTracers, std::numeric_limits<double>::quiet_NaN());
    const std::int64_t N = (std::int64_t)entry.nTracers;
#pragma omp parallel for schedule(static)
    for (std::int64_t i = 0; i < N; ++i) {
      const std::int64_t c = div.cell[(std::size_t)i];
      if (c < 0) continue;
      const std::int64_t v = lc.cells.voidIndex[(std::size_t)c];
      const std::int64_t o = lc.cells.overdenseIndex[(std::size_t)c];
      a.voidIndex[(std::size_t)i] = v;
      a.overdenseIndex[(std::size_t)i] = o;
      if (v < 0 && o < 0) continue;
      const double* centre = v >= 0 ? &result.voids.centre[3 * (std::size_t)v]
                                    : &result.overdense.centre[3 * (std::size_t)o];
      const double* x = &entry.tracers[3 * (std::size_t)i];
      const double dx = x[0] - centre[0];
      const double dy = x[1] - centre[1];
      const double dz = x[2] - centre[2];
      a.distance[(std::size_t)i] = std::sqrt(dx*dx + dy*dy + dz*dz);
    }
    result.assignment = std::move(a);
  }
  if (config.keepDivergence) {
    lc.cells.nRealizations = entry.nRealizations;
    lc.cells.nRealizationsMean = config.nRealizationsMean;
    result.divergence = std::move(lc.cells);
  }
  if (report.detailed() && (config.keepAssignment || config.keepDivergence)) {
    std::ostringstream out = Report::line();
    out << "kept the " << (!config.keepDivergence ? "tracer assignment"
                           : !config.keepAssignment ? "divergence grid"
                           : "tracer assignment and the divergence grid");
    report.step(out);
  }

  result.elapsedSeconds = report.elapsed();
  if (report.normal()) {
    const Counts& counts = result.counts;
    std::ostringstream out = Report::line();
    out << (randoms != nullptr ? "findVoidsLightconeFromCartesian" : "findVoidsLightcone") << ": ";
    Report::basins(out, result.voids.nBasins, result.overdense.nBasins);
    out << " from " << counts.tracers << (counts.tracers == 1 ? " tracer " : " tracers ");
    Report::time(out, result.elapsedSeconds);
    out << "; "
        << counts.tracers - counts.tracersOutsideMask - tracersOutsideCut - counts.tracersOutsideGrid -
           counts.tracersUsed
        << " without a valid displacement";
    report.write(out.str());
  }
  return result;
}


// ============================================================================


bitvf::internal::PipelineSelection bitvf::internal::check_pipeline_sky (const std::vector<double>& tracersSky,
                                                         const std::vector<double>& randomsSky,
                                                         const otswap::Mask& mask,
                                                         const otswap::DistanceTable& distances,
                                                         const otswap::RedshiftCut& cut,
                                                         const std::vector<std::int64_t>& ids, const std::string& fn)
{
  const std::size_t N = check_sky(tracersSky, "tracersSky", fn);
  const std::size_t M = check_sky(randomsSky, "randomsSky", fn);
  if (std::isnan(cut.min) || std::isnan(cut.max) || cut.min > cut.max)
    throw Error("the redshift cut is [" + num(cut.min) + ", " + num(cut.max) +
                "]; neither bound may be NaN and the lower bound must not exceed the upper one");
  check_ids(ids, N, fn, false);
  check_sky_rows(tracersSky, "tracers", "");
  check_sky_rows(randomsSky, "randoms", "");

  std::vector<double> tSky = tracersSky, rSky = randomsSky;
  fold_right_ascension(tSky);
  fold_right_ascension(rSky);
  const Selection ts = select_rows(tSky, mask, cut.min, cut.max);
  const Selection rs = select_rows(rSky, mask, cut.min, cut.max);
  check_usable(tSky, ts, distances, "tracers");
  check_usable(rSky, rs, distances, "randoms");
  if (M - rs.outsideMask - rs.outsideCut == 0)
    throw Error("no random is left: of " + std::to_string(M) + " randoms, " + left_out(rs.outsideMask, rs.outsideCut));

  PipelineSelection out;
  out.inMask = ts.inMask;
  out.inCut = ts.inCut;
  out.tracersOutsideMask = ts.outsideMask;
  out.tracersOutsideRedshiftCut = ts.outsideCut;
  out.redshift.reserve(N - ts.outsideMask - ts.outsideCut);
  for (std::size_t i = 0; i < N; ++i)
    if (ts.inMask[i] && ts.inCut[i]) out.redshift.push_back(tSky[3*i+2]);
  out.nRandomsKept = M - rs.outsideMask - rs.outsideCut;
  out.randomRows.reserve(out.nRandomsKept);
  for (std::size_t i = 0; i < M; ++i)
    if (rs.inMask[i] && rs.inCut[i]) out.randomRows.push_back(i);
  return out;
}


// ============================================================================


bitvf::internal::ExternalSelection bitvf::internal::select_external_randoms (const std::vector<double>& sky,
                                                                             const otswap::Mask& mask,
                                                                             const otswap::DistanceTable& distances,
                                                                             const otswap::RedshiftCut& cut,
                                                                             const std::string& fn)
{
  const std::size_t E = check_sky(sky, "randomsSkySecondPass", fn);
  check_sky_rows(sky, "second-pass randoms", "");
  std::vector<double> folded = sky;
  fold_right_ascension(folded);
  const Selection s = select_rows(folded, mask, cut.min, cut.max);
  const double lo = distances.minRedshift(), hi = distances.maxRedshift();
  ExternalSelection out;
  out.nGiven = E;
  out.outsideMask = s.outsideMask;
  out.outsideCut = s.outsideCut;
  for (std::size_t i = 0; i < E; ++i) {
    if (!s.inMask[i] || !s.inCut[i]) continue;
    const double z = folded[3*i+2];
    if (!(z >= lo && z <= hi))
      throw Error("the redshift of second-pass random " + std::to_string(i) + " (from 0) is " + num(z) +
                  ", outside the distance table [" + num(lo) + ", " + num(hi) + "]");
    out.rows.push_back(i);
  }
  if (out.rows.empty())
    throw Error("no second-pass random is left: of " + std::to_string(E) + " randoms, " +
                left_out(s.outsideMask, s.outsideCut));
  return out;
}

std::vector<std::size_t> bitvf::internal::external_in_grid (const std::vector<double>& sky,
                                                            const std::vector<std::size_t>& rows,
                                                            const LightconeGrid& grid,
                                                            const otswap::DistanceTable& distances)
{
  std::vector<std::size_t> inside;
  inside.reserve(rows.size());
  for (const std::size_t r : rows) {
    std::vector<double> row(sky.begin() + 3*r, sky.begin() + 3*r + 3);
    fold_right_ascension(row);
    const double d = call_otswap([&] { return distances.distanceAt(row[2]); });
    if (lightcone_cell(grid, d, row[0], row[1]) >= 0) inside.push_back(r);
  }
  return inside;
}


// ============================================================================


bitvf::internal::PipelineSelection bitvf::internal::check_pipeline_cartesian (const std::vector<double>& tracers,
                                                                              const std::vector<double>& randoms,
                                                                              const otswap::Mask& mask,
                                                                              const otswap::DistanceCut& cut,
                                                                              const std::vector<std::int64_t>& ids,
                                                                              const std::string& fn)
{
  const std::size_t N = check_sky(tracers, "tracers", fn);
  const std::size_t M = check_sky(randoms, "randoms", fn);
  if (std::isnan(cut.min) || std::isnan(cut.max) || cut.min > cut.max)
    throw Error("the distance cut is [" + num(cut.min) + ", " + num(cut.max) +
                "]; neither bound may be NaN and the lower bound must not exceed the upper one");
  check_ids(ids, N, fn, false);
  check_finite_rows(tracers, "tracers");
  check_finite_rows(randoms, "randoms");
  const std::vector<double> tSky = polar_of(tracers, "tracers");
  const std::vector<double> rSky = polar_of(randoms, "randoms");
  const Selection ts = select_rows(tSky, mask, cut.min, cut.max);
  const Selection rs = select_rows(rSky, mask, cut.min, cut.max);
  if (M - rs.outsideMask - rs.outsideCut == 0)
    throw Error("no random is left: of " + std::to_string(M) + " randoms, " +
                left_out(rs.outsideMask, rs.outsideCut, "distance cut"));

  PipelineSelection out;
  out.inMask = ts.inMask;
  out.inCut = ts.inCut;
  out.tracersOutsideMask = ts.outsideMask;
  out.tracersOutsideDistanceCut = ts.outsideCut;
  out.distance.reserve(N - ts.outsideMask - ts.outsideCut);
  for (std::size_t i = 0; i < N; ++i)
    if (ts.inMask[i] && ts.inCut[i]) out.distance.push_back(tSky[3*i+2]);
  out.nRandomsKept = M - rs.outsideMask - rs.outsideCut;
  out.randomRows.reserve(out.nRandomsKept);
  for (std::size_t i = 0; i < M; ++i)
    if (rs.inMask[i] && rs.inCut[i]) out.randomRows.push_back(i);
  return out;
}


// ============================================================================


bitvf::internal::ExternalSelection bitvf::internal::select_external_randoms_cartesian (
  const std::vector<double>& randoms, const otswap::Mask& mask, const otswap::DistanceCut& cut, const std::string& fn)
{
  const std::size_t E = check_sky(randoms, "randomsSecondPass", fn);
  check_finite_rows(randoms, "second-pass randoms");
  const std::vector<double> sky = polar_of(randoms, "second-pass randoms");
  const Selection s = select_rows(sky, mask, cut.min, cut.max);
  ExternalSelection out;
  out.nGiven = E;
  out.outsideMask = s.outsideMask;
  out.outsideCut = s.outsideCut;
  for (std::size_t i = 0; i < E; ++i)
    if (s.inMask[i] && s.inCut[i]) out.rows.push_back(i);
  if (out.rows.empty())
    throw Error("no second-pass random is left: of " + std::to_string(E) + " randoms, " +
                left_out(s.outsideMask, s.outsideCut, "distance cut"));
  return out;
}

std::vector<std::size_t> bitvf::internal::external_in_grid_cartesian (const std::vector<double>& randoms,
                                                                      const std::vector<std::size_t>& rows,
                                                                      const LightconeGrid& grid)
{
  std::vector<std::size_t> inside;
  inside.reserve(rows.size());
  for (const std::size_t r : rows) {
    double d, ra, dec;
    otswap::pointToSky(randoms[3*r], randoms[3*r+1], randoms[3*r+2], d, ra, dec);
    if (lightcone_cell(grid, d, ra, dec) >= 0) inside.push_back(r);
  }
  return inside;
}


// ============================================================================


bitvf::DivergenceGrid bitvf::lightconeGrid (const otswap::Result& reconstruction, const std::vector<double>& randomsSky,
                                            const otswap::Mask& mask, const std::optional<double> divergenceCellSize)
{
  const std::string fn = "lightconeGrid";
  const ResultCuts cuts = check_reconstruction(reconstruction, mask, nullptr, true, false);
  const otswap::Result& rec = reconstruction;
  Config config;
  config.verbosity = otswap::Verbosity::Silent;
  config.divergenceCellSize = divergenceCellSize;
  internal::Report report(config.verbosity, nullptr);
  Entry entry = check_entry(&rec.tracers, rec.tracersSky, rec.displacement, rec.valid, nullptr, randomsSky, mask,
                            rec.distances.get(), rec.mpsProfile, config, cuts.redshift, {}, rec.ids, nullptr, &rec,
                            fn, true, report);
  const internal::LightconeGrid lc = entry_grid(entry, mask, rec.distances.get(), rec.mpsProfile,
                                                divergenceCellSize, nullptr, fn, report);
  return defining_fields(lc.cells);
}

bitvf::DivergenceGrid bitvf::lightconeGridFromCartesian (const otswap::Result& reconstruction,
                                                         const std::vector<double>& randoms, const otswap::Mask& mask,
                                                         const std::optional<double> divergenceCellSize)
{
  const std::string fn = "lightconeGridFromCartesian";
  const ResultCuts cuts = check_reconstruction(reconstruction, mask, nullptr, true, true);
  const otswap::Result& rec = reconstruction;
  Config config;
  config.verbosity = otswap::Verbosity::Silent;
  config.divergenceCellSize = divergenceCellSize;
  internal::Report report(config.verbosity, nullptr);
  Entry entry = check_entry(&rec.tracers, {}, rec.displacement, rec.valid, &randoms, {}, mask, rec.distances.get(),
                            rec.mpsProfile, config, {}, cuts.distance, rec.ids, nullptr, &rec, fn, true, report);
  const internal::LightconeGrid lc = entry_grid(entry, mask, rec.distances.get(), rec.mpsProfile,
                                                divergenceCellSize, nullptr, fn, report);
  return defining_fields(lc.cells);
}


// ============================================================================


bitvf::DivergenceGrid bitvf::lightconeGrid (const std::vector<double>& tracersSky, const std::vector<double>& randomsSky,
                                            const otswap::Mask& mask, const otswap::DistanceTable& distances,
                                            const otswap::MpsProfile& mps, const double divergenceCellSize,
                                            const otswap::RedshiftCut& redshiftCut)
{
  const std::string fn = "lightconeGrid";
  Config config;
  config.verbosity = otswap::Verbosity::Silent;
  config.divergenceCellSize = divergenceCellSize;
  internal::Report report(config.verbosity, nullptr);
  Entry entry = check_entry(nullptr, tracersSky, {}, {}, nullptr, randomsSky, mask, &distances, mps, config,
                            redshiftCut, {}, {}, nullptr, nullptr, fn, false, report);
  const internal::LightconeGrid lc = entry_grid(entry, mask, &distances, mps,
                                                config.divergenceCellSize, nullptr, fn, report);
  return defining_fields(lc.cells);
}

bitvf::DivergenceGrid bitvf::lightconeGridFromCartesian (const std::vector<double>& tracers,
                                                         const std::vector<double>& randoms, const otswap::Mask& mask,
                                                         const otswap::MpsProfile& mps, const double divergenceCellSize,
                                                         const otswap::DistanceTable* distances,
                                                         const otswap::DistanceCut& distanceCut)
{
  const std::string fn = "lightconeGridFromCartesian";
  Config config;
  config.verbosity = otswap::Verbosity::Silent;
  config.divergenceCellSize = divergenceCellSize;
  internal::Report report(config.verbosity, nullptr);
  Entry entry = check_entry(&tracers, {}, {}, {}, &randoms, {}, mask, distances, mps, config, {}, distanceCut, {},
                            nullptr, nullptr, fn, false, report);
  const internal::LightconeGrid lc = entry_grid(entry, mask, distances, mps,
                                                config.divergenceCellSize, nullptr, fn, report);
  return defining_fields(lc.cells);
}


// ============================================================================


bitvf::Result bitvf::findVoidsLightcone (const std::vector<double>& tracersSky,
                                         const std::vector<double>& displacement,
                                         const std::vector<std::uint8_t>& valid,
                                         const std::vector<double>& randomsSky, const otswap::Mask& mask,
                                         const otswap::DistanceTable& distances, const otswap::MpsProfile& mps,
                                         const Config& config, const otswap::RedshiftCut& redshiftCut,
                                         const std::vector<std::int64_t>& ids, const DivergenceGrid* grid)
{
  return internal::runLightcone(nullptr, tracersSky, displacement, valid, nullptr, randomsSky, mask, &distances,
                                mps, config, redshiftCut, {}, ids, grid, nullptr);
}

bitvf::Result bitvf::findVoidsLightconeFromCartesian (const std::vector<double>& tracers,
                                                      const std::vector<double>& displacement,
                                                      const std::vector<std::uint8_t>& valid,
                                                      const std::vector<double>& randoms, const otswap::Mask& mask,
                                                      const otswap::MpsProfile& mps, const Config& config,
                                                      const otswap::DistanceTable* distances,
                                                      const otswap::DistanceCut& distanceCut,
                                                      const std::vector<std::int64_t>& ids, const DivergenceGrid* grid)
{
  return internal::runLightcone(&tracers, {}, displacement, valid, &randoms, {}, mask, distances, mps, config,
                                {}, distanceCut, ids, grid, nullptr);
}

bitvf::Result bitvf::findVoidsLightcone (const otswap::Result& reconstruction, const std::vector<double>& randomsSky,
                                         const otswap::Mask& mask, const Config& config, const DivergenceGrid* grid)
{
  const ResultCuts cuts = check_reconstruction(reconstruction, mask, grid, false, false);
  const otswap::Result& rec = reconstruction;
  Result result = internal::runLightcone(&rec.tracers, rec.tracersSky, rec.displacement, rec.valid, nullptr, randomsSky,
                                         mask, rec.distances.get(), rec.mpsProfile, config, cuts.redshift, {}, rec.ids,
                                         grid, &rec);
  result.seed = rec.config.seed;
  return result;
}

bitvf::Result bitvf::findVoidsLightconeFromCartesian (const otswap::Result& reconstruction,
                                                      const std::vector<double>& randoms, const otswap::Mask& mask,
                                                      const Config& config, const DivergenceGrid* grid)
{
  const ResultCuts cuts = check_reconstruction(reconstruction, mask, grid, false, true);
  const otswap::Result& rec = reconstruction;
  Result result = internal::runLightcone(&rec.tracers, {}, rec.displacement, rec.valid, &randoms, {}, mask,
                                         rec.distances.get(), rec.mpsProfile, config, {}, cuts.distance, rec.ids, grid,
                                         &rec);
  result.seed = rec.config.seed;
  return result;
}


// ============================================================================


void bitvf::internal::check_lightcone_record (const DivergenceGrid& grid, const std::string& fn,
                                              const std::string& name)
{
  check_grid(grid, fn, name);
}
