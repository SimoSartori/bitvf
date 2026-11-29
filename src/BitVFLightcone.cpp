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

/**
 *  @file src/BitVFLightcone.cpp
 *
 *  @brief The lightcone pipelines, runLightcone and runLightconeFromCartesian.
 *
 *  @author Simone Sartori <simone.sartori@inaf.it>
 */

#include <cmath>
#include <cstdint>
#include <limits>
#include <locale>
#include <optional>
#include <random>
#include <sstream>
#include <string>
#include <utility>
#include <vector>

#include "otswap/Random.h"
#include "internal.h"


bitvf::internal::LightconeSecondPass bitvf::internal::lightcone_second_pass (const otswap::RealSpaceCatalog& real,
                                                                             const LightconeGrid& grid,
                                                                             const otswap::DistanceTable& distances,
                                                                             const otswap::RedshiftCut& cut,
                                                                             const std::vector<std::int64_t>& ids)
{
  const std::size_t N = real.nObjects;
  LightconeSecondPass pass;
  pass.uncorrected.assign(N, 0);
  pass.outsideCut.assign(N, 0);
  pass.outsideGrid.assign(N, 0);
  for (std::size_t i = 0; i < N; ++i) {
    const otswap::CorrectionStatus status = real.status[i];
    if (status != otswap::CorrectionStatus::Corrected && status != otswap::CorrectionStatus::MovedByNeighbours) {
      pass.uncorrected[i] = 1;
      ++pass.nUncorrected;
      continue;
    }
    const double* sky = &real.sky[3*i];
    if (!(sky[2] >= cut.min && sky[2] <= cut.max)) {
      pass.outsideCut[i] = 1;
      ++pass.nOutsideCut;
      continue;
    }
    const double distance = call_otswap([&] { return distances.distanceAt(sky[2]); });
    if (lightcone_cell(grid, distance, sky[0], sky[1]) < 0) {
      pass.outsideGrid[i] = 1;
      ++pass.nOutsideGrid;
      continue;
    }
    pass.rows.push_back(i);
    pass.tracersSky.insert(pass.tracersSky.end(), sky, sky + 3);
    pass.ids.push_back(ids.empty() ? (std::int64_t)i : ids[i]);
  }
  if (pass.rows.empty())
    throw Error("no tracer is left for the real-space reconstruction: of " + std::to_string(N) + " tracers, " +
                std::to_string(pass.nUncorrected) + " were left uncorrected, " + std::to_string(pass.nOutsideCut) +
                " were moved outside the redshift cut and " + std::to_string(pass.nOutsideGrid) +
                " were moved outside the first pass's grid");
  return pass;
}


bitvf::internal::LightconeSecondPass bitvf::internal::lightcone_second_pass_cartesian (
  const otswap::RealSpaceCatalog& real, const LightconeGrid& grid, const otswap::DistanceCut& cut,
  const std::vector<std::int64_t>& ids)
{
  const std::size_t N = real.nObjects;
  LightconeSecondPass pass;
  pass.uncorrected.assign(N, 0);
  pass.outsideCut.assign(N, 0);
  pass.outsideGrid.assign(N, 0);
  for (std::size_t i = 0; i < N; ++i) {
    const otswap::CorrectionStatus status = real.status[i];
    if (status != otswap::CorrectionStatus::Corrected && status != otswap::CorrectionStatus::MovedByNeighbours) {
      pass.uncorrected[i] = 1;
      ++pass.nUncorrected;
      continue;
    }
    const double* x = &real.cartesian[3*i];
    double distance, ra, dec;
    otswap::pointToSky(x[0], x[1], x[2], distance, ra, dec);
    if (!(distance >= cut.min && distance <= cut.max)) {
      pass.outsideCut[i] = 1;
      ++pass.nOutsideCut;
      continue;
    }
    if (lightcone_cell(grid, distance, ra, dec) < 0) {
      pass.outsideGrid[i] = 1;
      ++pass.nOutsideGrid;
      continue;
    }
    pass.rows.push_back(i);
    pass.tracers.insert(pass.tracers.end(), x, x + 3);
    pass.tracersSky.push_back(ra);
    pass.tracersSky.push_back(dec);
    pass.tracersSky.push_back(distance);
    pass.ids.push_back(ids.empty() ? (std::int64_t)i : ids[i]);
  }
  if (pass.rows.empty())
    throw Error("no tracer is left for the real-space reconstruction: of " + std::to_string(N) + " tracers, " +
                std::to_string(pass.nUncorrected) + " were left uncorrected, " + std::to_string(pass.nOutsideCut) +
                " were moved outside the distance cut and " + std::to_string(pass.nOutsideGrid) +
                " were moved outside the first pass's grid");
  return pass;
}


// ============================================================================


std::vector<double> bitvf::internal::resample_randoms (const std::vector<double>& randomsSky,
                                                       const std::vector<std::size_t>& rows,
                                                       const std::vector<double>& tracersSky, const unsigned seed)
{
  const unsigned k = (unsigned)(tracersSky.size() / 3);
  std::mt19937 engine(seed);
  std::vector<double> out;
  out.reserve(3 * rows.size());
  for (const std::size_t row : rows) {
    const unsigned t = otswap::uniformInt(engine, k);
    out.push_back(randomsSky[3*row]);
    out.push_back(randomsSky[3*row+1]);
    out.push_back(tracersSky[3*t+2]);
  }
  return out;
}

std::vector<double> bitvf::internal::resample_randoms_cartesian (const std::vector<double>& randoms,
                                                                 const std::vector<std::size_t>& rows,
                                                                 const std::vector<double>& tracersSky,
                                                                 const unsigned seed)
{
  const unsigned k = (unsigned)(tracersSky.size() / 3);
  std::mt19937 engine(seed);
  std::vector<double> out;
  out.reserve(3 * rows.size());
  for (const std::size_t row : rows) {
    const unsigned t = otswap::uniformInt(engine, k);
    const double* x = &randoms[3*row];
    double distance, ra, dec;
    otswap::pointToSky(x[0], x[1], x[2], distance, ra, dec);
    const double scale = tracersSky[3*t+2] / distance;
    out.push_back(x[0] * scale);
    out.push_back(x[1] * scale);
    out.push_back(x[2] * scale);
  }
  return out;
}


// ============================================================================


namespace {

  /// The offset from the reconstruction's seed to the seed of the resampled randoms
  constexpr unsigned kRandomSeedOffset = 104729u;

  /**
   *  @brief Describe every input row in the result of the real-space
   *  search, which holds the rows of the second pass only: the sizes,
   *  the flags and the counts of the run, and the assignment's columns
   *  one per input row.
   *  @param result the result of the second search, its rows those of pass.rows
   *  @param pass the second pass; its flags are moved into result
   *  @param first the first pass's selection, carried into result
   */
  void map_back (bitvf::Result& result, bitvf::internal::LightconeSecondPass& pass,
                 const bitvf::internal::PipelineSelection& first, const std::size_t N,
                 const std::vector<std::int64_t>& ids)
  {
    result.nTracers = N;
    result.ids = ids;
    result.counts.tracers = N;
    result.counts.tracersUncorrected = pass.nUncorrected;
    result.counts.tracersOutsideCut = pass.nOutsideCut;
    result.counts.tracersOutsideGrid = pass.nOutsideGrid;
    result.counts.tracersOutsideMask = first.tracersOutsideMask;
    result.counts.tracersOutsideRedshiftCut = first.tracersOutsideRedshiftCut;
    result.counts.tracersOutsideDistanceCut = first.tracersOutsideDistanceCut;
    result.uncorrected = std::move(pass.uncorrected);
    result.outsideCut = std::move(pass.outsideCut);
    result.outsideGrid = std::move(pass.outsideGrid);

    if (!result.assignment) return;
    const bitvf::TracerAssignment& from = *result.assignment;
    bitvf::TracerAssignment to;
    to.cellIndex.assign(N, -1);
    to.voidIndex.assign(N, -1);
    to.overdenseIndex.assign(N, -1);
    to.distance.assign(N, std::numeric_limits<double>::quiet_NaN());
    to.inMask = first.inMask;
    to.inCut = first.inCut;
    if (!from.used.empty()) to.used.assign(N, 0);
    for (std::size_t j = 0; j < pass.rows.size(); ++j) {
      const std::size_t i = pass.rows[j];
      to.cellIndex[i] = from.cellIndex[j];
      to.voidIndex[i] = from.voidIndex[j];
      to.overdenseIndex[i] = from.overdenseIndex[j];
      to.distance[i] = from.distance[j];
      if (!from.used.empty()) to.used[i] = from.used[j];
    }
    result.assignment = std::move(to);
  }

  /**
   *  @brief Check every argument of runLightcone that can be checked before
   *  any work, in the order of the table of its errors, and select the rows
   *  the first reconstruction keeps.
   *  @return the redshifts of the kept tracers and the number of randoms kept
   */
  bitvf::internal::PipelineSelection check_run (const std::vector<double>& tracersSky,
                                                const std::vector<double>& randomsSky, const otswap::Mask& mask,
                                                const otswap::DistanceTable& distances,
                                                const bitvf::LightconeConfig& config,
                                                const std::vector<double>& randomsSkySecondPass,
                                                const std::vector<std::int64_t>& ids, const std::string& fn,
                                                bitvf::internal::ExternalSelection& external)
  {
    using bitvf::Error;

    const bitvf::internal::PipelineSelection selected =
      bitvf::internal::check_pipeline_sky(tracersSky, randomsSky, mask, distances, config.cut, ids, fn);
    if (config.nBins == 0) throw Error("the number of bins is 0; it must be at least 1");
    if (config.ot.nRealizations == 0) throw Error("the number of realizations is 0; it must be at least 1");
    bitvf::internal::check_config(config.voids, false);

    if (!randomsSkySecondPass.empty() && !config.rsd)
      throw Error("second-pass randoms were given, but no correction of redshift-space distortions is requested");
    if (config.rsd) {
      const bitvf::LightconeRsd& rsd = *config.rsd;
      if (rsd.secondPassRandoms == bitvf::SecondPassRandoms::External && randomsSkySecondPass.empty())
        throw Error("the second-pass randoms are External but none were given");
      if (rsd.secondPassRandoms != bitvf::SecondPassRandoms::External && !randomsSkySecondPass.empty())
        throw Error("second-pass randoms were given, but their mode is None or Resample, which draws its own");
      if (!std::isfinite(rsd.sigma) || rsd.sigma < 0.)
        throw Error("the smoothing width is " + std::to_string(rsd.sigma) +
                         " in coordinate units; it must be finite and non-negative");
      if (rsd.secondPassRandoms == bitvf::SecondPassRandoms::External)
        external = bitvf::internal::select_external_randoms(randomsSkySecondPass, mask, distances, config.cut, fn);
      bitvf::internal::call_otswap([&] { return otswap::rsdFactor(selected.redshift, distances, rsd.bias); });
    }

    return selected;
  }

  /**
   *  @brief Check every argument of runLightconeFromCartesian that can be
   *  checked before any work, in the order of the table of its errors, and
   *  select the rows the first reconstruction keeps.
   *  @return the distances of the kept tracers and the number of randoms
   *  kept
   */
  bitvf::internal::PipelineSelection check_run_cartesian (const std::vector<double>& tracers,
                                                          const std::vector<double>& randoms,
                                                          const otswap::Mask& mask,
                                                          const bitvf::LightconeConfig& config,
                                                          const std::vector<double>& randomsSecondPass,
                                                          const otswap::DistanceTable* distances,
                                                          const otswap::DistanceCut& cut,
                                                          const std::vector<std::int64_t>& ids, const std::string& fn,
                                                          bitvf::internal::ExternalSelection& external)
  {
    using bitvf::Error;

    const bitvf::internal::PipelineSelection selected =
      bitvf::internal::check_pipeline_cartesian(tracers, randoms, mask, cut, ids, fn);
    if (!(config.cut.min == -std::numeric_limits<double>::infinity() &&
          config.cut.max == std::numeric_limits<double>::infinity()))
      throw Error("a redshift cut is set in the configuration; a run from Cartesian positions takes a distance cut "
                  "instead");
    if (config.nBins == 0) throw Error("the number of bins is 0; it must be at least 1");
    if (config.ot.nRealizations == 0) throw Error("the number of realizations is 0; it must be at least 1");
    bitvf::internal::check_config(config.voids, false);

    if (!randomsSecondPass.empty() && !config.rsd)
      throw Error("second-pass randoms were given, but no correction of redshift-space distortions is requested");
    if (config.rsd) {
      const bitvf::LightconeRsd& rsd = *config.rsd;
      if (distances == nullptr)
        throw Error("a correction of redshift-space distortions is requested but no distance table is given; the "
                    "correction needs one");
      if (rsd.secondPassRandoms == bitvf::SecondPassRandoms::External && randomsSecondPass.empty())
        throw Error("the second-pass randoms are External but none were given");
      if (rsd.secondPassRandoms != bitvf::SecondPassRandoms::External && !randomsSecondPass.empty())
        throw Error("second-pass randoms were given, but their mode is None or Resample, which draws its own");
      if (!std::isfinite(rsd.sigma) || rsd.sigma < 0.)
        throw Error("the smoothing width is " + std::to_string(rsd.sigma) +
                         " in coordinate units; it must be finite and non-negative");
      if (rsd.secondPassRandoms == bitvf::SecondPassRandoms::External)
        external = bitvf::internal::select_external_randoms_cartesian(randomsSecondPass, mask, cut, fn);
      const double lo = distances->distance().front(), hi = distances->distance().back();
      std::vector<double> redshift;
      redshift.reserve(selected.distance.size());
      std::size_t j = 0;
      for (std::size_t i = 0; i < selected.inMask.size(); ++i) {
        if (!selected.inMask[i] || !selected.inCut[i]) continue;
        const double d = selected.distance[j++];
        if (!(d >= lo && d <= hi)) {
          std::ostringstream message;
          message.imbue(std::locale::classic());
          message.precision(17);
          message << "the distance of tracer " << i << " (from 0) is " << d << ", outside the distance table ["
                  << lo << ", " << hi << "]; the correction of redshift-space distortions needs every tracer kept "
                  << "inside it";
          throw Error(message.str());
        }
        redshift.push_back(bitvf::internal::call_otswap([&] { return distances->redshiftAt(d); }));
      }
      bitvf::internal::call_otswap([&] { return otswap::rsdFactor(redshift, *distances, rsd.bias); });
    }

    return selected;
  }

}


// ============================================================================


bitvf::BitVFResult bitvf::runLightcone (const std::vector<double>& tracersSky, const std::vector<double>& randomsSky,
                                        const otswap::Mask& mask, const otswap::DistanceTable& distances,
                                        const LightconeConfig& config,
                                        const std::vector<double>& randomsSkySecondPass,
                                        const std::vector<std::int64_t>& ids)
{
  const std::string fn = "runLightcone";
  internal::Report report(config.voids.verbosity, config.voids.log);

  internal::ExternalSelection external;
  const internal::PipelineSelection selected =
    check_run(tracersSky, randomsSky, mask, distances, config, randomsSkySecondPass, ids, fn, external);

  otswap::Config ot = config.ot;
  if (ot.seed == 0) {
    std::random_device device;
    unsigned drawn = device();
    while (drawn == 0) drawn = device();
    ot.seed = drawn;
  }

  auto reconstruct = [&] (const std::vector<double>& sky, const std::vector<double>& randoms) {
    return internal::call_otswap([&] {
      return otswap::reconstructLightcone(sky, randoms, mask, config.nBins, distances, ot, config.cut);
    });
  };

  otswap::Result first = reconstruct(tracersSky, randomsSky);
  first.ids = ids;

  BitVFResult out;
  out.seed = ot.seed;
  if (!config.rsd) {
    out.voids = findVoidsLightcone(first, randomsSky, mask, config.voids);
    if (config.keepReconstructions) out.reconstruction = std::move(first);
  }
  else {
    const LightconeRsd& rsd = *config.rsd;
    const DivergenceGrid grid = lightconeGrid(first, randomsSky, mask, config.voids.divergenceCellSize);
    Config voids = config.voids;
    voids.divergenceCellSize.reset();
    if (rsd.zspaceVoids) out.zspaceVoids = findVoidsLightcone(first, randomsSky, mask, voids, &grid);

    otswap::RealSpaceCatalog real = internal::call_otswap([&] {
      return otswap::realSpaceLightcone(first, distances, rsd.bias, rsd.sigma, rsd.correction);
    });

    report.lap();
    const internal::LightconeGrid lc = internal::lightcone_grid(grid, &distances, mask, true);
    internal::LightconeSecondPass pass = internal::lightcone_second_pass(real, lc, distances, config.cut, ids);
    const std::size_t N = tracersSky.size() / 3;
    if (report.detailed()) {
      std::ostringstream line = internal::Report::line();
      line << "second pass on " << pass.rows.size() << " of " << N << (N == 1 ? " tracer: " : " tracers: ")
           << pass.nUncorrected << " uncorrected, " << pass.nOutsideCut << " outside the redshift cut, "
           << pass.nOutsideGrid << " outside the first pass's grid";
      report.step(line);
    }

    std::vector<double> resampled;
    std::optional<unsigned> randomSeed;
    if (rsd.secondPassRandoms == SecondPassRandoms::Resample) {
      randomSeed = ot.seed + kRandomSeedOffset;
      resampled = internal::resample_randoms(randomsSky, selected.randomRows, pass.tracersSky, *randomSeed);
      if (report.detailed()) {
        const std::size_t k = pass.rows.size();
        std::ostringstream line = internal::Report::line();
        line << "resampled the redshifts of " << selected.nRandomsKept << " randoms from " << k
             << (k == 1 ? " tracer" : " tracers") << " with seed " << *randomSeed;
        report.write(line.str());
      }
    }
    std::vector<double> reduced;
    if (rsd.secondPassRandoms == SecondPassRandoms::External) {
      const std::vector<std::size_t> inside = internal::external_in_grid(randomsSkySecondPass, external.rows, lc, distances);
      const std::size_t needed = (std::size_t)config.ot.nRealizations * pass.rows.size();
      const std::size_t outsideGrid = external.rows.size() - inside.size();
      if (report.normal()) {
        std::ostringstream line = internal::Report::line();
        line << "external randoms: " << external.nGiven << " given, " << external.outsideMask
             << " on unobserved pixels, " << external.outsideCut << " outside the redshift cut, " << outsideGrid
             << " outside the first pass's grid, " << inside.size() << " kept of " << needed << " needed";
        report.write(line.str());
      }
      if (inside.size() < needed)
        throw Error("the external randoms leave " + std::to_string(inside.size()) + " of the " +
                    std::to_string(needed) + " needed (the number of realizations times the " +
                    std::to_string(pass.rows.size()) + " tracers kept after the correction): of " +
                    std::to_string(external.nGiven) + " given, " + std::to_string(external.outsideMask) +
                    " lie on unobserved pixels and " + std::to_string(external.outsideCut) +
                    " outside the redshift cut (removed by the reconstruction), and " +
                    std::to_string(outsideGrid) + " outside the first pass's grid");
      reduced.reserve(3 * inside.size());
      for (const std::size_t r : inside)
        reduced.insert(reduced.end(), randomsSkySecondPass.begin() + 3*r, randomsSkySecondPass.begin() + 3*r + 3);
    }
    else if (!randomSeed && report.detailed()) {
      std::ostringstream line = internal::Report::line();
      line << "second-pass randoms: the first pass's " << selected.nRandomsKept;
      report.write(line.str());
    }
    const bool external2 = rsd.secondPassRandoms == SecondPassRandoms::External;
    const std::vector<double>& randoms2 = external2 ? randomsSkySecondPass : randomSeed ? resampled : randomsSky;
    const std::vector<double>& otRandoms2 = external2 ? reduced : randoms2;

    otswap::Result second = reconstruct(pass.tracersSky, otRandoms2);
    second.ids = std::move(pass.ids);
    out.voids = findVoidsLightcone(second, randoms2, mask, voids, &grid);
    out.voids.randomSeed = randomSeed;
    map_back(out.voids, pass, selected, N, ids);

    if (config.keepReconstructions) {
      out.reconstruction = std::move(second);
      out.zspaceReconstruction = std::move(first);
      out.realSpace = std::move(real);
    }
  }

  if (report.normal()) {
    const std::size_t N = tracersSky.size() / 3;
    std::ostringstream line = internal::Report::line();
    line << fn << ": ";
    internal::Report::basins(line, out.voids.voids.nBasins, out.voids.overdense.nBasins);
    line << " from " << N << (N == 1 ? " tracer " : " tracers ");
    internal::Report::time(line, report.elapsed());
    report.write(line.str());
  }
  return out;
}


// ============================================================================


bitvf::BitVFResult bitvf::runLightconeFromCartesian (const std::vector<double>& tracers,
                                                     const std::vector<double>& randoms, const otswap::Mask& mask,
                                                     const LightconeConfig& config,
                                                     const std::vector<double>& randomsSecondPass,
                                                     const otswap::DistanceTable* distances,
                                                     const otswap::DistanceCut& distanceCut,
                                                     const std::vector<std::int64_t>& ids)
{
  const std::string fn = "runLightconeFromCartesian";
  internal::Report report(config.voids.verbosity, config.voids.log);

  internal::ExternalSelection external;
  const internal::PipelineSelection selected = check_run_cartesian(tracers, randoms, mask, config, randomsSecondPass,
                                                                   distances, distanceCut, ids, fn, external);

  otswap::Config ot = config.ot;
  if (ot.seed == 0) {
    std::random_device device;
    unsigned drawn = device();
    while (drawn == 0) drawn = device();
    ot.seed = drawn;
  }

  auto reconstruct = [&] (const std::vector<double>& t, const std::vector<double>& r) {
    return internal::call_otswap([&] {
      return otswap::reconstructLightcone(t, r, mask, config.nBins, ot, distances, distanceCut);
    });
  };

  otswap::Result first = reconstruct(tracers, randoms);
  first.ids = ids;

  BitVFResult out;
  out.seed = ot.seed;
  if (!config.rsd) {
    out.voids = findVoidsLightconeFromCartesian(first, randoms, mask, config.voids);
    if (config.keepReconstructions) out.reconstruction = std::move(first);
  }
  else {
    const LightconeRsd& rsd = *config.rsd;
    const DivergenceGrid grid = lightconeGridFromCartesian(first, randoms, mask, config.voids.divergenceCellSize);
    Config voids = config.voids;
    voids.divergenceCellSize.reset();
    if (rsd.zspaceVoids) out.zspaceVoids = findVoidsLightconeFromCartesian(first, randoms, mask, voids, &grid);

    otswap::RealSpaceCatalog real = internal::call_otswap([&] {
      return otswap::realSpaceLightcone(first, *distances, rsd.bias, rsd.sigma, rsd.correction);
    });

    report.lap();
    const internal::LightconeGrid lc = internal::lightcone_grid(grid, distances, mask, true);
    internal::LightconeSecondPass pass = internal::lightcone_second_pass_cartesian(real, lc, distanceCut, ids);
    const std::size_t N = tracers.size() / 3;
    if (report.detailed()) {
      std::ostringstream line = internal::Report::line();
      line << "second pass on " << pass.rows.size() << " of " << N << (N == 1 ? " tracer: " : " tracers: ")
           << pass.nUncorrected << " uncorrected, " << pass.nOutsideCut << " outside the distance cut, "
           << pass.nOutsideGrid << " outside the first pass's grid";
      report.step(line);
    }

    std::vector<double> resampled;
    std::optional<unsigned> randomSeed;
    if (rsd.secondPassRandoms == SecondPassRandoms::Resample) {
      randomSeed = ot.seed + kRandomSeedOffset;
      resampled = internal::resample_randoms_cartesian(randoms, selected.randomRows, pass.tracersSky, *randomSeed);
      if (report.detailed()) {
        const std::size_t k = pass.rows.size();
        std::ostringstream line = internal::Report::line();
        line << "resampled the distances of " << selected.nRandomsKept << " randoms from " << k
             << (k == 1 ? " tracer" : " tracers") << " with seed " << *randomSeed;
        report.write(line.str());
      }
    }
    std::vector<double> reduced;
    if (rsd.secondPassRandoms == SecondPassRandoms::External) {
      const std::vector<std::size_t> inside = internal::external_in_grid_cartesian(randomsSecondPass, external.rows, lc);
      const std::size_t needed = (std::size_t)config.ot.nRealizations * pass.rows.size();
      const std::size_t outsideGrid = external.rows.size() - inside.size();
      if (report.normal()) {
        std::ostringstream line = internal::Report::line();
        line << "external randoms: " << external.nGiven << " given, " << external.outsideMask
             << " on unobserved pixels, " << external.outsideCut << " outside the distance cut, " << outsideGrid
             << " outside the first pass's grid, " << inside.size() << " kept of " << needed << " needed";
        report.write(line.str());
      }
      if (inside.size() < needed)
        throw Error("the external randoms leave " + std::to_string(inside.size()) + " of the " +
                    std::to_string(needed) + " needed (the number of realizations times the " +
                    std::to_string(pass.rows.size()) + " tracers kept after the correction): of " +
                    std::to_string(external.nGiven) + " given, " + std::to_string(external.outsideMask) +
                    " lie on unobserved pixels and " + std::to_string(external.outsideCut) +
                    " outside the distance cut (removed by the reconstruction), and " +
                    std::to_string(outsideGrid) + " outside the first pass's grid");
      reduced.reserve(3 * inside.size());
      for (const std::size_t r : inside)
        reduced.insert(reduced.end(), randomsSecondPass.begin() + 3*r, randomsSecondPass.begin() + 3*r + 3);
    }
    else if (!randomSeed && report.detailed()) {
      std::ostringstream line = internal::Report::line();
      line << "second-pass randoms: the first pass's " << selected.nRandomsKept;
      report.write(line.str());
    }
    const bool external2 = rsd.secondPassRandoms == SecondPassRandoms::External;
    const std::vector<double>& randoms2 = external2 ? randomsSecondPass : randomSeed ? resampled : randoms;
    const std::vector<double>& otRandoms2 = external2 ? reduced : randoms2;

    otswap::Result second = reconstruct(pass.tracers, otRandoms2);
    second.ids = std::move(pass.ids);
    out.voids = findVoidsLightconeFromCartesian(second, randoms2, mask, voids, &grid);
    out.voids.randomSeed = randomSeed;
    map_back(out.voids, pass, selected, N, ids);

    if (config.keepReconstructions) {
      out.reconstruction = std::move(second);
      out.zspaceReconstruction = std::move(first);
      out.realSpace = std::move(real);
    }
  }

  if (report.normal()) {
    const std::size_t N = tracers.size() / 3;
    std::ostringstream line = internal::Report::line();
    line << fn << ": ";
    internal::Report::basins(line, out.voids.voids.nBasins, out.voids.overdense.nBasins);
    line << " from " << N << (N == 1 ? " tracer " : " tracers ");
    internal::Report::time(line, report.elapsed());
    report.write(line.str());
  }
  return out;
}
