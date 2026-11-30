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
 *  @file tests/test_lightcone_cartesian.cpp
 *
 *  @brief The lightcone search from Cartesian positions: with or without
 *  a distance table, from arrays or from a reconstruction, its grid, its
 *  distance cut, the refusal of the wrong kind of reconstruction, and the
 *  Cartesian pipeline runLightconeFromCartesian.
 */

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <fstream>
#include <iterator>
#include <limits>
#include <random>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "otswap/Maths.h"
#include "otswap/RSD.h"
#include "otswap/Random.h"
#include "otswap/io.h"
#include "bitvf/io.h"

#include "check.h"
#include "internal.h"

using namespace bitvf;

namespace {

  const otswap::DistanceTable& table ()
  {
    static const otswap::DistanceTable t(0.3, 0.7, -1., 0., 0., 2., 1000);
    return t;
  }

  const otswap::Mask& full_mask ()
  {
    static const otswap::Mask m(std::vector<double>(12, 1.), otswap::PixelOrdering::Ring);
    return m;
  }

  std::vector<double> patch (const std::size_t n, const unsigned seed)
  {
    std::mt19937 rng(seed);
    auto uniform = [&rng] (const double lo, const double hi) { return lo + (hi - lo) * (rng() / 4294967296.); };
    std::vector<double> sky;
    for (std::size_t i = 0; i < n; ++i) {
      sky.push_back(uniform(0.5, 1.));
      sky.push_back(otswap::maths::asin(uniform(otswap::maths::sin(-0.25), otswap::maths::sin(0.25))));
      sky.push_back(uniform(0.25, 0.4));
    }
    return otswap::toCartesian(sky, table());
  }

  const std::vector<double>& tracers ()
  {
    static const std::vector<double> t = patch(500, 11);
    return t;
  }

  const std::vector<double>& randoms ()
  {
    static const std::vector<double> r = patch(1500, 12);
    return r;
  }

  otswap::Result reconstruction (const otswap::DistanceTable* distances, const otswap::DistanceCut& cut = {})
  {
    otswap::Config c;
    c.nRealizations = 2;
    c.seed = 7;
    c.verbosity = otswap::Verbosity::Silent;
    return otswap::reconstructLightcone(tracers(), randoms(), full_mask(), 1, c, distances, cut);
  }

  Config search_config ()
  {
    Config c;
    c.divergenceCellSize = 0.5;
    c.keepDivergence = true;
    c.verbosity = otswap::Verbosity::Silent;
    return c;
  }

  bool same (const std::vector<double>& a, const std::vector<double>& b)
  {
    return a.size() == b.size() && (a.empty() || std::memcmp(a.data(), b.data(), a.size() * sizeof(double)) == 0);
  }

  bool same_search (const Result& a, const Result& b)
  {
    return same(a.voids.centre, b.voids.centre) && same(a.voids.radius, b.voids.radius) &&
           same(a.voids.deltaAv, b.voids.deltaAv) && same(a.voids.delta2Mps, b.voids.delta2Mps) &&
           same(a.overdense.centre, b.overdense.centre) && same(a.divergence->divergence, b.divergence->divergence) &&
           a.divergence->nCells == b.divergence->nCells;
  }

  std::string temporary (const std::string& name)
  {
    const char* dir = std::getenv("TMPDIR");
    std::string base = dir != nullptr ? dir : "/tmp";
    if (!base.empty() && base.back() != '/') base += '/';
    return base + "bitvf_test_lightcone_cartesian_" + name;
  }

  /// The first occurrence of @p from in @p file replaced by @p to; false when absent.
  bool edit (const std::string& file, const std::string& from, const std::string& to)
  {
    std::ifstream in(file, std::ios::binary);
    std::string text((std::istreambuf_iterator<char>(in)), std::istreambuf_iterator<char>());
    in.close();
    const std::size_t at = text.find(from);
    if (at == std::string::npos) return false;
    text.replace(at, from.size(), to);
    std::ofstream out(file, std::ios::binary);
    out << text;
    return true;
  }

  std::string keyword (const std::string& file, const std::string& name, const std::string& extname = "")
  {
    for (const otswap::io::Keyword& k : otswap::io::readKeywords(file, extname))
      if (k.name == name) return k.value;
    return "";
  }

  constexpr std::uint64_t kRecordedRunHash = 0x69939f0e988c99b8ull;

  LightconeConfig run_config (const bool rsd, const SecondPassRandoms mode = SecondPassRandoms::None)
  {
    LightconeConfig c;
    c.ot.nRealizations = 2;
    c.ot.seed = 7;
    c.ot.verbosity = otswap::Verbosity::Silent;
    c.nBins = 1;
    c.voids = search_config();
    if (rsd) {
      LightconeRsd r;
      r.bias = {{0., 1.}, {1.5, 1.5}};
      r.sigma = 20.;
      r.correction.verbosity = otswap::Verbosity::Silent;
      r.secondPassRandoms = mode;
      c.rsd = r;
    }
    return c;
  }

  void hash_bytes (std::uint64_t& h, const void* data, const std::size_t size)
  {
    const unsigned char* p = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < size; ++i) {
      h ^= p[i];
      h *= 0x100000001b3ull;
    }
  }

  template <typename T>
  void hash_vector (std::uint64_t& h, const std::vector<T>& v)
  {
    const std::uint64_t n = v.size();
    hash_bytes(h, &n, sizeof n);
    hash_bytes(h, v.data(), v.size() * sizeof(T));
  }

  void hash_result (std::uint64_t& h, const Result& r)
  {
    for (const BasinCatalog* c : {&r.voids, &r.overdense}) {
      hash_bytes(h, &c->nBasins, sizeof c->nBasins);
      hash_vector(h, c->centre);
      hash_vector(h, c->centreSky);
      hash_vector(h, c->radius);
      hash_vector(h, c->deltaAv);
      hash_vector(h, c->delta2Mps);
      hash_vector(h, c->nTracers);
    }
    hash_vector(h, r.uncorrected);
    hash_vector(h, r.outsideCut);
    hash_vector(h, r.outsideGrid);
    const Counts& k = r.counts;
    for (const std::size_t v : {k.tracers, k.tracersUsed, k.tracersUncorrected, k.tracersOutsideGrid,
                                k.tracersOutsideCut, k.randoms, k.randomsOutsideGrid, k.tracersOutsideDistanceCut})
      hash_bytes(h, &v, sizeof v);
  }

  std::uint64_t run_hash ()
  {
    std::uint64_t h = 0xcbf29ce484222325ull;
    const otswap::DistanceCut cut {table().distanceAt(0.26), table().distanceAt(0.39)};
    for (const SecondPassRandoms mode : {SecondPassRandoms::None, SecondPassRandoms::Resample,
                                         SecondPassRandoms::External}) {
      const std::vector<double> second = mode == SecondPassRandoms::External ? patch(1500, 13) : std::vector<double>();
      hash_result(h, runLightconeFromCartesian(tracers(), randoms(), full_mask(), run_config(true, mode), second,
                                               &table(), cut).voids);
    }
    return h;
  }

  bool all_nan_redshifts (const std::vector<double>& sky)
  {
    for (std::size_t i = 2; i < sky.size(); i += 3)
      if (!std::isnan(sky[i])) return false;
    return !sky.empty();
  }

}

int main ()
{
  const otswap::Result bare = reconstruction(nullptr);
  const otswap::Result withTable = reconstruction(&table());

  // Without a distance table, a Cartesian search runs on the profile in distance and leaves every redshift NaN.
  group("a Cartesian search needs no distance table; its redshifts are then NaN");
  Result r;
  try {
    r = findVoidsLightconeFromCartesian(bare, randoms(), full_mask(), search_config());
    check(r.voids.nBasins > 0 && !r.distances && !r.mpsProfile.distance.empty() && r.mpsProfile.redshift.empty(),
          "voids found, no table, profile in distance");
    check(all_nan_redshifts(r.voids.centreSky) && all_nan_redshifts(r.divergence->centreSky),
          "centre and cell redshifts are NaN");
    bool distances = r.voids.centreDistance.size() == r.voids.nBasins &&
                     r.overdense.centreDistance.size() == r.overdense.nBasins;
    for (const BasinCatalog* c : {&r.voids, &r.overdense})
      for (std::size_t b = 0; distances && b < c->nBasins; ++b) {
        double d = 0., ra = 0., dec = 0.;
        otswap::pointToSky(c->centre[3*b], c->centre[3*b+1], c->centre[3*b+2], d, ra, dec);
        distances = c->centreDistance[b] == d;
      }
    check(distances, "centreDistance is the distance of each centre from the observer");
  }
  catch (const std::exception& e) {
    check(false, std::string("the search without a table throws: ") + e.what());
  }

  // A distance table changes only the redshifts of the outputs, which it fills.
  group("a distance table fills the redshifts and changes nothing else");
  try {
    const Result t = findVoidsLightconeFromCartesian(withTable, randoms(), full_mask(), search_config());
    check(same_search(r, t), "the same search with and without the table");
    check(t.distances != nullptr, "Result::distances shares the table");
    bool filled = t.voids.nBasins > 0;
    for (std::size_t b = 0; b < t.voids.nBasins; ++b) {
      double d = 0., ra = 0., dec = 0.;
      otswap::pointToSky(t.voids.centre[3*b], t.voids.centre[3*b+1], t.voids.centre[3*b+2], d, ra, dec);
      filled = filled && t.voids.centreSky[3*b+2] == table().redshiftAt(d);
    }
    check(filled, "each centre's redshift is that of its distance");
  }
  catch (const std::exception& e) {
    check(false, std::string("the search with a table throws: ") + e.what());
  }

  // The array overload and the reconstruction overload give the same search.
  group("the array and reconstruction overloads agree bit for bit");
  try {
    const Result a = findVoidsLightconeFromCartesian(tracers(), bare.displacement, bare.valid, randoms(), full_mask(),
                                                     bare.mpsProfile, search_config());
    check(same_search(r, a), "arrays against reconstruction");
    check(r.seed == bare.config.seed && !a.seed, "the reconstruction's seed recorded, none from arrays");
  }
  catch (const std::exception& e) {
    check(false, std::string("the array overload throws: ") + e.what());
  }

  // The Cartesian grid builders return the grid the search builds.
  group("lightconeGridFromCartesian returns the grid of the search");
  try {
    const DivergenceGrid g = lightconeGridFromCartesian(bare, randoms(), full_mask(), 0.5);
    const DivergenceGrid h = lightconeGridFromCartesian(tracers(), randoms(), full_mask(), bare.mpsProfile, 0.5);
    for (const DivergenceGrid* x : {&g, &h})
      check(x->nCells == r.divergence->nCells && x->distanceMin == r.divergence->distanceMin &&
            x->distanceMax == r.divergence->distanceMax && x->raMin == r.divergence->raMin &&
            x->raMax == r.divergence->raMax && x->decMin == r.divergence->decMin &&
            x->decMax == r.divergence->decMax && same(x->mpsProfile.distance, r.mpsProfile.distance),
            "grid fields equal the search's");
    const Result reused = findVoidsLightconeFromCartesian(bare, randoms(), full_mask(),
                                                          [] { Config c = search_config(); c.divergenceCellSize.reset();
                                                               return c; }(), &g);
    check(same_search(r, reused), "a search on the built grid equals the search");
  }
  catch (const std::exception& e) {
    check(false, std::string("the Cartesian grid throws: ") + e.what());
  }

  // The result is the same with one thread and with several.
  group("a Cartesian search does not depend on the number of threads");
#ifdef _OPENMP
  {
    const int threads = omp_get_max_threads();
    omp_set_num_threads(1);
    const Result one = findVoidsLightconeFromCartesian(bare, randoms(), full_mask(), search_config());
    omp_set_num_threads(4);
    const Result four = findVoidsLightconeFromCartesian(bare, randoms(), full_mask(), search_config());
    omp_set_num_threads(threads);
    check(same_search(one, four) && same_search(one, r), "1 and 4 threads");
  }
#endif

  // The distance cut of the reconstruction is applied and counted as a distance cut.
  group("the reconstruction's distance cut is applied and counted");
  try {
    const double dLo = table().distanceAt(0.28);
    const double dHi = table().distanceAt(0.38);
    const otswap::Result cut = reconstruction(nullptr, {dLo, dHi});
    const Result c = findVoidsLightconeFromCartesian(cut, randoms(), full_mask(), search_config());
    std::size_t outside = 0;
    for (const std::uint8_t f : cut.outsideDistanceCut) outside += f;
    check(outside > 0 && c.counts.tracersOutsideDistanceCut == outside && c.counts.tracersOutsideRedshiftCut == 0,
          "tracers outside the distance cut counted");
    check(c.counts.randomsOutsideDistanceCut > 0 && c.counts.randomsOutsideRedshiftCut == 0,
          "randoms outside the distance cut counted");
    check(c.distanceCut.min == dLo && c.distanceCut.max == dHi && std::isinf(c.redshiftCut.min),
          "Result::distanceCut set, redshift cut left open");
  }
  catch (const std::exception& e) {
    check(false, std::string("the cut search throws: ") + e.what());
  }

  // A Cartesian result without a table is written and read back: profile in distance, NaN redshifts, the distance cut and centreDC.
  group("the files of a Cartesian search without a table: profile in distance, NaN redshifts, DCUTMIN, centreDC");
  try {
    const double dLo = table().distanceAt(0.28);
    const double dHi = table().distanceAt(0.38);
    const otswap::Result cut = reconstruction(nullptr, {dLo, dHi});
    Config config = search_config();
    config.keepAssignment = true;
    const Result c = findVoidsLightconeFromCartesian(cut, randoms(), full_mask(), config);
    for (const std::string format : {".fits", ".txt"}) {
      const bool fits = format == ".fits";
      const std::string voids = temporary("voids" + format);
      const std::string divergence = temporary("divergence" + format);
      const std::string galaxies = temporary("galaxies" + format);
      const std::string twin = fits ? divergence : otswap::io::twinFile(divergence, "mps");
      io::writeVoids(voids, c);
      io::writeDivergence(divergence, c);
      io::writeGalaxies(galaxies, c);

      const std::vector<std::string> names = otswap::io::columnNames(voids);
      check(names.size() > 5 && names[3] == "centreRed" && names[4] == "centreDC", "centreDC after centreRed " + format);
      const otswap::io::Table t = otswap::io::read(voids, {"centreRed", "centreDC"}, {});
      bool columns = t.nRows == c.voids.nBasins && t.nRows > 0;
      for (std::size_t b = 0; columns && b < t.nRows; ++b)
        columns = std::isnan(t.values[2*b]) &&
                  (fits ? t.values[2*b+1] == c.voids.centreDistance[b]
                        : std::fabs(t.values[2*b+1] - c.voids.centreDistance[b]) <= 1e-8 * c.voids.centreDistance[b]);
      check(columns, "centreRed NaN, centreDC the centre's distance " + format);
      check(std::strtod(keyword(voids, "DCUTMIN").c_str(), nullptr) == dLo &&
            std::strtod(keyword(galaxies, "DCUTMAX").c_str(), nullptr) == dHi && keyword(voids, "ZCUTMIN").empty(),
            "DCUTMIN and DCUTMAX recorded, no ZCUTMIN " + format);
      const std::vector<std::string> g = otswap::io::columnNames(galaxies);
      check(std::find(g.begin(), g.end(), "inCut") != g.end(), "the galaxies file has inCut " + format);
      check(!keyword(twin, "DISTMIN", fits ? "MPSPROF" : "").empty() &&
            keyword(twin, "ZMIN", fits ? "MPSPROF" : "").empty(), "the profile part has DISTMIN, no ZMIN " + format);

      const DivergenceGrid read = io::readDivergence(divergence);
      check(same(read.mpsProfile.distance, c.mpsProfile.distance) && same(read.mpsProfile.mps, c.mpsProfile.mps) &&
            read.mpsProfile.redshift.empty() && read.mpsProfile.distanceMin == c.mpsProfile.distanceMin &&
            read.mpsProfile.distanceMax == c.mpsProfile.distanceMax && all_nan_redshifts(read.centreSky),
            "the profile in distance and the NaN redshifts read back " + format);
      Config again = search_config();
      again.divergenceCellSize.reset();
      const Result reused = findVoidsLightconeFromCartesian(cut, randoms(), full_mask(), again, &read);
      check(reused.divergence->nCells == c.divergence->nCells && reused.voids.nBasins == c.voids.nBasins,
            "the grid read back is reused " + format);
      check(read.geometry == otswap::Geometry::LightconeCartesian &&
            keyword(divergence, "GEOMETRY") == "lightcone_cartesian" &&
            keyword(voids, "GEOMETRY") == "lightcone_cartesian" &&
            keyword(galaxies, "GEOMETRY") == "lightcone_cartesian", "the files of a Cartesian search say so " + format);
      DivergenceGrid skyGrid = read;
      skyGrid.geometry = otswap::Geometry::LightconeSky;
      throws_naming([&] { findVoidsLightconeFromCartesian(cut, randoms(), full_mask(), again, &skyGrid); },
                    "the grid to reuse is a sky lightcone grid; a Cartesian lightcone search needs a Cartesian "
                    "lightcone grid", "a sky grid reused by a Cartesian search " + format);
      if (!fits) {
        check(edit(divergence, "GEOMETRY = lightcone_cartesian", "GEOMETRY = lightcone"), "GEOMETRY set to the old value");
        check(io::readDivergence(divergence).geometry == otswap::Geometry::LightconeSky,
              "a file with GEOMETRY lightcone reads as a sky lightcone grid");
        io::writeDivergence(divergence, c);
      }

      if (!fits) {
        check(edit(twin, "DISTMIN", "ZMIN = 0.1\n## DISTMIN"), "ZMIN added");
        throws_naming([&] { io::readDivergence(divergence); }, "keywords DISTMIN and ZMIN are both present",
                      "a profile with DISTMIN and ZMIN");
        io::writeDivergence(divergence, c);
        check(edit(twin, "DISTMIN", "ZMIN") && edit(twin, "DISTMAX", "ZMAX") && edit(twin, "###   distance", "###   redshift"),
              "the profile turned into one in redshift");
        throws_naming([&] { io::readDivergence(divergence); },
                      ": data row 1 (from 1) has cellRed NaN; only a grid with an mps profile in distance",
                      "NaN cellRed with a profile in redshift");
        std::remove(twin.c_str());
      }
      for (const std::string& f : {voids, divergence, galaxies}) std::remove(f.c_str());
    }
  }
  catch (const std::exception& e) {
    check(false, std::string("the files of a Cartesian search throw: ") + e.what());
  }

  // Each reconstruction overload refuses a reconstruction of the other kind.
  group("a sky or Cartesian reconstruction is refused by the overload of the other kind");
  {
    throws_naming([&] { findVoidsLightcone(bare, patch(10, 3), full_mask(), search_config()); },
                  "findVoidsLightcone: the reconstruction is a Cartesian lightcone result; use findVoidsLightconeFromCartesian", "Cartesian result in the sky overload");
    throws_naming([&] { lightconeGrid(bare, patch(10, 3), full_mask()); },
                  "lightconeGrid: the reconstruction is a Cartesian lightcone result; use lightconeGridFromCartesian", "Cartesian result in the sky grid");
    otswap::Result sky = bare;
    sky.geometry = otswap::Geometry::LightconeSky;
    sky.mpsProfile.redshift = {0.3};
    sky.mpsProfile.distance.clear();
    sky.mpsProfile.mps = {sky.mpsProfile.mps.front()};
    throws_naming([&] { findVoidsLightconeFromCartesian(sky, randoms(), full_mask(), search_config()); },
                  "findVoidsLightconeFromCartesian: the reconstruction is a sky lightcone result; use findVoidsLightcone", "sky result, Cartesian overload");
    throws_naming([&] { lightconeGridFromCartesian(sky, randoms(), full_mask()); },
                  "lightconeGridFromCartesian: the reconstruction is a sky lightcone result; use lightconeGrid", "sky result, Cartesian grid");
  }

  // A profile in redshift needs a distance table; one holding both kinds of nodes is refused.
  group("an mps profile in redshift without a table, or with both kinds of nodes, is refused");
  {
    otswap::MpsProfile z;
    z.redshift = {0.3};
    z.mps = {bare.mpsProfile.mps.front()};
    throws_naming([&] { findVoidsLightconeFromCartesian(tracers(), bare.displacement, bare.valid, randoms(),
                                                        full_mask(), z, search_config()); },
                  "the mps profile is in redshift and no distance table is given", "redshift profile, no table");
    throws_naming([&] { lightconeGridFromCartesian(tracers(), randoms(), full_mask(), z, 0.5); },
                  "the mps profile is in redshift and no distance table is given", "redshift profile, no table (grid)");
    otswap::MpsProfile both = bare.mpsProfile;
    both.redshift = std::vector<double>(both.distance.size(), 0.3);
    throws_naming([&] { findVoidsLightconeFromCartesian(tracers(), bare.displacement, bare.valid, randoms(),
                                                        full_mask(), both, search_config()); },
                  "holds both redshift and distance nodes", "both kinds of nodes");
  }

  // A search from sky positions reads a profile in distance at the distance of each point.
  group("a sky search accepts an mps profile in distance");
  try {
    const std::vector<double> tSky = otswap::toSky(tracers(), table());
    const std::vector<double> rSky = otswap::toSky(randoms(), table());
    const Result s = findVoidsLightcone(tSky, withTable.displacement, withTable.valid, rSky, full_mask(), table(),
                                        withTable.mpsProfile, search_config());
    check(s.voids.nBasins > 0 && !s.mpsProfile.distance.empty() && !std::isnan(s.voids.centreSky[2]),
          "voids found with a profile in distance, redshifts filled");
  }
  catch (const std::exception& e) {
    check(false, std::string("the sky search with a profile in distance throws: ") + e.what());
  }

  // Without a correction, the Cartesian pipeline is the Cartesian reconstruction with the mask followed by the search.
  group("runLightconeFromCartesian without a correction is the reconstruction and the search");
  try {
    const BitVFResult run = runLightconeFromCartesian(tracers(), randoms(), full_mask(), run_config(false));
    check(same_search(run.voids, r) && !run.voids.distances && !run.zspaceVoids, "the run equals the two steps");
    check(run.seed == bare.config.seed && run.voids.seed == run.seed, "the run records its seed");
    const BitVFResult t = runLightconeFromCartesian(tracers(), randoms(), full_mask(), run_config(false), {},
                                                    &table());
    check(same_search(t.voids, r) && t.voids.distances != nullptr, "a table fills the redshifts only");
  }
  catch (const std::exception& e) {
    check(false, std::string("the run without a correction throws: ") + e.what());
  }

  // With a correction, the run is the chain of its steps: correction, selection by corrected distance, second reconstruction, search on the first grid.
  group("runLightconeFromCartesian with a correction is the chain of its steps");
  try {
    LightconeConfig c = run_config(true);
    c.rsd->zspaceVoids = true;
    c.keepReconstructions = true;
    const BitVFResult run = runLightconeFromCartesian(tracers(), randoms(), full_mask(), c, {}, &table());

    const DivergenceGrid grid = lightconeGridFromCartesian(withTable, randoms(), full_mask(), 0.5);
    const otswap::RealSpaceCatalog real = otswap::realSpaceLightcone(withTable, table(), c.rsd->bias, c.rsd->sigma,
                                                                     c.rsd->correction);
    const internal::LightconeGrid lc = internal::lightcone_grid(grid, &table(), full_mask(), true);
    const internal::LightconeSecondPass pass = internal::lightcone_second_pass_cartesian(real, lc, {}, {});
    otswap::Result second = otswap::reconstructLightcone(pass.tracers, randoms(), full_mask(), 1, c.ot, &table());
    second.ids = pass.ids;
    Config voids = search_config();
    voids.divergenceCellSize.reset();
    const Result s = findVoidsLightconeFromCartesian(second, randoms(), full_mask(), voids, &grid);
    check(same_search(run.voids, s), "the voids equal those of the chain");
    check(run.zspaceVoids && same_search(*run.zspaceVoids,
                                         findVoidsLightconeFromCartesian(withTable, randoms(), full_mask(), voids,
                                                                         &grid)),
          "the redshift-space voids are the first reconstruction's, on the same grid");
    check(run.reconstruction && same(run.reconstruction->tracers, pass.tracers) && run.realSpace &&
          same(run.realSpace->cartesian, real.cartesian), "the kept reconstructions and catalogue");
    bool rows = run.voids.nTracers == 500 && run.voids.uncorrected.size() == 500 && run.voids.counts.tracers == 500;
    for (std::size_t j = 0; rows && j < pass.rows.size(); ++j)
      for (std::size_t k = 0; k < 3; ++k)
        rows = rows && pass.tracers[3*j+k] == real.cartesian[3*pass.rows[j]+k];
    check(rows, "one row per input tracer; the second pass takes the corrected positions bit for bit");
  }
  catch (const std::exception& e) {
    check(false, std::string("the run with a correction throws: ") + e.what());
  }

  // Resample moves each random along its direction to the corrected distance of a drawn tracer.
  group("Resample keeps each random's direction and draws its distance from the corrected tracers");
  try {
    const std::vector<double> sky = {0.6, 0.1, 1000., 0.7, -0.1, 1100., 0.8, 0.0, 1200.};
    std::vector<std::size_t> rowsIn(500);
    for (std::size_t i = 0; i < rowsIn.size(); ++i) rowsIn[i] = i;
    const std::vector<double> out = internal::resample_randoms_cartesian(randoms(), rowsIn, sky, 104736u);
    std::mt19937 engine(104736u);
    bool ok = out.size() == 1500;
    for (std::size_t i = 0; ok && i < rowsIn.size(); ++i) {
      const unsigned t = otswap::uniformInt(engine, 3u);
      double d0, ra0, dec0, d1, ra1, dec1;
      otswap::pointToSky(randoms()[3*i], randoms()[3*i+1], randoms()[3*i+2], d0, ra0, dec0);
      otswap::pointToSky(out[3*i], out[3*i+1], out[3*i+2], d1, ra1, dec1);
      ok = std::fabs(d1 - sky[3*t+2]) <= 1e-12 * sky[3*t+2] && std::fabs(ra1 - ra0) <= 1e-12 &&
           std::fabs(dec1 - dec0) <= 1e-12;
    }
    check(ok, "the direction kept, the distance that of the tracer drawn");
    const BitVFResult run = runLightconeFromCartesian(tracers(), randoms(), full_mask(),
                                                      run_config(true, SecondPassRandoms::Resample), {}, &table());
    check(run.voids.randomSeed && *run.voids.randomSeed == 7u + 104729u && run.voids.voids.nBasins > 0,
          "the seed of the draw recorded");
  }
  catch (const std::exception& e) {
    check(false, std::string("the run with Resample throws: ") + e.what());
  }

  // External second-pass randoms are Cartesian, and too few are refused with the counts.
  group("External second-pass randoms are Cartesian; too few are refused");
  try {
    const BitVFResult run = runLightconeFromCartesian(tracers(), randoms(), full_mask(),
                                                      run_config(true, SecondPassRandoms::External), patch(1500, 13),
                                                      &table());
    check(run.voids.voids.nBasins > 0 && !run.voids.randomSeed, "the run with external randoms");
    throws_naming([&] { runLightconeFromCartesian(tracers(), randoms(), full_mask(),
                                                  run_config(true, SecondPassRandoms::External), patch(20, 13),
                                                  &table()); },
                  "the external randoms leave", "too few external randoms");
  }
  catch (const std::exception& e) {
    check(false, std::string("the run with External throws: ") + e.what());
  }

  // The distance cut is applied to both passes and counted in the input rows.
  group("the distance cut of a run is applied and counted");
  try {
    const otswap::DistanceCut cut {table().distanceAt(0.28), table().distanceAt(0.38)};
    const otswap::Result first = reconstruction(&table(), cut);
    std::size_t outside = 0;
    for (const std::uint8_t f : first.outsideDistanceCut) outside += f;
    for (const bool rsd : {false, true}) {
      const BitVFResult run = runLightconeFromCartesian(tracers(), randoms(), full_mask(), run_config(rsd), {},
                                                        &table(), cut);
      check(outside > 0 && run.voids.counts.tracersOutsideDistanceCut == outside &&
            run.voids.distanceCut.min == cut.min && run.voids.distanceCut.max == cut.max,
            std::string("tracers outside the cut counted, ") + (rsd ? "with" : "without") + " a correction");
    }
  }
  catch (const std::exception& e) {
    check(false, std::string("the run with a distance cut throws: ") + e.what());
  }

  // The Cartesian run refuses what it cannot run, before any work.
  group("runLightconeFromCartesian refuses a correction without a table and the wrong arguments");
  {
    throws_naming([&] { runLightconeFromCartesian(tracers(), randoms(), full_mask(), run_config(true)); },
                  "no distance table is given; the correction needs one", "a correction without a table");
    LightconeConfig z = run_config(false);
    z.cut = {0.1, 0.5};
    throws_naming([&] { runLightconeFromCartesian(tracers(), randoms(), full_mask(), z); },
                  "a redshift cut is set in the configuration", "a redshift cut");
    throws_naming([&] { runLightconeFromCartesian(tracers(), randoms(), full_mask(), run_config(false), randoms()); },
                  "no correction of redshift-space distortions is requested", "second-pass randoms without correction");
    std::vector<double> origin = tracers();
    origin[3] = origin[4] = origin[5] = 0.;
    throws_naming([&] { runLightconeFromCartesian(origin, randoms(), full_mask(), run_config(false)); },
                  "the tracers hold object 1 (from 0) at the origin", "a tracer at the origin");
    throws_naming([&] { runLightconeFromCartesian(tracers(), randoms(), full_mask(), run_config(false), {}, nullptr,
                                                  {2., 1.}); },
                  "the distance cut is [2, 1]", "an inverted distance cut");
    const otswap::DistanceTable shallow(0.3, 0.7, -1., 0., 0., 0.3, 1000);
    throws_naming([&] { runLightconeFromCartesian(tracers(), randoms(), full_mask(), run_config(true), {},
                                                  &shallow); },
                  "outside the distance table", "a tracer beyond the table with a correction");
  }

  // The run is the same with one thread and with several, and its hash is recorded.
  group("runLightconeFromCartesian does not depend on the number of threads");
  {
    const std::uint64_t h = run_hash();
#ifdef _OPENMP
    const int threads = omp_get_max_threads();
    omp_set_num_threads(1);
    const std::uint64_t one = run_hash();
    omp_set_num_threads(4);
    const std::uint64_t four = run_hash();
    omp_set_num_threads(threads);
    check(one == h && four == h, "1, 4 and the default threads");
#endif
    char text[32];
    std::snprintf(text, sizeof text, "0x%016llx", (unsigned long long)h);
    check(h == kRecordedRunHash, std::string("the recorded hash; computed ") + text);
  }

  return report("test_lightcone_cartesian");
}
