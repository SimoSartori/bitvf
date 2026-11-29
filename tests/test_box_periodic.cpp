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
 *  @file tests/test_box_periodic.cpp
 *
 *  @brief The search in a periodic box: its grid, the invariance of the
 *  basins under a circular shift of the box, the agreement of the array
 *  and reconstruction overloads, the absence of edges, the tracers
 *  wrapped into the box, its files, the reuse of its grid, the pipeline
 *  and its errors.
 */

#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <random>
#include <string>
#include <vector>

#ifdef _OPENMP
#include <omp.h>
#endif

#include "otswap/OT.h"
#include "otswap/io.h"
#include "bitvf/BitVF.h"
#include "bitvf/io.h"

#include "check.h"
#include "internal.h"

using namespace bitvf;

namespace {

  constexpr double kSide = 64.;
  constexpr double kMps = 4.;
  constexpr std::size_t kTracers = 1500;

  otswap::BoxLimits cube (const double side)
  {
    otswap::BoxLimits b;
    b.lower = {0., 0., 0.};
    b.upper = {side, side, side};
    return b;
  }

  /// A periodic reconstruction of tracers on multiples of 2^-20, so that
  /// shifting them by a whole number of cells is exact.
  const otswap::Result& reconstruction ()
  {
    static const otswap::Result rec = [] {
      std::mt19937 gen(4242);
      std::vector<double> tracers(3 * kTracers);
      for (double& x : tracers) x = std::ldexp((double)(gen() % (64u << 20)), -20);
      otswap::Config ot;
      ot.nRealizations = 2;
      ot.seed = 7;
      ot.verbosity = otswap::Verbosity::Silent;
      return otswap::reconstructBox(tracers, {}, kMps, ot, cube(kSide), true);
    }();
    return rec;
  }

  Config search_config (const double sigma = 1.)
  {
    Config c;
    c.smoothing.sigma = sigma;
    c.keepDivergence = true;
    c.keepAssignment = true;
    c.verbosity = otswap::Verbosity::Silent;
    return c;
  }

  Result from_arrays (const std::vector<double>& tracers, const Config& c, const DivergenceGrid* grid = nullptr)
  {
    const otswap::Result& rec = reconstruction();
    return findVoidsBox(tracers, rec.displacement, rec.valid, kMps, c, cube(kSide), true, {}, grid);
  }

  void fnv (std::uint64_t& h, const void* data, const std::size_t size)
  {
    const unsigned char* p = static_cast<const unsigned char*>(data);
    for (std::size_t i = 0; i < size; ++i) {
      h ^= p[i];
      h *= 0x100000001b3ull;
    }
  }

  template <typename T>
  void fnv_vector (std::uint64_t& h, const std::vector<T>& v)
  {
    fnv(h, v.data(), v.size() * sizeof(T));
  }

  std::uint64_t result_hash (const Result& r)
  {
    std::uint64_t h = 0xcbf29ce484222325ull;
    for (const BasinCatalog* c : {&r.voids, &r.overdense}) {
      fnv(h, &c->nBasins, sizeof(c->nBasins));
      fnv_vector(h, c->centre);
      fnv_vector(h, c->radius);
      fnv_vector(h, c->radiusExt);
      fnv_vector(h, c->deltaAv);
      fnv_vector(h, c->delta2Mps);
      fnv_vector(h, c->edgeFlag);
      fnv_vector(h, c->contamination);
      fnv_vector(h, c->nTracers);
    }
    if (r.divergence) {
      fnv_vector(h, r.divergence->divergence);
      fnv_vector(h, r.divergence->divergenceSmoothed);
      fnv_vector(h, r.divergence->weightSmoothed);
      fnv_vector(h, r.divergence->nDisplacements);
    }
    if (r.assignment) fnv_vector(h, r.assignment->distance);
    fnv(h, &r.mps, sizeof(r.mps));
    return h;
  }

  /// The tracers of the reconstruction, some moved by whole periods out
  /// of the box; nMoved counts them.
  std::vector<double> moved_out (std::size_t& nMoved)
  {
    std::vector<double> t = reconstruction().tracers;
    nMoved = 0;
    for (std::size_t i = 0; i < kTracers; ++i) {
      if (i % 7 == 0) t[3*i] += kSide;
      if (i % 11 == 0) t[3*i+2] -= 2 * kSide;
      nMoved += i % 7 == 0 || i % 11 == 0;
    }
    return t;
  }

  /// A periodic runBox on the cube, with the correction along z.
  BoxConfig run_config ()
  {
    BoxConfig c;
    c.ot.nRealizations = 2;
    c.ot.seed = 7;
    c.ot.verbosity = otswap::Verbosity::Silent;
    c.limits = cube(kSide);
    c.periodic = true;
    c.voids = search_config();
    BoxRsd rsd;
    rsd.axis = 2;
    rsd.redshift = 0.5;
    rsd.bias = 1.5;
    rsd.sigma = 4.;
    rsd.zspaceVoids = true;
    rsd.correction.verbosity = otswap::Verbosity::Silent;
    c.rsd = rsd;
    return c;
  }

  std::string temporary (const std::string& name)
  {
    const char* dir = std::getenv("TMPDIR");
    std::string base = dir != nullptr ? dir : "/tmp";
    if (!base.empty() && base.back() != '/') base += '/';
    return base + "bitvf_test_box_periodic_" + name;
  }

  const std::string* keyword (const std::string& file, const std::string& name)
  {
    static std::vector<otswap::io::Keyword> k;
    k = otswap::io::readKeywords(file);
    for (const otswap::io::Keyword& w : k)
      if (w.name == name) return &w.value;
    return nullptr;
  }

}


int main ()
{
  std::cout << "test_box_periodic" << std::endl;

  // A periodic grid covers the box exactly, with the largest side not above the requested one that divides the sides.
  group("the periodic grid covers the box exactly, its cells dividing every side");
  {
    otswap::BoxLimits b;
    b.lower = {-10., 0., 5.};
    b.upper = {90., 50., 105.};
    const DivergenceGrid g = boxGrid(b, 5., 1.3, true);
    check(g.periodic && g.lower == b.lower && g.upper == b.upper, "lower and upper are the limits");
    check(g.cellSize == 50. / 8. && g.cellSizeMps == g.cellSize / 5., "side 50 / 8, the largest not above 6.5");
    check(g.nCellsAxis[0] == 16 && g.nCellsAxis[1] == 8 && g.nCellsAxis[2] == 16 && g.nCells == 16 * 8 * 16,
          "an axis of side m L has m n cells");
    const double onUpper[3] = {90., 50., 105.};
    const double justInside[3] = {-10., 0., 5.};
    check(internal::box_cell(g, onUpper) == internal::box_cell(g, justInside) && internal::box_cell(g, onUpper) == 0,
          "a point on the upper faces lies in the first cells");
    const double outside[3] = {95., 51., 4.};
    check(internal::box_cell(g, outside) >= 0, "a point outside the box lies in the cell of its wrapped position");
    const DivergenceGrid open = boxGrid(b, 5., 1.3);
    check(!open.periodic && open.nCellsAxis[0] == open.nCellsAxis[1], "without periodic, the cubic grid of before");
    const DivergenceGrid fromRec = boxGrid(reconstruction());
    check(fromRec.periodic && fromRec.cellSize == 4. && fromRec.nCellsAxis[0] == 16,
          "boxGrid of a periodic reconstruction is periodic");
    Config c = search_config();
    c.divergenceCellSize = 1.1;
    const Result reduced = from_arrays(reconstruction().tracers, c);
    check(reduced.divergence->cellSize == kSide / 15. && reduced.divergence->nCellsAxis[0] == 15 &&
          *reduced.config.divergenceCellSize == reduced.divergence->cellSizeMps,
          "the search records the side used, below the one requested");
    const std::string file = temporary("reduced.txt");
    io::writeDivergence(file, reduced);
    check(io::readDivergence(file).cellSizeMps == reduced.divergence->cellSizeMps, "and its file reads back");
    std::remove(file.c_str());
  }

  const otswap::Result& rec = reconstruction();
  const Result base = from_arrays(rec.tracers, search_config());

  // A circular shift of the tracers by whole cells shifts the field, the basins and their centres, and changes nothing else.
  group("a circular shift of the box by whole cells shifts the field and the basins");
  {
    std::vector<double> shifted = rec.tracers;
    for (std::size_t i = 0; i < kTracers; ++i) {
      shifted[3*i] += 16.;
      if (shifted[3*i] >= kSide) shifted[3*i] -= kSide;
    }
    const Result moved = from_arrays(shifted, search_config());
    const DivergenceGrid& a = *base.divergence;
    const DivergenceGrid& b = *moved.divergence;
    const std::size_t n = a.nCellsAxis[0], plane = n * n;
    bool sameField = a.nCells == b.nCells, samePartition = true;
    std::map<std::int64_t, std::int64_t> voidMap;
    for (std::size_t c = 0; sameField && c < a.nCells; ++c) {
      const std::size_t r = ((c / plane + 4) % n) * plane + c % plane;
      sameField = a.divergence[c] == b.divergence[r] && a.divergenceSmoothed[c] == b.divergenceSmoothed[r] &&
                  a.nDisplacements[c] == b.nDisplacements[r] && a.nTracers[c] == b.nTracers[r];
      if (a.voidIndex[c] >= 0) {
        const auto found = voidMap.emplace(a.voidIndex[c], b.voidIndex[r]);
        samePartition = samePartition && found.first->second == b.voidIndex[r];
      }
      else samePartition = samePartition && b.voidIndex[r] < 0;
    }
    check(sameField, "the divergence, its smoothing and the counts are rolled by four cells, bit for bit");
    check(samePartition && base.voids.nBasins == moved.voids.nBasins && voidMap.size() == base.voids.nBasins,
          "the same voids, numbered by their new seeds");
    bool sameVoids = true;
    for (const auto& [i, j] : voidMap) {
      double dx = moved.voids.centre[3*j] - base.voids.centre[3*i] - 16.;
      dx -= kSide * std::floor(dx / kSide + 0.5);
      sameVoids = sameVoids && std::abs(dx) <= 1e-9 &&
                  moved.voids.centre[3*j+1] == base.voids.centre[3*i+1] &&
                  moved.voids.centre[3*j+2] == base.voids.centre[3*i+2] &&
                  moved.voids.radius[j] == base.voids.radius[i] &&
                  moved.voids.radiusExt[j] == base.voids.radiusExt[i] &&
                  moved.voids.deltaAv[j] == base.voids.deltaAv[i] &&
                  moved.voids.delta2Mps[j] == base.voids.delta2Mps[i];
    }
    check(sameVoids, "each void keeps its radii and densities, its centre shifted by 16 modulo the side");
  }

  // A periodic box has no boundary, and every cell lies in one basin.
  group("no basin touches a boundary, and the basins tile the box");
  {
    bool zero = true;
    std::uint64_t cells = 0;
    for (const BasinCatalog* c : {&base.voids, &base.overdense}) {
      for (std::size_t b = 0; b < c->nBasins; ++b) zero = zero && c->edgeFlag[b] == 0 && c->contamination[b] == 0.;
    }
    for (std::size_t c = 0; c < base.divergence->nCells; ++c)
      cells += (base.divergence->voidIndex[c] >= 0) + (base.divergence->overdenseIndex[c] >= 0);
    check(zero, "edgeFlag and contamination are 0");
    check(cells == base.divergence->nCells, "each cell in exactly one basin");
    bool inside = true;
    for (const BasinCatalog* c : {&base.voids, &base.overdense})
      for (std::size_t k = 0; k < 3 * c->nBasins; ++k) inside = inside && c->centre[k] >= 0. && c->centre[k] < kSide;
    check(inside, "every centre lies in [lower, upper)");
    bool within = true;
    for (std::size_t i = 0; i < kTracers; ++i) within = within && base.assignment->distance[i] <= std::sqrt(3.) * kSide / 2;
    check(within, "the distance to the centre is that of the minimum image");
    check(base.periodic && base.limits && base.divergence->periodic, "the result and its grid are periodic");
  }

  // The reconstruction overload reads the periodicity from the reconstruction and equals the array overload.
  group("the reconstruction overload equals the array overload with periodic");
  {
    const Result r = findVoidsBox(rec, search_config());
    check(r.periodic && result_hash(r) == result_hash(base), "same result bit for bit");
    const DivergenceGrid g = boxGrid(rec);
    const Result reused = findVoidsBox(rec, search_config(), &g);
    check(result_hash(reused) == result_hash(base), "a reused boxGrid of the reconstruction gives the same result");
  }

  // The result does not depend on the number of threads.
  group("a periodic search does not depend on the number of threads");
#ifdef _OPENMP
  {
    const int threads = omp_get_max_threads();
    omp_set_num_threads(1);
    const std::uint64_t one = result_hash(from_arrays(rec.tracers, search_config()));
    omp_set_num_threads(4);
    const std::uint64_t four = result_hash(from_arrays(rec.tracers, search_config()));
    omp_set_num_threads(threads);
    check(one == four && one == result_hash(base), "1 and 4 threads");
  }
#endif

  // The periodic search gives the same bits on every supported platform and compiler.
  group("the periodic search matches its recorded hash");
  check(result_hash(base) == 0xd5e569af24a6dbc1ull, "recorded hash");

  // The files record PERIODIC = 1, and a divergence file read back gives the same search.
  group("the files record PERIODIC = 1 and the divergence file reads back periodic");
  try {
    for (const char* format : {".fits", ".txt"}) {
      const std::string voids = temporary(std::string("voids") + format);
      const std::string divergence = temporary(std::string("divergence") + format);
      io::writeVoids(voids, base);
      io::writeDivergence(divergence, base);
      const std::string* v = keyword(voids, "PERIODIC");
      check(v != nullptr && *v == "1", std::string("voids file: PERIODIC = 1, ") + format);
      const DivergenceGrid g = io::readDivergence(divergence);
      check(g.periodic && g.nCellsAxis == base.divergence->nCellsAxis, std::string("read back periodic, ") + format);
      const Result again = findVoidsBoxFromDivergence(g, rec.tracers, search_config());
      check(again.periodic && again.voids.centre == base.voids.centre && again.voids.delta2Mps == base.voids.delta2Mps,
            std::string("the search from the divergence file gives the same voids, ") + format);
      std::remove(voids.c_str());
      std::remove(divergence.c_str());
    }
    Config open = search_config();
    const Result plain = findVoidsBox(rec.tracers, rec.displacement, rec.valid, kMps, open, std::nullopt);
    const std::string file = temporary("plain.txt");
    io::writeVoids(file, plain);
    check(keyword(file, "PERIODIC") == nullptr, "a search that is not periodic writes no PERIODIC");
    std::remove(file.c_str());
  }
  catch (const std::exception& e) {
    check(false, std::string("the files throw: ") + e.what());
  }

  // Tracers outside a periodic box are wrapped into it, read and counted, as otswap wraps them; the result is that of the wrapped tracers.
  group("tracers outside a periodic box are wrapped into it, read and counted");
  {
    std::size_t nMoved = 0;
    const std::vector<double> outside = moved_out(nMoved);
    const Result r = from_arrays(outside, search_config());
    check(base.counts.tracersWrapped == 0 && r.counts.tracersWrapped == nMoved && nMoved > 0,
          "the arrays overload counts the tracers wrapped");
    check(r.counts.tracersOutsideBox == 0 && result_hash(r) == result_hash(base),
          "none is skipped, and the result is that of the wrapped tracers, bit for bit");
    bool allIn = true;
    for (const std::uint8_t b : r.assignment->inBox) allIn = allIn && b == 1;
    check(allIn, "every tracer is in the box");
    const Result d = findVoidsBoxFromDivergence(*base.divergence, outside, search_config());
    check(d.counts.tracersWrapped == nMoved && d.counts.tracersOutsideBox == 0 &&
          d.voids.centre == base.voids.centre && d.assignment->distance == base.assignment->distance,
          "findVoidsBoxFromDivergence wraps and counts them too");
    otswap::Config ot = reconstruction().config;
    const otswap::Result again = otswap::reconstructBox(outside, {}, kMps, ot, cube(kSide), true);
    const Result fromRec = findVoidsBox(again, search_config());
    check(fromRec.counts.tracersWrapped == again.selection.tracersWrapped && fromRec.counts.tracersWrapped == nMoved,
          "the reconstruction overload reports otswap's count");
  }

  // runBox with periodic: every tracer is read, no tracer leaves the box or the grid, and the run is reproducible.
  group("runBox in a periodic box, with the correction");
  try {
    std::size_t nMoved = 0;
    const std::vector<double> outside = moved_out(nMoved);
    const otswap::DistanceTable distances(0.3, 0.7);
    BoxConfig kept = run_config();
    kept.keepReconstructions = true;
    const BitVFResult run = runBox(outside, {}, distances, kept);
    check(run.voids.periodic && run.zspaceVoids->periodic && run.voids.divergence->periodic,
          "both passes search a periodic box");
    check(run.zspaceVoids->counts.tracersWrapped == nMoved &&
          run.voids.counts.tracersWrapped == run.reconstruction->selection.tracersWrapped,
          "each pass counts the tracers its own reconstruction wrapped");
    check(run.voids.counts.tracersOutsideBox == 0 && run.voids.counts.tracersOutsideGrid == 0,
          "no tracer is outside the box or the grid");
    BoxConfig plain = run_config();
    plain.rsd.reset();
    const BitVFResult one = runBox(outside, {}, plain);
    const BitVFResult wrapped = runBox(reconstruction().tracers, {}, plain);
    check(one.voids.counts.tracersWrapped == nMoved && result_hash(one.voids) == result_hash(wrapped.voids),
          "without correction, the run equals that of the wrapped tracers, bit for bit");
#ifdef _OPENMP
    const int threads = omp_get_max_threads();
    omp_set_num_threads(1);
    const std::uint64_t single = result_hash(runBox(outside, {}, distances, run_config()).voids);
    omp_set_num_threads(threads);
    check(single == result_hash(run.voids), "1 thread and the default give the same run");
#endif
    check(result_hash(run.voids) == 0x30eae5b1a8ecc489ull, "recorded hash of the periodic run with correction");
  }
  catch (const std::exception& e) {
    check(false, std::string("runBox throws: ") + e.what());
  }

  // A grid is reused only by a search of the same periodicity and on its own box; a periodic search needs valid limits.
  group("errors: limits, sides, periodicity of a reused grid, box of a periodic grid, long displacements");
  {
    const Config c = search_config();
    throws_naming([&] { findVoidsBox(rec.tracers, rec.displacement, rec.valid, kMps, c, std::nullopt, true); },
                  "a periodic box needs its limits", "periodic without limits");
    otswap::BoxLimits uneven = cube(kSide);
    uneven.upper[1] = 50.;
    throws_naming([&] { findVoidsBox(rec.tracers, rec.displacement, rec.valid, kMps, c, uneven, true); },
                  "is not an integer multiple of the shortest", "sides not multiples of the shortest");
    throws_naming([&] { boxGrid(uneven, kMps, 1., true); }, "is not an integer multiple of the shortest",
                  "boxGrid with sides not multiples of the shortest");
    const DivergenceGrid periodicGrid = boxGrid(cube(kSide), kMps, 1., true);
    const DivergenceGrid openGrid = boxGrid(cube(kSide), kMps, 1.);
    throws_naming([&] { findVoidsBox(rec.tracers, rec.displacement, rec.valid, kMps, c, cube(kSide), false, {},
                                     &periodicGrid); },
                  "the grid to reuse is periodic, but the search is not", "periodic grid, open search");
    throws_naming([&] { from_arrays(rec.tracers, c, &openGrid); },
                  "the grid to reuse is not periodic, but the search is", "open grid, periodic search");
    const DivergenceGrid other = boxGrid(cube(2 * kSide), kMps, 1., true);
    throws_naming([&] { from_arrays(rec.tracers, c, &other); }, "a periodic grid is reused only on its own box",
                  "periodic grid of another box");
    std::vector<double> longer = rec.displacement;
    longer[0] = 1.5 * kSide;
    throws_naming([&] { findVoidsBox(rec.tracers, longer, rec.valid, kMps, c, cube(kSide), true); },
                  "longer than the period", "a displacement longer than a period");
    DivergenceGrid broken = periodicGrid;
    broken.nCellsAxis[1] = 15;
    broken.nCells = 16 * 15 * 16;
    throws_naming([&] { from_arrays(rec.tracers, c, &broken); }, "do not span the box side",
                  "a periodic grid whose cells do not span its box");
    BoxConfig noLimits = run_config();
    noLimits.rsd.reset();
    noLimits.limits.reset();
    throws_naming([&] { runBox(rec.tracers, {}, noLimits); }, "a periodic box needs its limits; give them",
                  "runBox periodic without limits");
    BoxConfig unevenRun = noLimits;
    unevenRun.limits = uneven;
    throws_naming([&] { runBox(rec.tracers, {}, unevenRun); }, "is not an integer multiple of the shortest",
                  "runBox periodic with sides not multiples of the shortest");
  }

  return report("test_box_periodic");
}
