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
 *  @file src/Readers.cpp
 *
 *  @brief The readers of bitvf::io.
 *
 *  @author Simone Sartori <simone.sartori@inaf.it>
 */

#include <algorithm>
#include <cctype>
#include <charconv>
#include <cmath>
#include <cstdint>
#include <exception>
#include <fstream>
#include <limits>
#include <locale>
#include <optional>
#include <sstream>
#include <string>
#include <system_error>
#include <utility>
#include <vector>

#include "otswap/io.h"

#include "bitvf/io.h"
#include "internal.h"

namespace {

  using bitvf::Error;
  using otswap::io::Keyword;
  namespace internal = bitvf::internal;

  constexpr std::uint64_t kUnsigned = std::numeric_limits<unsigned>::max();
  constexpr std::uint64_t kSize = std::numeric_limits<std::size_t>::max();

  const char* const kBoxKeywords[6] = {"BOXXLO", "BOXXHI", "BOXYLO", "BOXYHI", "BOXZLO", "BOXZHI"};
  const char* const kAxis[3] = {"X", "Y", "Z"};
  constexpr double kRadians = 0.017453292519943295769236907684886;
  constexpr double kTwoPi = 6.283185307179586476925286766559;

  std::string lower_case (std::string s)
  {
    std::transform(s.begin(), s.end(), s.begin(), [] (unsigned char c) { return (char)std::tolower(c); });
    return s;
  }

  /**
   *  @brief The keywords of a table, looked up by name, with errors that
   *  name the file and the keyword.
   */
  struct Header {

    std::string file;
    std::vector<Keyword> keywords;

    const std::string* find (const std::string& name) const
    {
      for (const Keyword& k : keywords)
        if (k.name == name) return &k.value;
      return nullptr;
    }

    std::string text (const std::string& name) const
    {
      const std::string* value = find(name);
      if (value == nullptr) throw Error(file + ": keyword " + name + " is missing");
      return *value;
    }

    double real (const std::string& name) const
    {
      const std::string v = text(name);
      std::istringstream in(v);
      in.imbue(std::locale::classic());
      double x = 0.;
      if (v.empty() || !(in >> x) || in.get() != std::char_traits<char>::eof())
        throw Error(file + ": keyword " + name + " is '" + v + "', not a number");
      return x;
    }

    std::uint64_t whole (const std::string& name, const std::uint64_t max) const
    {
      const std::string v = text(name);
      std::uint64_t n = 0;
      const auto conversion = std::from_chars(v.data(), v.data() + v.size(), n);
      if (conversion.ec != std::errc() || conversion.ptr != v.data() + v.size() || n > max)
        throw Error(file + ": keyword " + name + " is '" + v + "', not a whole number in [0, " +
                    std::to_string(max) + "]");
      return n;
    }

    void product (const std::string& expected, const std::string& what, const std::string& source) const
    {
      const std::string* product = find("PRODUCT");
      if (product == nullptr) throw Error(file + " has no PRODUCT keyword: not " + source + " file");
      const std::string found = *product;
      if (found != expected)
        throw Error(file + " is not a " + what + " file: its PRODUCT is '" + found + "', where '" + expected +
                    "' is expected" +
                    (found == "complete displacements"
                     ? "; read it with otswap::io::readDisplacementComplete and pass the otswap::Result to "
                       "findVoidsBox"
                     : ""));
    }

    void box_geometry (const std::string& what) const
    {
      const std::string geometry = text("GEOMETRY");
      if (geometry == "lightcone" || geometry == "lightcone_sky" || geometry == "lightcone_cartesian")
        throw Error("reading a lightcone " + what + " file is not implemented");
      if (geometry != "box")
        throw Error(file + ": GEOMETRY is '" + geometry + "'; it must be box, lightcone_sky or lightcone_cartesian");
    }

    /**
     *  @brief An error unless none of @p names is a keyword of the file:
     *  the keywords of the other geometry.
     */
    void absent (const std::vector<std::string>& names, const std::string& geometry) const
    {
      for (const std::string& k : names)
        if (find(k) != nullptr)
          throw Error(file + ": keyword " + k + " is present, which a " + geometry + " file does not hold");
    }

    /**
     *  @brief The box limits: the six box keywords when BOXLIM = 1, else
     *  none. A box keyword without BOXLIM is an error.
     */
    std::optional<otswap::BoxLimits> limits () const
    {
      const std::string* boxlim = find("BOXLIM");
      if (boxlim != nullptr && *boxlim != "1")
        throw Error(file + ": keyword BOXLIM is '" + *boxlim + "', where only 1 is written");
      if (boxlim == nullptr) {
        for (const char* k : kBoxKeywords)
          if (find(k) != nullptr)
            throw Error(file + ": keyword " + std::string(k) + " is present without BOXLIM = 1, "
                        "which bitvf writes with the box limits");
        return std::nullopt;
      }
      for (const char* k : kBoxKeywords)
        if (find(k) == nullptr)
          throw Error(file + ": BOXLIM = 1 records box limits, but keyword " + std::string(k) + " is missing");
      otswap::BoxLimits box;
      for (int c = 0; c < 3; ++c) {
        box.lower[c] = real(kBoxKeywords[2*c]);
        box.upper[c] = real(kBoxKeywords[2*c+1]);
      }
      return box;
    }

    /**
     *  @brief Whether @p names, the columns of the table, holds that
     *  name, ignoring case.
     */
    static bool has_column (const std::vector<std::string>& names, const std::string& name)
    {
      const std::string wanted = lower_case(name);
      for (const std::string& n : names)
        if (lower_case(n) == wanted) return true;
      return false;
    }
  };

  /// The grid of a lightcone divergence file, its keywords read in @p h, of the given lightcone geometry.
  bitvf::DivergenceGrid read_lightcone_divergence (const Header& h, const otswap::Geometry geometry)
  {
    using bitvf::DivergenceGrid;
    const std::string& file = h.file;
    h.absent({"BOXLIM", "BOXXLO", "BOXXHI", "BOXYLO", "BOXYHI", "BOXZLO", "BOXZHI", "LOWERX", "LOWERY", "LOWERZ",
              "UPPERX", "UPPERY", "UPPERZ", "CELLSIDE", "NCELLX", "NCELLY", "NCELLZ", "MPS", "PERIODIC"}, "lightcone");

    DivergenceGrid grid;
    grid.geometry = geometry;
    grid.nCells = (std::size_t)h.whole("NCELLS", kSize);
    grid.nRealizations = (unsigned)h.whole("NREC", kUnsigned);
    if (grid.nRealizations == 0) throw Error(file + ": NREC is 0; it must be at least 1");
    grid.nRealizationsMean = (unsigned)h.whole("NRECMEAN", kUnsigned);
    if (grid.nRealizationsMean == 0) throw Error(file + ": NRECMEAN is 0; it must be at least 1");
    grid.cellSizeMps = h.real("CELLSIZE");
    grid.distanceMin = h.real("DISTMIN");
    grid.distanceMax = h.real("DISTMAX");
    grid.raMin = h.real("RAMIN") * kRadians;
    grid.raMax = h.real("RAMAX") * kRadians;
    grid.decMin = h.real("DECMIN") * kRadians;
    grid.decMax = h.real("DECMAX") * kRadians;
    if (h.real("RAMAX") - h.real("RAMIN") <= 360.)
      while (grid.raMax - grid.raMin > kTwoPi) grid.raMax = std::nextafter(grid.raMax, grid.raMin);

    const std::string lower = lower_case(file);
    const bool fits = lower.size() >= 5 && (lower.compare(lower.size() - 5, 5, ".fits") == 0 ||
                      lower.compare(lower.size() - 4, 4, ".fit") == 0 ||
                      (lower.size() >= 8 && lower.compare(lower.size() - 8, 8, ".fits.gz") == 0));
    if (!internal::call_otswap([&] { return otswap::io::hasPart(file, "MPSPROF", "mps"); }))
      throw Error(file + ": the mps profile part is missing; a lightcone divergence file holds it beside the grid");
    const std::string profileFile = fits ? file : internal::call_otswap([&] { return otswap::io::twinFile(file, "mps"); });
    const Header p {profileFile, internal::call_otswap([&] {
                                   return otswap::io::readKeywords(profileFile, fits ? "MPSPROF" : "");
                                 })};
    p.product("divergence mps profile", "divergence mps profile", "a bitvf divergence mps profile");
    const bool byDistance = p.find("DISTMIN") != nullptr;
    if (byDistance) {
      for (const char* z : {"ZMIN", "ZMAX"})
        if (p.find(z) != nullptr)
          throw Error(profileFile + ": keywords DISTMIN and " + z + " are both present; a profile is in distance "
                      "(DISTMIN, DISTMAX) or in redshift (ZMIN, ZMAX)");
      grid.mpsProfile.distanceMin = p.real("DISTMIN");
      grid.mpsProfile.distanceMax = p.real("DISTMAX");
    }
    else {
      if (p.find("DISTMAX") != nullptr)
        throw Error(profileFile + ": keyword DISTMAX is present without DISTMIN; a profile is in distance "
                    "(DISTMIN, DISTMAX) or in redshift (ZMIN, ZMAX)");
      grid.mpsProfile.redshiftMin = p.real("ZMIN");
      grid.mpsProfile.redshiftMax = p.real("ZMAX");
    }
    grid.mpsProfile.representative = p.real("MPSREPR");
    std::vector<double>& centres = byDistance ? grid.mpsProfile.distance : grid.mpsProfile.redshift;
    const otswap::io::Table pt = internal::call_otswap([&] {
      return otswap::io::readPart(file, "MPSPROF", "mps", {byDistance ? "distance" : "redshift", "MPS"}, {"nTracers"});
    });
    for (std::size_t row = 0; row < pt.nRows; ++row) {
      if (pt.integers[row] < 0)
        throw Error(profileFile + ": data row " + std::to_string(row + 1) + " (from 1) has a negative count (nTracers " +
                    std::to_string(pt.integers[row]) + ")");
      centres.push_back(pt.values[2*row]);
      grid.mpsProfile.mps.push_back(pt.values[2*row+1]);
      grid.mpsProfile.count.push_back((std::size_t)pt.integers[row]);
    }

    try {
      internal::check_lightcone_record(grid, "", "the grid to reuse");
    }
    catch (const Error& e) {
      throw Error(file + ": " + e.what());
    }

    const std::vector<std::string> names = internal::call_otswap([&file] { return otswap::io::columnNames(file); });
    const bool smoothed = Header::has_column(names, "divergenceSmoothed");
    const bool weightSmoothed = Header::has_column(names, "weightSmoothed");
    std::vector<std::string> columns = {"cellX", "cellY", "cellZ", "cellRA", "cellDec", "cellRed", "divergence"};
    if (smoothed) columns.push_back("divergenceSmoothed");
    columns.push_back("volume");
    columns.push_back("weight");
    if (weightSmoothed) columns.push_back("weightSmoothed");
    const otswap::io::Table t = internal::call_otswap([&] {
      return otswap::io::read(file, columns, {"index", "nDispl", "nTracers", "voidIndex", "overdenseIndex", "masked"});
    });

    const std::size_t n = grid.nCells;
    if (t.nRows != n)
      throw Error(file + ": it holds " + std::to_string(t.nRows) + " rows, but NCELLS is " + std::to_string(n));

    const std::size_t nc = columns.size();
    const std::size_t s = smoothed ? 1 : 0;
    grid.centre.resize(3 * n);
    grid.centreSky.resize(3 * n);
    grid.divergence.resize(n);
    if (smoothed) grid.divergenceSmoothed.resize(n);
    grid.volume.resize(n);
    grid.weight.resize(n);
    if (weightSmoothed) grid.weightSmoothed.resize(n);
    grid.nDisplacements.resize(n);
    grid.nTracers.resize(n);
    grid.voidIndex.resize(n);
    grid.overdenseIndex.resize(n);
    grid.masked.resize(n);
    for (std::size_t c = 0; c < n; ++c) {
      const double* v = &t.values[nc*c];
      const std::int64_t* k = &t.integers[6*c];
      const std::string row = file + ": data row " + std::to_string(c+1) + " (from 1) has ";
      if (k[0] != (std::int64_t)c)
        throw Error(row + "index " + std::to_string(k[0]) + "; the rows must hold the cells 0 to NCELLS - 1 in order");
      if (k[1] < 0 || k[2] < 0)
        throw Error(row + "a negative count (nDispl " + std::to_string(k[1]) + ", nTracers " + std::to_string(k[2]) + ")");
      if (k[3] < -1 || k[4] < -1)
        throw Error(row + "a basin index below -1 (voidIndex " + std::to_string(k[3]) + ", overdenseIndex " +
                    std::to_string(k[4]) + ")");
      if (k[5] != 0 && k[5] != 1)
        throw Error(row + "masked " + std::to_string(k[5]) + "; it must be 0 or 1");
      for (std::size_t a = 0; a < 3; ++a) grid.centre[3*c+a] = v[a];
      grid.centreSky[3*c] = v[3] * kRadians;
      grid.centreSky[3*c+1] = v[4] * kRadians;
      if (std::isnan(v[5]) && !byDistance)
        throw Error(row + "cellRed NaN; only a grid with an mps profile in distance may lack the redshifts");
      grid.centreSky[3*c+2] = v[5];
      grid.divergence[c] = v[6];
      if (smoothed) grid.divergenceSmoothed[c] = v[7];
      grid.volume[c] = v[7+s];
      grid.weight[c] = v[8+s];
      if (weightSmoothed) grid.weightSmoothed[c] = v[9+s];
      grid.nDisplacements[c] = (std::uint64_t)k[1];
      grid.nTracers[c] = (std::uint64_t)k[2];
      grid.voidIndex[c] = k[3];
      grid.overdenseIndex[c] = k[4];
      grid.masked[c] = (std::uint8_t)k[5];
    }
    return grid;
  }

}


// ============================================================================


bitvf::DivergenceGrid bitvf::io::readDivergence (const std::string& file)
{
  const Header h {file, internal::call_otswap([&file] { return otswap::io::readKeywords(file); })};
  h.product("divergence", "divergence", "a bitvf divergence");
  const std::string geometry = h.text("GEOMETRY");
  if (geometry == "lightcone" || geometry == "lightcone_sky" || geometry == "lightcone_cartesian")
    return read_lightcone_divergence(h, geometry == "lightcone_cartesian" ? otswap::Geometry::LightconeCartesian
                                                                          : otswap::Geometry::LightconeSky);
  h.box_geometry("divergence");
  h.absent({"DISTMIN", "DISTMAX", "RAMIN", "RAMAX", "DECMIN", "DECMAX"}, "box");

  DivergenceGrid grid;
  grid.geometry = otswap::Geometry::Box;
  grid.nCells = (std::size_t)h.whole("NCELLS", kSize);
  grid.nRealizations = (unsigned)h.whole("NREC", kUnsigned);
  if (grid.nRealizations == 0) throw Error(file + ": NREC is 0; it must be at least 1");
  grid.nRealizationsMean = (unsigned)h.whole("NRECMEAN", kUnsigned);
  if (grid.nRealizationsMean == 0) throw Error(file + ": NRECMEAN is 0; it must be at least 1");
  grid.mps = h.real("MPS");
  grid.cellSizeMps = h.real("CELLSIZE");
  grid.cellSize = h.real("CELLSIDE");
  for (int c = 0; c < 3; ++c) {
    grid.lower[c] = h.real(std::string("LOWER") + kAxis[c]);
    grid.upper[c] = h.real(std::string("UPPER") + kAxis[c]);
    grid.nCellsAxis[c] = (std::size_t)h.whole(std::string("NCELL") + kAxis[c], kSize);
  }
  grid.limits = h.limits();
  const std::string* periodic = h.find("PERIODIC");
  if (periodic != nullptr && *periodic != "1")
    throw Error(file + ": keyword PERIODIC is '" + *periodic + "', where only 1 is written");
  grid.periodic = periodic != nullptr;
  if (grid.periodic && (!grid.limits || grid.limits->lower != grid.lower || grid.limits->upper != grid.upper))
    throw Error(file + ": PERIODIC = 1, but the box limits (BOXLIM and BOX*) are " +
                std::string(grid.limits ? "not the grid's LOWER* and UPPER*" : "missing") +
                "; a periodic grid covers its box limits exactly");

  try {
    internal::check_box_grid(grid, grid.mps, true, "");
  }
  catch (const Error& e) {
    throw Error(file + ": " + e.what());
  }

  const std::vector<std::string> names = internal::call_otswap([&file] { return otswap::io::columnNames(file); });
  const bool smoothed = Header::has_column(names, "divergenceSmoothed");
  const bool weightSmoothed = Header::has_column(names, "weightSmoothed");
  std::vector<std::string> columns = {"cellX", "cellY", "cellZ", "divergence"};
  if (smoothed) columns.push_back("divergenceSmoothed");
  columns.push_back("volume");
  columns.push_back("weight");
  if (weightSmoothed) columns.push_back("weightSmoothed");
  const otswap::io::Table t = internal::call_otswap([&] {
    return otswap::io::read(file, columns, {"index", "nDispl", "nTracers", "voidIndex", "overdenseIndex"});
  });

  const std::size_t n = grid.nCells;
  if (t.nRows != n)
    throw Error(file + ": it holds " + std::to_string(t.nRows) + " rows, but NCELLS is " + std::to_string(n));

  const std::size_t nc = columns.size();
  const std::size_t s = smoothed ? 1 : 0;
  grid.centre.resize(3 * n);
  grid.divergence.resize(n);
  if (smoothed) grid.divergenceSmoothed.resize(n);
  grid.volume.resize(n);
  grid.weight.resize(n);
  if (weightSmoothed) grid.weightSmoothed.resize(n);
  grid.nDisplacements.resize(n);
  grid.nTracers.resize(n);
  grid.voidIndex.resize(n);
  grid.overdenseIndex.resize(n);
  for (std::size_t c = 0; c < n; ++c) {
    const double* v = &t.values[nc*c];
    const std::int64_t* k = &t.integers[5*c];
    if (k[0] != (std::int64_t)c)
      throw Error(file + ": data row " + std::to_string(c+1) + " (from 1) has index " + std::to_string(k[0]) +
                  "; the rows must hold the cells 0 to NCELLS - 1 in order");
    if (k[1] < 0 || k[2] < 0)
      throw Error(file + ": data row " + std::to_string(c+1) + " (from 1) has a negative count (nDispl " +
                  std::to_string(k[1]) + ", nTracers " + std::to_string(k[2]) + ")");
    if (k[3] < -1 || k[4] < -1)
      throw Error(file + ": data row " + std::to_string(c+1) + " (from 1) has a basin index below -1 (voidIndex " +
                  std::to_string(k[3]) + ", overdenseIndex " + std::to_string(k[4]) + ")");
    for (std::size_t a = 0; a < 3; ++a) grid.centre[3*c+a] = v[a];
    grid.divergence[c] = v[3];
    if (smoothed) grid.divergenceSmoothed[c] = v[4];
    grid.volume[c] = v[4+s];
    grid.weight[c] = v[5+s];
    if (weightSmoothed) grid.weightSmoothed[c] = v[6+s];
    grid.nDisplacements[c] = (std::uint64_t)k[1];
    grid.nTracers[c] = (std::uint64_t)k[2];
    grid.voidIndex[c] = k[3];
    grid.overdenseIndex[c] = k[4];
  }

  return grid;
}


// ============================================================================


bitvf::io::Field bitvf::io::readField (const std::string& file, const std::array<std::string, 3>& centreColumns,
                                       const std::string& valueColumn, const std::string& weightColumn,
                                       const char delimiter, const char comment)
{
  std::vector<std::string> columns = {centreColumns[0], centreColumns[1], centreColumns[2], valueColumn};
  const bool weighted = !weightColumn.empty();
  if (weighted) columns.push_back(weightColumn);
  const otswap::io::Table t = internal::call_otswap([&] { return otswap::io::read(file, columns, delimiter, comment); });

  const std::size_t n = t.nRows;
  const std::size_t nc = columns.size();
  for (std::size_t i = 0; i < nc * n; ++i)
    if (!std::isfinite(t.values[i])) {
      const double v = t.values[i];
      throw Error(file + ": data row " + std::to_string(i / nc + 1) + " (from 1) has " +
                  (v != v ? "nan" : v > 0. ? "inf" : "-inf") + " in column " + columns[i % nc] + "; every value must be finite");
    }
  Field f;
  f.centres.resize(3 * n);
  f.values.resize(n);
  if (weighted) f.weights.resize(n);
  for (std::size_t c = 0; c < n; ++c) {
    const double* v = &t.values[nc*c];
    for (std::size_t a = 0; a < 3; ++a) f.centres[3*c+a] = v[a];
    f.values[c] = v[3];
    if (weighted) f.weights[c] = v[4];
  }

  return f;
}
