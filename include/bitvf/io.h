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
 *  @file include/bitvf/io.h
 *
 *  @brief The writers of the results of the void finder, and the reader
 *  of a divergence file.
 *
 *  Each writer writes one product of a Result, a table with one row per
 *  void, overdense basin, cell or input tracer. The format follows the
 *  extension of the file name, as in otswap::io: FITS for .fits, .fit and
 *  .fits.gz, ASCII for anything else, with the layouts otswap::io::write
 *  produces. An existing file is overwritten. Every check runs before the
 *  file is opened, so a call that throws leaves no file.
 *
 *  Lengths are in coordinate units, which bitvf cannot know, so their
 *  columns carry no unit and their descriptions say "in coordinate units".
 *  Index columns hold rows of the products: index is the row of the file
 *  itself, voidIndex, overdenseIndex and cellIndex the rows of the voids,
 *  overdense basins and divergence files of the same result, -1 for none.
 *  Counts and indices are 64-bit integers (FITS K), flags 32-bit integers
 *  (FITS J) holding 0 or 1 (edgeFlag: 0, 1 or 2), and every other column a double (FITS D),
 *  written in ASCII with 9 significant digits, or 17 in the divergence
 *  file, which then reads back as the same double. FITS stores the doubles
 *  themselves. NaN is written as NaN.
 *
 *  Every file starts with these keywords, in this order:
 *  - PRODUCT, what the file holds: voids, overdense_basins, divergence or
 *    galaxies;
 *  - BITVFV, the bitvf version that wrote it;
 *  - GEOMETRY, box, lightcone_sky or lightcone_cartesian;
 *  - the row count: NBASINS (voids, overdense basins), NCELLS (divergence)
 *    or NOBJECTS (galaxies, the input tracers);
 *  - NREC, Result::nRealizations;
 *  - NRECMEAN, Config::nRealizationsMean of the search;
 *  - SIGMA and SIGUNIT, the smoothing sigma and its unit, mps or
 *    coordinate;
 *  - CELLSIZE, the divergence cell size used, in units of the mps;
 *  - MPS, the mean particle separation, in coordinate units (a box);
 *  - SEED, Result::seed, when set;
 *  - RANDSEED, Result::randomSeed, when set;
 *  - a lightcone: ZCUTMIN and ZCUTMAX, the bounds of Result::redshiftCut,
 *    then DCUTMIN and DCUTMAX, those of Result::distanceCut, each only
 *    when finite; NRANDUSE, the randoms used
 *    (Counts::randoms); MASKNSID, Result::maskNside;
 *  - a box: BOXLIM = 1, then BOXXLO, BOXXHI, BOXYLO, BOXYHI, BOXZLO,
 *    BOXZHI, the box limits of the search in coordinate units, when
 *    Result::limits is set; PERIODIC = 1 when the box is periodic
 *    (Result::periodic), omitted otherwise.
 *
 *  A number is written as the shortest decimal of at most 17 significant
 *  digits that reads back as the same double, an integer as an integer;
 *  otswap::io::readKeywords returns them as written, in both formats.
 *
 *  A field result (findVoidsBoxFromField, Result::nTracers 0) has no
 *  tracer: its files carry no NREC and NRECMEAN, MPS and CELLSIZE only
 *  when an mps was given, and none of the columns that count tracers or
 *  displacements; its voids and overdense basins files carry fieldCentre.
 *  It has no galaxies file.
 *
 *  A lightcone result is written as a box one, with the sky columns and
 *  keywords above in place of the box's. Its divergence file also holds
 *  the mps(z) profile, in a second table (see writeDivergence).
 *
 *  @author Simone Sartori <simone.sartori@inaf.it>
 */

#ifndef BITVF_IO_H
#define BITVF_IO_H

#include <array>
#include <cstdint>
#include <limits>
#include <optional>
#include <string>
#include <vector>

#include "bitvf/VoidFinder.h"

namespace bitvf::io {

  /// The products, each with its file-name stem: voids,
  /// overdense_basins, divergence, galaxies.
  enum class Product { Voids, Overdense, Divergence, Galaxies };

  /**
   *  @brief The conventional name of the file of a product.
   *
   *  `<directory>/<stem>_[zspace_]<name>`, with the stem of the product. A
   *  '/' is added only when directory is not empty and does not end in
   *  one; an empty directory gives `<stem>_[zspace_]<name>`. The extension,
   *  which sets the format, is part of name.
   *
   *  @param product the product, which sets the stem.
   *  @param directory the folder of the file; empty for none.
   *  @param name the end of the file name, with the extension that sets
   *  the format.
   *  @param zspace true only for the redshift-space pass of a run with
   *  redshift-space correction, whose files then do not collide with those
   *  of the real-space pass.
   *
   *  @exception Error if name is empty.
   *
   *  @return the path of the file.
   */
  std::string fileName (Product product, const std::string& directory, const std::string& name, bool zspace);

  /**
   *  @brief Write the voids, one row per void (Result::voids).
   *
   *  Columns: index (K); in a lightcone centreRA and centreDec, in
   *  degrees, centreRed (NaN without a distance table, or outside it) and centreDC, the
   *  comoving distance of the centre from the observer in coordinate
   *  units (BasinCatalog::centreDistance); centreX, centreY, centreZ, in coordinate
   *  units; radius, radiusExt, in coordinate units; deltaAv; delta2Mps; edgeFlag
   *  (J; 0 none, 1 extended basin only, 2 core); contamination; nTracers (K). A field result has no deltaAv,
   *  delta2Mps and nTracers, and has fieldCentre after contamination.
   *  Keywords as listed in the file description, the row count NBASINS.
   *  ASCII: 9 significant digits.
   *
   *  @param file the file to write; its extension sets the format.
   *  @param result the result of a box or lightcone search.
   *
   *  @exception Error
   *  - if it is malformed, the message starting with "writeVoids: ":
   *    Config::divergenceCellSize empty (in a field
   *    result, only when Result::mps is a number),
   *    Config::nRealizationsMean 0, a column of the catalogue not of
   *    nBasins entries (centre 3 * nBasins; centreSky 3 * nBasins in a
   *    lightcone, empty in a box), in a lightcone maskNside outside
   *    [1, 536870912], periodic set outside a box result with box
   *    limits, a column
   *    of the other kind of result not empty (fieldCentre, or deltaAv,
   *    delta2Mps and nTracers in a field result), a count above the
   *    largest 64-bit integer;
   *  - if the file cannot be written: the message starts with "otswap: ",
   *    the otswap::Error nested.
   */
  void writeVoids (const std::string& file, const Result& result);

  /**
   *  @brief Write the overdense basins, one row per basin
   *  (Result::overdense), with the columns, keywords and errors of
   *  writeVoids.
   *
   *  @param file the file to write, as writeVoids.
   *  @param result the result of a box or lightcone search.
   */
  void writeOverdense (const std::string& file, const Result& result);

  /**
   *  @brief Write the divergence grid, one row per cell
   *  (Result::divergence).
   *
   *  Columns: index (K); cellX, cellY, cellZ, the cell centre, in
   *  coordinate units; in a lightcone cellRA, cellDec (degrees), cellRed,
   *  cellDist (the distance of the centre), cellRAMin, cellRAMax,
   *  cellDecMin, cellDecMax (degrees), cellDistMin, cellDistMax, which
   *  describe the cells, are taken from the grid rebuilt from its record
   *  and are not read back as the grid; divergence,
   *  before smoothing; divergenceSmoothed,
   *  only when DivergenceGrid::divergenceSmoothed is not empty; volume, in
   *  coordinate units cubed; weight; weightSmoothed, only when
   *  DivergenceGrid::weightSmoothed is not empty; nDispl (K), the
   *  displacement ends counted; nTracers (K); voidIndex (K);
   *  overdenseIndex (K); in a lightcone masked (J), 1 on an unobserved
   *  pixel. A field result has no nDispl and nTracers. ASCII: 17
   *  significant digits.
   *
   *  Keywords as listed in the file description, the row count NCELLS,
   *  followed by the record of the grid: LOWERX, LOWERY, LOWERZ, UPPERX,
   *  UPPERY, UPPERZ, CELLSIDE, in coordinate units, and NCELLX, NCELLY,
   *  NCELLZ. With MPS and CELLSIZE, they hold every field that defines the
   *  cells at 17 significant digits, so the grid read back is the same bit
   *  for bit.
   *
   *  A lightcone file has, after the common keywords, the record of the
   *  grid: DISTMIN, DISTMAX, in coordinate units, and RAMIN, RAMAX, DECMIN,
   *  DECMAX, in degrees, with CELLSIZE (the angles read back equal to the
   *  rounding of the conversion). The column cellRed is NaN where the
   *  result has no redshift: everywhere without a distance table. The mps
   *  profile follows in a second table, HDU MPSPROF in FITS and the twin
   *  file \<stem\>.mps.\<ext\> in ASCII (otswap::io::twinFile), with
   *  columns redshift (distance, in coordinate units, for a profile in
   *  distance), MPS and nTracers (J), 17 digits, and keywords PRODUCT
   *  (divergence mps profile), BITVFV, ZMIN and ZMAX (DISTMIN and DISTMAX,
   *  the binned range in coordinate units, for a profile in distance) and
   *  MPSREPR, as otswap names them. It holds no GEOMETRY. The grid is
   *  written only if it passes the checks of a grid to reuse and is
   *  rebuilt from its record and Result::distances (none needed for a
   *  profile in distance) with the same number of cells, and
   *  if it agrees with the result, so that every file written reads back
   *  as a grid to reuse; this costs one grid build.
   *
   *  @param file the file to write, as writeVoids.
   *  @param result the result of a box or lightcone search, with its
   *  divergence grid.
   *
   *  @exception Error
   *  - if the result holds no divergence grid (Config::keepDivergence);
   *  - lightcone: if the result holds no mps profile, a profile with both
   *    redshift and distance nodes, a profile in redshift and no distance
   *    table, or its maskNside is outside [1, 536870912], the message starting
   *    with "writeDivergence: the result is malformed: "; if the grid
   *    fails the checks of a grid to reuse (see findVoidsLightcone), the
   *    message starting with "writeDivergence: the divergence grid ..."; if
   *    its rebuild from the record fails, the builder's message after
   *    "writeDivergence: ", naming the divergence grid, or gives another
   *    number of cells; if a column of the grid is not of nCells entries
   *    (centre and centreSky 3 * nCells; divergenceSmoothed,
   *    weightSmoothed and the limits of the cells nCells or none); if its
   *    mps profile (its kind, nodes and values),
   *    cellSizeMps, nRealizations or nRealizationsMean differ from
   *    Result::mpsProfile, Config::divergenceCellSize, Result::nRealizations
   *    or Config::nRealizationsMean, bit for bit;
   *  - box: if the grid fails the checks of a grid to reuse (see findVoidsBox),
   *    the message starting with "writeDivergence: cannot write the
   *    divergence: "; in a
   *    field result, which no search reuses, only if its cell side is not
   *    finite and positive, a bound of lower or upper is not finite, or
   *    nCells is not the product of nCellsAxis;
   *  - box: if it is malformed, the message starting with "writeDivergence: ", as
   *    writeVoids; a column of the grid not of
   *    nCells entries (centre 3 * nCells; divergenceSmoothed and
   *    weightSmoothed nCells or none); outside a field result, the mps,
   *    cellSizeMps or limits of the grid different from Result::mps,
   *    Config::divergenceCellSize or Result::limits, bit for bit; its
   *    nRealizations or nRealizationsMean different from
   *    Result::nRealizations or Config::nRealizationsMean; its periodic
   *    different from Result::periodic;
   *  - if the file cannot be written, as writeVoids.
   */
  void writeDivergence (const std::string& file, const Result& result);

  /**
   *  @brief Write where each tracer ended up, one row per input tracer,
   *  in input order (Result::assignment).
   *
   *  Columns: id (K), Result::ids, or the row from 0 when it is empty;
   *  cellIndex (K); voidIndex (K); overdenseIndex (K); distance, from the
   *  centre of the tracer's basin, in coordinate units, NaN for a tracer
   *  not in a basin; inMask (J), only when TracerAssignment::inMask is
   *  not empty (a lightcone); inCut (J), only in a lightcone with a
   *  bounded Result::redshiftCut or Result::distanceCut; inBox (J), only when Result::limits is
   *  set; used (J), only when TracerAssignment::used is not empty (it is
   *  empty after findVoidsBoxFromDivergence); uncorrected (J), only when
   *  Result::uncorrected is not empty; outsideGrid (J), only when
   *  Result::outsideGrid is not empty; outsideCut (J), only when
   *  Result::outsideCut is not empty (its description names the distance
   *  cut for a Cartesian search and the redshift cut for a sky one).
   *  Keywords as listed in the file description, the row count NOBJECTS.
   *  ASCII: 9 significant digits.
   *
   *  @param file the file to write, as writeVoids.
   *  @param result the result of a box or lightcone search on tracers, with
   *  its tracer assignment.
   *
   *  @exception Error
   *  - if the result is a field result, or holds no tracer assignment
   *    (Config::keepAssignment);
   *  - if it is malformed, the message starting with "writeGalaxies: ":
   *    Config::divergenceCellSize empty,
   *    Config::nRealizationsMean 0; ids, uncorrected, outsideGrid or
   *    outsideCut neither empty nor of nTracers entries; a column of the
   *    assignment not of nTracers entries (inMask, and inCut with a
   *    bounded cut, in a lightcone; inBox in a box; the others empty);
   *  - if the file cannot be written, as writeVoids.
   */
  void writeGalaxies (const std::string& file, const Result& result);

  /**
   *  @brief Read a divergence file written by writeDivergence.
   *
   *  Every field the writer wrote is read back bit for bit, in both
   *  formats: the cells (lower, upper, cellSize, nCellsAxis, nCells, mps,
   *  cellSizeMps), the box limits, nRealizations, nRealizationsMean and
   *  every per-cell column, divergenceSmoothed and weightSmoothed when the
   *  file has them.
   *  The grid passes the checks of a grid to reuse, so it can be passed to
   *  findVoidsBox as grid; the per-search fields are records, which a
   *  search reusing the grid does not read.
   *
   *  A lightcone file gives a lightcone grid of the geometry in its
   *  GEOMETRY, LightconeSky or LightconeCartesian (a file with GEOMETRY
   *  lightcone, as bitvf 0.1 wrote, gives LightconeSky): the record (distances and
   *  cellSizeMps bit for bit, the angles within the rounding of their
   *  conversion from degrees, so a tracer within rounding of a cell edge
   *  can change cell; a right-ascension range of at most 360 degrees is
   *  kept within 2 pi), the mps profile from its part, the cell centres,
   *  their sky positions, the fields, the counts, the basin indices and
   *  masked. The limits of the cells (cellRaMin ... cellDistanceMax) are
   *  not read; writeDivergence rebuilds them. It passes the checks of a grid to reuse, so it can be passed
   *  to findVoidsLightcone as grid.
   *
   *  @param file the file, FITS or ASCII by its extension.
   *
   *  @exception Error
   *  - if the file cannot be read, or lacks a column, or an integer column
   *    holds anything but an integer: the message starts with "otswap: ",
   *    the otswap::Error nested;
   *  - if it has no PRODUCT keyword, its PRODUCT is not divergence, or
   *    GEOMETRY is not box, lightcone_sky or lightcone_cartesian; if a keyword of the other
   *    geometry is present (the box's MPS, CELLSIDE, LOWER*, UPPER*, NCELL*,
   *    BOXLIM, BOX*, PERIODIC; the lightcone's DISTMIN, DISTMAX, RAMIN,
   *    RAMAX, DECMIN, DECMAX);
   *  - lightcone: if the profile part is missing, "the mps profile part is
   *    missing", or its PRODUCT is not divergence mps profile; if its
   *    header holds DISTMIN (a profile in distance, then read from the
   *    column distance) with ZMIN or ZMAX, or DISTMAX without DISTMIN;
   *  - lightcone: if cellRed is NaN on a row while the profile is in
   *    redshift, naming the data row;
   *  - if a keyword of the grid record is missing, not a number, or not a
   *    whole number in range; if NREC or NRECMEAN is 0; if BOXLIM holds
   *    anything but 1, or BOXLIM and the six box keywords do not come
   *    together; if PERIODIC holds anything but 1, or comes without box
   *    limits equal to LOWER* and UPPER* (DivergenceGrid::periodic);
   *  - if the rows are not NCELLS, index is not 0 to NCELLS - 1 in order,
   *    a count is negative, a basin index is below -1, or (lightcone) masked
   *    is not 0 or 1: the message
   *    names the data row, counted from 1 among the data rows (comment
   *    and blank lines do not count), as "data row k (from 1)";
   *  - if the grid fails the checks of a grid to reuse (lightcone: of the
   *    record and the profile only, there being no distance table).
   *
   *  The divergence file of a field result has no NREC and is refused;
   *  read it with readField.
   *
   *  @return the grid, with every field the file holds.
   */
  DivergenceGrid readDivergence (const std::string& file);

  /// A field at the centres of cells, for findVoidsBoxFromField.
  struct Field {

    /// The centre of each cell, in coordinate units. Flat, [cell][xyz].
    std::vector<double> centres;

    /// The field at each centre. [cell].
    std::vector<double> values;

    /// The weight of each cell; empty when no weight column is named.
    /// [cell].
    std::vector<double> weights;
  };

  /**
   *  @brief Read a field at cell centres from a table, for
   *  findVoidsBoxFromField, in the order of the rows.
   *
   *  The columns are read through otswap::io::read: in FITS by name, from
   *  the table of HDU 2; in ASCII by name, from the last line starting with
   *  "###" before the data, or by 0-based index given as digits alone.
   *  Every value read must be finite; findVoidsBoxFromField checks the
   *  rest. A divergence file of bitvf is valid input:
   *
   *      const bitvf::io::Field f = bitvf::io::readField("divergence.fits", {"cellX", "cellY", "cellZ"},
   *                                                      "divergence", "weight");
   *
   *  @param file the table, FITS or ASCII by its extension.
   *  @param centreColumns the columns of x, y and z of the centres.
   *  @param valueColumn the column of the field.
   *  @param weightColumn the column of the weights, or empty for none.
   *  @param delimiter the separator of the columns of an ASCII file, as
   *  otswap::io::read; ignored for FITS.
   *  @param comment the character that starts a comment line of an ASCII
   *  file, as otswap::io::read; ignored for FITS.
   *
   *  @exception Error if the file cannot be read, a column is missing or
   *  named twice: the message starts with "otswap: ", the otswap::Error
   *  nested; if a value read is not finite: the message names the file,
   *  the data row, counted from 1 among the data rows (comment and blank
   *  lines do not count), as "data row k (from 1)", and the column as
   *  selected.
   *
   *  @return the centres, the values and the weights, one per row in the
   *  order of the rows; the weights empty without weightColumn.
   */
  Field readField (const std::string& file, const std::array<std::string, 3>& centreColumns,
                   const std::string& valueColumn, const std::string& weightColumn = "",
                   char delimiter = ' ', char comment = '#');

}

#endif
