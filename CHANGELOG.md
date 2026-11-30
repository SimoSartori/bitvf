# Changelog

## 0.2.0 — 2026-11-30

### Requirements

- Requires otswap 0.5 (and through it meshsearch 1.0); the Python package
  depends on `otswap >= 0.5, < 0.6`. When no installed otswap 0.5 is found,
  CMake fetches v0.5.0. A build directory configured for 0.1.0 keeps the
  otswap and meshsearch tags in its cache: configure a new one, or pass
  `-DBITVF_OTSWAP_TAG=v0.5.0 -DOTSWAP_MESHSEARCH_TAG=v1.0.0`.
- The CMake build asks for Python 3.10 or later, as the package does.
- otswap 0.4 and 0.5 have breaking changes of their own: read their
  changelogs before upgrading code that calls otswap directly. Programs and
  Python modules built against bitvf 0.1.0 must be rebuilt, since several
  public structs gain members.

### What code calling bitvf must change

- Change `find_package(bitvf 0.1 ...)` in your own CMake projects to
  `find_package(bitvf 0.2 ...)`: before 1.0 a request for a minor version
  accepts only that minor series.
- `otswap::Geometry::Lightcone` no longer exists. bitvf's `Result::geometry`
  and `DivergenceGrid::geometry` are `otswap::Geometry::LightconeSky` for a
  search or grid of the sky overloads and `LightconeCartesian` for one of
  the Cartesian overloads (`findVoidsLightconeFromCartesian`,
  `lightconeGridFromCartesian`, `runLightconeFromCartesian`); Python
  `geometry` returns `"lightcone_sky"` or `"lightcone_cartesian"`, never
  `"lightcone"`. Test a lightcone as "not a box".
- bitvf's own files write `GEOMETRY` as otswap does: `box`,
  `lightcone_sky` or `lightcone_cartesian`. `readDivergence` sets the grid's
  geometry from it, and reads `GEOMETRY = lightcone` (bitvf 0.1) as
  `lightcone_sky`.
- A grid to reuse must have the geometry of the search (sky or Cartesian);
  a grid of the other lightcone geometry is refused, in C++ and Python.
- The `outsideCut` column of the galaxies file describes the distance cut for
  a Cartesian search and the redshift cut for a sky one.
- The sky and Cartesian overloads tell an `otswap::Result` apart by its
  `geometry`, no longer by the kind of its mps profile. otswap 0.5 reads a
  Cartesian displacement file written by otswap 0.4 as a sky result, which
  the Cartesian overloads, and the executable with
  `lightcone_input = cartesian`, then refuse: write such files again with
  otswap 0.5.
- In Python, `otswap.io.read_displacement_complete` and
  `read_displacement_mean` take `angle_unit` only for a lightcone file, and
  `otswap.Result.from_arrays` requires `geometry=`.
- The error that refuses a reconstruction of the wrong geometry names it:
  "the reconstruction is a box result", "a sky lightcone result" or "a
  Cartesian lightcone result", with the function to use.

### Compatibility

- Searches and pipelines on sky lightcones and non-periodic boxes give the
  same results as 0.1.0 for the same inputs and configuration.
- Parameter files written for 0.1.0 run unchanged: the new keys are
  optional (`lightcone_input` defaults to `sky`, `periodic` to false).
- Lightcone void and overdense files gain the column `centreDC` after
  `centreRed`, so the columns from `centreX` on move one place: read
  columns by name, or update their indices.
- The files of a search on an otswap result, and so of every pipeline
  pass, gain the keyword `SEED`.

### Lightcone catalogues in Cartesian coordinates

- New pipeline `runLightconeFromCartesian` (Python
  `run_lightcone_from_cartesian`): `runLightcone` from Cartesian tracers and
  randoms, the observer at the origin, with a distance cut; the distance
  table is optional, required only for the correction of redshift-space
  distortions. The mps profile is measured in bins of comoving distance;
  the lightcone guide explains how its voids compare with a sky run's.
- `findVoidsLightconeFromCartesian` (C++) changes signature and needs no
  distance table: the table moves from before the mps profile to an
  optional pointer after the configuration, required only with a profile in
  redshift, and the redshift cut is replaced by an `otswap::DistanceCut` (`Result::distanceCut`,
  `Counts::tracersOutsideDistanceCut`, `randomsOutsideDistanceCut`). Points
  are located by `pointToSky`, so rows beyond the table are accepted with a
  profile in distance. Without a table, output redshifts are NaN.
- New C++ `findVoidsLightconeFromCartesian` from an `otswap::Result` of a
  Cartesian reconstruction, and `lightconeGridFromCartesian` (arrays or
  result). The sky overloads refuse a Cartesian result.
- Lightcone searches accept an mps profile in comoving distance, as otswap's
  Cartesian reconstructions measure it.
- New `BasinCatalog::centreDistance` (Python `centre_distance`), the
  comoving distance of the centre from the observer, written as the column
  `centreDC` after `centreRed` in the lightcone void and overdense files.
- Python mirrors the C++ Cartesian API: `find_voids_lightcone_from_cartesian`
  takes `distance_cut` in place of the removed `redshift_cut`, and an
  optional `distances`, or an `otswap.Result`; a search that cut in redshift
  now gives the equivalent bounds in comoving distance;
  new `lightcone_grid_from_cartesian`; `Result.distance_cut`,
  `Counts.tracers_outside_distance_cut`, `randoms_outside_distance_cut`;
  `mps_profile` returns a profile in distance instead of None.
- In a lightcone, a Cartesian point with a NaN coordinate now gives NaN
  distance, right ascension and declination, as otswap's `pointToSky` does.

### Periodic boxes

- `findVoidsBox` (arrays) takes `bool periodic` right after the limits,
  which it requires (each side an integer multiple of the shortest, as
  otswap's periodic `reconstructBox`); positional calls that pass `ids` or
  `grid` must insert it. The `otswap::Result` overload and
  `boxGrid(Result)` read `otswap::Result::periodic`; `boxGrid(box, mps,
  cell, periodic)`. Python: `periodic` argument of `find_voids_box` and
  `box_grid`; `box_grid`'s error now names the arguments given with a
  reconstruction.
- The periodic grid covers the box exactly with cubic cells of the largest
  side not above the requested one that divides the sides, so the counts
  may differ per axis; `Result::config.divergenceCellSize` records the side
  used. The watershed, the fill, the smoothing (circular), the centres, the
  densities and the tracer distances wrap around the faces; displacements
  cross the faces into the cell of their wrapped end; `edgeFlag` and
  `contamination` are 0. New `DivergenceGrid::periodic` and
  `Result::periodic` (Python `periodic`); a grid is reused only by a search
  of the same periodicity.
- Periodic boxes wrap the tracers outside the limits into them, as otswap
  does, instead of skipping them (`findVoidsBox`,
  `findVoidsBoxFromDivergence` on a periodic grid); new
  `Counts::tracersWrapped` (Python `tracers_wrapped`), from otswap's count
  for a reconstruction (in the real-space pass of a pipeline, the second
  reconstruction's, as the report prints it); the report's box line reads
  "wrapped <w> of <N> tracers into the periodic box …".
- `BoxConfig::periodic` (Python `BoxConfig.periodic`): `runBox` in a
  periodic box, limits required; with the correction the second pass
  reuses the first grid and no tracer leaves it.

### Seed

- New `BitVFResult::seed` (Python `BitVFResult.seed`): the seed of the
  pipeline's reconstructions, `config.ot.seed` or the one drawn at the
  start of the run when it is 0, so that a run with seed 0 can be repeated.
- New `Result::seed` (Python `Result.seed`): the seed of the reconstruction
  searched, from `otswap::Result::config`; set by every search on an otswap
  result, every pass of a pipeline included, `None` in a search from
  arrays, a divergence grid or a field.

### Files

- Every file of a result with a seed writes it as `SEED`, before
  `RANDSEED`.
- Box files write `PERIODIC = 1` for a periodic box, and `readDivergence`
  reads it.
- Divergence files hold an mps profile in distance with otswap's names
  (column `distance`, keywords `DISTMIN`, `DISTMAX` in the profile part) and
  can be written without a distance table, `cellRed` then NaN; the reader
  accepts both kinds and refuses a profile part with both.
- Files record a distance cut as `DCUTMIN`, `DCUTMAX`; the galaxies file
  writes `inCut` for a bounded distance cut too.

### Executable

- `lightcone_input = cartesian` reads a Cartesian lightcone: `d_min`/`d_max`
  give the distance cut, the cosmology is optional (required with
  `perform_recons`), and a displacement file of Cartesian positions is
  accepted.
- `periodic = true` runs a box pipeline in a periodic box, with `box_min`
  and `box_max`.
- `mesh_cellsize` defaults to 3, as otswap's `Config::cellSize`
  (Python `cell_size`), which C++ and Python runs also take by default; the
  results do not change.
- With `lightcone_input = cartesian`, `units`, `z_min` and `z_max` are
  errors, and the `.distances` twin of a displacement file is written only
  when the cosmology is given.

### Examples and documentation

- New examples `periodic_box` and `lightcone_cartesian`; the `box` example
  writes its reconstruction to otswap's displacement file and searches the
  file read back. Every example run has a commented parameter file in
  `examples/executable` that writes the same files with the executable.
- The guides, file formats and executable pages document Cartesian
  lightcones and periodic boxes.

## 0.1.0 — 2026-11-23

First public release.
