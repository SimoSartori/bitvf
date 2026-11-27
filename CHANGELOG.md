# Changelog

## Unreleased

- Requires otswap 0.4 (and through it meshsearch 0.3); the Python package
  depends on `otswap >= 0.4, < 0.5`.
- The executable's `mesh_cellsize` defaults to 3, otswap 0.4's default; the
  results do not change.
- In a lightcone, a Cartesian point with a NaN coordinate now gives NaN
  distance, right ascension and declination, as otswap's `pointToSky` does.
- The CMake build asks for Python 3.10 or later, as the package does.
- The executable reads a Cartesian lightcone with `lightcone_input = cartesian`: `d_min`/`d_max` give the distance cut, the cosmology is optional
  (required with `perform_recons`), and a displacement file of Cartesian positions is accepted.
- Lightcone searches accept an mps profile in comoving distance, as otswap
  0.4's Cartesian reconstructions measure it.
- `findVoidsLightconeFromCartesian` (C++) needs no distance table: the table
  is an optional pointer after the configuration, required only with a
  profile in redshift, and the redshift cut is replaced by an
  `otswap::DistanceCut` (`Result::distanceCut`,
  `Counts::tracersOutsideDistanceCut`, `randomsOutsideDistanceCut`). Points
  are located by `pointToSky`, so rows beyond the table are accepted with a
  profile in distance. Without a table, output redshifts are NaN.
- New C++ `findVoidsLightconeFromCartesian` from an `otswap::Result` of a
  Cartesian reconstruction, and `lightconeGridFromCartesian` (arrays or
  result). The sky overloads refuse a Cartesian result.
- Divergence files hold an mps profile in distance with otswap 0.4's names
  (column `distance`, keywords `DISTMIN`, `DISTMAX` in the profile part) and
  can be written without a distance table, `cellRed` then NaN; the reader
  accepts both kinds and refuses a profile part with both.
- Files record a distance cut as `DCUTMIN`, `DCUTMAX`; the galaxies file
  writes `inCut` for a bounded distance cut too.
- New `BasinCatalog::centreDistance` (Python `centre_distance`), the
  comoving distance of the centre from the observer, written as the column
  `centreDC` after `centreRed` in the lightcone void and overdense files.
- Python mirrors the C++ Cartesian API: `find_voids_lightcone_from_cartesian`
  takes `distance_cut` and an optional `distances`, or an `otswap.Result`;
  new `lightcone_grid_from_cartesian`; `Result.distance_cut`,
  `Counts.tracers_outside_distance_cut`, `randoms_outside_distance_cut`;
  `mps_profile` returns a profile in distance instead of None.
- New pipeline `runLightconeFromCartesian` (Python
  `run_lightcone_from_cartesian`): `runLightcone` from Cartesian tracers and
  randoms with a distance cut; the distance table is optional, required only
  for the correction of redshift-space distortions.
- Periodic boxes: `findVoidsBox` (arrays) takes `bool periodic` right
  after the limits, which it requires (each side an integer multiple of the
  shortest, as otswap's periodic `reconstructBox`); positional calls that
  pass `ids` or `grid` must insert it. The `otswap::Result` overload and
  `boxGrid(Result)` read `otswap::Result::periodic`; `boxGrid(box, mps,
  cell, periodic)`. The grid covers the box exactly with cubic cells of the
  largest side not above the requested one that divides the sides, so the
  counts may differ per axis; `Result::config.divergenceCellSize` records
  the side used. The watershed, the fill, the smoothing (circular), the
  centres, the densities and the tracer distances wrap around the faces;
  displacements cross the faces into the cell of their wrapped end;
  `edgeFlag` and `contamination` are 0. New `DivergenceGrid::periodic` and
  `Result::periodic` (Python `periodic`); a grid is reused only by a search
  of the same periodicity. Files write `PERIODIC = 1`, and
  `readDivergence` reads it. Python: `periodic` argument of
  `find_voids_box` and `box_grid`; `box_grid`'s error now names the
  arguments given with a reconstruction.
- Periodic boxes wrap the tracers outside the limits into them, as otswap
  does, instead of skipping them (`findVoidsBox`,
  `findVoidsBoxFromDivergence` on a periodic grid); new
  `Counts::tracersWrapped` (Python `tracers_wrapped`), from otswap's count
  for a reconstruction; the report's box line reads "wrapped <w> of <N>
  tracers into the periodic box …".
- `BoxConfig::periodic` (Python `BoxConfig.periodic`): `runBox` in a
  periodic box, limits required; with the correction the second pass
  reuses the first grid and no tracer leaves it. Executable: key
  `periodic` for a box pipeline, with `box_min` and `box_max`.

## 0.1.0 — 2026-11-23

First public release.
