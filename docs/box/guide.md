# Box guide

The box geometry is the one of a simulation snapshot, or of a cube cut from
one: tracers in a rectangular volume, in comoving Cartesian coordinates,
with a single mean particle separation (mps). This page explains how to
run a search in this geometry, from the C++ library, from Python and with
the executables, how to choose its parameters and how to read what it
returns. [The method](../method.md) explains what each step computes and
why; the [C++](../cpp.rst) and [Python](../python.rst) references give
every function in full.

## Which function

| Starting from | C++ | Python |
|---|---|---|
| a tracer catalogue: reconstruction, optional correction of redshift-space distortions, search | {cpp:func}`bitvf::runBox` | {py:func}`bitvf.run_box` |
| an otswap box reconstruction, kept in memory or read from otswap's complete or mean displacement file | {cpp:func}`bitvf::findVoidsBox`, the `otswap::Result` overload | {py:func}`bitvf.find_voids_box` with the `otswap.Result` |
| displacement arrays, from any source | {cpp:func}`bitvf::findVoidsBox` | {py:func}`bitvf.find_voids_box` |
| a divergence grid kept or written earlier, to search it again with another smoothing | {cpp:func}`bitvf::findVoidsBoxFromDivergence` | {py:func}`bitvf.find_voids_box_from_divergence` |
| any field at the centres of a box lattice, with no tracers | {cpp:func}`bitvf::findVoidsBoxFromField` | {py:func}`bitvf.find_voids_box_from_field` |
| a field on a grid, split into basins only | {cpp:func}`bitvf::watershedBox` | {py:func}`bitvf.watershed_box` |
| a grid to share among several searches | {cpp:func}`bitvf::boxGrid` | {py:func}`bitvf.box_grid` |
The pipeline is the simplest start. Its randoms are optional: given,
they must number at least the realizations times the tracers inside the
box, and those outside it are dropped (wrapped into it in a periodic box);
without them, bitvf draws them uniformly in the box. They serve the
reconstructions only; the search takes none. With `keepReconstructions`
(Python `keep_reconstructions`), the pipeline also keeps otswap's results
and the corrected catalogue, to write with otswap's writers. Calling otswap
and the search separately keeps the reconstruction as well, so that it can
be written, or searched again with other parameters without being computed
again. The [box
examples](examples.md) show both, and the [box
executables](executable.md) run them from a parameter file.

```{include} ../shared/guide.md
:start-after: <!-- results-start -->
:end-before: <!-- results-end -->
```

## A typical run

The runs below are the pipeline on the halos of a simulation box observed
in redshift space: otswap reconstructs them with 8 realizations and a fixed
seed, drawing the randoms uniformly in the box, the redshift-space
distortions along the y axis are corrected, and the voids are searched on
the second, real-space, reconstruction and on the first as well. They are
the core of the [full reconstruction example](examples.md#full-reconstruction),
which also locates the data folder `data`; the example page shows it whole.
The excerpts end with the writers, one file per product and pass.

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python

```{literalinclude} ../../examples/full_recons_box/full_recons_box.py
:language: python
:start-at: "# Comoving Cartesian coordinates in Mpc/h, shape (N, 3)"
:end-at: product.DIVERGENCE, output, "box.dat", zspace=False
:dedent: 4
```
:::

:::{tab-item} C++
:sync: cpp

```{literalinclude} ../../examples/full_recons_box/full_recons_box.cpp
:language: cpp
:start-at: "// Comoving Cartesian coordinates in Mpc/h, x, y, z for each halo"
:end-at: Product::Divergence, output, "box.dat", false
:dedent: 4
```
:::

::::

The real-space voids are in `run.voids`, the redshift-space ones in
`run.zspaceVoids` (Python `run.zspace_voids`). Without `rsd`, the pipeline
reconstructs once and searches that reconstruction. To search a
reconstruction kept from otswap instead, pass it to `findVoidsBox`
(`find_voids_box`), as the [box example](examples.md#box) does.

The executable runs the same pipeline from a parameter file, with no code
to write:

```
bitvf examples/executable/box.ini
```

The [box executables](executable.md) page lists its keys, and the commented
file {repo-file}`examples/executable/box.ini` sets each of them.

## Coordinates and units

- Cartesian coordinates and every length (the mps, the box limits, the
  displacements, the smoothing width, the radii) are in coordinate units:
  the unit of the tracers given. bitvf assumes none, and its files give
  lengths no unit.
- In C++ the arrays are flat and row-major, `[object][xyz]`, with
  displacements `[realization][tracer][xyz]`; the [array
  layout](../cpp.rst) section of the reference lists every array of a
  result.
- In Python a coordinate array has shape (N, 3), converted to float64.
  Every per-cell array of a box grid has shape (nx, ny, nz), C order, so
  that `a[i, j, k]` is cell (i, j, k). Flags are `bool`.

## The box and its limits

The box of a pipeline is the one given in `BoxConfig::limits` (Python
`limits`) or, without it, the smallest box containing the tracers and, when
given, the randoms. It is fixed once, before the reconstruction, and shared
by every later step. For a simulation snapshot, give the box of the
simulation.

Box limits, given to the search or recorded in the reconstruction, act like
a mask: a tracer outside them keeps its row in every per-tracer output but
takes no part, flagged in `TracerAssignment::inBox` (Python `in_box`). A
point on a face is inside. In a [periodic box](#periodic-boxes) the tracers
outside are wrapped into it instead. When searching displacement arrays, pass the
limits the reconstruction used: a valid displacement ending outside the
grid is an error.

## Mean particle separation and cell size

The mps sets the scale of the search: the cell size, the smoothing in mps,
the sphere of `delta2Mps` and the mean density of the density contrasts.
bitvf takes it from the reconstruction, `otswap::Result::mps`, or from the
caller (`BoxConfig::mps`); it never computes its own.

The cell side is `divergenceCellSize` (Python `divergence_cell_size`) times
the mps. Left empty, it is min(1, (20 / R)^(1/3)) mps, R the number of
realizations: 1 mps up to 20 realizations, smaller above. A search on a
mean displacement file counts as one realization, so its default is 1.
Smaller cells resolve smaller voids but hold fewer displacements each, so
the divergence is noisier. The value used is in `Result::config`.

## The grid

The grid is made of cubic cells covering the box limits of the search,
those of the reconstruction (`otswap::Result::box`) or, for displacement
arrays without limits, the tracers and the endpoints of their valid
displacements. It is padded by 0.1 mps on each side, and has the same number
of cells on the three axes, so it may overhang a box that is not a cube. In
a box that is not periodic, a cell on a face has fewer neighbours, and a
basin touching the faces is flagged; a [periodic box](#periodic-boxes) has
a grid of its own.

Each cell has 26 neighbours, the cells sharing a face, an edge or a corner
with it. A point on a face between two cells belongs to the upper one.

A grid can be reused: the `grid` argument of `findVoidsBox` takes one from
an earlier result (`Result::divergence`), from `boxGrid` (Python
`box_grid`) or from a divergence file (`bitvf::io::readDivergence`, Python
`bitvf.io.read_divergence`). The search then uses its cells and its mps,
and excludes the tracers outside it, flagged in `Result::outsideGrid`.
Several searches on one grid give catalogues on the same cells. A periodic
grid is reused only by a periodic search on the same box, and a grid that
is not periodic only by a search that is not.

## Periodic boxes

A whole simulation box with periodic boundary conditions is searched as a
periodic box: no face is a boundary, and every distance is the minimum
image. Declare it with `BoxConfig::periodic` (Python `periodic`) for the
pipeline, or with the `periodic` argument of `findVoidsBox` and `boxGrid`
(Python `find_voids_box`, `box_grid`) for displacement arrays; a periodic
otswap reconstruction (`otswap::Result::periodic`) is searched as periodic
by itself. The executable takes `periodic = true`.

- **Limits.** A periodic box needs its limits, and each side must be an
  integer multiple of the shortest, as otswap's periodic reconstruction
  requires: a cube, or for instance a box of sides L, L and 2L. Give the
  box of the simulation.
- **Grid.** The grid covers the box exactly, without padding. The shortest
  side is divided into the fewest equal cells no larger than the requested
  cell, so the cell used can be slightly smaller than
  `divergenceCellSize` times the mps; `Result::config` records the size
  used, and an axis twice as long has twice as many cells. Every step that
  stops at the faces of a box that is not periodic wraps around them: the
  displacements, which may cross a face, the flow of the watershed, the
  filling of empty cells, the smoothing, the centres, which are placed
  inside the box, and the tracer distances.
- **Tracers outside the limits** are wrapped into the box by a whole number
  of periods, as otswap does, their displacements unchanged, and counted in
  `Counts::tracersWrapped` (Python `tracers_wrapped`); none is left out, so
  `inBox` is 1 for every tracer. The report prints the count.
- **No boundary.** `edgeFlag` and `contamination` are 0 for every basin.
- **Correction of redshift-space distortions.** The neighbours of a tracer
  near a face include those beyond it, and each corrected coordinate is
  wrapped into the box; the second pass reuses the grid of the first, and
  no corrected tracer leaves it.

Searched as not periodic, the basins at the faces of a periodic simulation
are cut by the boundary and flagged; a periodic search finds them whole, so
use it whenever the simulation is periodic. The [periodic box
example](examples.md#periodic-box) runs it in real space and in redshift
space.

## Smoothing

`Config::smoothing` (Python `smoothing`) holds `sigma`, the width of the
Gaussian, and `unit`, mps (`LengthUnit::Mps`, Python `LengthUnit.MPS`, the
default) or coordinate units (`Coordinate`, Python `COORDINATE`); 1 mps, the default, is
a reasonable start, and a width of 0 turns the smoothing off. In a box, each
cell takes the mean of the cells within 3.5 widths along each axis, a cube
rather than a sphere.

`findVoidsBoxFromDivergence` (Python `find_voids_box_from_divergence`)
searches a divergence again with another width, from a grid kept with
`keepDivergence` or read from a divergence file, without the
reconstruction.

## The correction of redshift-space distortions

With `BoxConfig::rsd` (Python `rsd`), `runBox` takes the tracers as
redshift-space positions: after the first reconstruction they are moved
along the line of sight with otswap's correction, reconstructed again with
the same randoms and seed, and searched in real space on the grid of the
first pass, with its mps. [The
method](../method.md#6-correction-of-redshift-space-distortions) explains
the correction.

`bitvf::BoxRsd` (Python `bitvf.BoxRsd`) sets the axis of the line of sight,
the redshift of the box and the linear bias of the tracers, all fixed by
the simulation, and the width of the average of the displacements over
neighbouring tracers: 10 Mpc/h is a reasonable start for coordinates in
Mpc/h, to be checked in each analysis. The distance table given to the run
carries the growth rate. `zspaceVoids` (Python `zspace_voids`) also
searches the first, redshift-space, reconstruction.

Tracers the correction leaves unmoved, or moves outside the grid, keep
their rows and take no part in the second pass, flagged in
`Result::uncorrected` and `Result::outsideGrid`.

## Reading and checking the results

The catalogues of voids and overdense basins have the same columns, one row
per basin, in the order of the seed cells, whatever the number of threads.
[The method](../method.md#5-voids-and-overdense-regions) defines each one.
In Python, the columns are NumPy arrays with snake-case names, such as
`result.voids.radius`, `radius_ext`, `delta_av`, `delta_2mps`, `edge_flag`
and `contamination`; [names side by side](../naming.md) gives each C++
name.

`edgeFlag` marks the basins that touch the faces of the grid: 1 when only
the extended basin does, 2 when the core does. The flow is not known beyond
the faces, so for statistics that need whole voids keep those with
`edgeFlag` 0, or 0 and 1. In a periodic box it is always 0.

In a box that is not periodic, `delta2Mps` counts the tracers in a sphere
of radius 2 mps against the mean density times the whole sphere's volume,
with no randoms to correct for the part of the sphere outside the box, so it
is biased low for voids near the faces. `edgeFlag` does not mark every such
void: it looks at the basin's cells, not at the sphere, so a void whose
sphere crosses a face while its basin does not reach it has `edgeFlag` 0.
Where `delta2Mps` matters, keep the voids whose centre lies more than 2 mps
from every face.

With `keepDivergence`, the smoothed weight of
each cell (`weightSmoothed`, Python `weight_smoothed`) shows how much of
its smoothed divergence comes from displacements: near 0, it comes mostly
from cells that no displacement reached, and should be read with care.

## Writing the results

```{include} ../shared/guide.md
:start-after: <!-- writing-start -->
:end-before: <!-- writing-end -->
```

The [box file formats](formats.md) page lists every column and keyword.

## Reproducibility and threads

```{include} ../shared/guide.md
:start-after: <!-- reproducibility-start -->
:end-before: <!-- reproducibility-end -->
```

A box pipeline given no randoms draws them uniformly in the box, as many as
the realizations times the tracers inside it (every tracer in a periodic
box), from a seed derived from the
reconstruction's, recorded in `Result::randomSeed` (Python `random_seed`)
and in the files as `RANDSEED`.

## What it prints

```{include} ../shared/guide.md
:start-after: <!-- prints-start -->
:end-before: <!-- prints-end -->
```

At Normal verbosity a box search prints the tracers left out by the box
limits or a reused grid, when there are limits or a grid, or in a periodic
box the tracers wrapped into it, and a last line
with the number of voids and overdense basins and the time; `bitvf::Config`
lists every line.

## Errors

```{include} ../shared/guide.md
:start-after: <!-- errors-start -->
:end-before: <!-- errors-end -->
```
