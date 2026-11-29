# Lightcone examples

Three examples, in the lightcone geometry, on the same survey-like
catalogue: tracers between redshifts 0.885 and 1.10, a random catalogue with
the same footprint and redshift distribution, about eight randoms per
tracer, and the footprint as a HEALPix mask. The third reads the catalogue
in Cartesian coordinates.

```{include} ../shared/examples.md
:start-after: <!-- intro-start -->
:end-before: <!-- intro-end -->
```

## The data

```{include} ../shared/examples.md
:start-after: <!-- data-start -->
:end-before: <!-- data-end -->
```

The mask, {repo-file}`examples/data/lightcone_mask.fits.gz`, is read as it
is: otswap reads a gzip-compressed FITS file directly. The Cartesian
catalogues, {repo-file}`examples/data/lightcone_tracers_cartesian.dat` and
{repo-file}`examples/data/lightcone_randoms_cartesian.dat`, are the same
tracers and randoms converted to x, y, z in Mpc/h, the observer at the
origin, with `otswap.to_cartesian` in a flat cosmology with Ωm = 0.286 and
h = 0.7.

## Building and running

```{include} ../shared/examples.md
:start-after: <!-- building-start -->
:end-before: <!-- building-end -->
```

The catalogues give the angles in degrees. The C++ programs convert them to
radians, the unit of the C++ library; the Python scripts pass them as they
are, with `angle_unit="deg"`.

## Lightcone

Reconstructs the tracers, observed in redshift space, with otswap, without
the correction of redshift-space distortions, then finds the voids of that
reconstruction with {cpp:func}`bitvf::findVoidsLightcone`
({py:func}`bitvf.find_voids_lightcone`): two separate calls, so that the
reconstruction can be searched several times.

Reads {repo-file}`examples/data/lightcone_tracers.dat`,
{repo-file}`examples/data/lightcone_randoms.dat` and
{repo-file}`examples/data/lightcone_mask.fits.gz`.

Writes `output/voids_lightcone.dat`, `output/overdense_basins_lightcone.dat`
and `output/galaxies_lightcone.dat`; their columns and keywords are on the
[file formats](formats.md) page.

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python

```{literalinclude} ../../examples/lightcone/lightcone.py
:language: python
```
:::

:::{tab-item} C++
:sync: cpp

```{literalinclude} ../../examples/lightcone/lightcone.cpp
:language: cpp
```
:::

::::

## Full reconstruction

Runs the whole pipeline on the same tracers taken as observed in redshift
space, in one call to {cpp:func}`bitvf::runLightcone`
({py:func}`bitvf.run_lightcone`): the reconstruction, the correction of
redshift-space distortions with the bias of
{repo-file}`examples/data/lightcone_bias.dat`, a second reconstruction in
real space with resampled randoms, and the void search, also on the
redshift-space pass.

Reads the files of the previous example and
{repo-file}`examples/data/lightcone_bias.dat`.

Writes `output/voids_zspace_lightcone.dat`,
`output/divergence_zspace_lightcone.dat`, `output/voids_lightcone.dat` and
`output/divergence_lightcone.dat`, each divergence file with its twin file
of the mps(z) profile, `.mps.dat`.
{repo-file}`examples/executable/lightcone.ini` runs the same pipeline with
the `bitvf` executable and writes the same files.

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python

```{literalinclude} ../../examples/full_recons_lightcone/full_recons_lightcone.py
:language: python
```
:::

:::{tab-item} C++
:sync: cpp

```{literalinclude} ../../examples/full_recons_lightcone/full_recons_lightcone.cpp
:language: cpp
```
:::

::::

## Cartesian lightcone

Runs five searches on the catalogue given in Cartesian coordinates, with a
cut in comoving distance from 2200 to 2450 Mpc/h:

1. the pipeline, {cpp:func}`bitvf::runLightconeFromCartesian`
   ({py:func}`bitvf.run_lightcone_from_cartesian`), with a distance table
   and the correction of redshift-space distortions, also searching the
   redshift-space pass; the reconstructions are kept;
2. a search of the first run's redshift-space reconstruction, kept in
   memory, with {cpp:func}`bitvf::findVoidsLightconeFromCartesian`
   ({py:func}`bitvf.find_voids_lightcone_from_cartesian`) on an otswap
   result: with the same configuration it writes the files of the
   redshift-space pass, byte for byte;
3. the same pipeline without a distance table and without the correction:
   no cosmology is assumed, and the redshift columns of the files are NaN;
   the reconstruction is kept;
4. a search of the mean displacements of the third run, written to a file
   by otswap and read back, as when they come from another run, with the
   same function on the otswap result read;
5. a search of the same displacements given as arrays, with the same
   function: the voids of the fourth search, in files without `SEED`, since
   arrays carry no seed.

The mps is measured in 30 bins of comoving distance.

Reads {repo-file}`examples/data/lightcone_tracers_cartesian.dat`,
{repo-file}`examples/data/lightcone_randoms_cartesian.dat`,
{repo-file}`examples/data/lightcone_mask.fits.gz` and
{repo-file}`examples/data/lightcone_bias.dat`.

Writes, for each run, `output/voids_<name>.dat` and
`output/divergence_<name>.dat`, each divergence file with its twin
`.mps.dat` of the mps(d) profile, with `<name>` `lightcone_cartesian`
(and `voids_zspace_`, `divergence_zspace_` for its redshift-space pass),
`lightcone_cartesian_from_result`, `lightcone_cartesian_no_table`,
`lightcone_cartesian_displacements` and `lightcone_cartesian_arrays`; and
the mean displacement file of the third run,
`output/displacement_lightcone_cartesian_no_table.dat`, with its twin
`.mps.dat`. {repo-file}`examples/executable/lightcone_cartesian.ini`,
`lightcone_cartesian_no_table.ini` and
`lightcone_cartesian_displacements.ini` run the first, third and fourth
searches with the `bitvf` executable and write the same voids and divergence
files; the second writes those of the first run's redshift-space pass. The
executable takes no arrays, so the fifth has no counterpart there.

::::{tab-set}
:sync-group: lang

:::{tab-item} Python
:sync: python

```{literalinclude} ../../examples/lightcone_cartesian/lightcone_cartesian.py
:language: python
```
:::

:::{tab-item} C++
:sync: cpp

```{literalinclude} ../../examples/lightcone_cartesian/lightcone_cartesian.cpp
:language: cpp
```
:::

::::
