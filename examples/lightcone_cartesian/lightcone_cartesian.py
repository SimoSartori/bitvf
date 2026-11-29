# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by Simone Sartori, simone.sartori@inaf.it

# ============================================================================
# Example code: how to find voids in a lightcone given in Cartesian
# coordinates
# ============================================================================

"""This example explains how to find voids in a survey catalogue given in
comoving Cartesian coordinates, with the observer at the origin, instead of
right ascension, declination and redshift. Its tracers and randoms are those
of the lightcone and full_recons_lightcone examples, converted to Cartesian
coordinates with the same cosmology by otswap.to_cartesian, and it runs five
searches on them:

1. the whole pipeline with the correction of redshift-space distortions,
   which needs a distance table: the growth rate f and the bias b(z) are
   taken at the redshift of each tracer, which the table gives from its
   distance;
2. a search of that pipeline's redshift-space reconstruction, kept in memory,
   which can be searched again with other parameters;
3. the pipeline without a distance table, which needs no cosmology when no
   correction is made;
4. a search of the mean displacements of the third, written to a file and
   read back, as when they were made in another run;
5. a search of the same displacements given as arrays, as when they were
   computed elsewhere.

Without redshifts the mean particle separation (mps) is a function of the
comoving distance from the origin, measured in uniform bins in distance. The
mask and the optional distance cut act on the angles and the distance of each
object, found by otswap.point_to_sky; the cut replaces the redshift cut of the
sky functions.

Usage: python lightcone_cartesian.py [data_dir]. The catalogues are read from
data_dir, by default the examples' data folder; the output is written to the
folder output/ next to this file, created if missing.
"""

import sys
from pathlib import Path

import numpy as np
import otswap

import bitvf


def main():

    # -------------------------------------------------------------
    # ------------ Locate the input and output folders ------------
    # -------------------------------------------------------------

    # The data folder is the examples' one, next to this example's folder,
    # unless a first command-line argument replaces it
    here = Path(__file__).resolve().parent
    data = Path(sys.argv[1]) if len(sys.argv) > 1 else here.parent / "data"
    output = here / "output"
    output.mkdir(parents=True, exist_ok=True)

    # ---------------------------------------------------------------
    # ------------ Read the tracer and random catalogues ------------
    # ---------------------------------------------------------------

    # x, y and z for each object, in Mpc/h, the observer at the origin; shape
    # (N, 3)
    tracers = otswap.io.read(data / "lightcone_tracers_cartesian.dat", [0, 1, 2]).values
    randoms = otswap.io.read(data / "lightcone_randoms_cartesian.dat", [0, 1, 2]).values

    print(f"Tracers read: {len(tracers)}")
    print(f"Randoms read: {len(randoms)}")

    # ---------------------------------------
    # ------------ Read the mask ------------
    # ---------------------------------------

    # A HEALPix map from a FITS file, here gzip-compressed: a pixel is
    # observed when its value is greater than 0
    mask = otswap.Mask(str(data / "lightcone_mask.fits.gz"))

    print(f"Mask: NSIDE {mask.nside}, {mask.sky_area_deg2:g} deg^2")

    # --------------------------------------------------
    # ------------ Configure the pipeline --------------
    # --------------------------------------------------

    # The reconstruction, for every pass: 8 realizations, a convergence
    # threshold of 1e-2 and a fixed seed; displacements that cross an
    # unobserved pixel of the mask are rejected
    ot_config = otswap.Config(n_realizations=8, convergence=1e-2, seed=12345, reject_crossings=True,
                              max_unobserved_pixels_crossed=0)

    # The tracers and randoms whose comoving distance from the origin lies
    # outside this closed range, in coordinate units, are left out: the
    # randoms are removed, and the tracers keep their row, flagged. The
    # catalogue spans 2125 to 2500 Mpc/h. None cuts nothing
    cut = (2200.0, 2450.0)

    # The void search, on every pass: the default smoothing of 1 mps and the
    # default cell size. The divergence grid is kept, so that it can be
    # written
    voids = bitvf.Config(keep_divergence=True, verbosity="detailed")

    # ------------------------------------------------------------------
    # ------------ Run the pipeline with the correction ----------------
    # ------------------------------------------------------------------

    # The distance table gives the linear growth rate f(z) of the correction
    # and the redshift of each tracer, from Omega_m, h, w0 and wa of a flat
    # cosmology. Its distances are in Mpc/h, so the coordinates must be in
    # Mpc/h too: the coordinates are in the unit of the table. It must cover
    # the corrected distances too, which can fall slightly outside the
    # catalogue's range: the default range, z = 0 to 10, leaves room for that
    distances = otswap.DistanceTable.flat(0.286, 0.7, w0=-1.0, wa=0.0)

    # The correction: the tracers' linear bias as nodes in redshift, and
    # sigma, the width of the Gaussian average of the displacements around
    # each tracer, in Mpc/h: 10 Mpc/h is a reasonable starting value, but the
    # best value depends on the sample and should be checked in each analysis.
    # RESAMPLE, the default, gives the randoms of the second reconstruction
    # the distance distribution of the corrected tracers. zspace_voids also
    # searches the redshift-space pass, and keep_reconstructions keeps the
    # otswap results, one of which the next step searches again
    rsd = bitvf.LightconeRsd(bias=otswap.io.read_bias_table(data / "lightcone_bias.dat"), sigma=10.0,
                             second_pass_randoms=bitvf.SecondPassRandoms.RESAMPLE, zspace_voids=True)

    # The mps is measured in 30 bins of the comoving distance; each needs
    # enough tracers, so use fewer bins for a small sample. The cut in
    # redshift of LightconeConfig stays as it is, which cuts nothing: the run
    # takes a cut in distance instead
    config = bitvf.LightconeConfig(ot=ot_config, n_bins=30, rsd=rsd, voids=voids, keep_reconstructions=True)

    # The distance table and the cut in distance
    corrected = bitvf.run_lightcone_from_cartesian(tracers, randoms, mask=mask, distances=distances,
                                                   angle_unit="deg", config=config, distance_cut=cut)

    real, zspace = corrected.voids, corrected.zspace_voids

    print(f"Tracers outside the distance cut: {real.counts.tracers_outside_distance_cut}")
    print(f"Tracers left out of the second pass: {real.counts.tracers_uncorrected} uncorrected, "
          f"{real.counts.tracers_outside_grid} moved outside the grid")
    print(f"Voids in redshift space: {zspace.voids.n_basins}")
    print(f"Voids in real space: {real.voids.n_basins}")

    # The voids and the divergence grid of each pass, with the mps(d) profile
    # of the grid in a twin file (.mps.dat). The redshift-space files have
    # zspace_ in their names. The writers are the C++ library's, so the files
    # are the C++ example's, byte for byte
    product = bitvf.io.Product
    name = "lightcone_cartesian.dat"
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, name, zspace=True), zspace)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, name, zspace=True), zspace)
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, name, zspace=False), real)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, name, zspace=False), real)

    print("Written: output/voids_zspace_lightcone_cartesian.dat, "
          "output/divergence_zspace_lightcone_cartesian.dat, output/voids_lightcone_cartesian.dat, "
          "output/divergence_lightcone_cartesian.dat")

    # --------------------------------------------------------------
    # ------------ Search a reconstruction kept in memory ----------
    # --------------------------------------------------------------

    # find_voids_lightcone_from_cartesian also takes an otswap result, which
    # gives the tracers, their displacements in each realization, the mps(d)
    # profile and the distance cut; the randoms and the mask are given again,
    # because the grid is built on them. The first reconstruction of the run
    # above, in redshift space, searched with the same configuration, gives
    # the voids of that run's redshift-space pass, byte for byte; change the
    # configuration to search it again with other parameters, without
    # reconstructing
    from_result = bitvf.find_voids_lightcone_from_cartesian(corrected.zspace_reconstruction, randoms, mask=mask,
                                                            angle_unit="deg", config=voids)

    print(f"Voids of the kept redshift-space reconstruction: {from_result.voids.n_basins}")

    name = "lightcone_cartesian_from_result.dat"
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, name, zspace=False), from_result)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, name, zspace=False), from_result)

    print("Written: output/voids_lightcone_cartesian_from_result.dat, "
          "output/divergence_lightcone_cartesian_from_result.dat")

    # ---------------------------------------------------------------
    # ------------ Run the pipeline without a distance table --------
    # ---------------------------------------------------------------

    # Without a correction no cosmology is needed: no distance table. The
    # searches are the same, but the redshift columns of the outputs are NaN
    # and the files hold no distance table. keep_reconstructions keeps the
    # otswap result, whose displacements the next step uses
    plain = bitvf.LightconeConfig(ot=ot_config, n_bins=30, voids=voids, keep_reconstructions=True)

    without_table = bitvf.run_lightcone_from_cartesian(tracers, randoms, mask=mask, angle_unit="deg",
                                                       config=plain, distance_cut=cut)

    print(f"Voids without a distance table: {without_table.voids.voids.n_basins}")

    name = "lightcone_cartesian_no_table.dat"
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, name, zspace=False), without_table.voids)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, name, zspace=False),
                              without_table.voids)

    print("Written: output/voids_lightcone_cartesian_no_table.dat, "
          "output/divergence_lightcone_cartesian_no_table.dat")

    # ----------------------------------------------------------------
    # ------------ Search a reconstruction read from a file ----------
    # ----------------------------------------------------------------

    # otswap writes the mean displacement of each tracer over the realizations
    # of the previous step, with its tracers, its mps profile, its distance
    # cut and its seed, and reads it back, as when the reconstruction was
    # made in another run. The file is the input of the executable's search
    # (displacement_file)
    displacement_file = output / "displacement_lightcone_cartesian_no_table.dat"
    otswap.io.write_displacement_mean(displacement_file, without_table.reconstruction)
    given = otswap.io.read_displacement_mean(displacement_file, angle_unit="deg")

    print("Written: output/displacement_lightcone_cartesian_no_table.dat")

    # The result read back holds one realization, the mean.
    # n_realizations_mean, a record written in the files, is the number of
    # realizations the mean was taken over
    search = bitvf.Config(keep_divergence=True, n_realizations_mean=given.n_realizations_mean,
                          verbosity="detailed")

    from_file = bitvf.find_voids_lightcone_from_cartesian(given, randoms, mask=mask, angle_unit="deg",
                                                          config=search)

    print(f"Voids from the file: {from_file.voids.n_basins}")

    name = "lightcone_cartesian_displacements.dat"
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, name, zspace=False), from_file)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, name, zspace=False), from_file)

    print("Written: output/voids_lightcone_cartesian_displacements.dat, "
          "output/divergence_lightcone_cartesian_displacements.dat")

    # --------------------------------------------------------------
    # ------------ Search displacements given as arrays ------------
    # --------------------------------------------------------------

    # find_voids_lightcone_from_cartesian also takes the displacements as
    # arrays, from any source; here, those of the file: one realization, shape
    # (1, N, 3). valid flags the tracers with a displacement; those without
    # one, left out by the mask or the cut, are not read. The mps profile and
    # the cut are given explicitly: the file's profile, and the cut the
    # reconstruction used. The voids are those of the previous step; arrays
    # carry no seed, so the files hold no SEED
    from_arrays = bitvf.find_voids_lightcone_from_cartesian(
        given.tracers, given.mean_displacement[np.newaxis], randoms, given.valid, mask=mask,
        mps_profile=given.mps_profile, angle_unit="deg", config=search, distance_cut=cut)

    print(f"Voids from the arrays: {from_arrays.voids.n_basins}")

    name = "lightcone_cartesian_arrays.dat"
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, name, zspace=False), from_arrays)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, name, zspace=False), from_arrays)

    print("Written: output/voids_lightcone_cartesian_arrays.dat, "
          "output/divergence_lightcone_cartesian_arrays.dat")

if __name__ == "__main__":
    main()
