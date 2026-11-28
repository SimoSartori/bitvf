# SPDX-License-Identifier: GPL-2.0-or-later
# Copyright (C) 2026 by Simone Sartori, simone.sartori@inaf.it

# ===========================================================================
# Example code: how to find voids in a periodic box, in real space and in
# redshift space
# ===========================================================================

"""This example explains how to find the voids of a cube with periodic
boundary conditions, such as a simulation box, with the run_box pipeline. The
box is given by its limits and declared periodic: every distance is then the
minimum image, so no face is a boundary. The optimal transport matches a
tracer near a face to a random near the opposite one as anywhere else, the
divergence grid covers the box exactly and its cells, the watershed, the
smoothing and the void centres wrap around the faces. No void is flagged as
touching a face, and no tracer is left out: those outside the limits are
wrapped into the box and counted.

The halos are at redshift 0, with the line of sight along the z axis, and are
given in real space and in redshift space. Two runs:

1. the halos in real space, whose voids need no correction;
2. the halos in redshift space, with the correction of redshift-space
   distortions: the pipeline reconstructs them, moves each halo along the line
   of sight to its real-space position, reconstructs the corrected halos
   again and finds their voids, as in the full_recons_box example, but in the
   periodic box. The voids of the redshift-space pass are found too.

Usage: python periodic_box.py [data_dir]. The catalogue is read from
data_dir, by default the examples' data folder; the output is written to the
folder output/ next to this file, created if missing.
"""

import sys
from pathlib import Path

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

    # ---------------------------------------------------
    # ------------ Read the tracer catalogues ------------
    # ---------------------------------------------------

    # Halos of a simulation at redshift 0 in a cube of side 1000 Mpc/h,
    # [0, 1000] on each axis, comoving coordinates in Mpc/h. The file holds
    # x, y and z in real space, then z in redshift space, with the line of
    # sight along the z axis, wrapped into the box: the real-space positions
    # are the first three columns, the redshift-space ones x, y and the
    # fourth column
    real = otswap.io.read(data / "periodic_halos.dat", [0, 1, 2]).values
    redshift = otswap.io.read(data / "periodic_halos.dat", [0, 1, 3]).values

    print(f"Tracers: {len(real)}")

    # --------------------------------------------------
    # ------------ Configure the pipeline --------------
    # --------------------------------------------------

    # The reconstruction: 8 realizations, a convergence threshold of 1e-2 and
    # a fixed seed, so that the run can be repeated. No randoms are given, so
    # bitvf draws 8 per halo, uniformly in the box. The grid cell of the
    # neighbour search, in units of the mean particle separation, affects the
    # speed only; in a periodic box the cells divide the shortest side a whole
    # number of times, so the cell used can be smaller
    ot_config = otswap.Config(n_realizations=8, convergence=1e-2, seed=12345, cell_size=3.0)

    # The box is periodic: the limits are required, each side an integer
    # multiple of the shortest, and the mean particle separation follows from
    # their volume and the number of halos. The limits are closed: a halo on
    # an upper face stays there, and one outside the limits would be wrapped
    # into the box and counted in Counts.tracers_wrapped
    box = ((0.0, 0.0, 0.0), (1000.0, 1000.0, 1000.0))

    # The void search: the default smoothing of 1 mps and the default cell
    # size. The divergence grid is kept, so that it can be written
    voids = bitvf.Config(keep_divergence=True, verbosity="detailed")

    config = bitvf.BoxConfig(ot=ot_config, limits=box, periodic=True, voids=voids)

    # --------------------------------------------------
    # ------------ Run in real space ---------------------
    # --------------------------------------------------

    # One reconstruction and one search: no correction is needed
    real_run = bitvf.run_box(real, config=config)

    print(f"Voids in real space: {real_run.voids.voids.n_basins}, tracers wrapped: "
          f"{real_run.voids.counts.tracers_wrapped}")

    # The voids and the divergence grid. The grid file records that the box is
    # periodic. The writers are the C++ library's, so the files are the C++
    # example's, byte for byte
    product = bitvf.io.Product
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, "periodic_box_real_space.dat", zspace=False),
                         real_run.voids)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, "periodic_box_real_space.dat",
                                                 zspace=False), real_run.voids)

    print("Written: output/voids_periodic_box_real_space.dat, output/divergence_periodic_box_real_space.dat")

    # ------------------------------------------------------------------
    # ------------ Run in redshift space with the correction -----------
    # ------------------------------------------------------------------

    # The correction needs only the linear growth rate f at the box's
    # redshift. The table computes it from Omega_m, h, w0 and wa of a flat
    # cosmology; here Omega_m comes from the physical densities of baryons
    # and cold dark matter, omega_b = 0.02244 and omega_c = 0.1206, and
    # h = 0.67
    h = 0.67
    omega_m = (0.02244 + 0.1206) / (h * h)
    distances = otswap.DistanceTable.flat(omega_m, h, w0=-1.0, wa=0.0)

    # The line of sight (axis 0, 1 or 2 for x, y or z), the box's redshift, at
    # which the growth rate is read from the table, and the halos' linear
    # bias. sigma is the width of the Gaussian average of the displacements
    # around each halo, in Mpc/h: 10 Mpc/h is a reasonable starting value, but
    # the best value depends on the sample and should be checked in each
    # analysis. In a periodic box the neighbours of a halo near a face include
    # those beyond it, and each corrected coordinate is wrapped into the box.
    # zspace_voids also searches the redshift-space pass
    config.rsd = bitvf.BoxRsd(axis=2, redshift=0.0, bias=1.14, sigma=10.0, zspace_voids=True)

    run = bitvf.run_box(redshift, config=config, distances=distances)

    corrected, zspace = run.voids, run.zspace_voids

    print(f"Halos left out of the second pass: {corrected.counts.tracers_uncorrected} uncorrected, "
          f"{corrected.counts.tracers_outside_grid} moved outside the grid")
    print(f"Voids in redshift space: {zspace.voids.n_basins}")
    print(f"Voids after the correction: {corrected.voids.n_basins}")

    # The redshift-space files have zspace_ in their names:
    # voids_zspace_periodic_box_rsd.dat and divergence_zspace_periodic_box_rsd.dat, then
    # voids_periodic_box_rsd.dat and divergence_periodic_box_rsd.dat
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, "periodic_box_rsd.dat", zspace=True), zspace)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, "periodic_box_rsd.dat", zspace=True),
                              zspace)
    bitvf.io.write_voids(bitvf.io.file_name(product.VOIDS, output, "periodic_box_rsd.dat", zspace=False),
                         corrected)
    bitvf.io.write_divergence(bitvf.io.file_name(product.DIVERGENCE, output, "periodic_box_rsd.dat", zspace=False),
                              corrected)

    print("Written: output/voids_zspace_periodic_box_rsd.dat, output/divergence_zspace_periodic_box_rsd.dat, "
          "output/voids_periodic_box_rsd.dat, output/divergence_periodic_box_rsd.dat")


if __name__ == "__main__":
    main()
