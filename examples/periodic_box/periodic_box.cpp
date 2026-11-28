// SPDX-License-Identifier: GPL-2.0-or-later
// Copyright (C) 2026 by Simone Sartori, simone.sartori@inaf.it

// ===========================================================================
// Example code: how to find voids in a periodic box, in real space and in
// redshift space
// ===========================================================================

/*
  This example explains how to find the voids of a cube with periodic
  boundary conditions, such as a simulation box, with the runBox
  pipeline. The box is given by its limits and declared periodic: every
  distance is then the minimum image, so no face is a boundary. The
  optimal transport matches a tracer near a face to a random near the
  opposite one as anywhere else, the divergence grid covers the box
  exactly and its cells, the watershed, the smoothing and the void
  centres wrap around the faces. No void is flagged as touching a face,
  and no tracer is left out: those outside the limits are wrapped into
  the box and counted.

  The halos are at redshift 0, with the line of sight along the z axis,
  and are given in real space and in redshift space. Two runs:

  1. the halos in real space, whose voids need no correction;
  2. the halos in redshift space, with the correction of redshift-space
     distortions: the pipeline reconstructs them, moves each halo along
     the line of sight to its real-space position, reconstructs the
     corrected halos again and finds their voids, as in the
     full_recons_box example, but in the periodic box. The voids of the
     redshift-space pass are found too.

  Usage: periodic_box [data_dir]. The catalogue is read from data_dir, by
  default the examples' data folder; the output is written to the folder
  output/ next to this file, created if missing.
*/

#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include "bitvf/BitVF.h"
#include "bitvf/io.h"


// ==========================================================================


int main (int argc, char** argv)
{
  try {

    // -------------------------------------------------------------
    // ------------ Locate the input and output folders ------------
    // -------------------------------------------------------------

    // BITVF_EXAMPLES_DATA and BITVF_EXAMPLE_OUTPUT are set by this
    // example's CMakeLists.txt to the data folder and to output/ next to
    // this file. A first command-line argument replaces the data folder
    const std::string data = (argc > 1) ? argv[1] : BITVF_EXAMPLES_DATA;
    const std::string output = BITVF_EXAMPLE_OUTPUT;
    std::filesystem::create_directories(output);


    // ---------------------------------------------------
    // ------------ Read the tracer catalogues ------------
    // ---------------------------------------------------

    // Halos of a simulation at redshift 0 in a cube of side 1000 Mpc/h,
    // [0, 1000] on each axis, comoving coordinates in Mpc/h. The file holds
    // x, y and z in real space, then z in redshift space, with the line of
    // sight along the z axis, wrapped into the box: the real-space
    // positions are the first three columns, the redshift-space ones x, y
    // and the fourth column
    const std::vector<double> real = otswap::io::read(data + "/periodic_halos.dat", {"0", "1", "2"}).values;
    const std::vector<double> redshift = otswap::io::read(data + "/periodic_halos.dat", {"0", "1", "3"}).values;

    std::cout << "Tracers: " << real.size() / 3 << std::endl;


    // --------------------------------------------------
    // ------------ Configure the pipeline --------------
    // --------------------------------------------------

    // The reconstruction: 8 realizations, a convergence threshold of 1e-2
    // and a fixed seed, so that the run can be repeated. No randoms are
    // given, so bitvf draws 8 per halo, uniformly in the box. The grid
    // cell of the neighbour search, in units of the mean particle
    // separation, affects the speed only; in a periodic box the cells
    // divide the shortest side a whole number of times, so the cell used
    // can be smaller
    bitvf::BoxConfig config;
    config.ot.nRealizations = 8;
    config.ot.convergence = 1.e-2;
    config.ot.seed = 12345;
    config.ot.cellSize = 3.;
    config.ot.log = &std::cout;

    // The box is periodic: the limits are required, each side an integer
    // multiple of the shortest, and the mean particle separation follows
    // from their volume and the halos inside it. The limits are closed: a
    // halo on an upper face stays there, and one outside the limits would
    // be wrapped into the box and counted in Counts::tracersWrapped
    config.limits = otswap::BoxLimits{{0., 0., 0.}, {1000., 1000., 1000.}};
    config.periodic = true;

    // The void search: the default smoothing of 1 mps and the default cell
    // size. The divergence grid is kept, so that it can be written
    config.voids.keepDivergence = true;
    config.voids.verbosity = otswap::Verbosity::Detailed;
    config.voids.log = &std::cout;


    // --------------------------------------------------
    // ------------ Run in real space ---------------------
    // --------------------------------------------------

    // One reconstruction and one search: no correction is needed
    const bitvf::BitVFResult realRun = bitvf::runBox(real, {}, config);

    std::cout << "Voids in real space: " << realRun.voids.voids.nBasins << ", tracers wrapped: "
              << realRun.voids.counts.tracersWrapped << std::endl;

    // The voids and the divergence grid. The grid file records that the
    // box is periodic
    using bitvf::io::Product;
    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "periodic_box_real_space.dat", false),
                          realRun.voids);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output, "periodic_box_real_space.dat",
                                                   false), realRun.voids);

    std::cout << "Written: output/voids_periodic_box_real_space.dat, "
                 "output/divergence_periodic_box_real_space.dat" << std::endl;


    // ------------------------------------------------------------------
    // ------------ Run in redshift space with the correction -----------
    // ------------------------------------------------------------------

    // The correction needs only the linear growth rate f at the box's
    // redshift. The table computes it from Omega_m, h, w0 and wa of a flat
    // cosmology; here Omega_m comes from the physical densities of baryons
    // and cold dark matter, omega_b = 0.02244 and omega_c = 0.1206, and
    // h = 0.67
    const double h = 0.67;
    const double omegaM = (0.02244 + 0.1206) / (h * h);
    const otswap::DistanceTable distances(omegaM, h, -1., 0.);

    // The line of sight (axis 0, 1 or 2 for x, y or z), the box's redshift,
    // at which the growth rate is read from the table, and the halos'
    // linear bias. sigma is the width of the Gaussian average of the
    // displacements around each halo, in Mpc/h: 10 Mpc/h is a reasonable
    // starting value, but the best value depends on the sample and should
    // be checked in each analysis. In a periodic box the neighbours of a
    // halo near a face include those beyond it, and each corrected
    // coordinate is wrapped into the box. zspaceVoids also searches the
    // redshift-space pass
    bitvf::BoxRsd rsd;
    rsd.axis = 2;
    rsd.redshift = 0.;
    rsd.bias = 1.14;
    rsd.sigma = 10.;
    rsd.correction.log = &std::cout;
    rsd.zspaceVoids = true;
    config.rsd = rsd;

    const bitvf::BitVFResult run = bitvf::runBox(redshift, {}, distances, config);

    const bitvf::Result& corrected = run.voids;
    const bitvf::Result& zspace = *run.zspaceVoids;

    std::cout << "Halos left out of the second pass: " << corrected.counts.tracersUncorrected
              << " uncorrected, " << corrected.counts.tracersOutsideGrid << " moved outside the grid" << std::endl;
    std::cout << "Voids in redshift space: " << zspace.voids.nBasins << std::endl;
    std::cout << "Voids after the correction: " << corrected.voids.nBasins << std::endl;

    // The redshift-space files have zspace_ in their names:
    // voids_zspace_periodic_box_rsd.dat and divergence_zspace_periodic_box_rsd.dat, then
    // voids_periodic_box_rsd.dat and divergence_periodic_box_rsd.dat
    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "periodic_box_rsd.dat", true), zspace);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output, "periodic_box_rsd.dat", true),
                               zspace);
    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "periodic_box_rsd.dat", false), corrected);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output, "periodic_box_rsd.dat", false),
                               corrected);

    std::cout << "Written: output/voids_zspace_periodic_box_rsd.dat, "
                 "output/divergence_zspace_periodic_box_rsd.dat, output/voids_periodic_box_rsd.dat, "
                 "output/divergence_periodic_box_rsd.dat" << std::endl;

  }

  catch (const otswap::Error& e) { std::cerr << e.what() << std::endl; return 1; }
  catch (const bitvf::Error& e) { std::cerr << e.what() << std::endl; return 1; }

  return 0;
}
