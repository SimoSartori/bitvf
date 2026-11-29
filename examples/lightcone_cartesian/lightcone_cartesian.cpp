// SPDX-License-Identifier: GPL-2.0-or-later
// Copyright (C) 2026 by Simone Sartori, simone.sartori@inaf.it

// ============================================================================
// Example code: how to find voids in a lightcone given in Cartesian
// coordinates
// ============================================================================

/*
  This example explains how to find voids in a survey catalogue given in
  comoving Cartesian coordinates, with the observer at the origin, instead
  of right ascension, declination and redshift. Its tracers and randoms
  are those of the lightcone and full_recons_lightcone examples,
  converted to Cartesian coordinates with the same cosmology by
  otswap::toCartesian, and it runs five searches on them:

  1. the whole pipeline with the correction of redshift-space
     distortions, which needs a distance table: the growth rate f and the
     bias b(z) are taken at the redshift of each tracer, which the table
     gives from its distance;
  2. a search of that pipeline's redshift-space reconstruction, kept in
     memory, which can be searched again with other parameters;
  3. the pipeline without a distance table, which needs no cosmology
     when no correction is made;
  4. a search of the mean displacements of the third, written to a file
     and read back, as when they were made in another run;
  5. a search of the same displacements given as arrays, as when they
     were computed elsewhere.

  Without redshifts the mean particle separation (mps) is a function of
  the comoving distance from the origin, measured in uniform bins in
  distance. The mask and the optional distance cut act on the angles and
  the distance of each object, found by otswap::pointToSky; the cut
  replaces the redshift cut of the sky functions.

  Usage: lightcone_cartesian [data_dir]. The catalogues are read from
  data_dir, by default the examples' data folder; the output is written
  to the folder output/ next to this file, created if missing.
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


    // ---------------------------------------------------------------
    // ------------ Read the tracer and random catalogues ------------
    // ---------------------------------------------------------------

    // x, y and z for each object, in Mpc/h, the observer at the origin
    const std::vector<double> tracers = otswap::io::read(data + "/lightcone_tracers_cartesian.dat",
                                                         {"0", "1", "2"}).values;
    const std::vector<double> randoms = otswap::io::read(data + "/lightcone_randoms_cartesian.dat",
                                                         {"0", "1", "2"}).values;

    std::cout << "Tracers read: " << tracers.size() / 3 << std::endl;
    std::cout << "Randoms read: " << randoms.size() / 3 << std::endl;


    // ---------------------------------------
    // ------------ Read the mask ------------
    // ---------------------------------------

    // A HEALPix map from a FITS file, here gzip-compressed: a pixel is
    // observed when its value is greater than 0
    const otswap::Mask mask(data + "/lightcone_mask.fits.gz");

    std::cout << "Mask: NSIDE " << mask.nside() << ", " << mask.skyAreaDeg2() << " deg^2" << std::endl;


    // --------------------------------------------------
    // ------------ Configure the pipeline --------------
    // --------------------------------------------------

    // The reconstruction, for every pass: 8 realizations, a convergence
    // threshold of 1e-2 and a fixed seed; displacements that cross an
    // unobserved pixel of the mask are rejected
    bitvf::LightconeConfig config;
    config.ot.nRealizations = 8;
    config.ot.convergence = 1.e-2;
    config.ot.seed = 12345;
    config.ot.rejectCrossings = true;
    config.ot.maxUnobservedPixelsCrossed = 0;
    config.ot.log = &std::cout;

    // The mps is measured in 30 bins of the comoving distance; each needs
    // enough tracers, so use fewer bins for a small sample. The cut in
    // redshift of LightconeConfig stays as it is, which cuts nothing: the
    // run takes a cut in distance instead, below
    config.nBins = 30;

    // The tracers and randoms whose comoving distance from the origin lies
    // outside this closed range, in coordinate units, are left out: the
    // randoms are removed, and the tracers keep their row, flagged. The
    // catalogue spans 2125 to 2500 Mpc/h. The default, {}, cuts nothing
    otswap::DistanceCut cut;
    cut.min = 2200.;
    cut.max = 2450.;

    // The void search, on every pass: the default smoothing of 1 mps and
    // the default cell size. The divergence grid is kept, so that it can
    // be written
    config.voids.keepDivergence = true;
    config.voids.verbosity = otswap::Verbosity::Detailed;
    config.voids.log = &std::cout;


    // ------------------------------------------------------------------
    // ------------ Run the pipeline with the correction ----------------
    // ------------------------------------------------------------------

    // The distance table gives the linear growth rate f(z) of the
    // correction and the redshift of each tracer, from Omega_m, h, w0 and
    // wa of a flat cosmology. Its distances are in Mpc/h, so the
    // coordinates must be in Mpc/h too: the coordinates are in the unit of
    // the table. It must cover the corrected distances too, which can fall
    // slightly outside the catalogue's range: the default range, z = 0 to
    // 10, leaves room for that
    const otswap::DistanceTable distances(0.286, 0.7, -1., 0.);

    // The correction: the tracers' linear bias as nodes in redshift, and
    // sigma, the width of the Gaussian average of the displacements around
    // each tracer, in Mpc/h: 10 Mpc/h is a reasonable starting value, but
    // the best value depends on the sample and should be checked in each
    // analysis. Resample, the default, gives the randoms of the second
    // reconstruction the distance distribution of the corrected tracers.
    // zspaceVoids also searches the redshift-space pass, and
    // keepReconstructions keeps the otswap results, one of which the next
    // step searches again
    bitvf::LightconeRsd rsd;
    rsd.bias = otswap::io::readBiasTable(data + "/lightcone_bias.dat");
    rsd.sigma = 10.;
    rsd.correction.log = &std::cout;
    rsd.secondPassRandoms = bitvf::SecondPassRandoms::Resample;
    rsd.zspaceVoids = true;
    config.rsd = rsd;
    config.keepReconstructions = true;

    // The distance table, by pointer, and the cut in distance
    const bitvf::BitVFResult corrected =
      bitvf::runLightconeFromCartesian(tracers, randoms, mask, config, {}, &distances, cut);

    const bitvf::Result& real = corrected.voids;
    const bitvf::Result& zspace = *corrected.zspaceVoids;

    std::cout << "Tracers outside the distance cut: " << real.counts.tracersOutsideDistanceCut << std::endl;
    std::cout << "Tracers left out of the second pass: " << real.counts.tracersUncorrected << " uncorrected, "
              << real.counts.tracersOutsideGrid << " moved outside the grid" << std::endl;
    std::cout << "Voids in redshift space: " << zspace.voids.nBasins << std::endl;
    std::cout << "Voids in real space: " << real.voids.nBasins << std::endl;

    // The voids and the divergence grid of each pass, with the mps(d)
    // profile of the grid in a twin file (.mps.dat). The redshift-space
    // files have zspace_ in their names
    using bitvf::io::Product;
    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "lightcone_cartesian.dat", true), zspace);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output, "lightcone_cartesian.dat", true),
                               zspace);
    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "lightcone_cartesian.dat", false), real);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output, "lightcone_cartesian.dat", false),
                               real);

    std::cout << "Written: output/voids_zspace_lightcone_cartesian.dat, "
                 "output/divergence_zspace_lightcone_cartesian.dat, output/voids_lightcone_cartesian.dat, "
                 "output/divergence_lightcone_cartesian.dat" << std::endl;


    // --------------------------------------------------------------
    // ------------ Search a reconstruction kept in memory ----------
    // --------------------------------------------------------------

    // findVoidsLightconeFromCartesian also takes an otswap result, which
    // gives the tracers, their displacements in each realization, the
    // mps(d) profile and the distance cut; the randoms and the mask are
    // given again, because the grid is built on them. The first
    // reconstruction of the run above, in redshift space, searched with the
    // same configuration, gives the voids of that run's redshift-space pass,
    // byte for byte; change the configuration to search it again with other
    // parameters, without reconstructing
    const bitvf::Result fromResult =
      bitvf::findVoidsLightconeFromCartesian(*corrected.zspaceReconstruction, randoms, mask, config.voids);

    std::cout << "Voids of the kept redshift-space reconstruction: " << fromResult.voids.nBasins << std::endl;

    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "lightcone_cartesian_from_result.dat", false),
                          fromResult);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output,
                                                   "lightcone_cartesian_from_result.dat", false),
                               fromResult);

    std::cout << "Written: output/voids_lightcone_cartesian_from_result.dat, "
                 "output/divergence_lightcone_cartesian_from_result.dat" << std::endl;


    // ---------------------------------------------------------------
    // ------------ Run the pipeline without a distance table --------
    // ---------------------------------------------------------------

    // Without a correction no cosmology is needed: the table is null. The
    // searches are the same, but the redshift columns of the outputs are
    // NaN and the files hold no distance table. keepReconstructions keeps
    // the otswap result, whose displacements the next step uses
    bitvf::LightconeConfig plain = config;
    plain.rsd.reset();
    plain.keepReconstructions = true;

    const bitvf::BitVFResult withoutTable =
      bitvf::runLightconeFromCartesian(tracers, randoms, mask, plain, {}, nullptr, cut);

    std::cout << "Voids without a distance table: " << withoutTable.voids.voids.nBasins << std::endl;

    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "lightcone_cartesian_no_table.dat", false),
                          withoutTable.voids);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output,
                                                   "lightcone_cartesian_no_table.dat", false),
                               withoutTable.voids);

    std::cout << "Written: output/voids_lightcone_cartesian_no_table.dat, "
                 "output/divergence_lightcone_cartesian_no_table.dat" << std::endl;


    // ----------------------------------------------------------------
    // ------------ Search a reconstruction read from a file ----------
    // ----------------------------------------------------------------

    // otswap writes the mean displacement of each tracer over the
    // realizations of the previous step, with its tracers, its mps profile,
    // its distance cut and its seed, and reads it back, as when the
    // reconstruction was made in another run. The file is the input of the
    // executable's search (displacement_file)
    const std::string displacementFile = output + "/displacement_lightcone_cartesian_no_table.dat";
    otswap::io::writeDisplacementMean(displacementFile, *withoutTable.reconstruction);
    const otswap::Result given = otswap::io::readDisplacementMean(displacementFile);

    std::cout << "Written: output/displacement_lightcone_cartesian_no_table.dat" << std::endl;

    // The result read back holds one realization, the mean. nRealizationsMean,
    // a record written in the files, is the number of realizations the mean
    // was taken over
    bitvf::Config search;
    search.keepDivergence = true;
    search.nRealizationsMean = given.nRealizationsMean;
    search.verbosity = otswap::Verbosity::Detailed;
    search.log = &std::cout;

    const bitvf::Result fromFile = bitvf::findVoidsLightconeFromCartesian(given, randoms, mask, search);

    std::cout << "Voids from the file: " << fromFile.voids.nBasins << std::endl;

    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "lightcone_cartesian_displacements.dat",
                                              false), fromFile);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output,
                                                   "lightcone_cartesian_displacements.dat", false),
                               fromFile);

    std::cout << "Written: output/voids_lightcone_cartesian_displacements.dat, "
                 "output/divergence_lightcone_cartesian_displacements.dat" << std::endl;


    // --------------------------------------------------------------
    // ------------ Search displacements given as arrays ------------
    // --------------------------------------------------------------

    // findVoidsLightconeFromCartesian also takes the displacements as
    // arrays, from any source; here, those of the file. valid flags the
    // tracers with a displacement; those without one, left out by the mask
    // or the cut, are not read. The mps profile and the cut are given
    // explicitly: the file's profile, and the cut the reconstruction used.
    // The voids are those of the previous step; arrays carry no seed, so the
    // files hold no SEED
    const bitvf::Result fromArrays =
      bitvf::findVoidsLightconeFromCartesian(given.tracers, given.meanDisplacement, given.valid, randoms, mask,
                                             given.mpsProfile, search, nullptr, cut);

    std::cout << "Voids from the arrays: " << fromArrays.voids.nBasins << std::endl;

    bitvf::io::writeVoids(bitvf::io::fileName(Product::Voids, output, "lightcone_cartesian_arrays.dat", false),
                          fromArrays);
    bitvf::io::writeDivergence(bitvf::io::fileName(Product::Divergence, output, "lightcone_cartesian_arrays.dat",
                                                   false),
                               fromArrays);

    std::cout << "Written: output/voids_lightcone_cartesian_arrays.dat, "
                 "output/divergence_lightcone_cartesian_arrays.dat" << std::endl;

  }

  catch (const otswap::Error& e) { std::cerr << e.what() << std::endl; return 1; }
  catch (const bitvf::Error& e) { std::cerr << e.what() << std::endl; return 1; }

  return 0;
}
