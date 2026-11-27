# Changelog

## Unreleased

- Requires otswap 0.4 (and through it meshsearch 0.3); the Python package
  depends on `otswap >= 0.4, < 0.5`.
- The executable's `mesh_cellsize` defaults to 3, otswap 0.4's default; the
  results do not change.
- In a lightcone, a Cartesian point with a NaN coordinate now gives NaN
  distance, right ascension and declination, as otswap's `pointToSky` does.
- The CMake build asks for Python 3.10 or later, as the package does.

## 0.1.0 — 2026-11-23

First public release.
