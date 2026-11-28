# Changelog

All notable changes to this project are documented here. The format follows
[Keep a Changelog](https://keepachangelog.com/en/1.1.0/) and the project uses
[Semantic Versioning](https://semver.org/).

## [Unreleased]

### Added (M1: level-set core)

* `Grid2D` uniform node grid and `LevelSet` with circle / box / half-plane
  primitives and union / intersection / difference.
* Level-set advection `phi_t + V|grad phi| = 0` with the Osher–Sethian upwind
  Hamiltonian, forward Euler and automatic CFL sub-stepping; OpenMP node loops.
* Fast Marching reinitialisation with second-order geometric band seeding and
  optional narrow band.
* Marching-squares interface extraction with consistent orientation, saddle
  disambiguation, shoelace area with boundary closure, perimeter.
* Legacy VTK writer.
* pybind11 module `topotcad._core`, Python package `topotcad` with matplotlib
  helpers, scikit-build-core packaging.
* GoogleTest and pytest suites, expanding-circle convergence study, CI with
  an ASan/UBSan job.
