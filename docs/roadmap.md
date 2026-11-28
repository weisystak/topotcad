# Roadmap

Each milestone adds one physical capability, its verification against a
known solution, and the Python API to drive it. The milestones map onto GitHub
Milestones and the issues under them.

## M1: level-set core (done)

* 2D grid, level-set evolution with upwind Hamiltonian and CFL sub-stepping
* Fast Marching reinitialisation with geometric band seeding, optional narrow band
* Marching-squares contour, oriented segments, shoelace area, perimeter
* Circle / box / half-plane primitives, union / intersection / difference
* Legacy VTK output
* pybind11 bindings, zero-copy `phi` view, matplotlib helpers
* GoogleTest + pytest, ASan/UBSan job, CI on two Python versions
* Verification: expanding circle (order 1), FMM seed order 2, area order 2

## M2: process steps and multi-material (next)

* One level set per material (substrate, mask, films); surface velocity
  defined by the material exposed at each interface node
* Process models: isotropic etch/deposition, directional (ion) etch with a
  tunable lateral component, selective etch by material, mask stripping
* Narrow-band time stepping; periodic reinitialisation policy
* Higher order: WENO5 + TVD-RK3, with the expanding circle showing order 3
* Zalesak's slotted disc: area loss and shape distortion after one rotation
* Python process-flow API: `Domain2D`, `substrate()`, `deposit()`, `etch()`,
  material names, step history
* Example: isotropic undercut under a mask, directional trench with tapered
  sidewalls

## M3: particle flux and feature-scale transport

* Monte-Carlo ray tracing from a cosine source at the top boundary to the
  marching-squares surface; sticking coefficient with re-emission
* Flux-dependent rates: aspect-ratio-dependent etching, overhang and void
  formation in trench fill
* OpenMP over rays; measured speed-up on 1/2/4/8 threads
* Verification: direct flux at the centre of a trench bottom against the
  analytic view factor `W / sqrt(W² + 4H²)`
* Example and figure: trench fill animation for aspect ratios 1, 3 and 6;
  process-window map (aspect ratio × sticking coefficient) marking the
  void-free region

## M4: thermo-mechanical stress

* Triangular mesh of the material regions from the level sets (Delaunay via
  Triangle or Gmsh, or a simple advancing-front generator)
* Plane-strain linear elasticity with thermal expansion mismatch; Eigen sparse
  matrices with preconditioned conjugate gradients
* Verification: Stoney wafer curvature for a thin film; Lamé solution for a
  cylindrical inclusion (TSV-like)
* Example: stress map after cooling a filled trench from 400 °C to 25 °C

## M5: polish and release

* Process-window sweep driver with multiprocessing
* Performance study: run time vs grid size, OpenMP scaling plots
* API documentation, tutorials, v0.1.0 tag and changelog

## Stretch goals

* 3D: marching cubes, FMM in 3D, VTK image data output
* CUDA ray tracing
* MPI / PETSc for large elasticity problems
* Thermal oxidation: Deal–Grove kinetics coupled to a Stokes viscous-flow model
