# topotcad

[![CI](https://github.com/weisystak/topotcad/actions/workflows/ci.yml/badge.svg)](https://github.com/weisystak/topotcad/actions/workflows/ci.yml)

A small **process-TCAD** toolkit: level-set simulation of wafer topography
(etching, deposition) written in C++17 with a Python front end.

The long-term goal is a multi-physics process simulator for semiconductor
technology development: topography evolution, particle-flux transport in
high-aspect-ratio features, and the thermo-mechanical stress left behind.
See the [roadmap](docs/roadmap.md). This repository is at **milestone M1**:
the level-set core, its verification, and the Python API.

![expanding circle verification](docs/figures/expanding_circle.png)

*Left: interface snapshots of a circle expanding at unit normal speed, drawn
over the exact solution. Right: grid convergence of the area and of the
maximum radius error, both first order as expected for the upwind scheme.*

## What is in M1

| Component | Implementation | Verification |
|---|---|---|
| Level-set evolution `phi_t + V|grad phi| = 0` | Osher–Sethian upwind Hamiltonian, forward Euler, automatic CFL sub-stepping, OpenMP | Expanding circle: observed order 1.02–1.05 ([`examples/expanding_circle.py`](examples/expanding_circle.py)) |
| Signed-distance reinitialisation | Fast Marching Method with geometric band seeding (exact distance to the marching-squares interface) | Seeds converge at 2nd order, march at 1st order; zero level set does not move |
| Interface extraction | Marching squares with consistent orientation and saddle disambiguation; shoelace area with boundary closure | Circle area 2nd order; boxes exact up to corner chamfer; half-plane exact |
| Geometry primitives | Circle, box, half-plane as exact signed distances; union / intersection / difference | Inclusion–exclusion identities |
| I/O | Legacy VTK (`STRUCTURED_POINTS`) for ParaView | Header round-trip |
| Python API | pybind11, zero-copy NumPy view of `phi`, scalar or array speed fields | 16 pytest cases, run in CI against both the build tree and the installed wheel |

The C++ core has 30 GoogleTest cases, also run under AddressSanitizer and
UndefinedBehaviorSanitizer in CI.

## Quick start

Requirements: a C++17 compiler, CMake ≥ 3.20, Python ≥ 3.9.

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements-dev.txt          # pybind11, numpy, pytest, matplotlib, scikit-build-core
pip install -e . --no-build-isolation        # builds the extension with CMake
pytest                                       # Python tests
python examples/expanding_circle.py          # verification study + figure
```

C++ unit tests (GoogleTest is fetched automatically):

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build --parallel
ctest --test-dir build --output-on-failure    # C++ tests + pytest against build/python
```

## Example

```python
import numpy as np
import topotcad as tt

g = tt.Grid2D(201, 161, dx=1.0)                       # 200 x 160 nm, 1 nm nodes
wafer = tt.LevelSet.halfplane(g, 0, 1, 0, 100)        # silicon below y = 100 nm
mask = tt.LevelSet.box(g, 0, 99, 70, 110) | tt.LevelSet.box(g, 130, 99, 200, 110)

X, Y = g.meshgrid()
speed = np.where((X > 70) & (X < 130), -1.0, 0.0)     # etch only below the opening
wafer.advect(speed, time=40)                          # 40 nm directional etch
wafer.reinitialize()

liner = wafer | mask
liner.deposit(rate=1.0, time=15)                      # 15 nm conformal liner
liner.save_vtk("trench.vtk")                          # open in ParaView
print(liner.area(), liner.perimeter())
```

![trench example](docs/figures/trench_etch_deposit.png)

## Project layout

```
include/topotcad/   public C++ headers (grid, level_set, advection, fast_marching, geometry, io)
src/                C++ implementation + pybind11 bindings
python/topotcad/    Python package (thin wrapper + matplotlib helpers)
tests/cpp/          GoogleTest unit tests
tests/python/       pytest: bindings + convergence study
examples/           runnable studies that produce the figures in docs/figures
docs/               numerics.md (methods and design decisions), roadmap.md
```

## Documentation

* [docs/numerics.md](docs/numerics.md): equations, discretisation, sign
  conventions, and why each method was chosen.
* [docs/roadmap.md](docs/roadmap.md): milestones M1–M5 and the verification
  planned for each.
* [CHANGELOG.md](CHANGELOG.md)

## References

* J. A. Sethian, *Level Set Methods and Fast Marching Methods*, 2nd ed., Cambridge University Press, 1999.
* S. Osher and R. Fedkiw, *Level Set Methods and Dynamic Implicit Surfaces*, Springer, 2003.
* D. Adalsteinsson and J. A. Sethian, "A Level Set Approach to a Unified Model for Etching, Deposition, and Lithography", *J. Comput. Phys.* 120 (1995), 128–144.

## License

MIT, see [LICENSE](LICENSE).
