# Numerics

This document records the equations, the discretisations and the design
decisions behind the M1 core. The guiding rule is: every method has a
verification test with a known answer, and the observed order of accuracy is
measured rather than assumed.

## 1. Level-set representation

A material region is described implicitly by a scalar field `phi(x, y)` on a
uniform Cartesian grid of nodes:

* `phi < 0` inside the material, `phi > 0` outside, `phi = 0` on the interface;
* `phi` is kept close to a *signed distance function*, `|grad phi| = 1`, so
  that the interface position can be read off with sub-cell accuracy and the
  numerical derivatives are well conditioned.

The interface moves with a normal speed `V(x, y)`:

```
phi_t + V |grad phi| = 0
```

For a circle, `phi = |x| - r(t)` gives `r' = V`: **positive `V` grows the
material (deposition), negative `V` removes it (etching).** With this
convention a process step is just a speed field; M2 builds those fields from
etch/deposition models instead of hand-written arrays.

Why level sets and not an explicit surface mesh? Topological changes (a
trench closing into a void, two deposited films merging) happen for free, and
the same representation extends to 3D without rewriting the mesh handling.

## 2. Advection: upwind Hamiltonian

`V |grad phi|` is a Hamilton–Jacobi term, so the spatial derivative must be
*upwinded* in the direction information travels, otherwise the scheme is
unstable and develops oscillations where `phi` has kinks. We use the
Osher–Sethian form (Sethian 1999, §6.4): with one-sided differences
`D-x = (phi_i - phi_{i-1}) / h` and `D+x = (phi_{i+1} - phi_i) / h`,

```
V > 0:  |grad phi|^2 ≈ max(D-x, 0)^2 + min(D+x, 0)^2 + max(D-y, 0)^2 + min(D+y, 0)^2
V < 0:  |grad phi|^2 ≈ max(D+x, 0)^2 + min(D-x, 0)^2 + max(D+y, 0)^2 + min(D-y, 0)^2
```

At domain boundaries the missing one-sided difference is replaced by the
available one (zero-gradient extrapolation). This keeps a film growing on a
substrate that spans the whole domain behaving correctly at the side walls.

Time integration is forward Euler. The step is `dt = cfl * h / max|V|`; for the
2D first-order scheme `cfl <= 1/sqrt(2)` is required and `0.5` is the default.
A request to advance by `T` is split into equal sub-steps no larger than that.

The scheme is **first order** in space and time. The expanding-circle study
(`examples/expanding_circle.py`) measures an observed order of 1.02 (max
radius error) and 1.05 (area error) over `h = 0.08 … 0.0025`. Second-order
accuracy (ENO/WENO with TVD Runge–Kutta) is on the roadmap; the upwind
scheme is kept as the reference implementation that the higher-order one is
tested against.

Implementation notes:

* `phi` is updated in place through a scratch buffer and never reallocated, so
  a NumPy view of it stays valid across calls.
* The node loop is parallelised with OpenMP (`TOPOTCAD_OMP_FOR`); the
  Hamiltonian is embarrassingly parallel.

## 3. Reinitialisation: Fast Marching Method

Advection with a non-uniform `V` destroys the distance property. `reinitialize()`
rebuilds `phi` as a signed distance to the *current* zero level set, which it
must not move.

**Band seeding.** The nodes of every grid cell cut by the interface are given
their exact Euclidean distance to the piecewise-linear interface produced by
marching squares (§4). Such a node is at most `sqrt(2) h` from the interface,
so its nearest interface point lies in one of the 4×4 cells around it; the
seed is the minimum over the segments in that block. Searching only the
node's own cell is not enough: when a neighbouring cell touches the interface
only at a corner (which happens whenever `phi` is exactly zero, or within
round-off of zero, at a node) that cell's degenerate segment is a poor
proxy for the interface, and a node seeded from it alone is frozen with an
over-estimate the march can never correct. The geometric seed is second order
(measured: error quarters when `h` halves) and reuses the contour extraction
code. The classic alternative, combining the one-axis crossing distances
`h |phi_i| / (|phi_i| + |phi_j|)` harmonically, is only first order and is
exact only when the interface is a straight line through the node's cell.

**Marching.** From the seeds, the Eikonal equation `|grad d| = 1` is solved
outward in order of increasing distance with a binary heap (Sethian's Fast
Marching Method, `O(N log N)`). The upwind update at a node uses the smallest
known neighbour value `a` in x and `b` in y:

```
|a - b| <  h:  d = (a + b + sqrt(2 h^2 - (a - b)^2)) / 2
|a - b| >= h:  d = min(a, b) + h
```

The sign of the original `phi` is restored at the end. The optional
`max_distance` stops the march at a band width and clamps everything outside
to `±max_distance`; M2 uses this narrow band so that the cost of a process
step scales with the interface length rather than the domain area.

Measured on a circle of radius 0.4 with `phi` scaled by 3: distance error
below `0.5 h` inside a band of width 0.3 and halving with `h`; `|grad phi|`
within 3 % of 1 at `h = 0.01` (central differences).

## 4. Interface extraction: marching squares

Each cell has 16 sign configurations of its four corners. The zero crossing
on an edge is placed by linear interpolation. Two details matter for what the
contour is used for:

* **Orientation.** Segments are emitted so that the material (`phi < 0`) is on
  the left when walking from `a` to `b`. Closed contours are then
  counter-clockwise, and the shoelace sum `½ Σ (x_a y_b − x_b y_a)` over all
  segments gives the enclosed area without assembling the segments into
  loops.
* **Saddles.** Configurations 5 and 10 (two diagonal corners inside) are
  ambiguous; the cell-centre average of the four corner values decides
  whether the two inside corners are connected.

`area()` closes the contour along the domain boundary (walking it
counter-clockwise and adding the inside portions of each boundary edge), so
material touching the boundary, such as a substrate, is measured correctly.

Accuracy: second order for smooth interfaces (circle area error quarters when
`h` halves). A sharp corner cannot be represented by linear interpolation
inside a cell and is chamfered by at most a triangle of area `h²/2`; straight
edges and half-planes are reproduced exactly.

## 5. Geometry primitives and CSG

`circle`, `box` and `halfplane` are initialised with their exact signed
distance (the box uses the standard clamped-corner formula). Boolean
operations on level sets are `min` (union), `max` (intersection) and
`max(a, -b)` (difference). The result is not an exact distance function near
the seams; call `reinitialize()` if you need one.

Coincident faces need care, as in any CSG modeller. A node that lies exactly
on the shared face of two united shapes has `phi = min(0, 0) = 0`, which
counts as *outside*, so the union carries a zero-thickness seam that the
contour extraction sees from both sides (and that `reinitialize()` preserves,
since nodes with `phi = 0` are interface seeds). Overlap shapes by at least
one cell instead of butting them together; the trench example does this with
its mask blocks.

## 6. Verification summary

| Test | Exact answer | Observed |
|---|---|---|
| Expanding circle, radius error | `r0 + V T` | order 1.02 |
| Expanding circle, area error | `π (r0 + V T)²` | order 1.05 |
| Uniform-speed shift along grid axes | `phi0 − V t` | exact to 1e-10 |
| FMM seeds | distance to the linear interface | order 2 |
| FMM march | signed distance | order 1 |
| Circle area via marching squares | `π r²` | order 2 |
| Half-plane area and perimeter | exact | 1e-12 |
| Inclusion–exclusion of two discs | `A∪ + A∩ = 2A` | 2e-3 absolute |

## 7. Next steps that touch this document

* WENO5 spatial reconstruction + TVD-RK3 time stepping (target order 3 on the
  expanding circle).
* Narrow-band time stepping.
* Zalesak's rotating slotted disc as the standard distortion/area-loss test.
* Multi-material level sets (one `phi` per material) with a consistent
  surface velocity.
