# Phase XVII — bounded vortex filament dynamics and topology

This dimensionless, unbounded-space reference evolves closed polygonal vortex centerlines with fixed positive circulation and regularized Biot–Savart segment-midpoint quadrature. For target x, the velocity is the sum Γ/(4π) Δℓ × (x−m) / (|x−m|²+a²)^(3/2), with segment midpoint m, oriented edge Δℓ and positive core parameter a. This is a specific smoothed kernel, not a resolved vortex core or a quantum microscopic model. Explicit RK4 advances every vertex; guards restrict stage displacement, segment length/ratio and a conservative nonadjacent segment clearance lower bound. This does not certify continuous-time nonintersection.

Supported fixtures are an isolated circular ring, two separated coplanar rings, and a Hopf pair with signed link −1 in the stated orientations. Grids have 32, 64 or 128 vertices per loop and total duration at most 0.2. The report includes full sampled centerlines, lengths, centroids, impulse proxy, signed Gauss linking estimates and self-writhe. Unregularized midpoint Gauss quadrature is evaluated on each polygon and its straight-edge subdivision; it is an estimate, not an exact knot classifier. Reversing one loop reverses mutual linking; planar writhe vanishes. Writhe changes with geometry and is not a topological invariant. The centerline helicity proxy Γ²(sum Wr + 2 sum Lk) excludes core twist and is not a certified physical helicity.

Tests cover signed linking, orientation reversal, ring translation symmetry, finite-duration linked evolution, node and timestep refinement, geometry rejection and deterministic replay. No reconnection, remeshing, vortex stretching at a resolved core, wall boundary, periodic images, or coupling with the Eulerian Navier–Stokes/quantum solvers. No calibrated physical circulation or empirical validation.

```sh
python -m tect_fluids.filaments run examples/filament_reference.json --output filament-run
python -m tect_fluids.filaments verify filament-run
python -m unittest discover -s tests -p 'test_filaments.py' -v
```

The unified study adds a synthetic UNVERIFIED claim and zero-weight uncertain evidence. The existing separate reproduction audit does not assess filament dynamics.
