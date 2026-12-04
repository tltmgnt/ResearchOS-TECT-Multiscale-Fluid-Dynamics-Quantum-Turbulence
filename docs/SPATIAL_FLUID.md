# Phase IX — spatial fluid reference research

The periodic nondimensional cube [0, 2π)^3 uses grids of 16, 32 or 64 points per side. The ABC Beltrami field is an exact unforced incompressible viscous reference with amplitude proportional to exp(-νt), pressure equal to minus kinetic energy density up to a constant, and curl u = u. The 3D Taylor–Green field is an initial snapshot only. The multiscale field superposes ABC modes at wavenumbers 1 and 3 and is a prescribed snapshot, not a nonlinear evolution solution.

Fourier differentiation computes divergence, curl, enstrophy (half mean squared vorticity), helicity (mean velocity dot vorticity), Q = -tr(grad u squared)/2, mean vortex stretching, and instantaneous viscous dissipation. Shell energies use nearest integer radial wavenumber and include all represented modes. Checks compare closed-form energy, enstrophy and helicity and check Parseval, spectral enstrophy and divergence. The ABC case also checks curl u = u.

Q excursions at 25%, 50% and 75% of the positive sampled peak are characterized by periodic six-neighbor connected components, largest component, and aligned finite-scale box occupancy. Euler characteristic counts vertices minus edges plus faces minus cubes of the closed periodic cubical complex. Corner contacts count for that complex but not for face-connected components. No knot/link invariant, vortex filament tracing, continuum topology convergence, or fractal exponent is inferred.

```sh
python -m pip install .
python -m tect_fluids.spatial run examples/spatial_multiscale.json --output spatial-run
python -m tect_fluids.spatial verify spatial-run
python -m unittest discover -s tests -p 'test_spatial.py' -v
```

Change the model to abc_decay (time in [0,5]) or taylor_green_snapshot (time=0). Snapshot viscosity is only used to calculate instantaneous dissipation. The local report contains exact-reference comparisons and SHA-256 replay fingerprints; the environment must match. These are synthetic mathematical and numerical checks, not independent evidence. No general 3D solver, resolved turbulent cascade, experimental validation or cross-regime coupling is claimed.
