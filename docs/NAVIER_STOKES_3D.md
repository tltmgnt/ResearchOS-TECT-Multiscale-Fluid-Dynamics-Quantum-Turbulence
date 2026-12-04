# Phase XVI — bounded three-dimensional incompressible Navier–Stokes dynamics

The nondimensional unforced periodic cube [0,2π)^3 uses a velocity Fourier Galerkin projection with strict componentwise two-thirds truncation (|k_i| < N/3), grids 16, 24 or 32, and explicit RK4. The rotational form is du/dt=P(u×ω)-ν|k|²u in Fourier space, where P is the divergence-free Leray projector. The pressure gradient is removed by projection; pressure is not reconstructed. The supported initial conditions are unit-amplitude ABC Beltrami decay and 3D Taylor–Green initial data. The latter evolves nonlinearly rather than being a prescribed snapshot. Courant and diffusion guards are conservative operational bounds, not a stability proof.

The report measures kinetic energy, helicity, enstrophy, incompressibility, spectral truncation, instantaneous radial shell energy, nonlinear transfer and cumulative outward shell flux. It compares spectral enstrophy production against the physical-space mean vortex stretching contraction ω_i ω_j ∂_j u_i. RK4 stage quadrature integrates viscous energy loss, viscous enstrophy loss and signed vortex stretching to assess both energy and enstrophy balance. Enstrophy is not required to decrease in three dimensions. Shell transfer and flux refer to the finite discrete system, not a measured inertial range.

ABC energy follows 1.5 exp(-2νt); its full Fourier field is checked against analytic decay. The Taylor–Green regression tests compare three time resolutions at equal final time and two spatial resolutions on a common sampled grid. These scoped checks do not prove continuum convergence for arbitrary data. No forcing, walls, arbitrary geometry, adaptive refinement, general turbulence validation or empirical claims.

```sh
python -m tect_fluids.navier_stokes3d run examples/navier_stokes3d_reference.json --output ns3d-run
python -m tect_fluids.navier_stokes3d verify ns3d-run
python -m unittest discover -s tests -p 'test_navier_stokes3d.py' -v
```

The unified study records this synthetic case as UNVERIFIED with uncertain zero-weight evidence. The selected reproduction audit does not cover this solver. The local workspace exposes its energy, enstrophy and last-shell transfer charts. No cross-regime physical coupling or experimental acceptance is claimed.
