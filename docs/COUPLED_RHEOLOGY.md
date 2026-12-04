# Phase XVIII — momentum-coupled Oldroyd-B reference

The unforced dimensionless periodic square [0,2π)^2 evolves incompressible velocity u and symmetric conformation C=I+B, density one. The momentum equation includes the projected polymer stress divergence G div B, G=ηp/λ, and solvent viscosity. The conformation equation includes material advection, upper-convected stretching and relaxation: C_t+u·∇C=(∇u)C+C(∇u)^T−(C−I)/λ. The velocity is not prescribed; polymer stress feeds back on momentum. Quadratic terms use strict componentwise two-thirds Fourier truncation; RK4 evolves both fields. Supported grids are 16² and 32² and the short bounded fixtures are low-amplitude Taylor–Green and parallel shear with C initially I.

Kinetic energy K=mean(|u|²)/2 and elastic free energy F=G mean(tr C−log det C−2)/2 have balances K'=−D_s−W and F'=W−D_p, where W=G mean(B:∇u), D_s=ν_s mean(|∇u|²), and D_p=G mean(tr C+tr C^-1−4)/(2λ). RK4 stage quadrature integrates the rates. The finite spectral truncation need not preserve the nonlinear free-energy identity exactly; the residual is explicitly reported, not assumed zero. Stage guards reject loss of sampled positive definiteness or excessive timestep. No artificial clipping or stress diffusion is applied.

Regression tests compare a closed linear shear amplitude subsystem, the Newtonian decay limit, feedback versus uncoupled evolution, timestep and grid refinement, and replay/tampering. These are bounded numerical checks, not a general convergence theorem. No high-Weissenberg stability guarantee, log-conformation method, walls, three-dimensional elastic turbulence, calibrated material parameters or empirical validation.

```sh
python -m tect_fluids.coupled_rheology run examples/coupled_rheology_reference.json --output coupled-run
python -m tect_fluids.coupled_rheology verify coupled-run
python -m unittest discover -s tests -p 'test_coupled_rheology.py' -v
```

The unified study records this synthetic reference as UNVERIFIED with uncertain zero-weight evidence. The separate reproduction audit remains restricted to its four prior cases.
