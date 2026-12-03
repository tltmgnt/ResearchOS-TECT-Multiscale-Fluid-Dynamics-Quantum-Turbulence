# Bounded time-dependent classical fluid reference

The solver advances the vorticity equation on the dimensionless periodic square [0,2π)², with zero mean velocity, unforced incompressible Newtonian flow. It is an educational/reference numerical model, not a general CFD system.

```sh
python -m tect_fluids.evolution run examples/evolution_taylor_green.json --output evolution-run
python -m tect_fluids.evolution verify evolution-run
python -m tect_fluids.evolution run examples/evolution_interacting.json --output interacting-run
python -m tect_fluids.evolution verify interacting-run
```

## Numerical model

With ω = ∂x v − ∂y u and ψ solving −Δψ = ω, velocity is (∂y ψ, −∂x ψ). The RHS is −u·∇ω + νΔω. Fourier derivatives and inversion use forward-normalized FFTs. Nonlinear products are formed in physical space and projected to the strict componentwise 2/3 retained set, with the mean removed. Explicit classical RK4 advances the projected ODE. Stage guards bound an advective Courant proxy and the diffusive eigenvalue times dt; these are numerical screening checks, not a proof of stability. Only the two declared smooth synthetic initial fields, bounded grids, positive viscosity and short dimensionless runs are supported.

## Diagnostics

Mean energy is half the sum of |ω_k|²/|k|²; enstrophy is half the sum of |ω_k|². Their losses are ν times the respective sums of |ω_k|² and |k|²|ω_k|². Stage-weighted quadrature integrates losses and records balance residuals. The inviscid nonlinear contributions should cancel in the total energy and enstrophy sums. Energy shell transfer uses Re(conj(ω_k) N_k)/|k|² with N the projected nonlinear RHS; outward flux is minus its cumulative radial-shell sum. This is a discrete instantaneous transfer diagnostic, not evidence of a statistically developed cascade. Finite resolution and model choices limit the interpretation.

The report includes vorticity pattern correlation with the initial snapshot, peak vorticity and area fraction above half the initial peak; these are Eulerian pattern summaries, not individual material vortex trajectories. No three-dimensional vortex stretching is represented.

## Acceptance

Tests compare the Taylor–Green field and energy against exact decay, test nonzero mode interactions and cancellation, compare one interacting case across two time steps and grids, and verify deterministic bundle replay. These bounded checks do not establish general convergence, a certified PDE solution or independent experimental validity. All quantities are dimensionless; no mapping to a particular physical fluid is implied. No canonical TECT connection or automatic claim promotion.
