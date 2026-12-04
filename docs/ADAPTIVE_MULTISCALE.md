# Phase XX — adaptive Fourier evolution

The Phase XVI periodic 3D solver is reused with global grid promotion 16→24→32 and RK4 step doubling. Each attempted step compares one full step with two half steps, accepting the two-half-step field when the coefficient L2 difference divided by 15 is within absolute tolerance plus relative tolerance times the larger endpoint norm. The next step is scaled by a bounded safety factor with exponent −1/5; rejected trials do not update the trajectory or integrated balances. Timestep guards, a minimum step and a bounded attempt count apply.

The outer retained componentwise Fourier band (at least ceil(2/3 of the maximum retained component wavenumber) in any direction) is measured using its fraction of total enstrophy. Exceeding the configured threshold triggers global grid promotion when possible. Normalized Fourier coefficients are copied by signed integer mode, zero padding new modes and preserving energy and enstrophy. There is no coarsening or local adaptive mesh. The maximum-grid unresolved threshold is explicitly reported; it is not silently accepted as a resolved spatial solution. Neither the tail heuristic nor local temporal estimate bounds global continuum error.

The work proxy charges 12 RHS grid-point evaluations per attempted trial, including rejected and guard-failed trials, and compares the same attempt count at the maximum grid. It is not measured runtime or an actual fixed-grid algorithm cost comparison; diagnostics and FFT complexity are excluded. Tests compare adaptive and fixed-resolution final coefficients, verify prolongation, rejection, analytic ABC decay, threshold exhaustion and replay.

```sh
python -m tect_fluids.adaptive run examples/adaptive_reference.json --output adaptive-run
python -m tect_fluids.adaptive verify adaptive-run
python -m unittest discover -s tests -p 'test_adaptive.py' -v
```

The unified study adds the bounded reference as an UNVERIFIED claim with zero-weight uncertain evidence. The separate reproduction audit does not cover it. No experimental validation, general turbulence convergence or measured performance improvement is claimed.
