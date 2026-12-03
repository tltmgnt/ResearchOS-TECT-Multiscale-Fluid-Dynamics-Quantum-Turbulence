# Methods and scientific limits

The domain is a periodic square [0,2π)² sampled without duplicate endpoints. All variables are nondimensional. No physical scale or material mapping is inferred.

Taylor–Green: u = a sin(x) cos(y), v = -a cos(x) sin(y), a = exp(-2νt). This is an analytic incompressible Navier–Stokes velocity solution with a compatible periodic pressure. Mean kinetic energy E = a²/4; enstrophy Z = mean(ω²)/2 = 2E; viscous dissipation functional = 4νE. The implementation evaluates this exact solution, not a time-stepping solver.

The kinematic field is the sum of four prescribed streamfunction modes at k = 1, 2, 4, 8. Its coefficients are illustrative, not fitted. The 2D discrete Fourier transform uses coefficients normalized by N²; shell energies sum half the squared velocity coefficients for both signed modes, with integer radial shells rounded to nearest integer. The sum equals spatial mean kinetic energy by Parseval. Divergence and vorticity use spectral derivatives; all reference modes are below Nyquist. The dissipation functional is 2ν times the sum of squared wavenumber times modal energy. It is not evidence of a measured energy cascade.

The vorticity excursion mask is abs(ω) > half its maximum; counts depend on threshold, grid and box alignment. The carpet fixture contains 8⁴ retained cells and demonstrates finite box counting, with theoretical self-similar dimension log(8)/log(3). The fluid mask is not assumed fractal.

The rheology curves are dimensionless constitutive illustrations. Newtonian viscosity is constant; the Carreau example uses η = 0.1 + 0.9(1 + shear_rate²)^(-0.3). No viscoelastic memory, temperature dependence or material calibration is included.

Phase winding sums principal wrapped phase increments along a sampled closed loop. It rejects increments at the ±π ambiguity. A supplied smooth phase loop can be undersampled without detection: the caller must justify sampling. Quantum circulation quantization is a physical interpretation only when a coherent order parameter and relevant physical assumptions hold. No Gross–Pitaevskii evolution or two-fluid dynamics is solved.

Future scientific evaluation requires independent benchmarks, uncertainty estimates, model applicability review and externally sourced experimental observations. Classical and quantum models require distinct validated assumptions; neither infinite scale extension nor vanishing dissipation follows merely from a low viscosity.
