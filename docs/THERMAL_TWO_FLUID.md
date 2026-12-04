# Phase XIX — thermally coupled two-fluid reference

The bounded dimensionless model uses periodic transverse cosine shear modes and a single spatially uniform thermal reservoir. Normal fraction f=T^p, superfluid fraction 1−f, with positive constant heat capacity cv; T is an illustrative reduced temperature and not calibrated to a material. The reference stays away from zero temperature and the critical point.

For each mode define U=f*n+(1−f)*s and q=sqrt(f*(1−f))*(n−s), where n and s are component velocity amplitudes. Modal kinetic energy is w*(U²+q²)/2, with cosine weight w=1 for k=0 and w=1/2 otherwise. We choose a phenomenological conversion closure: changes in f alone keep U and q fixed. This redistributes component velocities without changing total kinetic energy or barycentric momentum; it is not a microscopic mass transfer law.

Writing a=sqrt(f*(1−f)), the dissipative equations are U'=-f*nu*k²*n and q'=-a*nu*k²*n−drag*q/a². Viscous and drag heating are Dv=sum(w*f*nu*k²*n²) and Dd=sum(w*drag*q²/a²). Consequently K'=−Dv−Dd, cv*T'=Dv+Dd and S'= (Dv+Dd)/T, with S−S0=cv*log(T/T0). RK4 advances the state and integrated heating and entropy diagnostics. This ensures a continuum energy identity within the chosen closure, not a calibrated quantum thermodynamics theory.

Tests cover zero dissipation, a uniform counterflow analytic elapsed-time relation for p=1, timestep refinement, energy and entropy budgets, fraction closure, mean momentum, temperature guards and replay. No heat diffusion, spatial temperature gradients, equation of state for helium, second sound, quantized vortex motion, vortex-dependent HVBK mutual friction, or coupling to Gross–Pitaevskii dynamics. No experimental validation.

```sh
python -m tect_fluids.thermal_two_fluid run examples/thermal_two_fluid_reference.json --output thermal-run
python -m tect_fluids.thermal_two_fluid verify thermal-run
python -m unittest discover -s tests -p 'test_thermal_two_fluid.py' -v
```

The unified study records an UNVERIFIED synthetic claim and uncertain zero-weight evidence. The existing separate reproduction audit does not cover this case.
