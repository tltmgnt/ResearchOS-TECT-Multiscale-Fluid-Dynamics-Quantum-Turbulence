# Homogeneous fluid rheology reference

This phase provides dimensionless constitutive and small-strain viscoelastic models for comparing fluid response. It is not a spatial non-Newtonian Navier–Stokes solver or a calibrated model of a named material.

```sh
python -m tect_fluids.rheology run examples/rheology_reference.json --output rheology-run
python -m tect_fluids.rheology verify rheology-run
```

## Steady shear

Newtonian stress is eta * shear rate. The Carreau-form apparent viscosity is eta_inf + (eta_0 - eta_inf)*(1+(lambda*shear_rate)^2)^((n-1)/2). Positive viscosity gives nonnegative stress times rate. The index below one describes thinning, one constant viscosity, and above one an illustrative thickening response over the bounded domain (eta_inf is not the high-rate limit of this thickening branch). No named fluid is calibrated.

## Linear viscoelastic shear

A scalar Maxwell element with modulus G=eta_p/lambda is placed in parallel with a Newtonian solvent. Polymer stress p obeys lambda*p' + p = eta_p*g, initially zero, where g is imposed shear rate. Each segment uses an exact constant-rate solution. Total stress at the left limit of the segment end is p+eta_s*g; solvent stress jumps when the imposed rate changes. The code bounds absolute accumulated strain to one, an illustrative reference constraint rather than a guarantee of material linearity.

Stored energy is p²/(2G). Work is the integral of (p+eta_s*g)*g. Dissipation is the integral of p²/eta_p + eta_s*g². The latter is calculated directly from the exact exponential integral, separately from stored-energy change. Segment and cumulative residuals check work = dissipation + change in storage. Negative work during reversal is possible; it is not negative dissipation.

Under small-amplitude harmonic shear the storage modulus is G*x²/(1+x²), and the loss modulus is G*x/(1+x²)+eta_s*omega, where x=omega*lambda. This is the steady harmonic constitutive response, not a time-domain oscillation simulation. All units are nondimensional.

## Acceptance and limitations

Tests check stress relaxation, shear thinning/thickening, Newtonian limit, reversal, harmonic moduli, balance closure, input rejection and replay. No tensorial constitutive transport, spatial coupling, normal stresses, material fitting, nonlinear elastic turbulence, instrument integration or empirical validity is established. All claims remain UNVERIFIED. REMETHEON and canonical TECT are not used to certify this rheology model. The existing upstream integration remains separately tested.

The evidence bundle contains input, report, HTML and a SHA-256 manifest. Replay recomputes every file in the same numerical environment. Hashes provide internal consistency, not provenance.
