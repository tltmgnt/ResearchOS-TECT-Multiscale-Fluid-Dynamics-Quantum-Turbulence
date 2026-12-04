# Phase XII — spatial non-Newtonian and viscoelastic references

Dimensionless prescribed parallel periodic shear u=(sum A_k sin(ky),0,0) on y in [0,2π), with segmentwise amplitude scales and 32, 64 or 128 points. Material advection vanishes for this ansatz. Starting from C=I, Oldroyd-B conformation evolves as Cdot=L_v C+C L_v^T-(C-I)/λ. With g=∂u_x/∂y, Cyy=Czz=1, a=Cxy and b=Cxx-1 satisfy a'=g-a/λ and b'=2ga-b/λ. Both are advanced analytically across startup, reversal and cessation. Polymer stress τp=(ηp/λ)(C-I), solvent shear stress ηs g; normal stress difference and spatial stress power spectra are reported.

Polymer free energy is G/2(tr C-log det C-3), G=ηp/λ, and relaxation dissipation G/(2λ)(tr C+tr C^-1-6). The work identity dF/dt=τp:D-dissipation is checked pointwise at quadrature samples. Simpson quadrature (128 and 256 subintervals per segment) compares work, storage change and relaxation plus solvent dissipation. Positive conformation eigenvalues and stress Parseval are checked. Grid profiles are reported at segment ends using the left-hand velocity limit. A separate Carreau-form generalized Newtonian response uses the same prescribed shear; it is not combined with Oldroyd-B.

```sh
python -m tect_fluids.spatial_rheology run examples/spatial_rheology_reference.json --output spatial-rheology-run
python -m tect_fluids.spatial_rheology verify spatial-rheology-run
python -m unittest discover -s tests -p 'test_spatial_rheology.py' -v
```

No momentum feedback, general stress advection, pressure solver, material calibration, elastic instability, or empirical validation. Exact segment evolution is specific to this prescribed shear, not a solution of arbitrary coupled flow. Spatial stress power is not energy flux. Replay fingerprints prove local consistency only. Unified governance includes the synthetic reference without promoting the scientific claim.
