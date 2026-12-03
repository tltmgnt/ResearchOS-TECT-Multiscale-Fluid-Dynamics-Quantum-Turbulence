# Finite-scale fluid geometry and intermittency

Analyze processed planar velocity vectors using the Phase III SI measurement schema. This module measures geometry on the sampled fluid field only; no inference of unmeasured fine scales.

```sh
python -m tect_fluids.geometry analyze examples/geometry_rotation.json --output geometry-run
python -m tect_fluids.geometry verify geometry-run
```

- Orthonormal 2D Haar velocity decomposition reports detail energy at each dyadic support and coarse energy, normalized to half mean squared velocity. Square power-of-two grids only; no silent cropping or padding. The coefficient-energy sum is checked against direct energy.
- Swirling strength is the magnitude of the imaginary eigenvalue of the local planar velocity-gradient matrix (zero when its eigenvalues are real). Central derivatives use interior points. Excursion masks use 25%, 50%, 75% of the observed peak, with four-neighbor connected components and nonperiodic box occupancy. These are threshold-sensitive instantaneous regions, not verified material vortices or tracks. Areas are cell-count estimates and centroid indices refer to the interior grid. Thresholds are descriptive, not confidence levels.
- Absolute vorticity mass is partitioned into dyadic boxes on an isotropic square dyadic interior grid. Renyi entropies for q=0,1,2,3 are reported with scale and occupied box count. Generalized dimensions are intentionally null: the finite entropy table alone does not establish scaling. A grid incompatible with the method is explicitly unavailable.
- Directional longitudinal/transverse absolute increment moments of orders 1–4 and flatness are calculated over nonwrapping valid pairs. Zero increments give null flatness. Moments have SI units (m/s)^q. No isotropy, noise removal, statistical independence, or universal scaling is assumed.
- The declared vorticity standard-uncertainty bound is carried forward from Phase III; uncertainty in swirl, moments and partition statistics is not estimated. Wavelet bands represent energy distribution, not energy transfer or flux. No fractal exponent or cascade is inferred.

The included solid-body rotation example has known swirl and constant velocity gradients. Unit tests additionally cover random Haar closure, uniform mass entropy, zero fields, connected components and bundle tampering. These are synthetic software checks, not empirical validation.

Reports contain the exact input, JSON diagnostics, escaped offline HTML and a hash manifest; verification recomputes all files in the same numerical environment. The output directory must be new. Canonical TECT remains disconnected and scientific claims remain UNVERIFIED.
