# Planar fluid velocimetry and uncertainty

This offline module ingests already processed planar 2D, two-component velocity samples from a declared PIV, PTV, LDV or micro-PIV workflow. It does not extract vectors from images, control instruments, or infer the third velocity component.

## Execute
```sh
python -m tect_fluids.measurements analyze examples/planar_velocimetry.json --output measurement-run
python -m tect_fluids.measurements verify measurement-run
python -m unittest discover -s tests -p 'test_measurements.py' -v
```

The example is synthetic solid-body planar rotation with two snapshots; it is not experimental data. Input JSON schema version 1 requires source_id, method, data_kind (synthetic or declared_measurement), x_m and y_m coordinate lists, and frames. Each frame contains time_s, u_m_s and v_m_s nested matrices (rows=y, columns=x) and positive declared component standard uncertainties sigma_u_m_s and sigma_v_m_s. Axes must be increasing, uniform, and have at least three samples; times must increase. No missing vectors are silently interpolated. Limits are 128 points per axis, 32 frames, 131072 vector samples and 8 MiB input.

## Diagnostics

Specific resolved kinetic energy is half the spatial mean of u²+v². It excludes the unmeasured component. Planar vorticity is dv/dx−du/dy, planar divergence is du/dx+dv/dy, and planar enstrophy is half mean squared planar vorticity. Derivatives use interior centered differences without wrapping. The strain diagnostic is sqrt(2 S:S) for the planar symmetric strain tensor. Planar divergence alone does not certify 3D incompressibility.

For equal per-component standard uncertainty at every grid point, the triangle inequality in the standard-deviation norm gives upper bounds sigma_v/dx+sigma_u/dy for the vorticity estimate and sigma_u/dx+sigma_v/dy for planar divergence. These require no independence assumption; they are not confidence intervals, and exclude derivative discretization bias, spatial resolution, coordinate uncertainty and any unmodeled systematic effects.

Directional second-order structure functions use all valid nonwrapping pairs at lags of one to sixteen cells. Both longitudinal and transverse velocity increments are squared and averaged, without isotropy assumptions, noise subtraction or scaling-law fits. Pair counts are not independent sample counts. Multiple snapshots yield equally weighted resolved fluctuation energy about the pointwise snapshot mean; this is not a time-weighted or statistically converged turbulence estimate.

## Reproducibility and research acceptance

The report, input and HTML are hashed and replayed in the same numerical environment. The output directory must be new. Caller-declared source, uncertainty and instrument method are not authenticated. Missing third-component motion, independent reproduction and empirical validation remain explicitly unresolved. No spectral flux, fractal dimension or infinite scale range is inferred. The REMETHEON scalar EFO bridge remains separate; no canonical TECT connection or claim promotion is asserted.
