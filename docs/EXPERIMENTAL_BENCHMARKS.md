# Phase X — offline dataset ingestion and benchmark comparison

This adapter accepts caller-supplied processed planar two-component velocity CSV, not raw camera frames or remote downloads. A dataset manifest declares source URI, license, instrument, calibration, processing, method, coordinate frame, dataset ID, data kind, raw SHA-256, and a supplied affine reference. These are declarations, not authenticated provenance.

Required exact CSV header:

```
time_s,x_m,y_m,u_m_s,v_m_s,sigma_u_m_s,sigma_v_m_s
```

Use SI, complete uniform common Cartesian grids, unique space-time points, 3–128 coordinates per axis, 1–32 frames, up to 131072 points and 2 MiB raw UTF-8 CSV. Both component standard uncertainties must be positive and constant within a frame. No interpolation, missing-value replacement, unit conversion, or silent duplicate resolution. Input bytes must match the declared digest; the bundle retains those bytes as UTF-8 text, as well as the processed-data hash.

The reference is u(x)=offset+gradient·(x-origin), a two-component time-independent affine velocity field. The supplied manifest fixes parameters and vector RMSE limit for a run; it does not prove independent calibration or preregistration. The comparison computes component bias, component RMSE, vector RMSE, vector mean absolute norm error, maximum vector error and descriptive component-uncertainty-normalized RMS residuals. Aggregate vector RMSE weights all sampled points equally. No probability, chi-square test or confidence interval is inferred.

```sh
python -m tect_fluids.benchmarks run examples/benchmark_rotation.json --output benchmark-run
python -m tect_fluids.benchmarks verify benchmark-run
python -m tect_fluids.benchmarks ingest manifest.json measured.csv --output declared-run
```

The example package is fully synthetic and includes an example manifest. For external data, extract/adapt its manifest, declare actual provenance, provide the independently specified reference and calculate the SHA-256 of the original CSV. The ingest command returns exit 0 for a completed comparison even outside the declared limit; inspect comparison_status in the report. Exit 2 means invalid input or replay mismatch.

No actual experimental dataset is distributed or claimed validated. The unified synthetic-only study exercises the fixture and registers a zero-weight UNCERTAIN claim record. External data stays in a separate local bundle; it is not automatically registered as validation evidence. Independent source/license review, calibration traceability, model applicability, uncertainty propagation, reference selection review, and independent reproduction remain required.

## Phase XXI companion

See [public experiment benchmark workflow](PUBLIC_EXPERIMENT_BENCHMARK.md) for a separately scoped comparison of published PIV and numerical midplane flow-rate ratios, with explicit geometry and header mapping and unknown-correlation spread sensitivity. This does not relax the planar vector schema above, and does not add external measurements to the synthetic unified study.
