# Phase XXII — parallel simulation ensembles

This module runs independent bounded Phase XVI 3D Navier–Stokes cases using a spawned process pool. The serial and parallel executions share the same solver, inputs, ordering and numerical comparison rules. It supports 2–12 jobs, 1–4 workers, 1–3 repetitions, at most 40 steps and 10 sample intervals per job, and an aggregate grid-point step budget. It does not distribute the FFT or spatial domain of a single simulation.

```sh
python -m tect_fluids.ensemble run examples/ensemble_reference.json --output ensemble-run
python -m tect_fluids.ensemble verify ensemble-run
python -m unittest discover -s tests -p 'test_ensemble.py' -v
```

The runner records actual end-to-end wall-clock timings using a monotonic performance counter, alternates serial/parallel order across repeats, and reports median timings, their ratio and nominal worker efficiency. Each parallel repetition starts a fresh pool; startup, imports and data serialization count toward elapsed time. Small jobs can be slower in parallel. The thread-related environment, logical CPU count and software/platform versions are recorded, not controlled. To make a controlled experiment, set native thread limits before starting Python, use a dedicated machine, record CPU allocation and repeat with larger valid workloads. CI is a smoke benchmark, not a stable performance environment or a speedup gate.

The worker computes a digest of its final normalized complex Fourier coefficients in little-endian contiguous complex128 representation. It returns only the report, coefficient digest, shape and payload size, not the full field. The sum of final coefficient payload sizes is reported separately from a concurrent final-field size proxy; neither measures actual peak memory or all communication overhead. This avoids returning full coefficient arrays, but no solver memory optimization or memory reduction versus a measured baseline is established.

Numerical comparison checks exact report and final-field hashes, configuration hashes, solver check outcomes and recursively compares report floats using relative tolerance 1e-9 and absolute tolerance 1e-12. Exact hash mismatch fails the same-environment benchmark even if report values agree numerically. This is not a cross-platform bitwise reproducibility promise. Parallel results are compared to serial within each repetition; repeated serial results are compared with the first serial run.

The output contains config.json, numerical.json, performance.json and manifest.json. Verification checks all recorded file hashes and reruns the serial baseline; it does not rerun timings or independently re-execute the recorded parallel comparisons. No authentication, independent scientific reproduction, empirical validation or production HPC certification is claimed. Unified study remains synthetic-only, unchanged at 18 cases/schema v11. The Phase XXI actual data acquisition blocker remains open.
