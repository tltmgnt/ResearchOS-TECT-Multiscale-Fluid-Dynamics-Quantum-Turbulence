# Phase XI — statistical multifractal reference characterization

The module separates exact mathematical mass partitions from descriptive statistics of planar velocity data. The deterministic positive four-weight dyadic measure uses 3–7 levels. At level j, scale r=2^(-j), partition sum Z(q)=sum(m_i^q)=(sum(w_i^q))^j, and tau(q)=-log2(sum(w_i^q)). Generalized dimensions are D(q)=tau(q)/(q-1), with the Shannon limit D(1)=-sum(w_i log2(w_i)). Orders 0 through 4 are implemented. These exact checks do not establish a multifractal fluid.

For processed SI planar velocity snapshots, calculate directional vector-increment absolute moments of orders 1–4 on dyadic lags no larger than half the sampled axis (maximum 32 cells). Full-window and endpoint-omission log-log fits require at least three positive moment values; zero or insufficient windows are unresolved. Report sample counts, slopes, log-fit residual RMS and descriptive frame-to-frame ranges. Overlapping increment pairs are not independent. No confidence intervals, inertial-range detection, physical intermittency law, singularity spectrum or negative moments are claimed. The deterministic affine fixture expects slopes equal to moment order.

```sh
python -m tect_fluids.multifractal run examples/multifractal_reference.json --output multifractal-run
python -m tect_fluids.multifractal verify multifractal-run
python -m unittest discover -s tests -p 'test_multifractal.py' -v
```

The synthetic cascade software status is separate from physical scaling validity. The unified study accepts only the synthetic measurement fixture label; externally supplied measurement data stays in a local bundle and remains unverified. Hashes and deterministic replay do not establish provenance or independent reproduction.
