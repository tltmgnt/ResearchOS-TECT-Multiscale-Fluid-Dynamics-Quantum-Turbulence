# Phase XV — reproduction and scientific validation infrastructure

The local audit inspects the fixed unified study bundle inventory and hashes, then calculates 19 selected scalar metrics across four cases without calling their primary analysis functions. This is a separate algorithmic reference, not independent research: it shares the repository, equations and synthetic fixtures.

Coverage: spatial energy, enstrophy and helicity; dyadic mass tau and generalized dimensions at q=0–4; affine benchmark sample count and vector RMSE via scalar CSV calculations; two-fluid final time, normal and superfluid energy and mean momentum via a direct scalar 2x2 matrix exponential rather than eigendecomposition. All other cases remain NOT ASSESSED by this audit. Tolerances are fixed at 1e-10 absolute plus 1e-8 relative to the reference. These are numerical agreement thresholds, not empirical uncertainty bounds.

```sh
python -m tect_fluids.reproduction unified-run --output reproduction-audit
python -m tect_fluids.reproduction unified-run --submission external.json --output reproduction-comparison
```

The audit writes a report, protocol and manifest; optional submission adds its canonical bytes and a comparison report. The protocol lists mandatory metric IDs, fixed tolerances and submission fields. An external researcher should independently derive or implement the metrics, record the implementation SHA-256, environment, method and reviewer identifier, and supply metrics keyed by ID. The submission must target the exact baseline manifest SHA-256. An example submission is not evidence of independent execution. The implementation hash and reviewer identity are declarations, not verified signatures.

A matching comparison never promotes a claim, registers positive evidence, or certifies the model. The output always requires human review. A genuine validation campaign still needs independent researchers, source and license authentication, experimental measurements, calibration traceability, uncertainty propagation, applicability review, and documented independent acceptance. Run the canonical unified verifier separately for actual replay. Do not edit a bundle during audit; the local directory must be trusted. No network acquisition or scientific certification is performed.

Phase XXIV adds a separate [validation campaign framework](VALIDATION_CAMPAIGN.md) with expanded selected metrics, explicit unassessed cases and review declarations. The original protocol and four-case audit remain unchanged.
