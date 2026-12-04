# Unified fluid reference study and governance

This offline workflow runs thirteen scoped reference analyses in one evidence bundle: classical, prescribed multiscale, planar measurement, geometry, classical evolution, homogeneous rheology, quantum evolution, REMETHEON exact reference/EFO, and 3D spatial reference topology. It does not couple their equations or treat dimensionless and SI energies as interchangeable.

## Execution

Install the fluid package, and obtain separately trusted pinned checkouts.

```sh
git clone https://github.com/tltmgnt/REMETHEON-AI.git ../REMETHEON-AI
git -C ../REMETHEON-AI checkout --detach eec518c3842d8a45faf859582ef0e90500900704
git clone https://github.com/tltmgnt/ResearchOs.git ../ResearchOs
git -C ../ResearchOs checkout --detach f0a0f42d09b532ae797e0497d8e089f21f7cb2cd
python -m tect_fluids.study --remetheon ../REMETHEON-AI --researchos ../ResearchOs run --examples examples --output unified-run
python -m tect_fluids.study --remetheon ../REMETHEON-AI --researchos ../ResearchOs verify unified-run
```

Both bridges check the revision and relevant source Git hashes; isolated Python subprocesses are not sandboxes. Only trusted upstream checkouts should be executed. No network is needed after installation/checkout. These pins do not certify upstream release readiness.

The report records each software check status separately. Measurement processing without an explicit check is NOT_ASSESSED, not PASS. The actual canonical TECT controller registers thirteen claims, transitions each to UNVERIFIED and attaches a compact report fingerprint as UNCERTAIN, zero-weight evidence. No independent validation or reproduction is claimed. The fixed year-2000 assessment interval is a deterministic governance fixture, not an assertion of observation time. The controller ledger is replayed and compared, and every bundle file is recomputed for verification. Source labels and hashes do not establish provenance or empirical truth.

Outputs: inputs.json, summary.json, reports.json, tect.json (scenario, ledger and report), review.html and manifest.json. An output directory must not already exist. Replay requires the same numerical environment and the same pins. The workflow only accepts explicitly synthetic measurement fixtures; caller labels are not authenticated. Independent measurement, material calibration, statistical uncertainty, model applicability review, and human scientific acceptance remain outstanding. No validated universal fluid model, cross-regime energy coupling, or operational approval is asserted.

Phase IX adds a spatial reference to the exact case inventory. Older eight-case bundles require their original revision for replay.

Phase X adds the synthetic dataset benchmark as a tenth case. Its comparison is descriptive (software status NOT_ASSESSED); the supplied error limit is not scientific validation. Schema version 3 requires its matching revision for replay.

Phase XI adds an exact dyadic mass reference with descriptive velocity moments. Software PASS applies to the mathematical mass construction, not fitted physical slopes. Unified schema version 4 requires its matching revision for replay.

Phase XII adds a prescribed periodic spatial rheology reference. Its checks address exact segment evolution and energy diagnostics, not momentum-coupled flow or calibrated material validity. Unified schema version 5 requires its matching revision for replay.

Phase XIII adds the linear two-fluid shear reference. Checks cover modal evolution and component kinetic energy budgets, not thermodynamic or vortex-dependent quantum-fluid validity. Unified schema version 6 requires its matching revision for replay.

Phase XVI adds a nonlinear periodic 3D Navier–Stokes case, increasing the unified inventory to fourteen. Schema version 7 requires its matching revision for replay. The separate reproduction audit covers four cases, with ten not assessed; no new external reproduction is asserted.

Phase XVII adds regularized vortex filaments as the fifteenth unified case. Schema version 8 requires its matching revision for replay. Eleven cases remain outside the four-case separate reproduction audit.

Phase XVIII adds the coupled Oldroyd-B reference as the sixteenth case. Schema version 9 requires its matching revision for replay. Twelve cases remain outside the four-case separate reproduction audit.

Phase XIX adds a phenomenological thermal two-fluid reference as the seventeenth case. Schema version 10 requires its matching revision for replay. Thirteen cases remain outside the four-case separate reproduction audit.

Phase XX adds the adaptive Fourier reference as the eighteenth case. Schema version 11 requires its matching revision for replay. Fourteen cases remain outside the separate four-case reproduction audit. Spatial threshold exhaustion remains a separate diagnostic rather than evidence of physical resolution.
