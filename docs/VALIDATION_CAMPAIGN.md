# Phase XXIV — scientific validation campaign framework

This is infrastructure for external scientific review, not a completed independent validation campaign. The baseline remains the synthetic unified study (schema 11, eighteen cases). No external researcher was recruited, no experimental data was acquired, and no claim is promoted by this module.

## 1. Baseline and mathematical audit

Run the existing unified study and its canonical verifier with the pinned ResearchOS and REMETHEON checkouts as documented in UNIFIED_STUDY.md. Then run:

```sh
python -m tect_fluids.campaign unified-run --output campaign-run
python -m tect_fluids.campaign unified-run --submission reviewer.json --output review-intake
```

The campaign reads the local bundle, checks its file and report fingerprints using evidence_view, and independently recomputes selected scalar expectations without running the primary solvers. It extends the original 19-metric reproduction audit with classical and multiscale analytical energies, 3D and adaptive initial conditions and budget identities, initial filament geometry/linking, coupled rheology energy, and thermal two-fluid identities. For the committed fixtures there are 47 selected metrics across eleven cases: 39 input-derived reference metrics and eight reported-balance checks. Seven cases remain outside the selected audit. Reported-balance checks use primary report quantities and are not independent trajectory calculations. Initial geometry and scalar metrics do not validate evolution.

The original reproduction-v1 protocol remains unchanged. The campaign protocol lists input-derived metric IDs and numerical agreement limits; reported-balance checks are not requested as independent external calculations. Tolerances are fixed numerical comparison limits, not experimental uncertainties. Each case separately records software status, selected audit status, and external review status. NOT_ASSESSED is not PASS. A local successful exit means the selected metrics match, no reported software failure and a recorded replay match; it is not certification and does not newly execute canonical replay.

## 2. External submission and review

A reviewer should obtain the exact baseline, independently implement the required reference calculations, record the implementation hash, method, environment and conflicts, and submit numerical values keyed by the IDs in protocol.json. The required submission fields and seven review items are listed in the generated protocol. Each review item has disposition SUPPORTED, NOT_SUPPORTED or NOT_ASSESSED, a nonempty rationale and artifact_sha256 (a SHA-256 string or null; required for SUPPORTED). These are declarations. The tool does not fetch or verify artifact bytes, verify signatures, authenticate identity, establish independence or approve a reviewer.

Reviewers should be outside the implementation team, disclose conflicts, and use an independently controlled environment and separately derived code. Retain software revisions, lockfiles, raw outputs and negative findings. A human review coordinator must verify identities, conflicts, artifact bytes, provenance, method applicability and reproducibility before recording any acceptance through a separate authorized governance process. Do not treat a matching numeric submission as sufficient.

## 3. Case-specific outstanding validation

| Case | Outstanding independent work |
|---|---|
| classical | Full field and decay verification against analytic solution |
| multiscale | Independent spectral and finite-scale calculations |
| measurement | Traceable PIV calibration, measurement covariance and processing verification |
| geometry | Independent geometric and wavelet diagnostics |
| evolution | Independent time-dependent 2D reference and convergence |
| rheology | Constitutive parameter calibration and stress histories |
| quantum | Independent wavefunction evolution and vortex diagnostics |
| remetheon | Independent upstream replay and interpretation review |
| spatial | 3D field and discrete topology verification |
| benchmark | Source and independently specified model applicability |
| multifractal | Independent estimator and sampling uncertainty |
| spatial_rheology | Independent conformation history and energy budget |
| two_fluid | Separate component dynamics and calibrated applicability |
| navier_stokes3d | Independent nonlinear trajectory and resolution study |
| filaments | Independent integration, link and writhe quadrature refinement |
| coupled_rheology | Independent coupled tensor trajectory and positivity study |
| thermal_two_fluid | Physical closure review and calibrated thermodynamics |
| adaptive | Independent temporal/global spatial error study |

## 4. Experimental campaign

Phase XXI's Dryad PIV/COMSOL source catalog is not a measured-data run. Acquire and fingerprint original files, verify version and licensing, confirm geometry/header/unit mapping, calibration and uncertainty. The published numerical results are not TECT predictions. A geometry-matched TECT solver and independently preregistered comparison protocol are necessary before claiming model validation. Preserve failed and unmatched cases, document experimental covariance, model and discretization uncertainty, and report limits of applicability. No empirical thresholds are chosen after observing measurements.

## 5. Artifacts and assurance

The output includes audit.json, protocol.json, optional submission.json and intake.json, and a local fingerprint manifest. CI produces a campaign artifact from the synthetic baseline. It cannot authenticate source or reviewer declarations. Canonical TECT claims remain UNVERIFIED with zero-weight uncertain evidence; no new positive evidence or claim transitions are performed. The campaign's seven uncovered cases, full-trajectory validation, experimental acquisition and independent review remain outstanding.
