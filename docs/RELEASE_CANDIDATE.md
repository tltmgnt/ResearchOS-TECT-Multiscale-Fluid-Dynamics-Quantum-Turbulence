# Phase XXV — integrated research release candidate

Proposed version: 0.2.0rc1. This is a stacked draft, not a published release. The software qualification gate is separate from maintainer approval and scientific validation.

## Installation and package profile

Use Python 3.11 or 3.12 for the selected candidate reference profile. NumPy 2.2.6 and build tool versions in requirements/ are deliberately pinned for this profile, not claimed latest or free of vulnerabilities. Other compatible environments are not qualified by this profile. The requirements are version constraints, not a cryptographic lockfile. For stronger reproducibility retain hashes of platform-specific wheels, interpreter and OS details, and the exact source revision.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements/build-reference.txt -r requirements/reference-py311-312.txt
python -m build --no-isolation
python -m pip install --no-deps dist/*.whl
python -m pip check
tect-fluids-release environment
tect-fluids run examples/taylor_green.json --output reference-run
tect-fluids verify reference-run
tect-fluid-lab --examples examples
```

Examples and documentation are included in the source distribution; the wheel contains the Python package and local web assets. Keep a matching source checkout or extract the source distribution to obtain the examples directory. The wheel smoke CI runs outside the repository to avoid source import shadowing. CI builds both distribution types and tests the wheel and a wheel rebuilt from the sdist with the same tool profile; byte-identical build artifacts are not required. Artifacts are retained in GitHub Actions; no registry publish or release tag is created.

## Integrated qualification

Use trusted checkouts pinned to REMETHEON eec518c3842d8a45faf859582ef0e90500900704 and ResearchOS f0a0f42d09b532ae797e0497d8e089f21f7cb2cd. These adapters execute code from the supplied checkouts, not a sandbox. Follow UNIFIED_STUDY.md to generate the study and PARALLEL_ENSEMBLES.md for the ensemble.

```sh
tect-fluids-release qualify --study unified-run --ensemble ensemble-run \
  --remetheon upstream-remetheon --researchos upstream-researchos \
  --output qualification-run
```

The qualification command checks installed metadata and assets, the selected dependency profile, study inventory and pinned revisions, reruns canonical study verification, recomputes the selected mathematical audit and reruns the serial ensemble baseline. It checks the recorded parallel numerical results but does not newly rerun the parallel benchmark or verify timing observations. It emits qualification.json and manifest.json in a new directory. A successful exit means these bounded checks passed, not release approval or scientific acceptance. Use trusted immutable-by-convention bundles; hash checks do not authenticate their producer. No external reviewer or scientific claim is promoted.

## Maintainer release checklist

- Review and integrate the stacked draft PRs in dependency order, resolving conflicts; rerun CI on the actual final integration revision.
- Review the candidate license, dependency advisories and supply chain; use reviewed immutable action refs, platform-specific hash locks, and signed distribution provenance before publishing.
- Verify build, installed CLI and browser behavior on supported platforms, including accessibility and resource limits. Current CI is Linux only; no independent browser/security audit.
- Inspect the qualification and performance artifacts. Do not turn local timing ratios into general speedup claims.
- Document the known incomplete scientific work (Phase XXI raw data and matching model, Phase XXIV independent reviewers, seven unassessed audit cases, full convergence and experimental uncertainty).
- Obtain maintainer approval for a research-prototype release. Only then choose a tag and publication method; retain the prior revision and artifacts for rollback. A release may be scoped as a research prototype without empirical certification, but must make its limitations explicit.

No version tag, public release, package registry upload, main-branch merge, security certification or empirical validation is performed by this phase.
