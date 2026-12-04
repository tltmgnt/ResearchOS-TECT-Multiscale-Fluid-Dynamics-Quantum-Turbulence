# ResearchOS / TECT — Multiscale Fluid Dynamics and Quantum Turbulence

An offline, bounded computational research prototype for fluid properties, viscous decay, multiscale vortex geometry, spectral diagnostics, rheology and quantum phase topology. It separates physical hypotheses from software checks and keeps empirical acceptance explicitly unresolved.

## Quick start

Python 3.11+ and NumPy. No external service or account required.

```sh
python -m venv .venv
source .venv/bin/activate
python -m pip install .
python -m unittest discover -s tests -v
tect-fluids run examples/taylor_green.json --output reference-run
tect-fluids verify reference-run
tect-fluids run examples/multiscale.json --output multiscale-run
tect-fluids verify multiscale-run
```

Open either run's review.html locally for a shell-energy plot and full diagnostics. Each bundle contains config.json, report.json, review.html, manifest.json. Output directories must be new. Replay recomputes every file; Python/NumPy versions and numerical environment matter. Hashes do not establish source authenticity or prevent replacement of the entire bundle. Exit 0 means scoped software checks pass (or replay matches); 1 means a computed check failed; 2 means invalid input, output conflict or replay mismatch.

## Implemented

- Exact periodic 2D incompressible Taylor–Green decaying velocity field and analytic energy/dissipation checks.
- Prescribed multiscale divergence-free streamfunction snapshot with vorticity, enstrophy, energy and a discrete shell spectrum.
- Parseval, divergence and spectral closure diagnostics.
- Vorticity excursion box occupancy across grid scales; separate finite Sierpinski carpet fixture.
- Dimensionless Newtonian and Carreau shear-thinning constitutive curves.
- Discrete phase winding on synthetic loops; no quantum dynamical claim.
- Versioned local research reports, deterministic replay, evidence limitations and CI.

## Scientific boundaries

No observed inertial-range cascade, spectral flux, multifractal exponent or physical infinite fractal is claimed. A static multiscale spectrum does not demonstrate nonlinear transfer. The analytic 2D vortex solution is not 3D turbulence. A phase-loop winding is not evidence of superfluidity. Quantum fluids and highly viscous fluids are distinct physical regimes; adding kinetic energy does not make water a superfluid. The package does not model extreme compressible/reactive flow, molecular dynamics, or equipment. All quantities in the fixtures are nondimensional.

ResearchOS status is a local evidence record, not a connected shared runtime, not external reproduction, and not a certification.

[Methods and scope](docs/METHODS.md) · [ResearchOS integration](docs/INTEGRATION.md)

Apache-2.0; original LICENSE retained.

## REMETHEON exact mathematical verification (optional)

The [pinned integration guide](docs/REMETHEON_BRIDGE.md) describes the actual upstream Fourier–Galerkin cross-check and EFO fluid measurement records. This uses a shared synthetic reference and does not confer empirical validation or release acceptance.

## Planar fluid measurement analysis

The [measurement workflow](docs/MEASUREMENT_METHODS.md) analyzes processed SI velocity fields, planar derivatives, declared uncertainty bounds and directional structure functions. Run `python -m tect_fluids.measurements analyze examples/planar_velocimetry.json --output measurement-run` and `python -m tect_fluids.measurements verify measurement-run`. The example is synthetic; physical validity is not inferred.

## Finite-scale fluid geometry

The [geometry workflow](docs/FLUID_GEOMETRY.md) adds orthonormal Haar energy bands, planar swirl excursions, connected components, box occupancy, finite-scale Renyi entropies and directional increment moments. Run `python -m tect_fluids.geometry analyze examples/geometry_rotation.json --output geometry-run` and `python -m tect_fluids.geometry verify geometry-run`. No fractal dimension or spectral flux is inferred.

## Time-dependent classical fluid reference

The [evolution workflow](docs/FLUID_EVOLUTION.md) advances a bounded 2D periodic incompressible Newtonian model using dealiased Fourier derivatives and RK4, with energy/enstrophy balance and discrete shell transfer diagnostics. Run `python -m tect_fluids.evolution run examples/evolution_taylor_green.json --output evolution-run` and `python -m tect_fluids.evolution verify evolution-run`. No 3D or physical turbulence validation is claimed.

## Non-Newtonian and linear viscoelastic references

The [rheology workflow](docs/FLUID_RHEOLOGY.md) compares Newtonian and Carreau-form constitutive responses, exact homogeneous Maxwell stress histories, oscillatory moduli and energy budgets. Run `python -m tect_fluids.rheology run examples/rheology_reference.json --output rheology-run` and `python -m tect_fluids.rheology verify rheology-run`. It is not a spatial non-Newtonian CFD solver or calibrated material model.

## Quantum-fluid reference evolution

The [quantum workflow](docs/QUANTUM_FLUID.md) implements a bounded periodic defocusing Gross–Pitaevskii reference with split-step evolution, norm and energy diagnostics, and sampled signed phase winding. Run `python -m tect_fluids.quantum run examples/quantum_vortex_quartet.json --output quantum-vortex-run` and `python -m tect_fluids.quantum verify quantum-vortex-run`. No physical quantum turbulence or material calibration is claimed.

## Unified fluid reference study and governance

The [unified study guide](docs/UNIFIED_STUDY.md) connects thirteen scoped reference analyses to actual pinned REMETHEON and canonical ResearchOS/TECT replay. Claims remain UNVERIFIED; the workflow does not establish empirical validation or physical coupling across models.

## TECT Fluid Lab — local browser app

Install with `python -m pip install .`, run `tect-fluid-lab --examples examples` and open http://127.0.0.1:8765/. The [workspace guide](docs/FLUID_WORKSPACE.md) explains model selection, computed charts, processed fluid measurement uploads and downloadable research results.

## Phase IX — 3D spatial reference fields

The [spatial research guide](docs/SPATIAL_FLUID.md) covers ABC decay, Taylor–Green initial data, prescribed multiscale snapshots, 3D spectra, helicity, Q excursions and periodic voxel topology. The spatial case is included in unified governance replay and Fluid Lab. No general 3D solver or validated turbulence is claimed.

## Phase X — experimental dataset ingestion and comparison

The [benchmark guide](docs/EXPERIMENTAL_BENCHMARKS.md) describes offline processed SI velocity CSV ingestion, declared provenance, exact raw fingerprints and collocated affine reference comparison. Only the synthetic fixture enters unified governance; external datasets remain unverified in separate bundles.

## Phase XI — statistical multifractal characterization

The [multifractal statistics guide](docs/MULTIFRACTAL_STATISTICS.md) describes exact synthetic dyadic mass partition checks, generalized dimensions, directional velocity moments and finite-window slope sensitivity. No physical multifractal law or inertial range is established.

## Phase XII — spatial non-Newtonian and viscoelastic references

The [spatial rheology guide](docs/SPATIAL_RHEOLOGY.md) describes exact tensorial Oldroyd-B conformation in prescribed periodic parallel shear, independent Carreau response, energy and stress power diagnostics, and deterministic replay. No general coupled CFD or empirical validation is claimed.

## Phase XIII — phenomenological two-fluid reference

The [two-fluid guide](docs/TWO_FLUID_REFERENCE.md) describes linear periodic normal and superfluid shear modes with fixed density fractions, viscous loss, isotropic drag and component kinetic energy budgets. No temperature calibration, HVBK vortex dynamics or empirical validation is claimed.

## Phase XIV — advanced local research workspace

Run `tect-fluid-lab --examples examples` to explore thirteen local analysis choices, computed charts, sampled 3D field slices and projected points. Optional `--study-bundle PATH` inspects local bundle fingerprints and recorded claim states without executing upstream code. See [workspace guide](docs/FLUID_WORKSPACE.md). No browser automation, full-volume isosurface rendering or empirical validation is claimed.

## Phase XV — reproduction and validation infrastructure

The [reproduction guide](docs/INDEPENDENT_REPRODUCTION.md) describes a separately implemented 19-metric scalar audit of four reference cases and a fixed external submission protocol. Run `python -m tect_fluids.reproduction unified-run --output reproduction-audit`. This is not independently conducted research or empirical acceptance. All claims remain unverified; the fifteen-phase software roadmap does not certify scientific or production readiness.

## Phase XVI — nonlinear 3D incompressible Navier–Stokes

The [3D evolution guide](docs/NAVIER_STOKES_3D.md) describes bounded dealiased Fourier RK4 evolution, ABC decay, nonlinear Taylor–Green dynamics, vortex stretching and discrete energy/enstrophy budgets. The unified study now contains fourteen cases (schema v7); the selected reproduction audit remains limited to its original four cases. No general continuum convergence or empirical validation is claimed.

## Phase XVII — vortex filament dynamics and topology

The [filament guide](docs/VORTEX_FILAMENTS.md) describes regularized Biot–Savart RK4 evolution, signed linking and writhe estimates, and bounded geometry/refinement checks. Unified study schema v8 contains fifteen cases; the external reproduction audit still covers its original four. No reconnection or certified knot invariants, physical core resolution, or empirical validation is established.

## Phase XVIII — momentum-coupled viscoelastic flow

The [coupled rheology guide](docs/COUPLED_RHEOLOGY.md) describes bounded periodic 2D Oldroyd-B evolution, stress feedback, tensor advection and elastic energy exchange. Unified study schema v9 contains sixteen cases. No general high-Weissenberg stability or empirical validation is claimed.

## Phase XIX — thermally coupled two-fluid reference

The [thermal two-fluid guide](docs/THERMAL_TWO_FLUID.md) describes an illustrative temperature-dependent density closure, spatial shear modes, dissipative heating and entropy production. Unified study schema v10 contains seventeen cases. No calibrated helium equation of state, vortex-dependent friction or empirical validation is claimed.

## Phase XX — adaptive multiscale computation

The [adaptive guide](docs/ADAPTIVE_MULTISCALE.md) describes global Fourier-grid promotion, RK4 step doubling, local temporal error control, outer-band enstrophy indicators and work proxies. Unified schema v11 contains eighteen cases. No local adaptive mesh, global error guarantee or measured speedup is claimed.

## Phase XXI — public experiment benchmark workflow

The [public experiment guide](docs/PUBLIC_EXPERIMENT_BENCHMARK.md) identifies a published Dryad PIV/COMSOL dataset and implements an offline, hash-bound paired flow-rate ratio comparison with exact condition matching and reported-spread sensitivity. The [source catalog](examples/public_benchmark_source.json) contains publication metadata and download links, not actual measurements. The raw source downloads could not be verified during implementation; mappings and measured-data execution remain outstanding. No TECT solver validation is claimed.

## Phase XXII — parallel simulation ensembles

The [parallel ensemble guide](docs/PARALLEL_ENSEMBLES.md) describes spawned process pools, serial/parallel comparison of numerical reports and final Fourier field digests, measured wall-clock timings, payload size diagnostics and serial replay. No distributed FFT, measured peak memory reduction or guaranteed speedup is claimed. The unified synthetic study remains unchanged.

## Phase XXIII — time-dependent 3D visualization

The [volumetric visualization guide](docs/VOLUMETRIC_VISUALIZATION.md) describes actual accepted-state scalar capture, periodic marching-tetrahedra isosurfaces, synchronized slices and available shell spectra, and filament playback with common sequence bounds. Local workspace schema v2 adds separate visualization hashes. The unified study remains at 18 cases/schema v11. Full browser validation, GPU ray casting and certified surface topology are not established.

## Phase XXIV — scientific validation campaign framework

The [validation campaign guide](docs/VALIDATION_CAMPAIGN.md) extends selected mathematical auditing, separates analytic references from reported-balance identities, and provides baseline-bound external review intake. Independent reproduction, measured-data acquisition, authenticated review and empirical acceptance remain outstanding; the unified synthetic study and original reproduction protocol remain unchanged.

## Phase XXV — integrated research release candidate

Version `0.2.0rc1` is a proposed release candidate, not a published or production-approved release. See [release engineering and qualification](docs/RELEASE_CANDIDATE.md), [security boundaries](SECURITY.md) and [changelog](CHANGELOG.md). The selected Python 3.11/3.12 reference profile uses pinned NumPy and build tool versions. CI builds wheel and sdist, tests installed artifacts and generates a separate integrated qualification report. The unified 18-case study and all UNVERIFIED scientific claim states remain unchanged. Actual experimental acquisition and independent scientific review remain outstanding.
