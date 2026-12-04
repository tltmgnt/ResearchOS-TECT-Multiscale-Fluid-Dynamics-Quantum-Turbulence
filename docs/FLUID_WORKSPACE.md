# TECT Fluid Lab

Local browser workspace for the existing fluid-only reference and measurement modules. Run from a reviewed repository checkout:

```sh
python -m pip install .
tect-fluid-lab --examples examples
```

Open http://127.0.0.1:8765/ in your browser. Stop with Ctrl+C. The app is not hosted, and does not listen on public interfaces. Choose one of nine reference analyses, optionally supply a processed planar measurement JSON for measurement or geometry, then run. Charts are computed from actual returned model diagnostics. Download includes inputs, result, charts, and input/report SHA-256 fingerprints. These fingerprints are not independent validation or a signed evidence bundle. The full unified REMETHEON/TECT study remains a separate CLI workflow; the browser does not execute upstream checkouts.

The server uses a bounded single-request-at-a-time local HTTP server, strict host and origin checks, explicit endpoints, no remote resources, no shell execution or arbitrary file access from the browser, no persistence, and a request-size limit. This is not authentication or a hardened multiuser service; do not expose it through a proxy. The local process and supplied examples directory must be trusted. Uploads are processed in memory; downloaded files are stored by the browser at the user's discretion.

Reference physics, measurement method limits, and empirical validation boundaries remain unchanged. A PASS is a scoped software check, NOT_ASSESSED means no explicit check, and all scientific claims remain UNVERIFIED. No live instrument acquisition, real-time physical sensor stream or cross-regime energy equivalence is implemented.

Tests exercise all nine analysis cases directly, HTTP routes, same-origin rejection, invalid cases, measurement restrictions and report integrity fields. Browser interaction and accessibility require separate manual review.

Phase IX adds 3D spatial reference shell energies and Q excursion component charts, not interactive 3D rendering.

## Phase XIV — advanced workspace

The workspace offers thirteen local analysis choices (including a separate plane-wave fixture). Benchmark, multifractal, spatial rheology and two-fluid charts retain their own units and scopes. The standalone unified study contains thirteen cases including REMETHEON rather than the separate plane-wave option. No upstream code runs in the browser server.

The spatial view uses the actual computed periodic speed, vorticity magnitude and Q arrays, subsampled to 16³. Change slice normal, slice index, quantity, rotation and relative magnitude threshold. The projection is a depth-sorted point preview, not a volumetric reconstruction or isosurface; Q is signed, with negative and positive values distinguished by color. The preview is included in local downloaded analysis JSON but not the unified study report, preserving its existing schema and fingerprints.

Start with `tect-fluid-lab --examples examples --study-bundle PATH` to inspect an existing trusted local unified study directory. The server checks the fixed file inventory, file SHA-256 values, case report hashes, and unverified claim/zero-weight uncertain evidence status. It exposes a read-only summary via `/api/evidence`; no arbitrary file path is accepted from HTTP clients, and raw input files are not served. The recorded replay flag is not a new replay, provenance authentication, or independent validation. Each selected bundle file is bounded to 16 MiB. Run the existing unified CLI verifier for actual deterministic replay.

Tests cover local API, field preview shape and reference values, hash tampering and the real unified bundle inspection when upstream checkouts are available. Manual browser and accessibility testing remain outstanding.

Phase XVI adds a fourteenth local analysis option for 3D Navier–Stokes evolution with time histories and instantaneous final shell transfer/flux charts. This does not add time-dependent volumetric rendering.

Phase XVII adds a fifteenth local option with filament lengths, writhe and linking time histories. Full sampled centerline coordinates are available in report JSON; the workspace does not yet render a time-dependent filament animation.

Phase XVIII adds a sixteenth local option with kinetic and elastic energies, exchange/dissipation and conformation positivity charts for the bounded 2D Oldroyd-B solver.

Phase XIX adds a seventeenth local analysis option with reduced temperature, density fractions, kinetic/thermal energy and entropy charts. These are dimensionless synthetic model outputs, not calibrated measurements.

Phase XX adds an eighteenth local analysis option with grid resolution, accepted timestep, estimated local error, outer-band enstrophy fraction and kinetic energy charts.

Phase XXIII adds time-dependent scalar isosurface and slice previews for fixed/adaptive 3D evolution, and stored filament centerline playback. See [volumetric visualization](VOLUMETRIC_VISUALIZATION.md). The workspace response schema v2 separates sampled sequence data from the unchanged scientific report for the evolution cases.
