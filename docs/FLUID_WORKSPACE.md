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
