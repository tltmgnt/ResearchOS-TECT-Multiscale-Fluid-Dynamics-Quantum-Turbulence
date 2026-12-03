# Pinned mathematical and fluid measurement integration

The optional bridge executes actual upstream REMETHEON code at revision
[eec518c3842d8a45faf859582ef0e90500900704](https://github.com/tltmgnt/REMETHEON-AI/tree/eec518c3842d8a45faf859582ef0e90500900704).
It uses the documented exact Fourier–Galerkin engine and EFO observation API; it
does not install or claim release acceptance for the entire upstream platform.

## Run locally

From the installed fluid package checkout:

```sh
git clone https://github.com/tltmgnt/REMETHEON-AI.git ../REMETHEON-AI
git -C ../REMETHEON-AI checkout --detach eec518c3842d8a45faf859582ef0e90500900704
python -m tect_fluids.remetheon_bridge --checkout ../REMETHEON-AI --measurement examples/piv_observation.json --output bridge-report.json
REMETHEON_CHECKOUT=../REMETHEON-AI python -m unittest discover -s tests -p 'test_remetheon_bridge.py' -v
```

Requires Git and a trusted local upstream checkout. HEAD and the relevant source
file Git hashes are checked before execution. The isolated Python interpreter is
not a sandbox; do not execute untrusted repositories. Upstream is a separately
reviewed component candidate, not a certified release. No runtime network or
API key is needed after checkout. Output must not exist.

## Scope

The exact four-mode Taylor–Green initial field is embedded in a 3D periodic
domain. Compare its exact energy, energy rate, gradient norm and transport
cancellation with the local FFT diagnostics. This is a cross-implementation
arithmetic comparison on a shared model, not an independent physical experiment.
No global regularity, arbitrary-time certificate or turbulence cascade is claimed.

The optional measurement record supports declared speed observations from PIV,
PTV, LDV and micro-PIV. SI m/s, positive standard uncertainty and explicit
source/timestamps are required. EFO serializes and replays that observation.
The supplied fixture is synthetic, not instrument data. No threshold hypothesis
or empirical PASS is inferred. There is no implicit mapping between physical
units and the nondimensional benchmark. The uncertainty is declared, not
estimated or independently verified.

The bridge report retains the upstream certificate, exact scalars, EFO export,
pin, comparisons, and unresolved TECT/empirical gates. The canonical ResearchOS
runtime remains disconnected; no automatic claim promotion is implemented.
