# Quantum-fluid reference evolution

This phase evolves a dimensionless conservative defocusing Gross–Pitaevskii model on the periodic square [0,2π)². It is a bounded mean-field reference for a coherent order parameter, not a calibrated helium model or a general quantum turbulence simulator.

```sh
python -m tect_fluids.quantum run examples/quantum_plane_wave.json --output quantum-plane-run
python -m tect_fluids.quantum verify quantum-plane-run
python -m tect_fluids.quantum run examples/quantum_vortex_quartet.json --output quantum-vortex-run
python -m tect_fluids.quantum verify quantum-vortex-run
```

The equation is i ∂t ψ = −(1/2) Δψ + g |ψ|² ψ. Fourier split-step Strang evolution applies half nonlinear, full kinetic, and half nonlinear phase steps. Positive g represents the defocusing reference. Two prescribed smooth periodic initial fields are supported: a unit-density plane wave and sin(x)+i sin(y), normalized to mean density one. The latter has four phase zeros with two positive and two negative windings. It is not a steady equilibrium vortex state. A half-cell shift avoids placing the initial zeros at sample vertices.

Diagnostics include mean density (normalized norm), density extrema, current Im(conj(ψ)∇ψ), kinetic energy 1/2 mean |∇ψ|², interaction energy g/2 mean |ψ|⁴, and energy/norm drift. The discrete norm is preserved by the split operators up to floating point error. Energy is not exactly conserved by the integrator; the bounded drift check is a numerical acceptance criterion for these fixtures. The high-wavenumber norm screen is descriptive, not an error estimate or dealiasing guarantee.

Phase circulation is estimated by summing wrapped phase increments around positively oriented periodic grid plaquettes. Cells with small vertex density, near-π increments, or unresolved integer sums are flagged rather than assigned a winding. The convention is dimensionless circulation 2π times integer charge for resolved loops, with no claim that physical vortex cores are fully resolved. No trajectories or reconnections are inferred. Sampled winding can miss subgrid pairs. The report preserves signed charges and unresolved counts.

Tests compare the exact plane wave, initial vortex quartet, one time-step refinement, split-step reversal, ambiguous phase samples and replay. These are synthetic checks, not independent experimental or general mathematical validation. No finite-temperature two-fluid dynamics, dissipation coupling, Kelvin-wave cascade or calibrated superfluid parameters are implemented. Quantum coherence is assumed by the model; adding kinetic energy to a classical fluid does not produce this state. No live TECT connection or claim promotion is asserted.

The evidence bundle includes input, JSON report, HTML review and SHA-256 manifest. Replay recomputes all files in the same numerical environment.
