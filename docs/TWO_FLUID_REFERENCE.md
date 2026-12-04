# Phase XIII — phenomenological finite-temperature two-fluid reference

On a nondimensional periodic transverse shear domain, both components have velocity along x and depend only on y through cosine modes. Normal and superfluid density fractions f and 1-f are fixed positive inputs. They motivate a finite-temperature two-component reference but are not inferred from temperature or material data. For each wavenumber k:

    n' = -nu k^2 n - drag/f (n-s)
    s' = drag/(1-f) (n-s)

Mass-weighted variables yield a symmetric negative semidefinite generator, advanced by eigendecomposition and exponential factors. The zero mode conserves total mean momentum; with zero viscosity, relative velocity decays as exp(-drag t/[f(1-f)]). With zero drag, the normal component follows viscous decay while the superfluid component stays constant.

Kinetic energy is half the density-weighted mean squared velocity. Integrated modal Gram products are calculated analytically from exponential factors, yielding normal viscous loss, drag loss and signed drag work on each component. The sum of the latter is minus drag loss. Both separate component and total energy balances are checked, alongside nonnegative loss and mean momentum conservation. Output includes modal amplitudes, component spectra, relative velocity RMS and time histories.

```sh
python -m tect_fluids.two_fluid run examples/two_fluid_reference.json --output two-fluid-run
python -m tect_fluids.two_fluid verify two-fluid-run
python -m unittest discover -s tests -p 'test_two_fluid.py' -v
```

This is linear isotropic drag, not vortex-dependent HVBK dynamics. No temperature or entropy evolution, second sound, quantized vortex motion, material calibration, nonlinear turbulent cascade or validation is established. The two-fluid reference does not couple to the Gross-Pitaevskii solver. Kinetic losses are not resolved heat. The unified TECT study includes the synthetic report with zero-weight uncertain evidence; hashes only establish local replay consistency.
