# Independent physics checks for 0.3.0

The [six review calculations](../validation/review/run.py) met the [13 predefined limits](../validation/review/criteria.json) on the development host. [Recorded errors](../validation/review/results.json) include both the uniform power scan and the bound after resolving its sampling error. The [platform tests](../tests/test_cross_review.py) repeat the calculations and check the set of metrics. The limits refer to the specific problems below.

Run these commands from the repository root with the package and test dependencies installed. A normal Python interpreter with assertions enabled is required.

```sh
python -m validation.review.run
python -m pytest -q tests/test_cross_review.py
```

| Quantity | Maximum error | Limit |
|---|---:|---:|
| Dilute ion cell density divided by initial density | 0.002468 | 0.005 |
| Dilute ion centroid, µm | 0.0004212 | 0.001 |
| Screened ion density divided by initial density | 0.0001472 | 0.005 |
| Screened electrostatic potential, V | 3.51 × 10⁻⁶ | 5 × 10⁻⁵ |
| Optical reflection and transmission fractions | 5.28 × 10⁻¹⁶ | 2 × 10⁻¹¹ |
| Cell absorption divided by total incident photon flux | 3.51 × 10⁻¹⁶ | 2 × 10⁻¹¹ |
| Incident optical power, relative | 2.23 × 10⁻¹⁶ | 10⁻¹² |
| Recovered electron mobility, cm²/(V s) | 6.41 × 10⁻¹¹ | 10⁻⁴ |
| Terminal current fit RMSE, A/cm² | 3.79 × 10⁻¹⁵ | 10⁻⁹ |
| Optimum series resistance, Ω cm² | 0 | 10⁻⁵ |
| Optimum shunt conductance, S/cm² | 0 | 10⁻⁸ |
| Optimum power, conservative bound in W/cm² | 4.05 × 10⁻¹⁰ | 10⁻⁸ |
| Four-state AC correction, relative row norm | 3.04 × 10⁻¹⁵ | 10⁻⁹ |

## Blocking-ion transport

The dilute check starts with a uniform doubly charged ion population in a 1 µm slab under 30 mV. The applied field dominates screening. Write x for fractional depth, τ for time scaled by L²/D, r for zV/(2Vₜ) and c for normalized number density. The transformation y = exp(rx)c gives ∂y/∂τ = ∂²y/∂x² − r²y with y′ + ry = 0 at both ends. The stationary term and 30 decaying eigenmodes give the concentration at 0.7 s. Gauss quadrature provides independent cell means and the centroid. The comparison uses 48 cells and 0.01 s maximum time steps.

The screening check uses two opposite species at 6 × 10¹³ cm⁻³ each in a wide-gap slab under 50 mV. A separate continuous Poisson–Boltzmann boundary value solution determines the two normalization constants by requiring each integrated inventory to remain fixed. The reference neglects dilute electronic charge. Both species' profiles and the potential are compared after a 5 s hold on 80 cells. These tests cover blocking boundaries and quasistatic carriers. Reactive contacts, degradation and quantitative device hysteresis still need experimental checks.

## Coherent generation

The reference solves all forward and backward amplitudes at once by enforcing tangential field continuity in a three-film stack. It integrates the local dissipated power proportional to Im(ε)|E|² over each cell using 16-point quadrature, including the normal electric component for p polarization. Both beams illuminate the structure at 44° with distinct wavelengths, 507 and 712 nm. The checks cover both assignments of beams to faces, s and p polarization, nonuniform volumes, escape fractions, local absorption and total power. The beams are mutually incoherent. Scattering, diffuse incidence and phase-locked beams remain outside this comparison.

## Parameter extraction and power optimization

An analytical uniformly doped resistor with known series resistance and shunt conductance supplies 13 synthetic dark measurements for the mobility fit. The forward calculation uses three voltages. This checks a single identifiable parameter in a noiseless control.

For the silicon example, adding passive series resistance or shunt conductance reduces delivered power on the monotone generating branch. Hence the optimum is at the lower bounds of both parameters. The independent power estimate uses fresh drift–diffusion solves at all 17 internal biases at this boundary. It bypasses the optimizer's cached network transformation and maximum-power routine.

The first uniform scan used 500,001 terminal voltages over 0 to 9.243 V. It underestimated peak power by 7.9024 × 10⁻⁸ W/cm² and exceeded the 10⁻⁸ limit. Its 18.49 µV spacing missed the sharp maximum at a measured grid point near 0.44326 V. The revised check retains the full uniform scan and includes **all** original curve voltages. On each linear current segment, the absolute second derivative of power is twice the current slope. A gap h between grid points can hide at most max(|dJ/dV|) h²/4 in power. Comparing both ends of that conservative interval to the optimizer controls the sampling error. The original upper limit remains in force. This check concerns the piecewise-linear curve at the specified sampling density. Power convergence with respect to internal bias spacing and global optimality for free material parameters require separate studies.

## Charge-state kinetics

A direct four-state transition generator provides stationary probabilities by normalization. Solving its full complex linear system at angular frequencies 100, 1,000 and 100,000 rad/s gives the change from the static response. The reference compares the three local charge, electron and hole residual corrections for all three drive variables against the reduced occupation formulation. Errors use the infinity norm of each reference row. This verifies one interior center with unequal capture rates and degeneracies. It leaves absolute trap rates, transition energies and measured admittance spectra uncalibrated.
