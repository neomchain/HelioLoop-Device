# Independent checks of tabulated trap capture

The [three calculations](../validation/capture/run.py) met all 15 [limits set before evaluation](../validation/capture/criteria.json) on Windows. The [recorded values](../validation/capture/results.json) use synthetic materials and no fitted parameters. Run both commands from the repository root.

```sh
python -m validation.capture.run
python -m pytest -q tests/test_capture_review.py tests/test_capture_inputs.py
```

| Maximum error or ratio | Observed | Limit |
|---|---:|---:|
| Occupation, absolute | 5.22e-15 | 1e-7 |
| Charge in units of q per local site | 5.11e-15 | 1e-7 |
| Pair rate vs. either carrier, relative | 7.22e-15 | 2e-7 |
| AC correction, relative row norm | 5.84e-12 | 2e-6 |
| Equilibrium pair rate, cm⁻³ s⁻¹ | 0 | 1e-8 |
| Graded charge per nominal site | 1.64e-14 | 2e-11 |
| Graded pair rate relative to peak | 3.08e-15 | 2e-11 |
| Integrated site count, relative | 1.97e-14 | 2e-11 |
| Cell Gauss balance, C/cm² | 6.37e-23 | 1e-14 |
| Cell carrier balance, A/cm² | 1.96e-17 | 1e-8 |
| DC current spread, A/cm² | 2.86e-17 | 1e-8 |
| AC terminal mismatch, relative | 3.74e-13 | 1e-6 |
| Zero-frequency conductance vs. DC derivative, relative | 9.52e-10 | 2e-5 |
| Largest change from 40 to 80 cells, relative | 0.0017655 | 0.005 |
| Ratio of successive mesh changes | 0.35123 | 0.65 |

## Independent energy integration

A five-row table gives different electron and hole cross sections. The reference interpolates them in eV from the intrinsic level and multiplies by 1.2 × 10⁷ and 7.6 × 10⁶ cm/s respectively, scaled by √(330/300). Each level has two states. A full transition matrix with a normalization row gives their stationary probabilities. The reference subtracts each carrier's emission from capture separately.

Adaptive Gauss–Kronrod integration in energy includes the table corners and distribution mode. Each integral is divided by the integrated distribution weight. The center is 0.011 eV. The uniform half-width is 0.106 eV, the Gaussian standard deviation is 0.032 eV and all exponential scales are 0.023 eV. The Gaussian spans four standard deviations on each side. Exponential tails span six scales in each supported direction. The solver uses 32 Gauss–Legendre nodes per panel.

The local test prescribes n/nᵢ = exp(1.4) and p/nᵢ = exp(0.8). At angular frequencies 10³ and 10⁵ rad/s it solves the full harmonic state equations, subtracts the static perturbation, then integrates the charge and carrier corrections over energy. The comparison removes the static Jacobian and mobile charge storage from the solver matrix. Errors use each reference row's infinity norm. A separate dark equilibrium solve checks net recombination.

## Spatial grading and transport

Two defect families share a film behind a trap-free layer. One is a donor with a narrow peak spanning fractional depths 0.213 to 0.25. The other has three coupled charge states and a different depth profile. Adaptive quadrature integrates each profile over nonuniform cells. The layer multiplier, when present, is sampled at each midpoint. Its product with the cell mean can differ from the integral of the continuous product. The inventory check therefore uses a constant layer multiplier. Independent values of the charge and carrier rate per site give two linear equations for the two sheet inventories. An [additional AC test](../tests/test_capture_review.py) checks active and inactive regions of the three-state center.

The transport run uses the graded film alone at 40 mV and 5% of the model illumination. It compares displacement flux with cell charge, and both carrier current differences with net pair production. The terminal AC check includes displacement at 10 Hz, 10 kHz and 10 MHz. Four independent DC solves spaced 1 mV apart give the central fourth-order conductance estimate. For 20, 40 and 80 cells, the mesh metric is the largest relative change in current, integrated recombination or complex admittance at 10 kHz. Each change uses the finer value as denominator.

## Boundary found during review

A separate input probe originally accepted a uniform band spanning ±0.55 eV in a symmetric 0.96 eV gap. Both two-point quadrature nodes at ±0.318 eV fell inside the gap. The engine now checks the full distribution support before sampling. The [input tests](../tests/test_capture_inputs.py) cover this case and an out-of-gap tabulated discrete level.

These results test the stated examples. Mesh changes measure sensitivity to resolution. They give no universal error bound. The cases do not establish measured cross sections, material calibration, or agreement with an external simulator.
