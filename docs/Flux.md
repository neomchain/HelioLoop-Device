# Independent frequency-domain comparison

**All six native comparisons remain open for physical terminal excitation.** The dominant discrepancy follows a specific difference in the right hole boundary condition. The diagnostic drive is confined to the validation code. See [physical AC implementation](Admittance.md), [fresh SCAPS experiments and reverse-engineering evidence](NativeAC.md), the [prior contact interventions](Controls.md) and the [strict comparison](Verification.md).

## Original and independent equations

The [SCAPS introduction](https://users.elis.ugent.be/ELISgroups/solar/projects/scaps/SCAPS%20introduction.pdf#page=12) uses a positive-frequency exponential and an equivalent parallel circuit. We compare signed Y = G + iωC. The units are S/cm², rad/s and F/cm² respectively. A raw two-wire impedance in Ω requires Y = 1/(A Z) for active area A in cm². The archived SCAPS impedances already include area normalization. Inverting the imaginary part as though it were a series capacitance is incorrect for the parallel convention.

The [independent solver](../validation/flux/run.py) uses the same DC state and grid, then builds a new AC system without the production residual derivative, terminal gradients or AC mass matrices. It covers uniform material homojunctions with neutral SRH and finite carrier speeds. There are two relative density perturbations per node and three unknowns at each face, the dimensionless potential drop and both carrier currents. A single sum of voltage drops replaces the electrostatic gauge. With w = Δψ/VT and B(w) = w/(exp(w)−1), the flux laws before differentiation are

```text
Jn = q μn VT/h [nR B(w) − nL B(−w)]
Jp = q μp VT/h [pL B(w) − pR B(−w)]
```

Here h is the center-to-center distance in cm. The reference differentiates the two functions analytically, uses series expansions near w = 0, and includes free-carrier storage, explicit SRH derivatives, Gauss's law and signed contact exchange. For unit AC excitation the total current at each face is −δJn − δJp + iωεVT δw/h. We report all faces' deviation from the measured terminal and independently reverse the physical stack, bias and beam. The separate [uniform-film calculations](NativeAC.md) remove the common DC junction solution from the test.

## What the two drives test

The physical right contact sets δJp = q Sp δp at finite exchange speed. The diagnostic holds the right hole electrochemical drive fixed while applying a unit electrostatic perturbation. In these variables that adds q Sp p/VT to the right hole boundary equation. This is a different experiment. It preserves the DC point, geometry and all transport parameters. It tests the effective boundary condition without asserting how a proprietary program is coded.

[Prespecified limits](../validation/flux/criteria.json) and [all 84 samples](../validation/flux/results.json) cover seven bias and seven frequency samples per device. The shared 0 V, 100 kHz point is present in both scans. The maximum absolute disagreement of the two physical formulations was 6.15 × 10⁻¹⁴ S/cm² or less. The maximum face imbalance was below 5.1 × 10⁻¹⁵ S/cm². Reversing the stack changed Y by less than 2.1 × 10⁻¹³ S/cm². These measurements are numerical cross-checks on this mesh, with no implied experimental precision.

The diagnostic matches every original C–V, G–V and C–f comparison within the original native bounds. G–f fails on the perovskite at 1 MHz. The [new impedance exports](../validation/acprobe/frequency.json) explain why. The G column reads 10⁻¹² S/cm², reciprocal impedance gives −1.90693 × 10⁻⁴ S/cm², and the diagnostic predicts −1.90371 × 10⁻⁴ S/cm². The original G value remains in the report and in the acceptance run.

| Device | Diagnostic maximum C–f error from fresh Z, nF/cm² | Diagnostic maximum G–f error from fresh Z, µS/cm² |
|---|---:|---:|
| Silicon | 0.0000963 | 28.7873 |
| Silicon dark | 0.000000263 | 0.17374 |
| Silicon half flux | 0.0000482 | 14.4726 |
| CdTe | 0.0000198 | 0.05060 |
| CIGS | 0.0000267 | 0.26737 |
| Perovskite | 0.0000368 | 0.32156 |

No sign clipping, response scaling or replacement of reference data is used. The split-reservoir experiment explains the observed response to within the numerical targets when compared to signed impedance. It cannot establish that this is the intended physical measurement. The opposing orientations of the original data still impose mutually incompatible capacitance targets on a reflection-invariant two-terminal solution. A corrected or independently characterized terminal experiment is necessary for device-level validation.

## Reproduction

```sh
python -m validation.flux.run > flux.json
python -m pytest -q tests/test_flux.py tests/test_native_ac.py tests/test_ac04.py
python -m validation.audit --statistics legacy-25.9mV --strict --output strict.json
```

The last command returns a failing status. Native remeasurement is optional. The archived datasets suffice for all offline comparisons.
