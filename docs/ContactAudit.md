# What the spatial AC exports measure

All six physical AC comparisons remain open. The new observation concerns the **reported** admittance. A simple arithmetic average of the printed total current over the native grid reproduces the signed inverse impedance in all 28 profiles. It can hide substantial spatial variation in the total current. The simulator still uses charge-conserving physical terminal conditions.

## Paired experiments

The [plan](../validation/doped/illuminated_criteria.json) preceded 12 new zero-bias runs at 300 K. Each C–f sweep used one calculation, then exported the frequency, spatial AC and DC band tables without changing the operating point. The last point was 100 kHz. The [numeric archive](../validation/doped/light_native.json) includes the two ends of the grid, the adjacent cell information, input and export hashes and six Reverse Engineering Anything comparisons. The normalized numerical files changed in every mirror pair. The probe checks deck identity, actual bias, temperature, frequency, electrode and beam. DC and AC row coordinates agreed exactly. Across all 60 frequency points the maximum C and G differences from the corresponding frozen curves were 3.0 × 10⁻¹¹ nF/cm² and 7.345 × 10⁻⁸ S/cm². This checks repeatability of the external calculation. No frozen input was replaced.

For density c at the operating point and equilibrium density c₀, invert the finite-speed boundary under the Boltzmann law. In thermal units and the spatial table's orientation, E = (c/c₀)(ψ + F) − ψ + s J/(1000 q S c₀), where s is −1 at the left and +1 at the right, J is the carrier current in mA/cm², S is the exchange velocity in cm/s and q is the SI elementary charge. The opposite hole population and charge signs cancel. Displacement current enters only the terminal balance. This inversion assumes that the contact value of current is exported. A first-face value can introduce an offset. Results are conditional on that distinction, the contact populations, and the physical constants. The [independent review](IlluminatedReview.md) tests face location, charge rounding, current reference, tabulation precision and alternative interpretations.

* [At 100 kHz](../validation/doped/illuminated_results.json) the right majority-hole channel in each original orientation is consistent with E = 0 and incompatible with E = 1. The five illuminated reflected right minority channels cannot discriminate those alternatives. The ratio c/c₀ reaches 2.1 × 10¹⁷. Six-decimal potential output cannot recover an order-one residual from such terms. Preserve all incompatible and unresolved channels. Only reflected dark silicon supports the four-channel fixed-hole diagnostic with both terminals consistent.
* [At 1 MHz](../validation/doped/results.json) the original 16 dark fixtures locally agree with the fixed-hole diagnostic. Eleven also pass the terminal consistency check. No physical four-channel hypothesis passes. See the [independent dark review](DopedReview.md) and [plan](../validation/doped/criteria.json).
* Under illumination, omitting the voltage term at the operating density in the earlier [flux comparison](Flux.md) differs from keeping a reservoir at its equilibrium target. They coincide at equilibrium. An effective split drive is a diagnostic, with no claim about a particular implementation.

## Spatial current and the impedance observable

The [aggregation plan](../validation/doped/spatial_criteria.json) compares the printed complex total J divided by 1000 × 0.0259 V with Y = 1/Z. Keep the signed real part and extract parallel C = Im(Y)/(2πf). At a layer boundary count both material-side rows. A trapezoidal rule gives their common interval zero width. Require a maximum relative error of 10⁻⁶, without a floor. The 100 kHz observation led to a [prospective prediction](../validation/doped/holdout_criteria.json) on a fresh set of 16 dark 1 MHz runs. Archived dark endpoints were known in advance. The new spectra and endpoints reproduced those archives exactly.

| Maximum relative difference | 100 kHz, 3,294 rows | 1 MHz, 2,600 rows |
|---|---:|---:|
| Mean of contact values | 7.7724 | 0.61271 |
| Arithmetic mean of all rows | 1.500 × 10⁻⁷ | 2.651 × 10⁻⁷ |
| Spatial integral divided by thickness | 0.85971 | 0.04841 |
| Median of each quadrature | 0.89514 | 0.04809 |

The [full results](../validation/doped/spatial_results.json) and independent decimal computation identify one common convention among the four tested. Possible alternative algorithms remain. Every local carrier-plus-displacement sum is consistent with its printed total at the available resolution. An unknown zero exponent leaves its component unconstrained. Taking differences of **individually printed totals** and subtracting their rounding intervals still leaves a spatial spread above twice the terminal limit on all six original devices and five dark n-left junctions. For dark silicon at 100 kHz it exceeds 18 times |Y|. A mean can reproduce an exported measurement while failing local continuity. This observation does not justify averaging away a solver error or assigning a cause inside a closed program.

## Mesh and boundary tests

The [seven-frequency runs](../validation/doped/frequency_results.json) used a separate mixed flux formulation and both drive laws. None of 16 passed every physical gate. Only the six single films passed all diagnostic gates. Every double layer missed the initial 80 to 160 cell step criterion. The [follow-up](../validation/doped/refinement_results.json) retained those misses. On flat and barrier junctions and their reflections the physical 320 to 640 step fell below 2.74 × 10⁻⁵ with approximately fourfold error reduction. Native disagreement persisted, including about 8.64 × 10⁻⁴ on the reflections. The diagnostic n-left step itself still exceeded 10⁻⁴. See the [first](../validation/doped/frequency_criteria.json) and [second](../validation/doped/refinement_criteria.json) plans.

## Reproduce

From the repository root, run each command separately. The scientific reports intentionally exit 1 on the recorded discrepancies. The regression tests check that the observations and failures are reproducible.

```sh
python -m validation.doped.check
python -m validation.doped.frequency
python -m validation.doped.refinement
python -m validation.doped.illuminated
python -m validation.doped.spatial
python -m pytest -q tests/test_doped.py tests/test_doped_review.py tests/test_illuminated_review.py
```

For optional Windows black-box replication use the same authorized local inputs as [the control study](Controls.md) and new output paths. No external software is needed for offline tests or normal application use. Adjacent NPZ files contain only the first ten spatial AC columns, with the schema given in the paired archive. Byte hashes of native exports can change with path and time.

```text
python -m validation.doped.probe --exe <local-exe> --template <local-def> --rea <local-rea.mjs> --output <new-folder>/light_native.json
python -m validation.doped.holdout --exe <local-exe> --template <local-def> --output <new-folder>/dark_native.json
```

The [16-case mesh and selector experiment](MeshReview.md) changed node count but left the first interval fixed. This still leaves the first-interval dependence unknown. Obtain a calibrated two-terminal measurement or corrected reference with known electrode excitation, current location and sign. Retain the six original AC failures, the fine-grid reflected conductance failures and strict SI checks.
