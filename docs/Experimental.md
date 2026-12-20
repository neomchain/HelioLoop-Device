# Experimental tandem checks

See [two additional open datasets](Spectral.md) and the [MR281 pairing audit](Pairing.md). The historical tests below retain all four expected failures.

**Nine of 13 checks pass. All three devices miss at least one preset limit.** Two GaInP/GaAs devices test electrical assembly on independent measurement sweeps. A GaAs//Si device tests extraction of operating points and integration of measured external quantum efficiency (EQE). These comparisons use measured subcell behavior as input. They leave predictive accuracy of the drift–diffusion, optical transfer and EQE solvers open.

Run these commands in a source checkout with the project dependencies installed.

```console
python -m validation.experimental.check
python -m pytest -q -rx tests/test_experimental.py
```

The [replay](../validation/experimental/check.py) verifies [source checksums](../validation/experimental/sha256.json), prints JSON and exits 1 on any failed criterion. It runs offline. The tests track each of the four known misses as a strict expected failure. See the [full report](../validation/experimental/results.json) and [preset limits](../validation/experimental/criteria.json). These absolute limits are engineering targets. They do not estimate measurement uncertainty. The [previous series benchmark](../TANDEM.md) remains separate.

| Device | Quantity | Absolute error | Limit | Result |
|---|---|---:|---:|---|
| WB417, 2T | Voc (mV) | 23.845 | 15 | **Fail** |
| | Jsc (mA/cm²) | 0.07655 | 0.55 | Pass |
| | FF (percentage points) | 1.02383 | 1.5 | Pass |
| | Efficiency (percentage points) | 0.23329 | 0.25 | Pass |
| | Voltage RMSE, 10–90% Jsc (mV) | 18.748 | 25 | Pass |
| MS874, 3T | Efficiency (percentage points) | 0.08018 | 0.25 | Pass |
| | Bottom voltage RMSE (mV) | 34.390 | 25 | **Fail** |
| | Top voltage RMSE (mV) | 18.032 | 25 | Pass |
| MR281, 4T | Maximum Voc (mV) | 8.595 | 15 | Pass |
| | Maximum Jsc (mA/cm²) | 3.923 | 0.55 | **Fail** |
| | Maximum FF (percentage points) | 0.07032 | 1.5 | Pass |
| | Combined efficiency (percentage points) | 2.20134 | 0.25 | **Fail** |
| | Maximum EQE-integrated Jsc (mA/cm²) | 0.00445 | 0.55 | Pass |

## GaInP/GaAs measurements

[Geisz et al., Cell Reports Physical Science 2, 100677 (2021)](https://doi.org/10.1016/j.xcrp.2021.100677) describe the measurements, current-density convention and series constraint. The [eight original CSVs](../validation/experimental/pvcircuit/) come from [PVcircuit notebook data at commit 5db41a0](https://github.com/NatLabRockies/PVcircuit/tree/5db41a0a6dadab3742aa08a63807a3120927c7c8/notebooks/notebook_data). The [BSD 3-Clause notice](../validation/experimental/pvcircuit/LICENSE.txt) accompanies them. The corresponding [WB417](https://github.com/NatLabRockies/PVcircuit/blob/5db41a0a6dadab3742aa08a63807a3120927c7c8/notebooks/WB417_3T.ipynb) and [MS874](https://github.com/NatLabRockies/PVcircuit/blob/5db41a0a6dadab3742aa08a63807a3120927c7c8/notebooks/MS874_3T.ipynb) notebooks identify the measured files and supply the common-contact resistances of 2.3 and 0.3 Ω cm². These are published model inputs for the same devices, which limits independence. HelioLoop performs no fit.

For each device the JA and JB files contain measured currents from a voltage sweep. Only the two cuts with the other port shorted supply the input curves. The VA and VB files contain voltages from a separate current sweep and supply the comparison data. As in [PVcircuit's CSV loader](https://github.com/NatLabRockies/PVcircuit/blob/5db41a0a6dadab3742aa08a63807a3120927c7c8/pvcircuit/iv3T.py), row labels specify port A (bottom) and column labels port B (top). Densities use the full device area. At 100 mW/cm², the numerical power density in mW/cm² equals efficiency in percent.

For each input point, subtract the signed common drop R(JA + JB) from each raw voltage using A/cm². Reverse the signs of both voltage and current for port B and, for MS874, port A. This makes delivered current negative in HelioLoop. Pool adjacent nonincreasing current samples in voltage order, replacing each pooled block with its mean voltage and current. This produces invertible branches from noisy plateaus without changing the raw files. Missing pairs are omitted. Every voltage comparison stays inside the measured current range.

### WB417 in series

With the middle contact open, JA = −JB and the terminal voltage is VA − VB. The common resistor carries zero current. The source sweeps yield 18 top and 40 bottom knots for `series_curve`. The measured reference uses the open-circuit sample, linear interpolation across the zero-voltage crossing, and the largest measured power sample.

| Quantity | Measured | Assembled |
|---|---:|---:|
| Voc (V) | 2.482520 | 2.506365 |
| Jsc (mA/cm²) | 12.274735 | 12.198188 |
| FF (%) | 79.073155 | 78.049327 |
| Efficiency (%) | 24.095389 | 23.862103 |

The top and bottom branches overestimate open-circuit voltage by 13.101 and 10.744 mV. The voltage criterion covers 20 interior samples. Across all 25 generating samples, RMSE rises to 48.286 mV. The difference between shorted-partner inputs and open-partner outputs can include subcell coupling and sampling effects.

### MS874 with a shared return

The 13 top and 21 bottom knots feed `shared_contact`. Its optimized efficiency is 27.765201% against the current map's sampled peak of 27.845385%. The map uses −JA VA − JB VB. Sampling the model only on the covered measurement grid gives 27.428491 mW/cm², so the peak comparison is sensitive to grid spacing.

The voltage test includes 713 of 764 points where both ports generate or sit at a boundary. The other 51 have JA of 11.5, 12 or 12.5 mA/cm², beyond the reconstructed bottom branch. The worst covered bottom error occurs at JA = 11 and JB = 0 mA/cm², with −0.82394 V predicted against −0.95023 V measured. Holding JA at 11 while varying JB changes the measured bottom voltage by **98.4 mV even after subtracting the contact drop**. A model with a fixed bottom curve and only a resistive common contact cannot reproduce this dependence. The experiment does not isolate its cause.

## MR281 predeployment laboratory measurements

Credit DOE/NLR/ALLIANCE. [Springer et al., NLR Data Catalog (2026), DOI 10.7799/3026700](https://data.nlr.gov/submissions/324) provide the [three original CSVs](../validation/experimental/nlr/) in `data/lab_reference/MR281_igor_{IV,STC,EQE}.csv` of archive version 1. Keep the [full dataset notice](../validation/experimental/nlr/LICENSE.txt) with copies under the [catalog license](https://data.nlr.gov/node/324/license). See also [Springer et al., PRX Energy 5, 023014 (2026)](https://doi.org/10.1103/cmw1-vsbd). This check excludes outdoor sweeps and PVcircuit simulation outputs.

The IV inputs are the `aperture` and `5BL` column pairs with 131 and 101 complete points. The catalog describes laboratory current density under simulated AM1.5G. We interpret the current columns as mA/cm², convert to A/cm², apply HelioLoop's `metrics` and sum independently tracked maxima using one incident power. The STC table gives 22.545% and 9.0459%, totaling 31.5909%. The IV curves yield 22.54912% and 6.84045%, totaling 29.38956%.

**The Si comparison is unresolved.** The sample at effectively zero volts gives 12.888 mA/cm² directly, against 16.811 in the STC table. The measured grid peak is 6.84040 mW/cm². Peak interpolation changes that by less than 0.00005 mW/cm². The bottom STC label `ISFH_Si101_3_5B_JscL` differs from the IV label `5BL`. Matching area normalization, optical filtering and measurement conditions are unconfirmed. No rescaling was applied. This cross-file disagreement cannot establish an error in the power optimizer.

For each of four measured EQE curves, interpolate the 181 samples from 350 to 1250 nm onto the bundled ASTM G173 AM1.5G photon bins, use zero outside the measured band, and sum charge times incident photons times EQE. Compare with that file's AM1.5G row.

| Curve | Reported Jsc (mA/cm²) | Integrated Jsc (mA/cm²) |
|---|---:|---:|
| Top stacked | 28.91 | 28.90606 |
| Bottom stacked | 12.13 | 12.13152 |
| Top laminated | 24.02 | 24.02445 |
| Bottom laminated | 9.34 | 9.33987 |

This agreement checks spectrum integration. The EQE file describes several configurations and its integrals do not stand in for the STC table.
