# Why the published tandem curve still fails

The [original comparison](../TANDEM.md#published-series-assembly-benchmark) remains open. The series circuit delivers 32.293809 mW/cm² from the two tabulated terminal curves. The [Mendeley Data v1 archive](https://doi.org/10.17632/v8jhf7r6tf.1) reports 32.70% under one sun, consistent with a nominal input of 100 mW/cm². A change of voltage convention brings the maximum closer but increases the full-curve error. **No single constant series-resistance adjustment can reconcile the two stages**, even allowing any monotone interpolation through the samples within the existing rounding allowances.

## Which data belong together?

We checked the original RAR by SHA-256 and verified both [reference files](../validation/tandem/README.md) byte for byte. The [archived observations](../validation/reconstruction/archive.json) summarize additional files by Paz Totolhua et al., distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/), and include derived comparisons.

- Both stage-1 SCAPS definitions specify three silicon layers with thicknesses 0.5, 200 and 10 µm. Even `Perovskite Top subcell.def` has this stack. The definitions differ in parameters including enabled series resistance, 0.15 and 0.10 Ω cm² respectively. Individual material files exist, but loading these definitions as supplied cannot reproduce the stated top device.
- The stage-6 workbook stores exactly the same 182 numeric cells as the CSV when read as binary64, with 59 top and 32 bottom pairs and no formulas. The separate thickness scan reports 21.56786 and 21.56896 mA/cm² at 250 nm and 130 µm. Interpolating the CSV at zero terminal voltage gives 21.567868 and 21.568963 mA/cm², within 0.00001 mA/cm² of that scan. The stage-4 curves describe standalone cells under different conditions.
- The 30 numeric rows of stage 7's power file agree with the archived voltage grid and with voltage times current to 0.000001 mW/cm². The 32.7033 mW/cm² peak is consistent across the exports. This confirms the arithmetic only.
- The archive README calls for Python interpolation in SCAPS 3.3.11 post-processing. It gives no source code or interpolation rule. The README names a manuscript for *Computational Materials Science*. The related [Paz Totolhua et al. article in *Processes*, section 3.7 and Table 2](https://doi.org/10.3390/pr14091415) describes adding voltages at common current. Its TiO₂ case uses 200 nm and 278 µm absorbers, 19.02 mA/cm² and 29.76% efficiency. Its results cannot substitute for this dataset's 250 nm and 130 µm case. We located no higher-resolution matched J–V export in either source.

## Internal and external voltage

[SCAPS manual §4.5](https://scaps.elis.ugent.be/SCAPS%20manual%20most%20recent.pdf#page=61) describes stepping internal voltage and reporting external voltage after applying series resistance. The stage-1 definitions specify positive current into the device. Stages 6 and 7 use positive delivered current, as shown by the decreasing current versus voltage curves and positive output power. With delivered current density I in mA/cm² the relation is

```text
Vint = Vterminal + 0.001 I Rs
```

Assume the first stage-6 point represents zero internal bias. Dividing its negative terminal voltage by delivered current in A/cm² and rounding to one significant digit gives 1.0 and 0.1 Ω cm². Applying these fixed values recovers a 20 mV internal grid across all 91 points to within 5.490 and 5.044 µV respectively. The standalone curves also agree with this grid from 0.54 V and 0.20 V to within 4.620 and 5.095 µV. This supports the voltage convention. In particular the inferred top resistance differs from the silicon definition carrying the top filename. No stage-7 data entered the choice of resistances.

| Inverse linear interpolation | Terminal sum | Internal sum hypothesis |
|---|---:|---:|
| Maximum I × V (mW/cm²) | 32.293809 | 32.756157 |
| Voltage at 20.3 mA/cm² (V), archived 1.611 | 1.584554 | 1.606884 |
| Voltage RMSE over 23 samples through 20.3 mA/cm² (mV) | 17.039 | 3.417 |
| Voltage RMSE over all 30 samples (mV) | 138.939 | 147.883 |
| Excess at 21.4 mA/cm² (mV) | 493.232 | 516.772 |

The internal sum omits I²R dissipation. Its maximum does not measure delivered terminal power. These calculations leave the [acceptance criteria](../validation/tandem/check.py) and simulator unchanged.

## Ruling out any fixed correction

For each positive archived current use the [existing monotonicity bounds](../validation/tandem/diagnose.py) to enclose the stage-6 sum S. Allow ±0.00001 in both stage-6 coordinates and ±0.0005 in both stage-7 coordinates in V and mA/cm². Test the hypothesis V₇ = S + 0.001 I R, allowing either sign of R. The extremal ratios 1000 (V₇ − S) / I at the four corners of the difference and current intervals give conservative outer bounds. The intervals ignore correlations, which can only enlarge the allowed set.

At 18 mA/cm² the upper bound on S is 1.66043 V against an archived 1.673 V. The correction requires R ≥ 0.67053 Ω cm². At 21.4 mA/cm² the lower bound on S is 1.37642 V against 0.898 V, requiring R ≤ −22.33218 Ω cm². The sets are disjoint. This result does not establish which data or procedure generated stage 7.

Resolving the discrepancy requires the matched SCAPS exports actually used for the tandem calculation and the post-processing script, including the voltage convention and any changes near short circuit. A corrected perovskite definition would also be needed to reproduce the original device run.

## Reproduce the audit

From the repository root, run the offline diagnostics and tests.

```console
python -m validation.reconstruction.check
python -m pytest -q tests/test_reconstruction.py
```

The first command combines the archived observations with a fresh calculation from the checked-in curves. To verify those observations, extract the single RAR file from the [Mendeley v1 ZIP](https://data.mendeley.com/public-api/zip/v8jhf7r6tf/download/1) and pass its path to the following command. It requires a RAR-capable libarchive tar. Windows tar was used here. On systems with GNU tar, pass `--tar bsdtar` if installed.

```console
python -m validation.reconstruction.archive path/to/source.rar
```

The [archive checker](../validation/reconstruction/archive.py) reads only the pinned archive, streams selected files without installing them and compares its output to the recorded JSON. It exits nonzero on a mismatch. No SCAPS execution is involved.
