# Independent spectral and operating-point arithmetic

## Review plan set before reading the worksheet values

Use the supplied workbooks for records 24419766 and 24201181. Check source identity using the deposited metadata and workbook digest. Inspect sheet labels, dimensions, units, pairing and physical orientation before calculation. Extract numerical pairs directly from worksheet XML. Preserve each complete contiguous trace, including duplicate coordinates and scan direction, without tuning points to the comparison. Check the independently extracted pairs against the corresponding archived arrays in their declared units. Exact worksheet values should agree to 10⁻¹² relative or absolute after unit conversion in double precision. Record any missing or ambiguous assignments.

Evaluate the ideal spectral current on the intersection of the measured EQE interval with the supplied ASTM G173 global spectrum. Use linear interpolation of each input on its own grid and exact integration of their product with wavelength over all knots. Require an independent quadrature agreement of 10⁻⁸ mA/cm² absolute. Never extrapolate. For each full current–voltage trace obtain Jsc at zero voltage by linear interpolation, Voc by the generating-branch zero of current, and the continuous maximum of delivered power on the measured generating quadrant by checking segment boundaries and interior stationary points. Require independent arithmetic agreement to 10⁻⁸ in V, mA/cm² and mW/cm², respectively. Flag unresolved multiple crossings or incomplete support. Compare individual subcells only when the workbook labels establish the assignment. Do not add separately optimized subcell power to infer a common operating point.

These checks address transcription and reproduction. A measured spectral residual, module mismatch or ambiguity in the experimental conditions remains separate from numerical agreement. No new physical acceptance criterion or substitution for the original benchmarks is introduced.

## Source and extraction checks

The deposited workbook checksums matched the supplied files for [Kaur, record 24201181](https://doi.org/10.5281/zenodo.24201181) and [Zhuang, Zhongyang and Chen, record 24419766](https://doi.org/10.5281/zenodo.24419766). Both datasets carry [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The [source manifest](../validation/spectral/sources.json) records the workbooks and SHA-256 values. The [archive](../validation/spectral/curves.csv) contains selected numerical pairs. The following analysis changes units, interpolates and computes derived quantities.

The independent XML reader follows each sheet's workbook relationship. It collects every row where **both** cells in a pair are numeric. All 1,529 row-number and coordinate pairs matched exactly across 13 traces. In Fig. 6 b and c some one-column trailing numbers have a missing partner marked with two dashes. They do not form J–V observations. The following checks concern these exact datasets.

- Fig.4C A:B descends in voltage while C:D ascends. Each has 110 distinct voltages, with positive delivered current near zero. The time series in F:G has different units and was excluded. Fig.4D has 88 points each for Si and PVSK on the shared wavelength grid.
- Fig. 6 b and c have 140 bottom, 145 top and 140 standalone J–V pairs each, with negative current near zero. Both E:F columns reproduce the same 145 top-cell coordinate pairs exactly. They cannot count as independent repetitions.
- Fig. S16 a has 61 ACIGS and 111 points for each CISe trace. Multiplying the standalone CISe EQE by the Fig. S16 b B:C top-cell transmission at identical wavelengths reproduces every filtered CISe EQE value to within 0.000008 percentage points. This is a derived spectral estimate. Its agreement with a J–V scan carries less independent information than another EQE measurement would.

## Operating points

All eight scans bracket zero voltage and have one generating-branch zero of current. The scan directions are retained in the archive. The calculation reverses decreasing voltage for interpolation and reports the magnitude of delivered current. For J(V) = aV + b the segment power is aV² + bV. A concave segment may have a maximum at −b/(2a) inside the generating quadrant. The standalone Si and both CISe traces reach their maxima between samples.

| Source | Jsc (mA/cm²) | Voc (V) | Vmp (V) | Jmp (mA/cm²) | Pmax (mW/cm²) |
|---|---:|---:|---:|---:|---:|
| Fig.4C A:B | 19.895430 | 1.872560 | 1.590000 | 19.083080 | 30.342097 |
| Fig.4C C:D | 19.894500 | 1.870904 | 1.590000 | 19.090460 | 30.353831 |
| Fig. 6 b Si bottom | 15.836440 | 0.665941 | 0.530000 | 14.116970 | 7.481994 |
| Fig. 6 b CIGS top | 19.957199 | 1.013760 | 0.844810 | 18.361340 | 15.511844 |
| Fig. 6 b Si standalone | 42.149900 | 0.703393 | 0.545967 | 37.191785 | 20.305469 |
| Fig. 6 c CISe bottom | 13.939960 | 0.516622 | 0.416845 | 12.203550 | 5.086987 |
| Fig. 6 c CIGS top | 19.957199 | 1.013760 | 0.844810 | 18.361340 | 15.511844 |
| Fig. 6 c CISe standalone | 41.245730 | 0.547585 | 0.417941 | 36.214965 | 15.135702 |

The independent Jsc, Voc and Pmax calculations agree with the [comparison code](../validation/spectral/check.py) within 4 × 10⁻¹⁵ in the listed units. These digits describe numerical agreement with piecewise-linear interpolation. They give no estimate of instrumental uncertainty.

## AM1.5G current

With wavelength λ in nm, irradiance I in W/(m² nm), and EQE E expressed as a percent, the collected current in mA/cm² is

```text
J = 10⁻¹² q/(hc) ∫ λ I(λ) E(λ) dλ
```

The wavelength conversion, percent conversion and conversion from A/m² to mA/cm² give the prefactor. Use the global tilted column of [ASTM G173](../helioloop_device/data/astmg173.csv) without renormalization. The numerical range suggests percent units for all five traces. The sheet headers alone do not confirm that scale. Split the integral at the union of the measured and irradiance knots within support. Each segment has a cubic integrand. Two-point Gaussian quadrature and Simpson's rule both integrate that polynomial exactly in real arithmetic.

| Trace | Support (nm) | Continuous J | Photon bins J | Bins minus continuous |
|---|---:|---:|---:|---:|
| Fig.4D Si | 330–1200 | 19.69904236 | 19.69915428 | +0.00011192 |
| Fig.4D PVSK | 330–1200 | 19.95483081 | 19.95599600 | +0.00116519 |
| Fig. S16 a ACIGS | 300–900 | 20.98653713 | 20.98655499 | +0.00001785 |
| Fig. S16 a CISe standalone | 300–1400 | 39.96452976 | 39.96451122 | −0.00001854 |
| Fig. S16 a CISe filtered | 300–1400 | 14.24602730 | 14.24599625 | −0.00003105 |

All current columns are in mA/cm². The two exact quadratures agree to within 10⁻⁸. The independent discrete calculation applies the trapezoid rule on the raw irradiance nodes with zero sampled EQE outside support. It reproduces the declared photon bins within 10⁻⁸. **None of the five discrete results agrees with the continuous integral at 10⁻⁸.** The differences arise from sampling a cubic and weighting endpoint samples in the discrete spectrum. In the largest case, extending the trapezoid weights from the supported interval to the full ASTM grid accounts for +0.001136 mA/cm² of the +0.001165 mA/cm² difference. Neither quadrature recovers unknown EQE outside the tabulated interval.

The original 0.55 mA/cm² decisions are unchanged by continuous integration. Conditional on series current limitation, the smaller Si integral differs from the two Fig.4C Jsc magnitudes by −0.19639 and −0.19546 mA/cm². The CISe filtered estimate differs by +0.30607 mA/cm². The ACIGS spectrum compared to the Fig. 6 c CIGS top gives **+1.02934 mA/cm²**, and CISe standalone gives **−1.28120 mA/cm²**. Both exceed the limit. The differing top-cell labels, scan-to-spectrum identity, illumination calibration and matching aperture remain material uncertainties. Neither the residuals nor a sum of independently optimized 4T powers demonstrate absolute device accuracy.

## Reproduction

`python -m pytest -qs tests/test_spectral_review.py` runs without external workbooks. The pinned aggregate digest covers the independently recovered row numbers and binary coordinates. For an optional direct replay, supply the three original workbooks in manifest order.

```sh
python tests/test_spectral_review.py "Main manuscript Figures data.xlsx" "Figures Data Supplementary Material.xlsx" "Fig.4.xlsx"
```
