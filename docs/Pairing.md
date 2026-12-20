# MR281 four-terminal file compatibility

**The original short-circuit current and efficiency failures remain open.** The published laboratory curves cannot reproduce both reported STC values by reassigning columns, changing the maximum-power interpolator within the measured sample envelopes, or applying a single shared current normalization. This conclusion is conditional on the archived inputs. The acquisition conditions of the individual curves are still insufficient to attribute the discrepancy to a particular physical cause.

## What the source establishes

Credit DOE/NLR/ALLIANCE. The [NLR Data Catalog record](https://data.nlr.gov/submissions/324), [DOI 10.7799/3026700](https://doi.org/10.7799/3026700), version 1, separates laboratory measurements from outdoor observations, fitted coefficients and PVcircuit model results. We inspected the version 1 archive manifest, README and original laboratory workbook. Only the laboratory files inform this test. See the [license](../validation/experimental/nlr/LICENSE.txt), [original replay](Experimental.md) and [workbook audit](../validation/pairing/workbook.json).

* The manifest identifies a 1 cm² module aperture. It does not assign an area normalization, test timestamp, spectral mismatch correction, filter, lamination state, terminal loading or irradiance calibration to each individual laboratory column.
* The three archived CSV entries are byte-identical to the [pinned inputs](../validation/experimental/sha256.json). The workbook and exports match at every populated numeric cell converted to binary64. There are 1,676 IV, 1,653 EQE and 14 STC entries. All populated labels also match. The original workbook holds 830 IV formulas confined to the voltage columns, 180 EQE formulas confined to wavelength and no STC formulas.
* The top STC identifier is `MR281n2)10_18_19L`, the bottom identifier is `ISFH_Si101_3_5B_JscL`, and the original IV pairs are `aperture` and `5BL`. A similar identifier alone cannot show the bottom scan used the same optical or electrical conditions as the STC measurement. No extra worksheet links these records. Some other traces are explicitly post-deployment. The EQE file separately distinguishes stacked, laminated and post-deployment configurations. Its integrated currents provide no unique pairing key.

## Bound independent of the optimizer

The [diagnostic](../validation/pairing/check.py) reads the original [limits](../validation/experimental/criteria.json) and decimal measurements, without importing the device solver. It uses positive delivered J in mA/cm², reversing the raw current sign once. Assume the current curve passes through the samples and remains between neighboring current values over each measured voltage interval. No global monotonicity or derivative model is required. For nonnegative V and adjacent voltages v < w, positive output power cannot exceed

```text
max(0, w) × max(0, J(v), J(w)).
```

Take the maximum over all rectangles as an upper bound. The best sampled generating power is a lower bound. Sum the two bounds independently for 4T operation. Input is 100 mW/cm², so the numerical value in mW/cm² equals efficiency in percent. The Jsc interval includes all endpoint currents bracketing zero, including both neighboring intervals where the nominal zero has a floating-point offset below 10⁻¹² V. Voc must lie in an interval where endpoint currents straddle zero.

| Original branch | Jsc envelope in mA/cm² | Voc envelope in V | Power envelope in mW/cm² |
|---|---:|---:|---:|
| aperture | 27.125–27.143999 | 1.05–1.06 | 22.54911912–22.80535911 |
| 5BL | 12.888–12.892 | 0.66–0.67 | 6.84039944–6.96254943 |

The combined maximum is bounded above by **29.76790854 mW/cm²**. The STC sum is 31.5909%. Minimum discrepancy is 1.82299146 percentage points, compared with the frozen 0.25-point criterion. The bottom Jsc gap is at least 3.919 mA/cm², compared with 0.55. The original [experimental result](../validation/experimental/results.json) lies inside these bounds. A separate illustrative stress calculation allows ±5 mV on each voltage, ±0.0005 mA/cm² on each current and ±0.00055 point on the STC sum. Enlarging the endpoint rectangles still leaves a minimum efficiency gap of 1.63251 points. The stress margins are hypothetical and do not represent instrument uncertainty or change any criterion.

## Alternative pairing and shared normalization

All eight laboratory IV traces give 56 ordered assignments of two distinct branches, including physically implausible assignments as a conservative test. **Zero assignments** can meet the power criterion without scaling. Zero can meet both Jsc limits without scaling. The smallest possible maximum Jsc error over assignments is 3.281 mA/cm². Four assignments could meet both 15 mV Voc limits. The original pairing is retained throughout.

For a hypothetical common positive current multiplier k, each branch with Jsc in [L,U] and positive STC target T would require k in [(T−0.55)/U,(T+0.55)/L]. The original top interval is approximately [0.979517,1.020756] and the bottom interval [1.261325,1.347067]. These do not intersect. Multiplication by a positive number preserves zeros. Among the four Voc-compatible assignments no assignment allows a shared multiplier satisfying both Jsc criteria. The [results](../validation/pairing/results.json) record these necessary-condition tests. No scaling was applied to any reference or model.

The bottom STC Voc of 0.67377 V also exceeds the 5BL crossing bracket by at least 3.77 mV. This rules out an **exact** match by a positive current multiplier, while remaining compatible with the 15 mV Voc tolerance. Separate subcell calibrations could still satisfy some limits. A spectrum or device-state change could alter the curve itself. Neither cause is identified here. The arithmetic and the distinction between exact and tolerance-based comparisons were independently cross-checked.

## Reproduction and next observation

Run from the checkout. The first command intentionally exits 1 for the two known mismatches. The second verifies the bounds and retained experimental outcomes.

```sh
python -m validation.pairing.check
python -m pytest -q -rx tests/test_pairing.py tests/test_experimental.py
```

Optional workbook verification uses only the first 206,970 and final 65,536 bytes of the [original ZIP](https://data.nlr.gov/system/files/324/1775237271-gaas-si-tandem-outdoor-deployment-data.zip). The [reader](../validation/pairing/archive.py) pins both ranges by SHA-256, reads cached numeric values without executing formulas and checks the recorded observations. With an existing full ZIP use the first command below. With authorized local byte ranges 0–206969 and 2208259922–2208325457 use the second instead.

```sh
python -m validation.pairing.archive path/to/archive.zip
python -m validation.pairing.archive path/to/first-range.bin --tail path/to/last-range.bin
```

To proceed, obtain a traceable Si IV scan tied to the STC record with matching aperture definition, optical stack, partner electrical state, irradiance, spectrum, temperature and measurement time. Keep outdoor fitted corrections and model output outside this laboratory check. Any new paired measurement needs its own prospective criteria and provenance. Preserve the original 4T benchmark unchanged.
