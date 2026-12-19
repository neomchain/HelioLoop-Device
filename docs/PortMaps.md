# Independent review of measured CZ two-port interpolation

**Decision.** WB417 passes the proposed criteria on the original 50 mV mesh. MS874 fails the required 100% coverage. Retain this failure. The experiment checks interpolation between two source modes on the same devices. The comparison data have already appeared in earlier validation work, so the new criteria can be prospective for this algorithm only. The results do not establish semiconductor transport accuracy or performance on unseen devices.

## Reproduction

Run `python -m pytest -q tests/test_ports.py` to reproduce the three independent checks in this report. Run `python -m validation.coupled.evaluate` separately. That command exits 1 because MS874 misses full coverage. The [results](../validation/coupled/results.json) record all criteria and sensitivity runs. The [measured data and licenses](Experimental.md) are unchanged.

## Signs and extrema

With current into the device positive, delivered power density is −VA JA − VB JB. WB417 with open common terminal has JA = −I, JB = I and delivers (VA − VB)I. Both MS874 voltages are negative at its generating optimum. The conversion of mA/cm² to A/cm² occurs once. At 100 mW/cm² input the numerical efficiency in percent equals the power density in mW/cm².

The coupled affine control uses J = G(V − Voc) with nonsymmetric G. Its stationary output solves (G + Gᵀ)V = G Voc. Series operation uses d = (1, −1), open-circuit voltage dᵀVoc and slope resistance dᵀG⁻¹d. The two diagonal choices each passed the 10⁻¹⁰ V inverse and 10⁻¹² W/cm² power limits. Other controls exercise an edge optimum, a missing grid vertex, two distinct preimages, a shared triangle edge and an out-of-range current.

The test independently forms triangles from the voltage-sourced CSVs. With nonnegative barycentric weights t summing to one, net power is Σᵢⱼ tᵢtⱼ Bᵢⱼ with Bᵢⱼ = −(Vᵢ·Jⱼ + Vⱼ·Jᵢ)/2. Every triangle's power is bounded above by its largest coefficient. For the WB417 series constraint, the test independently intersects each triangle edge with JA + JB = 0 and applies the same bound to each resulting segment. There are 112 such segments for the primary diagonal and 105 for the alternate. Both diagonals give matching attainable lower bounds and coefficient upper bounds within 10⁻¹² W/cm².

| Measured mesh domain | Peak in mW/cm² | Measured current-sweep grid peak in mW/cm² |
|---|---:|---:|
| WB417 unrestricted net power | 26.013040 | Outside series benchmark |
| WB417 series | 24.063047951 | 24.095388900 |
| MS874 unrestricted net power | 27.887500 | 27.845385315 |

WB417 series peaks at 2.234684368 V and 10.767985089 mA/cm². The MS874 peak has (VA, VB) = (−0.85, −1.25) V and (JA, JB) = (11.0200, 14.8164) mA/cm². Both MS874 ports deliver power there. In general an unrestricted net optimum can include one absorbing port. These bounds apply to the interpolants only.

## Coverage and sensitivity

The primary WB417 Voc absolute error is 4.231 mV. Its 10–90% Jsc voltage RMSE is 5.267 mV. The largest stack error is −94.49 mV at 11.5 mA/cm². No WB417 generating point is excluded. MS874 has three ambiguous queries. Independent signed-area barycentric tests give the following distinct roots.

| JA and JB in mA/cm² | Main | Main with both voltages negative | Other |
|---|---:|---:|---:|
| 11.5, 12 | 7 | 3 | 5 |
| 12, 8 | 11 | 7 | 13 |
| 12.5, 4 | 7 | 6 | 9 |

These folds occur within the interpolated data. They need not imply a physical instability. Even requiring generating voltage signs leaves multiple branches on the main diagonal. The physical origin remains unresolved.

| Device | Mesh | Diagonal | Unique coverage | Voltage RMSE in mV | Peak in mW/cm² |
|---|---:|---|---:|---:|---:|
| WB417 | 50 mV | main | 25/25 | 20.152 | 24.063048 |
| WB417 | 50 mV | other | 25/25 | 24.800 | 24.063048 |
| WB417 | 100 mV | main | 25/25 | 26.196 | 23.896521 |
| WB417 | 100 mV | other | 25/25 | 35.498 | 23.862680 |
| MS874 | 50 mV | main | 761/764 | 4.861, 4.027 | 27.887500 |
| MS874 | 50 mV | other | 761/764 | 6.809, 5.804 | 27.887500 |
| MS874 | 100 mV | main | 761/764 | 16.090, 14.685 | 27.213120 |
| MS874 | 100 mV | other | 761/764 | 21.736, 19.509 | 27.213120 |

The coarser meshes keep every other row and column starting at the first. This exploratory test demonstrates sensitivity to resolution. It cannot establish convergence. WB417 exceeds the 25 mV limit on the coarser meshes. MS874 peak error rises from 0.0421 to 0.6323 percentage points, above 0.25. RMSE always uses the uniquely covered subset.

## Review follow-up

The integrated evaluator now enforces every preset limit, including coverage. It separates the primary acceptance run from sensitivity trials and reports the sampled model peak separately. The low-to-high voltage diagonal is invariant under reversal of the input axes. The inverse checks unique endpoint preimages on rank-one segments. Overlapping voltage solutions remain ambiguous, including the three measured queries.

## Using the model

The Python API `PortMap(va, vb, ja, jb)` takes two voltage axes in V and two rectangular current arrays in A/cm², with A along the rows. `invert` accepts current pairs and returns the voltage pairs, covered mask and ambiguity mask. Use `maximum_power()` for unrestricted joint operation and `series_maximum()` for an open common lead. The **Measured tandem map** experiment accepts the same inputs, a `current` array of query pairs, optional `diagonal` and `series` choices. The provided synthetic grid illustrates the input format. It has no calibration significance. The experiment uses only the supplied terminal data. No output of the semiconductor project is incorporated.
