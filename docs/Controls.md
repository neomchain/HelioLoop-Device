# Independent probes of the SCAPS 3.3.12 controls

The [measured results](../validation/diagnostic_controls.json) cover the thermal statistics of four materials and the AC contact response of silicon. A separate sensitivity calculation uses all six archived homojunction controls. The original comparison criteria and reference arrays apply throughout. These probes explain discrepancies without granting a passing result to a failed comparison.

## Temperature convention

For each of silicon, CdTe, CIGS and perovskite, two dark equilibrium runs at 250 K and 370 K each supplied 200 grid points. The electron and hole fits use independent slopes and intercepts. With energies in eV and densities in cm⁻³ the regressions are

```text
Ec − Fn = a_n − VT ln(n)
Fp − Ev = a_p − VT ln(p)
Nc = exp(a_n / VT)     Nv = exp(a_p / VT)
```

The slopes require no assumed density of states. All 16 estimates agree with 0.0259 × T/300 V to within 7.3 × 10⁻¹¹ V. The densities of states inferred from the intercepts agree with the input 300 K values times (T/300)³ᐟ² to within 9.8 × 10⁻⁸ relative. These are observed discrepancies including printed precision. The samples are spatially correlated, so these maxima do not represent statistical confidence intervals. The temperature out-of-sample checks support the explicit `legacy-25.9mV` convention. The default still uses SI constants.

The difference is consequential for injection. For a Boltzmann factor exp(−Eg/VT), even a small change of VT affects the exponent over the entire band gap. The fits isolate the convention independently of the terminal currents. They cannot determine the source of all remaining errors at high injection.

## AC drive and orientation

SCAPS manual §3.2 explains voltage and current reference choices. Section 5.1.3 defines the parallel admittance G + iωC. Reversing the convention for both voltage and current leaves this ratio invariant at zero bias. Reflecting a one-dimensional homojunction, its contacts and its generation profile also preserves that ratio.

The silicon probes vary bias reference independently of layer order. Externally specified generation is reflected with the layers, keeping the illumination selector fixed. The following values are at zero DC voltage and 100 kHz. They come from the final point of each native C–f sweep.

| Run | Left side | Light | C (nF/cm²) | G (S/cm²) |
|---|---|---|---:|---:|
| case001 | n | dark | 2.608 × 10⁻⁷ | 1 × 10⁻¹² |
| case011 | p | dark | 31.9349 | 2.335 × 10⁻⁷ |
| case101 | n | full | −0.00279149 | 0.0047324 |
| case111 | p | full | 31.9306 | 0.00144279 |

The dark sweeps with only the voltage reference reversed have identical printed values. Under illumination the n-left G at 100 kHz changes by about 10⁻⁷ S/cm² as the reference reverses. This is much smaller than the effect of changing layer order. In the n-left dark run, Re(1/Z) is −1.927 × 10⁻⁷ S/cm² even though the exported G column reads 10⁻¹² S/cm². Treating that near-zero column as an accurate positive conductance would be misleading.

### Boundary consistency check

For a finite, bias-independent surface velocity in the dark, the magnitude of the incremental hole current at the right electrode satisfies

```text
|δjp| = q Sp p |δp/p|
δp/p = −(δψ + δFp)         with both potentials in thermal units
```

Here the equilibrium hole density is approximated by the fully ionized acceptor density 10¹⁶ cm⁻³ at the flat-band contact. In case001 the exported right endpoint gives δψ = −1 and δFp ≈ 0. The implied relative density magnitude is approximately 1. The measured hole current of 4.127 mA/cm² gives only 2.58 × 10⁻⁷ at Sp = 10⁷ cm/s. The hole and displacement currents have opposite imaginary parts of nearly equal magnitude. The resulting net capacitance is extremely small.

Reducing only right Sp to 10⁴ cm/s (rightp0) increases the magnitude inferred from current to 2.58 × 10⁻⁴. The exported ratio Im(δp)/Re(δp) increases by the same factor of 1000. The in-phase relative response inferred from the potentials remains near one. The ratio avoids relying on the absolute scaling of the exported density column. Potential components are printed to six decimal places. The order-one inconsistency exceeds that resolution. Varying right Sn instead changes the electron response and leaves the anomalous right hole response.

### A falsifiable sensitivity calculation

For each archived control, the script solves the physical DC problem and forms its small-signal Jacobian. In a separate calculation it omits the term proportional to the applied potential in the linearized right hole exchange. With a unit right drive the diagnostic adds q Sp p / VT to the last right-hand-side row to cancel that term. This counterfactual violates the ordinary contact law. It must stay outside the production solver and outside the acceptance tests.

One can isolate the choice of voltage reference by repeating the diagnostic with only the `rhs[-3]` assignment and leaving `rhs[-1]` at zero. Across the six physical calculations, driving the right terminal by +1 V instead of the left by −1 V changed C by at most 2.72 × 10⁻¹² nF/cm² and G by at most 1.75 × 10⁻¹⁰ S/cm² on the test machine. These are numerical differences between gauges in the Python solver.

| Control | Native n-left C | Omitted-drive C | Native n-left G | Omitted-drive G |
|---|---:|---:|---:|---:|
| silicon | −0.0027915 | −0.0028878 | 0.0047324 | 0.0047612 |
| silicon-half-flux | −0.0013956 | −0.0014437 | 0.0023661 | 0.0023804 |
| silicon-dark | 2.61 × 10⁻⁷ | −1.42 × 10⁻⁹ | 10⁻¹² | −1.90 × 10⁻⁸ |
| CdTe | 0.0012574 | 0.0012376 | 3.413 × 10⁻⁵ | 3.411 × 10⁻⁵ |
| CIGS | 0.0030020 | 0.0029840 | 3.446 × 10⁻⁵ | 3.459 × 10⁻⁵ |
| perovskite | 0.0089775 | 0.0090140 | 10⁻¹² | −1.13 × 10⁻⁶ |

Units are nF/cm² and S/cm². The counterfactual reproduces the orientation-dependent scale and sign of the five illuminated capacitances. The small dark and perovskite conductances remain unresolved. Subtracting nearly equal complex currents also limits accuracy when the terminal response approaches zero. The result supports a missing or misapplied right hole drive as an effective explanation at this operating point. Black-box data cannot identify the implementation inside SCAPS or establish that the same mechanism explains every bias and frequency. The mirrored reference and the physical HelioLoop response remain separately visible in the JSON.

## Reproduction

Run `python -m validation.diagnose_controls` from the repository root for the six-control sensitivity calculation. It needs only the installed Python package and archived data. With an authorized Windows installation of SCAPS 3.3.12, the same silicon template used by `validation.native`, and an optional local copy of Reverse Engineering Anything, run

```text
python -m validation.diagnose_controls --exe "path/to/scaps3312.exe" --template "path/to/Silicon Bottom subcell.def" --rea "path/to/scripts/rea.mjs" --output probes.json
```

The optional native probe uses two temporary installation copies. It reads only the final sweep from each cumulative C–f file, checks the working point in the spatial export and saves reduced measurements. Job labels use `case` followed by the light flag, mirror flag and native bias setting. A speed-perturbation label specifies the contact and carrier before reflection, followed by the mirror flag. Array pairs for currents are real and imaginary components. With Node and `--rea`, Reverse Engineering Anything compares the five numerical sweep columns across the two dark interventions. Time stamps, file paths and proprietary binaries are excluded from that comparison. REA evidence identifiers may change on another machine. Its artifact comparison establishes numerical identity or change, while the boundary equations supply the physical interpretation.
