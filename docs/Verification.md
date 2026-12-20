# Independent numerical audit

Read the [independent mesh and selector check](MeshReview.md) and [two new experimental tandem datasets](Spectral.md) with the post-transfer reports below. The original 0.25 percentage point efficiency and 0.55 mA/cm² short-circuit limits still apply.

**After the handover.** The [spatial comparison](ContactAudit.md) identifies a node average consistent with the external impedance while 11 profiles fail current consistency. [DC collocation](DCStudy.md) confirms the thermal discrepancy across six controls. [MR281](Pairing.md) rules out simple branch reassignment. [Ionic settling](IonStudy.md) retains four-period failures. [Joint transport](Joint.md) includes both raw and refined numerical checks. These studies leave the original thresholds intact.

## Unreleased 0.5.0.dev0

See [the native records](checkpoints/README.md) for 251 outcomes per target including the same five strict expected failures. The [selective-contact review](SelectiveReview.md) verifies the analytical solution and effective contact inference. The [new transfer-matrix comparisons](../validation/selective/results.json) fail physical AC and DC limits in every selective-contact case. Further checks include [dependent capture](CaptureReview.md), [multi-species optical balance](PhotoReview.md), [periodic response](Periodic.md), [voltage-driven maps](PortMaps.md) and [stage-6 reconstruction](Reconstruction.md). The controls below are retained.

## 0.4.0 review

The [physical AC operator](Admittance.md) agrees with a separately assembled [mixed current and density reference](Flux.md) on all 84 small-signal samples. A [new set of black-box experiments](NativeAC.md) reproduces the orientation effect on constant-material films. The original six native AC and reflected comparisons remain mandatory. The diagnostic perturbation and signed impedance measurements are additional evidence. They never change the physical drive or substitute a new reference column in the acceptance run.

The [new experimental tandem measurements](Experimental.md) meet nine of thirteen limits. All four misses and the [original series efficiency miss](../TANDEM.md) are separate strict expected failures. A pass of the regression workflow means the deviations are tracked. None of these tests establishes full SCAPS parity.

New independent tests cover [frequency-dependent ionic transport and spectroscopy](IonicAC.md), [barrier action, metastable populations and optical defects](ExtensionLimits.md), and [spatial diffusion and Richardson flux](Evolution.md). The [master register](../MASTER.md) covers the whole brief. Run `python -m validation.checklist --release` to reject a production release while any mandatory requirement remains open.

## 0.3.0 comparison

**Full scientific parity is unresolved.** The original [criteria](../validation/criteria.json), exported arrays and device inputs are unchanged. The [temperature and contact probes](Controls.md) separate the thermal statistics from the AC boundary response. The [paired study](../validation/conventions.json) reports all comparisons, including failed checks. The [compatibility audit](../validation/legacy-audit.json) covers the six controls, Sesame, mesh and stress cases. All 14 regression cases passed on the original grids. Six controls still missed strict targets.

The values below are the maximum absolute current difference divided by the peak absolute reference current across 40 biases, expressed in percent. Each mesh size is cells per layer. The additional target is 1%.

| Device | SI 40 | Reference convention 40 | Reference 80 | Reference 160 |
|---|---:|---:|---:|---:|
| Silicon | 1.20444 | 0.24119 | 0.16761 | 0.14749 |
| Silicon dark | 1.20481 | 0.24081 | 0.16722 | 0.14709 |
| Silicon half flux | 1.20443 | 0.24120 | 0.16761 | 0.14749 |
| CdTe | 2.25674 | 0.08370 | 0.03859 | 0.02694 |
| CIGS | 1.00830 | 0.15356 | 0.06029 | 0.03495 |
| Perovskite | 2.26550 | 0.01455 | 0.00528 | 0.00971 |

The unmodified default uses SI kT/q. To reproduce the archived simulator's Boltzmann convention, set `statistics_convention="legacy-25.9mV"` on a project or when calling `read_scaps_electrical`. The convention was derived from energy and density profiles and checked at two additional temperatures. No terminal current enters that derivation. When changing temperature, set `reference_temperature` separately to request density-of-states and capture scaling.

At 40 cells per layer, all reflected C and G checks now pass in compatibility mode. The stricter native C–V, C–f and G–V targets fail for every cell. Native G–f passes only for dark silicon. The diagnostic experiment that omits one boundary drive is isolated from the device solver. No orientation is silently substituted for the other. For dark silicon at 100 kHz the reference capacitances differ by almost 32 nF/cm², beyond the combined 0.60 nF/cm² tolerance for a reflection-invariant solution.

Mesh refinement reveals a further limitation. The reflected G–f error in fully illuminated silicon reaches 25.11 and 30.64 µS/cm² at 80 and 160 cells per layer. Half flux reaches 15.33 µS/cm² at 160. These exceed the existing 15 µS/cm² regression limit. All results remain in the paired study. Convergence toward the same numerical limit in both solvers has not been established.

The published series-tandem efficiency remains an expected failure. [Independent bounds and the source-table discrepancy](../TANDEM.md) explain why the existing data and piecewise-linear assumptions do not support an adjustment to the electrical model. See the [independent checks](CrossReview.md), [defect controls](Defects.md), [transport protocols](Transport.md), [grading controls](Grading.md) and [native packages](Release.md).

Run from a checkout after installing the test dependencies. The last command intentionally returns nonzero while strict targets are missed.

```sh
python -m pytest -q
python -m validation.conventions > paired.json
python -m validation.review.run
python -m validation.tandem.independent
python -m validation.audit --statistics legacy-25.9mV --strict --output strict.json
```

## Earlier baseline with SI statistics

**14 of 14 regression cases passed on Windows x64. All six SCAPS controls missed at least one stricter parity target.** A successful installation or a green regression test says nothing about agreement outside these experiments. See the [machine-readable run](../validation/audit.json), [acceptance limits](../validation/criteria.json), [test code](../tests/test_regression.py) and [historical comparisons](../VALIDATION.md).

### Reproduce the SI comparison without an external simulator

From a source checkout with the test dependencies installed, run

```sh
python -m pytest -q tests/test_regression.py
python -m validation.audit --output rerun.json
python -m validation.audit --strict --output parity.json
```

The last command returns a nonzero exit if any additional parity target fails. Neither command rewrites the source data. The JSON captures versions, per-case wall time, reference array hashes, parameters through the associated project files, actual errors, thresholds and failed checks. The live audit recomputes the Python solutions directly from inputs and reference coordinates. Historical Python results never enter the error calculation.

We fixed the first limits before the independent rerun, informed by the existing comparison records. The first audit added full conductance comparisons to both native orientations. Version 2 then added regression bounds on reflected G–V and G–f before rerunning the suite. The stricter scientific targets are unchanged. These limits protect against numerical regressions on known data. They do not constitute blind prediction intervals.

## Results and interpretation

Two separate checks complement the 14 regression cases.

* The [Sandia flash test](../validation/sandia/README.md) checks the operating-point extractor against 12,152 raw readings from three [laboratory curves](https://data.openei.org/submissions/8378). All 18 laboratory comparisons passed. This evidence covers extraction of observed metrics only. The layer stacks and transport inputs are unknown. To reproduce, run `python -m validation.sandia.check`.
* The [published tandem check](../TANDEM.md) tests series composition of [two simulated subcells](https://doi.org/10.17632/v8jhf7r6tf.1). Four of five thresholds passed. **Efficiency missed the 0.25 percentage point limit**, with 32.2938% from the assembled curve and 32.70% reported. Across all 30 current samples the voltage RMSE was 0.13894 V, substantially larger than the 0.01598 V on the nine interior probes. The full benchmark returns a nonzero status with `python -m validation.tandem.check`. The suite records this as a strict expected failure, so a change in that outcome requires review.

The three raw flash files were independently extracted again from the original ZIP and their metadata and file digests agreed with [the manifest](../validation/sandia/sources.json). The regression suite checks byte-level SHA-256 for those files and both [published tandem inputs](../validation/tandem/README.md). This protects the original line endings across checkouts.

Each SCAPS row compares all 40 J–V points, two 7-point C and G sweeps in both orientations, 19 dark EQE values and a short-circuit or equilibrium spatial profile. The last three columns show **maximum absolute** differences. The peak used for normalization is the maximum magnitude over the full reference J–V curve, including forward injection.

| Case | Full J RMS / peak | Full J max / peak | Dark EQE fraction | Reflected C–V (nF/cm²) | Reflected G–V (mS/cm²) |
|---|---:|---:|---:|---:|---:|
| Silicon | 0.286% | 1.204% | 0.000343 | 0.222 | 0.978 |
| Silicon dark | 0.287% | 1.205% | 0.000343 | 0.246 | 0.921 |
| Silicon half flux | 0.286% | 1.204% | 0.000343 | 0.221 | 0.949 |
| CdTe | 0.395% | 2.257% | 0.000223 | 0.095 | 0.012 |
| CIGS | 0.237% | 1.008% | 0.000165 | 0.168 | 0.027 |
| Perovskite | 0.385% | 2.265% | 0.000515 | 0.091 | 0.009 |

- The stricter 1% peak-normalized maximum current criterion failed in all six cases, at the final forward-bias sample. In silicon the discrepancy reaches 4.01 A/cm² at 0.78 V. The separate generating-range maximum error across the five illuminated cases was 1.008 mA/cm² or less. Peak normalization alone would hide this distinction.
- The original n-left, right-bias C–V deviations ranged from 29.56 to 47.33 nF/cm². Swapping layer order and contact roles and reflecting generation gave errors below 0.25 nF/cm². Original C–f and G–V also failed the strict targets. Original G–f passed only for dark silicon. Reflected G–f passed throughout. Reflected G–V still exceeded 0.1 mS/cm² on the three silicon cases. Repeating the external silicon run reproduced the discrepancy. Its cause remains unresolved.
- For illuminated cases the maximum absolute differences were below 1.34 mV in Voc, 0.028 mA/cm² in Jsc, 0.103 percentage points in FF and 0.054 percentage points in PCE. Both curves use the same interpolation and power-maximization code, so this comparison cannot independently test that code. Analytical metric tests supply a separate check.
- For all six controls, RMS Ec and Ev errors were below 0.70 meV. Carrier RMS errors were below 0.066 decades. Native depth profiles were interpolated onto solver sites. The integrated absolute recombination error divided by the integrated absolute reference magnitude stayed below 0.55% for illuminated cases. In equilibrium the two dark rate arrays are checked for exact zero instead of forming this ratio.
- The [independent NIST Sesame CdS/CdTe tutorial](https://github.com/usnistgov/sesame/blob/e2769a9d15c64415a87a5cfb566cbf2f3dac309f/examples/tutorial2/1d_heterojunction.py) gave 0.1501 mA/cm² RMS discrepancy on 21 J–V samples. The source CSV contains the earlier external solver output with the tutorial's current sign. The audit reran HelioLoop. No PCE was inferred from its generation-only input.

## Convergence and physical balances

The fixed silicon series uses 20, 40, 80 and 160 cells per layer at 0, 0.4 and 0.78 V. The final doubling changed J by 0.00503 and 0.00202 mA/cm² at the first two points and by 0.01994% at 0.78 V. The high-injection discrepancy persists after refinement. This measures sensitivity to mesh size only. It supplies no universal discretization or material uncertainty bound.

The five illuminated project files omit the solver tolerance. The 18 December 2026 rerun therefore used the new default of 10⁻⁹. Dark silicon retains the explicit 2 × 10⁻⁸ in its archived project. The default was tightened after the CLI installation check found excessive current spread at high forward bias. No material constants, reference traces or acceptance limits changed. In the rerun the worst full-flux silicon spread was 2.49 × 10⁻⁷ A/cm² or less over the 40-point archival scan. This scan has different contact speeds and voltage points from the CLI smoke test.

### Electric field and component currents

The [profile regression](../tests/test_regression.py) compares all 81 faces at zero terminal bias in each control. This additional check runs under pytest, separately from the JSON audit. A manufactured nonuniform mesh also verifies absolute positions at both contacts, the junction and each other face to 10⁻¹³ µm. The electric field is a center-to-center average, so its depth integral uses the distances between nodes. The reference field is interpolated at each physical face. The difference includes this sampling approximation.

The first direct comparison showed opposite current signs. In the exported tables the sum of electron and hole currents equals the **signed terminal** J–V sample to within 7.1 × 10⁻⁹ A/cm² across every face. The test checks that identity within 10⁻⁶ A/cm² before converting the reference from mA/cm² to A/cm² and reversing its sign to the Python positive-depth convention. The field sign is unchanged.

We specified a 5% normalized RMS threshold before comparing the profiles. The denominator is the peak absolute reference field or the absolute reference short-circuit current density, floored at 10⁻⁶ A/cm² for dark currents. No material parameters were fitted.

| Case | Electric field | Electron current | Hole current |
|---|---:|---:|---:|
| Silicon | 0.260% | 0.0625% | 0.0618% |
| Silicon dark | 0.366% | 0% | 0% |
| Silicon half flux | 0.260% | 0.0625% | 0.0618% |
| CdTe | 0.218% | 0.0487% | 0.0893% |
| CIGS | 0.236% | 0.0497% | 0.0814% |
| Perovskite | 0.172% | 0.0476% | 0.1747% |

All six SCAPS controls passed the absolute 10 µA/cm² face-current spread and 10⁻¹³ C/cm² integrated Gauss-law limits. On each monochromatic control the audit combines integrated finite-volume generation with analytic transmission and checks the incoming photon count and optical power separately. It assumes unit pair yield and a single optical pass. The optical tests cover multiple passes. Neither check provides a heat balance for an operating device.

The six additional silicon stress tests cover −1 V reverse bias, 250 K, 370 K, 0.78 V forward injection, 10¹⁸ cm⁻³ donor traps with 0.1 ns lifetimes, and a +0.5 eV base affinity shift. They require positive carriers, integrated charge balance and separate electron and hole continuity. Current errors are scaled by the larger of 1 A/cm² or the peak absolute face current. These are numerical stress checks. Independent reference measurements at those operating points, validated breakdown physics, high-density carrier statistics and an experimental calibration dataset are still needed.

## Fresh external black-box replay

An authorized local SCAPS 3.3.12 installation was exercised through its script and result files on 17 December 2026. Two disposable working directories isolated the original and reflected experiments. The [replay report](../validation/replay.json) records output hashes and numerical comparisons. All seven tables agreed exactly at exported precision with the corresponding archived columns, including 261 × 12 profile values. This validates repeatability of the silicon references. It does not validate the physical accuracy of either simulator. The other five external cases were read from the archive.

The Reverse Engineering Anything 7.0.0 `compare-artifacts` directory comparison flagged changes in all seven files plus the containing directory, with no added or removed files. Fresh headers contain different temporary paths and timestamps. The script below checks both deck hashes and script bodies before comparing selected numerical arrays. REA's file format detector does not interpret a standalone text `.iv` file. No executable inspection, disassembly or proprietary code was used for the physics.

To repeat this optional external control with your own authorized Windows installation and original study template, substitute the paths below and choose fresh output directories. This is the only step here requiring SCAPS. The template and third-party runtime are excluded from the package.

```sh
python -m validation.native "path/to/scaps3312.exe" fresh --case silicon --template "path/to/Silicon Bottom subcell.def"
python -m validation.native "path/to/scaps3312.exe" mirror --case silicon --template "path/to/Silicon Bottom subcell.def" --reflected
python -m validation.replay fresh mirror replay.json
```

The external runner accepts observed return codes 0 and 6 and requires all expected files. The recorded replay returned 6. Only the subsequent numerical comparison establishes that the expected arrays were obtained. A mismatched template is rejected by the replay. See [Ghent University’s SCAPS page](https://scaps.elis.ugent.be/) for access and citation instructions.
