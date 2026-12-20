# Separating thermal statistics and DC mesh error

The six 300 K homojunctions isolate two effects. With SI thermal voltage, the maximum discrepancy from native J–V exceeds 1% of the native peak on all four grids in every case. With the independently inferred [25.9 mV convention](Controls.md), all 24 sweeps meet every applicable DC limit. A second solution of the **continuous** drift–diffusion equations places the remaining endpoint difference with SCAPS well above the observed discretization change for several devices. These controls cannot identify the remaining native assumptions. No terminal-current fit, altered input, production change or AC exemption enters this study.

## Design

The [plan](../validation/dcstudy/plan.json) records the known 40-cell SI and 40/80/160-cell compatibility results. The paired calculation changes only the thermal convention and the number of cells per layer. Each of the 48 [finite-volume runs](../validation/dcstudy/grid.json) uses the original 40 bias points, graded meshes, full reference curves and 0 V spatial profiles. All DC error measures on the 24 previously recorded grids reproduced the archived [paired study](../validation/conventions.json) on this machine. The [original criteria](../validation/criteria.json) cover the generating region and derived photovoltaic metrics, spatial bands and densities, generation and recombination, photon and energy accounting, terminal current spread, integrated charge, carrier continuity and strict peak-normalized error. Dark controls retain their original exclusions. AC and EQE results are separate in each record.

The following entries are percentages of the maximum absolute native current. The two grid columns give the maximum absolute error across bias at 320 cells per layer. The shift is the **signed SI minus compatibility** difference at the upper bias. The last two columns give the **signed collocation minus native** discrepancy there, using the tightest completed collocation solve.

| Control | SI grid | 25.9 mV grid | Thermal shift | SI collocation | 25.9 mV collocation |
|---|---:|---:|---:|---:|---:|
| Silicon | 1.30117 | 0.14231 | −1.44347 | −1.30287 | +0.14057 |
| Silicon dark | 1.30155 | 0.14191 | −1.44346 | −1.30325 | +0.14017 |
| Silicon half flux | 1.30116 | 0.14231 | −1.44347 | −1.30286 | +0.14057 |
| CdTe | 2.31479 | 0.02400 | −2.33878 | −2.31574 | +0.02302 |
| CIGS | 1.13143 | 0.02844 | −1.15987 | −1.13358 | +0.02625 |
| Perovskite | 2.24598 | 0.01088 | −2.25687 | −2.24558 | +0.01130 |

The 160→320 change of the thermal difference is at most 1.14 × 10⁻⁶ of the native peak anywhere on any sweep. The upper-bias thermal change itself is 1.16–2.34% of that peak. At 300 K the two thermal voltages differ by about 48 µV. The change enters the Boltzmann exponent through the gap and injection, as well as the diffusion coefficient. This controlled intervention accounts for crossing the 1% criterion in all six cases. It leaves a smaller residual of either sign across the two thermal choices. It does not establish which internal approximations a native program uses.

## Independent differential-equation check

[The collocation code](../validation/dcstudy/collocation.py) takes the material, geometry, illumination and contact parameters plus the chosen endpoint voltage. It uses no device solver fields, mesh, current curve, optical trace, residual or Jacobian. Starting with an abrupt depletion guess, it solves equilibrium Poisson first. The illuminated or dark system then advances the bias in steps no larger than 25 mV. SciPy adaptive collocation uses a local coordinate from 0 to 1 for each of two smooth segments. Joining the two segments requires continuity of potential, potential gradient, both densities and both currents. This particular derivative condition requires equal permittivity.

With dimensional densities, x in cm and electrostatic potential u in thermal units relative to intrinsic neutrality, the equations are

```text
u'' = q(n − p − Nnet)/(ε VT)
n'  = n u' + Jn/(q μn VT)
p'  = −p u' − Jp/(q μp VT)
Jn' = q(R − G)     Jp' = −Jn'
R   = (np − ni²)/[τp(n + ni) + τn(p + ni)]
G   = Φ α exp(−αx)
```

Implementation scales densities by the maximum absolute doping and gradient by total length. At either flat-band contact, u equals asinh(Nnet/(2ni)) plus the applied voltage in thermal units. Finite exchange gives Jn = s q Sn (n − neq) and Jp = −s q Sp (p − peq), with s = +1 on the left and −1 on the right. Reported delivered-to-device current is −(Jn + Jp). The code checks finite positive carrier densities at nodes and interval midpoints throughout continuation. Endpoint records include BC residuals, sampled current spread and the maximum interval RMS residual. These are numerical diagnostics, not certified continuum error bounds.

[The independent runs](../validation/dcstudy/reference.json) use residual tolerances 10⁻⁴ and 10⁻⁵. Ten of twelve pairs meet the repeat bounds of 10⁻⁷ A/cm² at zero and 5 × 10⁻⁶ relative at upper bias. **Both perovskite pairs missed** at 1.25 V, by recording 1.0557 × 10⁻⁵ and 1.0578 × 10⁻⁵ relative. A [separate follow-up](../validation/dcstudy/repeat.json) at 10⁻⁶ residual changed those upper currents by 4.24 × 10⁻⁸ relative or less. The initial misses remain in the report. The dark collocation solution at zero bias has a small absolute numerical current below 8 × 10⁻¹¹ A/cm² at the tighter setting. This limits use for leakage inference.

## Mesh and conservation

All twelve 40→80 comparisons miss at least one mesh probe. All 80→160 and 160→320 comparisons pass. The original silicon probes use absolute 10⁻⁵ A/cm² at 0 and 0.4 V and relative 5 × 10⁻⁴ at 0.78 V. Other controls use the absolute short-circuit and relative upper-bias criteria from the plan. The 320-cell and tightest collocation endpoint results agree within 4.19 × 10⁻⁷ A/cm² at zero and 2.19 × 10⁻⁵ relative at upper bias. In compatibility mode the full-flux silicon collocation still differs from native by 2.99 × 10⁻⁵ A/cm² at short circuit and 0.14057% at upper bias. The dark endpoint discrepancy is very similar at 0.14017%. Illumination cannot explain the entire high-bias offset.

Across 1,920 finite-volume solutions the worst charge imbalance was 1.39 × 10⁻¹⁵ C/cm² and worst absolute face-current spread was 3.95 × 10⁻⁶ A/cm² or less. The normalized spread and carrier continuity errors were at most 5.28 × 10⁻⁸ and 9.48 × 10⁻⁹ with the prescribed 1 A/cm² floor. Optical accounting errors stayed below 5 × 10⁻¹⁶ relative. Separate reflected G–f regression failures persist at 320 cells with 32.07 and 16.05 µS/cm² errors for full and half illumination in compatibility mode against 15 µS/cm². Native AC failures persist for every case.

These results narrow P0-02 for six specific uniform homojunctions. H051, H052, H171 and H173 remain open. Independent heterojunctions, broader injection and temperature coverage, a separate review and comparison with physical measurements are still required. The collocation checks concern two bias endpoints. No measured material parameter or heterointerface model is established by these calculations.

## Reproduction

Run from the repository root. These three commands return nonzero on the recorded data to retain scientific misses. The last rechecks the [archived comparison](../validation/dcstudy/results.json) from recorded arrays and frozen inputs by default. To rerun end to end, redirect the first two JSON outputs to fresh UTF-8 files and pass their paths as `--grid` and `--reference` to the last command.

```sh
python -m validation.dcstudy.grid
python -m validation.dcstudy.reference
python -m validation.dcstudy.check
```

`python -m pytest -q tests/test_dcstudy.py` runs a live silicon calculation with both techniques and rechecks the full archive, scope and failure classifications. A pass means the diagnostics are reproducible within their test scope.
