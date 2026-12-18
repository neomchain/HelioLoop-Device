# Tandem and multijunction calculations

## Example

```python
from helioloop_device.tandem import perovskite_silicon, simulate_tandem

cells = perovskite_silicon()
stack = simulate_tandem(cells, points=61, wavelengths=[550., 950., 1300.])
print(stack.metrics, stack.max_current_spread_A_cm2)
for curve, metrics, eqe in zip(stack.subcells, stack.submetrics, stack.eqe):
    print(curve.shape, metrics["Jsc_A_cm2"], eqe)
independent = simulate_tandem(cells, terminals=4)
print(independent.metrics["Pmp_W_cm2"])
```

Supply two or more `Project` objects in optical order. The example uses a 1.73 eV, 0.6 µm perovskite n–p homojunction and the 4.4 µm silicon example with step absorption. These illustrative inputs have no fit to experimental performance. All calculations use the first project's source spectrum. Each following project receives only transmitted photon bins from its predecessor. Front illumination and spectral optics are required. An imported depth profile would leave the downstream spectrum unspecified. Each subcell is a separate drift–diffusion solution, with optical models described in [OPTICS.md](OPTICS.md).

The reported subcell EQE is differential at **its own illuminated terminal short circuit**, multiplied by upstream throughput at each probe wavelength. Subcell efficiencies use each cell's incoming power. Stack efficiency always uses the original irradiance once. The stack and individual terminal curves use voltage in V and signed current density in A/cm², negative while delivering power.

## Circuit and numerical method

The two-terminal model imposes common signed current density J on equal-area cells. The formula is V(J) = Σ Vᵢ(J) + J R, where `interconnect` is additional area-specific series resistance in Ω cm². Each curve already accounts for its own series and shunt terms. The solver extends the current-limiting subcell into reverse bias as needed to bracket stack short circuit. It rejects nonmonotone or uncovered branches. `series_curve` forms the union of current breakpoints in the shared range, interpolates voltages there, and combines those piecewise-linear segments without extrapolation. As in the parent HelioLoop study, the electrical operation follows [Rafieipour et al.](https://arxiv.org/abs/2308.01132). The standalone simulator uses signed currents and exact extrema of each quadratic power segment.

The forward step in V is min(0.06, minimum local band gap in eV / (points − 1)). The total row count depends on the voltage necessary to bracket the intercepts. Reverse continuation uses 0.06 V steps. Verify sampling and mesh convergence before interpreting small changes. `Jsc_spread_A_cm2` is the range of subcell short-circuit currents under coupled illumination. It measures supply mismatch separately from the equality of currents imposed by the circuit.

For N independently tracked cells, set `terminals=2*N`. The reported power is the sum of individual maxima and `curve` is None because the ports have separate voltages. The simulator rejects an extra series interconnect in this mode.

For two like-polarity subcells sharing a return, set `terminals=3`. The model assumes uniform area-specific shared resistance R from `interconnect`, in Ω cm². Using positive delivered current magnitudes i₁ and i₂, each load voltage is its independent branch voltage minus R(i₁+i₂). Total delivered power is i₁V₁ + i₂V₂ − R(i₁+i₂)² where V₁ and V₂ are the independent branch voltages. The shared terminal carries the sum, with opposite sign from the two output currents. See [three-terminal circuit configurations](https://doi.org/10.1016/j.joule.2020.08.021).

Each pair of linear voltage segments yields a concave quadratic. The optimizer evaluates the stationary point and each constrained edge optimum on the two generating branches. The returned operating point includes both port voltages, all three signed currents and contact dissipation. There is no unique stack J–V curve with two independent loads. The analytical two-source and open-output tests check signed currents and peak power to absolute tolerance 10⁻¹⁴. The example with R = 0.5 Ω cm² gives 23.55386% and dissipates 0.44733 mW/cm². This is an illustrative equivalent circuit. It excludes lateral spreading, transistor action and opposite-polarity coupling.

The series connection represents an ideal recombination contact plus the optional lumped resistance. There is no microscopic tunnel junction, intercell luminescent feedback, coherent optical feedback between separate projects, avalanche model or reverse-breakdown characterization. Reflections out of a subcell toward preceding cells are counted as losses. Use consistent incidence angles for adjacent cells. Strongly mismatched stacks can take a cell into a reverse regime where the transport model lacks physical validation.

## Numerical checks

Run `python -m pytest -q tests/test_tandem.py tests/test_tandem_reference.py`. The analytical three-cell control has V(J) = 2 + 125 J including a 5 Ω cm² interconnect. The acceptance tolerance is 10⁻¹³ for its operating points. The optical cascade test requires a maximum spatial current spread below 10⁻⁷ A/cm², summed Voc within 10⁻¹⁰ V, and series maximum power no higher than the independent sum. These checks passed. The independent published efficiency criterion below remains an expected failure in pytest.

The following Windows x64 Python 3.12 results explore discretization effects. They are numerical observations, without an independent physical acceptance threshold. Irradiance is the unscaled AM1.5G integral of 1000.37066 W/m². The interconnect resistance is zero.

| Cells per layer | points | 2T Jsc (mA/cm²) | Voc (V) | 2T PCE (%) | Independent Pmp (mW/cm²) | Current spread (A/cm²) |
|---:|---:|---:|---:|---:|---:|---:|
| 20 | 31 | 16.223775 | 1.778876 | 23.914287 | 23.953644 | 7.72 × 10⁻¹⁰ |
| 40 | 61 | 16.176276 | 1.791685 | 23.910413 | 24.009919 | 8.30 × 10⁻¹⁰ |
| 80 | 61 | 16.163827 | 1.791699 | 23.906490 | 24.006621 | 1.06 × 10⁻⁹ |
| 40 | 121 | 16.176281 | 1.794247 | 23.938288 | 24.031112 | 6.38 × 10⁻¹⁰ |
| 80 | 121 | 16.163847 | 1.794265 | 23.934148 | 24.027992 | 1.04 × 10⁻⁹ |

To reproduce the table, run the example imports and then the following loop.

```python
from dataclasses import replace

for n, steps in [(20,31), (40,61), (80,61), (40,121), (80,121)]:
    model = tuple(replace(p, cells_per_layer=n) for p in cells)
    result = simulate_tandem(model, points=steps, wavelengths=[550., 950., 1300.])
    print(n, steps, result.metrics, sum(m["Pmp_W_cm2"] for m in result.submetrics),
          result.max_current_spread_A_cm2)
```

## Published series-assembly benchmark

**Acceptance failed.** The [Paz Totolhua et al. data](validation/tandem/README.md) provide simulated CsSnBr₃/silicon subcell curves for a 250 nm top absorber and 130 µm silicon base. This independent circuit benchmark uses the stage-6 subcell points as inputs and the published stage-7 tandem as comparison. It leaves the authors' optical and semiconductor inputs outside the scope of the test. The original HelioLoop `tandem-v1` absolute thresholds were retained before the run. Reproduce with `python -m validation.tandem.check`, which exits nonzero on failure.

| Quantity | Reference | Assembled | Absolute limit | Result |
|---|---:|---:|---:|---|
| Voc (V) | 1.773 | 1.772559 | 0.015 | Pass |
| Jsc (mA/cm²) | 21.567 | 21.568835 | 0.55 | Pass |
| FF (%) | 85.52 | 84.467926 | 1.5 pp | Pass |
| PCE (%) | 32.70 | 32.293809 | 0.25 pp | **Fail** |
| Voltage RMSE at 10–90% of Jsc (V) | 0 | 0.015975 | 0.025 | Pass |

Across all 30 supplied currents, the voltage RMSE is 0.138939 V. The worst deviation occurs at 21.4 mA/cm². Direct interpolation gives 0.904712 V and 0.486520 V, summing to 1.391232 V against the archived 0.898 V. At the archived peak sample of 20.3 mA/cm², the same calculation gives 1.584554 V against 1.611 V. This check rules out a current-knot omission by the series routine. The exact interpolation or additional processing behind stage 7 is unresolved. The original parameters, input samples, and limits remain unchanged.

### Diagnosing the efficiency failure

Run `python -m validation.tandem.diagnose` for [the reconstruction](validation/tandem/diagnose.py). The published peak sample, 1.611 V × 20.3 mA/cm², gives 32.7033% at 100 mW/cm². The 0.406191 percentage point discrepancy exceeds the allowed error by **0.156191 percentage points**. The strict expected failure in `tests/test_tandem_reference.py` tracks this same discrepancy.

Three checks localize the problem to reconstructing stage 7 from the supplied stage 6 curves.

1. Direct summation of inversely interpolated subcell voltages agrees with the assembled curve at every archived query to within 1.6 × 10⁻¹³ V. A separate maximization of each linear branch gives 21.287720 and 11.028846 mW/cm². A series circuit with a common current cannot exceed their sum, even at zero contact resistance. Moving each knot up and right by the stage 6 uncertainty allowances gives an optimistic independent-tracking ceiling of **32.316996%**, below the required **32.45%**. This bound relies on piecewise-linear branches. A trial with shape-preserving cubic interpolation (PCHIP) gives 32.337827%.
2. For any monotone branch interpolating the samples, the actual voltage lies between the voltages of the two samples bracketing the queried current. The sum of the two brackets excludes 13 of the 30 archived voltages with assumed stage 7 rounding of ±0.0005 V and ±0.0005 mA/cm². At 21.4 mA/cm² the allowed sum is [1.37642, 1.41650] V. Even widening the current uncertainty to ±0.05 mA/cm² leaves a lower bound of 1.25638 V against 0.898 V. The stage 6 allowances throughout are ±0.00001 V and ±0.00001 mA/cm² per coordinate.
3. Monotonicity alone leaves an upper bound of 33.1030% on peak efficiency. Additional shape assumptions matter. A concave inverse voltage lies below adjacent extended secants. When its third derivative is also nonpositive, a quadratic through the bracketing knots and the next higher current bounds it from above by the interpolation remainder formula. An ideal illuminated diode with constant series resistance has both signs. Applying the sign assumptions only up to the first inconsistent sampled divided difference in each branch gives conditional ceilings of 32.4882% and 32.4052% respectively. The code includes rounding allowances and bounds power over each current interval [a,b] by b × max(V(a),0). These last two bounds depend on unobserved behavior between samples.

These data rule out exact reconstruction by monotone current matching through the published points under the stated rounding assumptions. They do not uniquely identify how stage 7 was generated. Reproduction needs the original interpolation procedure and confirmation of which subcell inputs it used. No downstream transport calibration can affect a test with fixed subcell curves.

## Independent nonlinear circuit tests

Run `python -m validation.tandem.independent` or `python -m pytest -q tests/test_tandem_independent.py`. The [criteria](validation/tandem/criteria.json) are separate from the original published comparison. The [numerical report](validation/tandem/results.json) includes both. Voltages use positive delivered current I in the following equations. The two-terminal series and three-terminal common contact resistances are each 0.5 Ω cm². The four-terminal calculation tracks each cell independently.

| Circuit | Exact diode pair | Sampled diode pair | Direct device pair | Sampled device pair |
|---|---:|---:|---:|---:|
| 2T | 22.466123 | 22.466120 | 23.846783 | 23.835638 |
| 3T | 21.851942 | 21.851938 | 23.601551 | 23.598195 |
| 4T | 22.674997 | 22.674992 | 24.039108 | 24.031112 |

All entries are maximum powers in mW/cm². For the diode pair, each branch obeys V(I) = a ln(1 + (Iph − I)/I₀) − Rₛ I. The direct solver finds stationary power using analytic derivatives. With Dᵢ = Vᵢ + Iᵢ dVᵢ/dIᵢ the 2T equations impose common I and ΣDᵢ = 2RI. The 3T equations impose Dᵢ = 2RΣIᵢ and 4T imposes Dᵢ = 0. Maximum power error on 2,048 voltage intervals was 4.97 nW/cm² against a 200 nW/cm² limit.

The device test reconstructs the filtered spectrum using Beer–Lambert transmission for the example step absorbers. It solves the same circuit equations directly at candidate biases using the differential conductance from the drift–diffusion model. At `points=121` the largest power error was 11.15 µW/cm² and the series MPP current error was 15.87 µA/cm², each below its respective 50 µW/cm² or 50 µA/cm² limit. These tests check electrical assembly and sampling. The direct and sampled device calculations share the semiconductor engine, so their agreement cannot establish experimental accuracy or SCAPS parity.
