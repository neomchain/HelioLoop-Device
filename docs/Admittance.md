# Electronic small-signal admittance

HelioLoop reports parallel admittance per area, `Y = G + i 2π f C`, using
the exp(iωt) convention. Current is positive into the right electrode from
the external circuit. Both face currents below use that same direction,
towards the left. Their difference measures current imbalance.

```python
from helioloop_device import Device, LinearResponse, silicon

d = Device(silicon())
ac = LinearResponse(d, d.solve(0.2, light=0.5))
r = ac.terminals(1e5)
print(r.left, r.right, r.mismatch)  # S/cm² per unit internal drive
print(r.right_electron, r.right_hole, r.right_displacement)
print(r.admittance)  # S/cm² including the external circuit
```

`terminals(f)` and `admittance(f)` take frequency in Hz. `matrix(ω)` takes
angular frequency in rad/s. At zero frequency the response gives the DC
differential conductance. Dividing its imaginary part by ω to get C requires
a positive frequency. The output arrays are small signals per internal volt.
`face_drop_V` holds right-minus-left node voltage changes across each face.
Their sum is 1 V. The node arrays `electron_log_density` and
`hole_log_density` give δn/n and δp/p, including both endpoints.

## Voltage reference and contacts

The solver linearizes the DC residual and adds free-carrier storage and the
frequency-dependent charge and capture response of the defect populations.
The unknowns are electrostatic potential and two quasi-Fermi levels in
thermal units. Adding a common step (1, −1, −1)/VT leaves densities and
occupations unchanged. Fluxes are also unchanged on either side of the step.
This lets the solver measure the small drop in a highly conducting contact
region without subtracting two quantities close to the applied voltage.

Both contacts are grounded in their own local coordinates. The solver puts
the step on the interior face with the smallest summed magnitude of the DC
cross-face continuity derivatives with respect to quasi-Fermi levels. Only
the two adjacent row blocks need the step on the right-hand side. The solver
restores the step when calculating that face's voltage drop. The choice of
face controls rounding error and introduces no material parameter.

The conduction components come from differentiating the actual face fluxes.
For a finite exchange speed S the contact law independently predicts
δJn = s q Sn δn and δJp = −s q Sp δp, where s is +1 on the right and −1 on
the left. The displacement contribution is iω times the differential
dielectric charge. The circuit adds the shunt conductance to the right-hand
total, then applies the series resistance, so that
`Yexternal = (Yright + Gsh) / (1 + Rs (Yright + Gsh))`.

## Absolute comparison with an intrinsic slab

The dark film is 8 µm thick at 300 K. Both species have mobility 15 cm²/V/s
and effective density of states 10¹⁸ cm⁻³. The band gap is 0.7 eV. Both
electrodes have the same exchange speed for both species. Symmetry gives
δp = −δn. Eliminating the potential using Poisson's equation gives
δn″ = k²δn. The density perturbation is odd about the midplane and varies
as sinh(kx) about that origin. Integrating the field and applying the
finite-speed boundary laws gives the continuum response for thickness L
and absolute permittivity ε in F/cm.

```text
D = μ VT                 σ = 2 q μ ni
κ² = σ / (ε D)           k² = κ² + iω / D
ℓ = 2 κ² D / [k² S + iω k coth(k L/2)]
Y = (σ + iω ε) / (L + ℓ)
```

The ideal ohmic limit has ℓ = 0. The comparison includes blocking contacts
(S = 0), 10³ and 10⁵ cm/s, and ideal ohmic contacts. Each mesh covers all
four contact choices at 100 Hz, 10 kHz, 1 MHz and 100 MHz. The [saved
results](../validation/admittance/results.json) give the maximum relative
errors in complex Y and parallel C across all 16 points per mesh.

| Cells | Maximum Y error | Maximum C error |
|---:|---:|---:|
| 32 | 1.122 × 10⁻³ | 1.122 × 10⁻³ |
| 64 | 2.809 × 10⁻⁴ | 2.809 × 10⁻⁴ |
| 128 | 7.024 × 10⁻⁵ | 7.024 × 10⁻⁵ |

The error ratios on doubling the mesh were 3.994 and 3.999. The
[criteria](../validation/admittance/criteria.json) require ratios of at
least 3 and both final relative errors at most 0.001.

## Device and circuit checks

Each of the six archived homojunctions supplies seven voltage and seven
frequency points. Each point also runs on a reflected stack with swapped
contacts, reversed illumination and opposite DC bias. These calculations
use the archived 25.9 mV thermal convention. For each comparison the
reported limit ratio is the absolute error divided by
`10⁻¹⁰ S/cm² + 10⁻⁶ |Yreference|`. A value at or below one passes.

| Quantity | Largest limit ratio across the six controls |
|---|---:|
| Total current at left and right contacts | 4.23 × 10⁻⁶ or less |
| Reflected versus original physical admittance | 5.73 × 10⁻⁶ or less |
| Four carrier currents versus the finite exchange laws | 1.27 × 10⁻⁸ or less |

The largest error in summed voltage was below 3.34 × 10⁻¹⁶ V. A separate
silicon case combines a multivalent center, a charged donor and a charged
interface at 0.3 V and quarter illumination. Four independent DC solves at
offsets ±1 and ±2 mV give a fourth-order centered slope within
1.40 × 10⁻¹¹ S/cm² of the zero-frequency admittance. With 1.3 Ω cm² series
resistance and 0.003 S/cm² shunt conductance, direct impedance addition and
the external admittance agree within 1.12 × 10⁻¹⁶ S/cm² across five
frequencies from DC to 10 MHz.

These tests establish specific continuum limits, conservation and symmetry.
The original [SCAPS controls](Controls.md) still show a discrepancy in the
native orientation. The solver retains both contact drives. Neither the
diagnostic missing-drive calculation nor the reflected results replace a
native comparison. The strict audit continues to apply the
[original targets](../validation/criteria.json).

Run from the repository root with the test dependencies installed.

```text
python -m validation.admittance.run --output admittance.json
python -m pytest -q tests/test_ac04.py
python -m validation.audit --statistics legacy-25.9mV --strict
```

The last command returns a nonzero status while the strict comparisons fail.
