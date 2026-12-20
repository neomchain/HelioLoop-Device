# Independent review of joint thermionic transport and charged capture

## Predeclared local tests

The following controls were specified before comparing the combined model. The [independent test module](../tests/test_joint_review.py) uses two uniform layers with three cells each. The widths are 0.24 and 0.51 µm, relative permittivities 8.5 and 13.9, affinities 4.05 and 4.00 eV, gaps 0.88 and 0.96 eV. Electron and hole mobilities are (4, 0.45) and (0.7, 2.6) cm²/V/s. Densities of states are (3, 7) and (11, 1.5) × 10¹⁸ cm⁻³. All material parameters refer to 300 K. The traps have a shared state 0.44 eV above the higher valence edge, areal density 3 × 10¹⁰ cm⁻², and electron and hole speeds (1150, 6100) at left and (9800, 270) at right in cm/s. Add −6 × 10⁹ fixed charges/cm².

The two adjacent nodes have dimensionless potentials (−0.48, 0.8). For injection, electron quasi-Fermi shifts are (1.3, 0.15) and hole shifts (−0.85, 0.52). For extraction, they are (−0.1, −1.25) and (0.85, 0.4). Test donor and acceptor sheets, each with both signs of net capture. At 300 K use electron and hole transfer speeds of (9, 35), (8600, 24000) and (4 × 10⁷, 1.8 × 10⁷) cm/s. Use relative masses (0.2, 0.6) for Richardson transfer at 265 and 335 K.

| Comparison | Required bound |
|---|---:|
| Independent scaled seven-equation residual, maximum absolute | 10⁻¹⁰ |
| Occupancy, maximum absolute difference | 10⁻⁸ |
| Total recombination and each carrier's two local continuity rows, relative norm per observable | 10⁻⁷ |
| Local total current and electron versus hole loss imbalance normalized by full flux scale | 10⁻⁹ |
| All quasi-Fermi shifts zero, net particle flux relative to equilibrium one-way scale | 10⁻⁹ |
| 10¹³ cm/s transfer versus continuous quasi-Fermi limit on injected acceptor | 10⁻⁶ |
| 10⁻⁹ times trap density and capture speeds versus trap-free transfer, injected acceptor | 10⁻⁶ |
| Complex local derivative relative norm for each of charge, electron and hole rows at 1, 10⁴ and 10⁷ Hz | 10⁻⁵ |

AC tests use donor and acceptor at the intermediate speeds and the warm Richardson setting with injection. The independent dynamic calculation retains the trap balance as an explicit frequency-dependent equation. This review covers a local model. A whole-device reference under bias, a microscopic barrier model and measured frequency sweeps remain distinct requirements.

## Follow-up plan for biased devices

After the local comparisons, the following separate test was fixed before the full-device runs. Use the same two layers, geometry, sheets, material conventions and both charge signs. Apply +30 mV to the right contact with ideal carrier reservoirs, no light and no bulk traps. Repeat for the slow and intermediate transfer speeds and the 335 K Richardson setting, with three and six uniform volumes per layer. Use 1 Hz, 10 kHz and 10 MHz. Solve all unknowns simultaneously with an independent dielectric Green function, both carrier densities and the seven interface unknowns. No production Jacobian or production initial guess enters this calculation.

Require the maximum absolute normalized nonlinear residual below 10⁻⁹. Require the difference in dimensionless potential and log carrier densities and the absolute occupancy error below 10⁻⁷. For both terminal DC currents require error below 10⁻⁷ times the one-way emission scale multiplied by q. Compare both complex terminal admittances within 10⁻⁶ relative to the independent solution. Require left and right admittances of each solver to agree within 10⁻⁷ relative and the maximum absolute phase error below 10⁻⁴ degrees. Report mesh sensitivity separately. Agreement on these two grids does not demonstrate convergence to the continuum.

## Local equations

The reference keeps two independent electron activities, two hole activities, one electron and one hole transfer flux and a shared occupancy. It solves for their logarithms, signed fluxes and occupancy logit together. Both sides share the electrostatic potential of the sheet. With Cᵢ = εᵢ/ℓᵢ for the half cell adjacent to the sheet, its potential in thermal units is

```text
uₛ = [Cₗuₗ + Cᵣuᵣ + q (Nfixed + Nt(d − f))/Vₜ] / (Cₗ + Cᵣ)
```

Here d is one for a donor and zero for an acceptor. For electrons use σ = +1 and for holes σ = −1. The carrier density at potential u and activity a is c₀ exp(σu) a. For each half cell the incoming particle flux toward the interface is

```text
Fᵢ = Dᵢ c₀ᵢ (aᵢ − aₛᵢ) / ∫ exp(−σu(x)) dx
```

Twelve-point Gauss–Legendre quadrature evaluates the integral over a linear potential. A shared transition level Eₜ fixes the detailed-balance densities n₁ᵢ and p₁ᵢ on each side. Local capture fluxes are

```text
Rₙᵢ = Sₙᵢ [(1 − f)nₛᵢ − f n₁ᵢ]
Rₚᵢ = Sₚᵢ [f pₛᵢ − (1 − f)p₁ᵢ]
```

For each carrier the directed transfer flux B is positive toward the right. The independent equations are Fₗ = Rₗ + B, Fᵣ = Rᵣ − B and B = K(aₛₗ − aₛᵣ). K uses the upper conduction edge or lower valence edge at the electrostatic interface potential. Specified speeds multiply the smaller density of states. In the mass-based model the thermal prefactor is computed from the spin-degenerate density of states times the mean positive normal component of Maxwellian velocity. In SI units this product is

```text
2 (2π m kT / h²)^(3/2) × √[kT / (2π m)]
```

Conversion to cm⁻² s⁻¹ divides by 10⁴. The seventh equation is Nt df/dt = Σ(Rₙᵢ − Rₚᵢ). At DC the right side vanishes. For exp(+iωt), include iωNt f(1 − f) times the logit perturbation on the left. A five-point centered derivative of the full nonlinear system with step 2 × 10⁻⁴ supplies the remaining terms. The AC reference solves all seven linearized balances together. It uses no production trap rate, Schur complement or face resistance.

The one-way scale is Σ(Sₙᵢ n₁ᵢ + Sₚᵢ p₁ᵢ). Incoming-flux and trap equations are normalized by this scale. For the constitutive transfer equation the denominator adds K, which preserves activity differences in the high-transfer limit. To compare both cell continuity balances, convert the reported currents to particle units and restore the integrated loss from each cell. On the electron rows this gives (Jₙ/q − Lₗ, −Jₙ/q − Lᵣ), and on the hole rows (Jₚ/q + Lₗ, −Jₚ/q + Lᵣ). The reference calculates these contributions directly from the two incoming fluxes. A numerical split of a single pair sink need not coincide with either physical side's capture.

## Device equations

The independent device solve uses log densities relative to the intrinsic density in each cell and the seven local unknowns. Define t(x) = ∫₀ˣ dx/ε(x), T = t(L), and ξ = t/T. For sheet charges Qⱼ including the volume charges integrated over each cell and the charged interface itself, the potential in volts is

```text
φ(ξ) = φₗ + ξ(φᵣ − φₗ) + T Σ [min(ξ, ξⱼ) − ξ ξⱼ] Qⱼ
```

The carrier equations impose incoming minus outgoing particle flux equal to the time derivative of the areal population in each cell. The contact densities equal the corresponding intrinsic densities. Both measured currents are positive into the device at the right. Their displacement terms differentiate (φᵣ − φₗ)/T plus Σ(1 − ξⱼ)Qⱼ at the left, or minus Σξⱼ Qⱼ at the right. This supplies an independent check of the trap storage sign. A finite difference of the full steady equations, storage and both terminal charges supplies a dense frequency-domain solve with 19 or 31 unknowns. The reference shares the cell layout and constitutive assumptions with the production calculation.

The initial unbounded nonlinear reference iteration overflowed exponential factors on some trial steps. Switching to a bounded trust-region solve kept all scaled unknowns strictly inside ±20 and met the original residual limit for every device. The device parameters and gates stayed fixed.

## Results

The 47 tests include 20 nonequilibrium local cases, 10 equilibrium cases, both separate-model limits in one test, four dynamic comparisons at three frequencies each, and 12 biased devices. Observed maxima on the local run are rounded upward.

| Quantity | Maximum discrepancy |
|---|---:|
| Local occupancy | 1.34 × 10⁻¹⁵ absolute |
| Integrated pair loss | 9.96 × 10⁻¹⁵ relative |
| Local electron or hole continuity rows | 1.10 × 10⁻¹⁴ relative |
| Local current or carrier loss imbalance | 8.22 × 10⁻¹⁶ normalized |
| Equilibrium flux | 2.38 × 10⁻¹⁶ normalized |
| High transfer versus continuous activities, carrier rows | 1.90 × 10⁻⁹ relative |
| Vanishing trap versus transfer alone, carrier rows | 3.60 × 10⁻⁹ relative |
| Local AC charge derivatives | 2.42 × 10⁻¹⁰ relative |
| Local AC carrier derivatives | 9.84 × 10⁻¹³ relative |
| Device thermal potential or log density | 2.69 × 10⁻¹⁴ absolute |
| Device occupancy | 4.45 × 10⁻¹⁶ absolute |
| Terminal DC current | 6.96 × 10⁻¹⁶ normalized |
| Complex terminal admittance | 2.26 × 10⁻¹² relative |
| Terminal phase | 7.72 × 10⁻¹¹ degrees |
| AC terminal imbalance, either solver | 3.55 × 10⁻¹² relative |

The largest relative changes in complex admittance from three to six cells per layer were 5.26 × 10⁻⁶ at 1 Hz, 1.43 × 10⁻⁵ at 10 kHz and 4.95 × 10⁻⁵ at 10 MHz. The high-frequency displacement term can dominate the complex norm. These limits do not independently bound relative error in every small conductance.

## Reproduction and limits

Run from the repository root in the test environment.

```sh
python -m pytest -q -W error tests/test_joint_review.py
```

The independent device predictions and discrepancies can also be printed in Python.

```python
from dataclasses import replace
from runpy import run_path

review = run_path("tests/test_joint_review.py")
for charge in ("acceptor", "donor"):
    for case in ("slow", "middle", "warm"):
        p = review["project"](case, charge)
        for cells in (3, 6):
            errors, y = review["terminal_errors"](replace(p, cells_per_layer=cells))
            print(charge, case, cells, errors, y)
```

This supports the combined finite-volume equations on the stated synthetic cases. H184 remains open for independent microscopic barrier and momentum selection evidence, calibrated material parameters, broader offsets, strong illumination, high injection, multiple interacting sheets and measured terminal spectra. The probes address one nondegenerate charged population, ideal interfaces without interfacial transit delay and a common electrostatic sheet potential. They do not establish general SCAPS agreement.
