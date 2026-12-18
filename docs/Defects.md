# Coupled defect and interface models

## Acceptance criteria defined before evaluation

* Compare three to seven charge-state probabilities with a normalized, independently assembled stationary rate matrix. Require 10⁻¹¹ absolute probability error and 10⁻⁹ relative carrier capture rate error away from equilibrium. Probabilities must sum to one to within 10⁻¹³.
* The two-state limit must reproduce discrete charged SRH at identical microscopic capture coefficients. Require the DC current to agree within 10⁻⁹ A/cm² and complex admittance within 10⁻⁶ relative plus 10⁻¹⁰ S/cm² absolute. Compare AC response for a multistate defect to a separate full-state master-equation calculation.
* At thermal equilibrium, require zero net interface recombination and agreement with Fermi occupation within 10⁻¹¹ absolute. Compare a symmetric fixture to the exact half-filled case. At nonzero bias require Gauss-law error below 10⁻¹⁴ C/cm², electron and hole sink residuals below 10⁻⁷ A/cm², and a total current spread below 10⁻⁷ A/cm². Check the coupled density derivative against finite differences.
* Verify thermionic prefactors independently using the free-electron Richardson value 120.17 A cm⁻² K⁻² (0.02% tolerance), and common-temperature current scaling with the activated barrier factored out. Require agreement to 10⁻⁸ relative on transfer-dominated artificial test structures. These tests do not certify material values or benchmark SCAPS parity.
* For charged interface AC, compare the half-filled symmetric film with the analytic capture pole and all 36 entries of the local correction block to 10⁻⁹ relative. Require terminal currents including displacement to agree within 10⁻⁶ relative plus 10⁻¹⁰ S/cm² absolute in illuminated asymmetric devices.

## Reproduction

Run `python -m pytest -q tests/test_defects.py` from the installed repository. The tests construct input structures directly and derive reference values from the equations below. They require no external solver or fitted reference curve.

```python
from dataclasses import replace
from helioloop_device import Device, LinearResponse, silicon
from helioloop_device.model import InterfaceTrap, MultiTrap, Transition

model = silicon()
emitter, base = model.layers
center = MultiTrap(3.5e13, 1, (
    Transition(-0.04, 2e-8, 4e-8, 2.0),
    Transition(0.04, 4e-8, 2e-8, 0.5),
))
base = replace(base, traps=(), multivalent=(center,))
sheet = InterfaceTrap(1000, 2000, 300, 500, 0.55, 1e11, "donor")
device = Device(replace(model, layers=(emitter, base), interface_traps=(sheet,)))
state = device.solve(0.1, 0.25)
nodes, faces = device.profile(state)
print(nodes["interface_occupation"][device.faces + 1])
print(LinearResponse(device, state).admittance(1000.0))
```

### Bulk charge ladder

Each transition adds an electron. Starting at charge +1, the two transitions in this example give +1, 0 and −1. A center has a single density in cm⁻³. Each transition specifies energy relative to the local intrinsic level in eV, electron and hole capture coefficients in cm³/s and the ratio of the new and old state degeneracies. For a known capture cross section, multiply it by the corresponding thermal velocity. The spatial `trap_scale` profile multiplies the center density. If `reference_temperature` is set, the engine scales the capture coefficients by the square root of the temperature ratio.

For transition j, set `n1 = ni exp(offset/VT) / g` and `p1 = ni² / n1`. The addition and removal rates are `a = cn n + cp p1` and `b = cp p + cn n1`. Steady state requires `P[j+1] / P[j] = a / b` and `sum(P) = 1`. Logarithmic weights avoid products of large ratios. The normalized populations determine both the charge density `N (initial_charge − mean(j))` in elementary charges per cm³ and the pair rate

```text
U = N (np − ni²) Σ_j P[j] cn[j] cp[j] / b[j].
```

At equilibrium the derivative of charge with respect to the dimensionless potential is `−N var(j)`. Under AC excitation the cumulative populations `F[j] = sum(P[k] for k > j)` obey `dF[j]/dt = a[j] P[j] − b[j] P[j+1]`. Solving this local linear system at each frequency preserves separate electron and hole capture and the delayed charge response. The test uses the full state generator with a normalization constraint as an independent calculation for three to seven states. The approach follows the coupled populations in [Decock, Khelifi and Burgelman, Thin Solid Films (2011)](https://scaps.elis.ugent.be/Decock%20TSF%202011.pdf).

Profiles use `center_1_state_0_occupation` and subsequent state numbers. Center numbering restarts in each layer. `trap_charge_cm3` and `srh_cm3_s` include all bulk centers. The original `traps` collection remains active unless explicitly cleared.

### Charged boundary

A sheet has four effective speeds in cm/s, ordered as electrons left and right, then holes left and right. They include the areal site density, for example `s = N c`. Set the level in eV above the higher valence edge within the shared gap. Set the density N in cm⁻² and the charge type to donor or acceptor. Neutral sheets keep the original interpolation model and use zero explicit density.

Both materials exchange carriers with one occupied fraction f, following the two-sided capture model in [Burgelman, Nollet and Degrave, section 2.2](https://scaps.elis.ugent.be/Burgelman%20TSF%202000a.pdf). Let E and H be the sums of speed times face density over both sides, with corresponding thermal emissions en and ep fixed by detailed balance. The electron and hole sinks are

```text
Sn = (1 − f) E − f en
Sp = f H − (1 − f) ep
N df/dt = Sn − Sp.
```

Each half-cell contributes a drift resistance. Their series combination gives the unperturbed face densities, and each sink depletes its own face density in proportion to the parallel resistance. At DC the sinks are equal. Substituting these linear depletions gives a quadratic for the pair sink. The engine evaluates the physical root in rationalized form and uses the quasi-Fermi splitting to avoid cancellation near equilibrium.

The signed sheet density is `Ns = N (D − f)`, with D equal to 1 for donors and 0 for acceptors. For dielectric resistance fraction w on the left and face flux coefficient K, the dimensionless face potential is

```text
u_face = (1 − w) u_left + w u_right + q w (1 − w) (Ns + Nfixed) / K.
```

The scalar equation for the resulting potential shift is bracketed between zero and full charging. Implicit differentiation retains its feedback on Poisson and transport. The finite-volume source apportions the sheet in the fractions 1 − w and w, reported as `interface_charge_cm3`. Integrate it against cell widths to recover the total sheet density. `interface_occupation` is stored in the cell immediately right of each face.

Linear response differentiates the separate sinks at fixed f and uses the relaxation rate `−∂(Sn − Sp)/∂f / N`. The response includes the effect of changing sheet charge on both drift resistances. In the flat half-filled film the rate is `(E' + H') (2 + qN/(8K)) / N`, where `E' = ni / (1/sn + dx/(8 VT μn))` and H' is the hole counterpart. This provides an analytic check including the electrostatic feedback.

#### Electrical reference and terminal conservation

In a highly conductive contact, subtracting two AC potentials close to the applied voltage can lose a small majority-carrier drift signal. In the illuminated donor test at 0.1 V and angular frequency 10⁴ s⁻¹, the original right-driven single-reference computation of the left current differed from the two-reference right current by 1.48 × 10⁻⁶ relative on Windows. That diagnostic exceeded the original tolerance.

For a charged interface, the solver now measures each side's perturbations relative to its own terminal. A constant shift proportional to `(1, −1, −1)` in potential and the two quasi-Fermi coordinates preserves both carrier densities, all occupations and every internal flux on a side. Only the matrix blocks connecting the two cells across the first charged interface require the voltage step. This change of variables leaves the DC operating point and the differential equations intact.

The check in `test_interface_conservation` assembles the left current directly from a directional derivative and adds dielectric displacement. The production calculation uses a right-contact gradient. They share the local kinetics and the two-reference convention, so this tests terminal conservation. With 12 cells per layer, a quarter of the nominal illumination, donor and acceptor sheets, and angular frequencies 10⁴ and 10⁷ s⁻¹, the largest relative difference on Windows was 3.78 × 10⁻⁷ or less. At zero frequency the right admittance also agrees with the fourth-order derivative of four separate nonlinear solutions spaced 2 mV apart within 10⁻⁸ relative. These checks retain the same terminal tolerance. They do not establish numerical accuracy across arbitrary conductivities and meshes.

### Thermionic transfer

For emission-limited transport, set `richardson_masses=((0.25, 0.8),)` for a two-layer device or one pair of effective electron and hole masses relative to the free-electron mass per interface. The current prefactor in A/cm² is `4π q m* (kT)² / (10⁴ h³)` times the activation factor at the higher conduction or lower valence edge. Both directions use a common prefactor to preserve detailed balance. The test checks both carriers at 275, 325 and 400 K against the Richardson law in [Verschraegen and Burgelman, Eq. 1](https://scaps.elis.ugent.be/Verschraegen%20TSF%202007.pdf).

### Limits of the evidence

These checks cover discrete sequential one-electron bulk transitions and one two-state sheet per boundary. They do not cover distributed multivalent centers, multiple charged sheets at one boundary, capture across a quasi-Fermi discontinuity, or full time-domain defect kinetics. Choose explicit thermionic speeds or Richardson masses. Both exclude the two-sided interface trap model, which assumes continuous quasi-Fermi levels. A fixed sheet charge can accompany either model. The analytic checks establish specific limiting cases and conservation properties. Reproduction of an independently measured device or the complete SCAPS feature set remains unverified.
