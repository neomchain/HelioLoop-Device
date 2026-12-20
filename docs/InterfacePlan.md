# H185 shared interface populations

## Scope and starting point

Extend the [single-site solver](Joint.md) without changing the accepted meaning of one InterfaceTrap. H185 needs several charged interface levels, their energy distributions, and a common electrostatic response. Multiple independent defects sharing a field differ physically from transitions of one multivalent defect. Model the two cases separately, with explicit degeneracy or multiplicity and clear energy references. The first development test uses independent donor and acceptor levels. No outcome of these tests alone closes H185. The archived H184, DC, AC and tandem gates remain in force.

## Real and complex balances

At a boundary let w be the dielectric weight already used to eliminate the electrostatic face potential, K the face dielectric coefficient and Nᵢ the sheet population per cm². Dᵢ equals one for a donor and zero for an acceptor. In thermal units, the sheet shift is

```text
z = q w (1 − w) [Nfixed + Σᵢ Nᵢ(Dᵢ − fᵢ)] / K .
```

For independent levels in equilibrium fᵢ = expit(u + z − eᵢ), where u is the interpolated electrostatic potential and eᵢ the level reference. If rates obey detailed balance, the shift residual has derivative 1 + q w (1−w) Σᵢ Nᵢ fᵢ(1−fᵢ)/K ≥ 1. Bracket using all occupancies set to one and zero and require the root inside the total available charge interval. Compare differential sheet charge with the analytic implicit derivative.

Out of equilibrium, solve a single electron and a single hole transport problem across the boundary at a given occupation vector. Use the **sums** of the individual undepleted and differential capture terms on each side when eliminating the face activities. Evaluate each level's capture at these same solved activities. A sum of independent single-site transfer currents counts the transfer channel multiple times. In the steady state enforce each Nᵢ dfᵢ/dt = Cnᵢ − Cpᵢ = 0. For correlated levels impose one normalization and a transition generator per defect. Preserve thermal emission and occupancy bounds when integrating a distribution. Refining quadrature must preserve total sites and total capture capacity.

With cell variables y and independent occupation coordinates a, define F(y,a) = da/dt and local balance R(y,a). Form A = −∂F/∂a, B = ∂F/∂y and S = ∂R/∂a at the operating point. Eliminate occupation perturbations with a dense local solve. The correction to the static Jacobian is S[(A + iωI)⁻¹ − A⁻¹]B. Evaluate through a solve with −iω times the static sensitivity to avoid subtracting equal matrices. Off-diagonal derivatives contain dielectric and carrier-depletion feedback. For a nonstationary or singular population, expose the failure and state history requirements. Do not silently diagonalize or clip unstable modes.

## Prospective checks before implementation

1. Keep the original H184 fixtures and all old scientific failures. Single-level reduction and replacing one population by two identical half-density, half-speed populations must agree to 10⁻⁹ absolute occupation and to 10⁻¹⁰ S/cm² + 10⁻⁶ relative admittance. Check both charge signs, permutation, and a 1:3 split. Compare separate carrier and sheet balances, not only the terminal sum.
2. Use two distinct levels, one donor and one acceptor, in a uniform dark slab with an analytic neutral equilibrium, then perturb one energy and one side's capture at a time. Match an independent scalar charge solution within 10⁻⁹ thermal units. Require charge residual ≤10⁻¹³ C/cm², no negative vacancy or occupation, and continuity errors ≤10⁻⁷ A/cm².
3. Assemble an explicit independent model retaining all four interfacial activities and both occupations. Check DC and the full complex current at DC, 1 Hz, 10 kHz and 10 MHz under nonzero illumination and bias. Keep the H184 current, admittance, grid and slope thresholds, including raw slope reports and a separately identified precision analysis. Check conservation including stored charge and both terminal displacement currents.
4. Compare continuous and finite thermionic transfer, include Richardson masses, and reverse the stack and light. Cover asymmetric capture, changing relative densities, a level near saturation and different relaxation scales. Agreement of independent discrete formulations does not provide device calibration.
5. For continuous energy distributions predeclare support, normalization, quadrature sequence and independent reference integrals before solving. Keep experimental validation open until traceable measurements constrain the defect populations, terminal response and microscopic transport. Require independent review before changing scientific status.

Use Python and existing NumPy/SciPy methods. Preserve serialization and reject ambiguous mixtures explicitly. Check CLI, workbench, distribution packages and native builds once the equations, data model and regression tests are integrated.
