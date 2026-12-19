# Independent selective-contact checks

The [boundary calculation](../tests/test_selective_review.py) and [transfer matrix](../validation/selective/check.py) agree for both reservoir conditions in the uniform dark film. The [finite-volume current calculation](../validation/flux/run.py) also passed the [prespecified 10⁻⁵ relative limit](../validation/selective/criteria.json) with 160 cells. The comparison includes all 12 contact assignments, DC and seven frequencies from 1 kHz through 1 MHz. Each entry is a maximum of |Y₁/Y₂ − 1| for complex admittances in S/cm².

| Comparison | Both carriers driven | Right hole drive fixed |
|---|---:|---:|
| Transfer matrix versus boundary calculation | 6.67 × 10⁻¹⁶ | 2.12 × 10⁻¹⁵ |
| Every finite-volume face versus transfer matrix | 3.89 × 10⁻⁸ | 4.75 × 10⁻⁸ |

These are checks of the predicted admittances. They do not imply that the archived simulation obeys the physical two-terminal boundary conditions.

## Eliminating the interior

Use distance in units of the thickness L, thermal voltage Vₜ = 25.9 mV, unit potential rise U(1) − U(0) = 1 and exp(+iωt). Let n and p denote fractional perturbations at intrinsic equilibrium, D = μVₜ, T = L²/D, s = iωT and b = q nᵢ L²/(εVₜ). For a single neutral midgap center, linearization of the SRH numerator gives nᵢ²(n+p). Its equilibrium denominator is 2nᵢ(τₙ+τₚ). Adding the continuity equations doubles the loss. Subtracting them cancels it.

```text
H = n + p        H″ = [s + T/(τₙ+τₚ)] H
C = n − p        C″ = [s + 2b] C
U″ = b C         U′ = 1 + b [C′ − C(1) + C(0)] / (s + 2b)
```

For either mode y″ = k²y, solve exactly between its two endpoint values.

```text
y′(0) = k [y(1) − cosh(k)y(0)] / sinh(k)
y′(1) = k [cosh(k)y(1) − y(0)] / sinh(k)
```

This leaves four unknown densities, determined by the four contact laws. In units qDnᵢ/L the conventional currents are jₙ = n′ − U′ and jₚ = −p′ − U′. At the right electrode jₚ = (SₚL/D)p for the physical voltage drive. Holding its hole electrochemical perturbation fixed changes the target fractional density to −1, giving jₚ = (SₚL/D)(p+1). The measured current in the model sign convention is −jₙ − jₚ + (s/b)U′. Both ends give the same result.

Exchanging electrons and holes or reflecting the contacts preserves physical Y for these films. At DC the two complementary single-carrier responses sum to physical Y because the extra pure equilibrium shift carries no steady current. At finite frequency that argument would omit displacement and stored charge. A separate sensitivity test for slow left holes and slow right electrons changes the two capture times from 1 µs each to 20 ns and 80 ns. Physical DC conductance changes by 1.69%. The three calculations still agree within their limits at DC and 1 MHz.

## Interpreting the archived endpoint currents

The [native endpoints](../validation/selective/native.json) use ψ = 0 on the left and −1 on the right. For a surface electrochemical perturbation F in thermal units, the fractional density perturbations are ψ+Fₙ and −ψ−Fₚ. Replace F with reservoir amplitude E to obtain the corresponding targets. The potential cancels on subtraction. At each surface the outward particle flux is S times excess density. Changing from outward to rightward flux reverses only the left endpoint. Multiplication by −q for electrons and +q for holes leaves the same electrochemical sign for both species.

```text
E_left  = F_left  − 10⁻³ J_left  / (q S_left  nᵢ)
E_right = F_right + 10⁻³ J_right / (q S_right nᵢ)
```

Here J is the individual carrier current in mA/cm². Displacement is excluded from this inversion. The forward test prescribes four distinct complex values of E, constructs outward electron and hole fluxes, and recovers the original drives within 10⁻¹³.

The table gives the maximum absolute deviation |E − target| across the twelve 1 MHz files, using the SI elementary charge.

| Endpoint and target (electron, hole) | Electron | Hole |
|---|---:|---:|
| Left (0, 0) | 7.93 × 10⁻⁵ | 6.98 × 10⁻⁷ |
| Right (1, 0) | 7.97 × 10⁻⁵ | 1.06 × 10⁻⁶ |

These deviations are descriptive. The inference assumes finite-speed exchange at intrinsic midgap equilibrium and the reported current and field normalization. It supports an effective fixed right-hole drive at the archived endpoints. It cannot identify the internal implementation or establish the same condition at frequencies lacking spatial output.

Run the checks from the repository root with `python -m pytest -q -s tests/test_selective_review.py`.
