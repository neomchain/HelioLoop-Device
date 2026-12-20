# Independent review of paired contact measurements

## Questions and protocol

The [dark study](DopedReview.md) assumes the operating density equals its equilibrium value. An illuminated surface violates this assumption. Earlier silicon probes `case101` and `case111`, together with the archived original DC profiles, suggested testing three boundary laws. This exploratory review specifies the following checks before analyzing the twelve paired exports. They leave all native acceptance criteria intact.

* Generate four independent complex reservoir drives from nonlinear outward electron and hole exchange. Use unequal exchange speeds, surface and equilibrium densities and nontrivial complex electrostatic perturbations. Require recovery within 10⁻¹¹ absolute for the synthetic cases. Check equal density against the earlier equilibrium inversion. For archived amplitudes use a separate high precision inversion and require error below 5 × 10⁻¹² relative to the largest term or unit amplitude, whichever is larger.
* Compare both possible DC export signs with local charge exchange. Use each printed DC carrier current, SI elementary charge, imposed speeds and the neutral contact densities. Report discrepancies and the sensitivity to rounded densities. A signed convention must be checked separately for the two orientations.
* At the right hole compare normal metal excitation, a fixed reservoir and the omitted surface term in [the earlier diagnostic](Controls.md). Normalize the forward AC current residual by 1000 q S times the operating density. Report the 10⁻⁴ drive screen in these units separately from the equilibrium-density screen. For the small nonzero DC currents, also report the sensitivity to the printed quasi-Fermi resolution. This is a test of observable separation and does not modify the original acceptance gate.
* If the auxiliary AC density columns are available, test the printed density label against the Boltzmann perturbation. Also check the pilot scaling hypothesis of 10⁶ Vₜ times a potential term weighted by operating density and a Fermi term weighted by equilibrium density, for either sign of the hole Fermi term. Normalize by 10⁶ Vₜ times the larger of the two densities for the alternative and by operating density for the literal label. These ambiguous columns cannot serve as inputs to the inversion.

After observing DC minority current deviations, the order of magnitude in the full-flux silicon fixture suggested a separate test. Treat the deviation as a possible difference between contact and first interior face values. At both illuminated minority contacts and both orientations compare the charge inferred from the carrier current and density difference with and without the generation integral over half the adjacent interval. Report the span of apparent charges and their distances to SI q and the four-significant-digit value 1.602 × 10⁻¹⁹ C. A spread below 10⁻⁵ relative and consistency with one of these two values to 10⁻⁵ relative would motivate further probes. Keep SI q and the measured current unchanged in the AC test. This follow-up is exploratory because one of the fixtures motivated its design.

The rectangular integral left a 1.20 × 10⁻⁷ relative residual, of the same order as the optical generation gradient integrated over the half interval. Compare with the integral for a piecewise linear source and sink using the same measurements. Report maximum residual and whether it falls below 10⁻⁸ relative to the four-digit charge. This comparison was specified after inspecting the rectangular results.

To quantify sensitivity after that DC study, repeat the forward AC check with the four-digit charge. Compare the maximum absolute normalized residuals across the remaining three carrier channels under ordinary electrodes, as well as the right-hole predictions. Use 10⁻⁴ and 10⁻⁶ as descriptive screens against the operating density and report failures with either constant. Neither value substitutes for the primary tests.

Investigators reported agreement between an arithmetic node mean of the printed current and inverse impedance after examining these same cases. Check the claim independently by summing decimal current components, multiplying the mean by the signed impedance and comparing it with 1000 Vₜ. Require relative difference ≤ 10⁻⁶ for this check. Compare the node mean, spatial trapezoidal mean and endpoints with the independent report to 10⁻¹² absolute in relative error. A successful reconstruction cannot establish current conservation.

Also apply the same calculation to the 16 [dark holdout profiles](../validation/doped/holdout_criteria.json), including the average of the two endpoints and component-wise node median. Retain both rows of any duplicated position for the node statistics. Prior to computation only the shapes and coordinates of the illuminated profiles and the above report of their numerical agreement were known.

## Derivation and software verification

Let s = −1 on the left and +1 on the right. Let z = −1 for electrons and +1 for holes. Use rightward conventional current in mA/cm², S in cm/s, carrier populations in cm⁻³ and perturbations in thermal units. The operating population c and the metal target c₀ need not coincide. For either real quadrature, change the perturbation amplitude t while holding the surface and reservoir amplitudes F and E fixed. The local surface and target populations obey

```text
c(t)  = c  exp[−z t (ψ + F)]
c₀(t) = c₀ exp[−z t (ψ + E)]
J(t)  = 1000 s z q S [c(t) − c₀(t)]
J′(0) = 1000 s q S [c₀(ψ + E) − c(ψ + F)]
E     = (c/c₀)(ψ + F) − ψ + s J′(0)/(1000 q S c₀)
```

Only the individual carrier current enters this formula. The electrostatic terms cancel at equilibrium. Away from equilibrium a small error in F is amplified by c/c₀. The [paired archive](../validation/doped/light_native.json) reaches c/c₀ ≈ 2.06 × 10¹⁷ for the perovskite minority holes.

The [independent test](../tests/test_illuminated_review.py) differentiates the exponentials with opposite 10⁻¹³ steps and 72 decimal digits. The maximum synthetic error was 6.76 × 10⁻¹⁶ or smaller. The archived inverse agreed with direct decimal recovery of reservoir density change to 5.57 × 10⁻¹⁴ on the stated scale. Each quadrature was evaluated at all 16 corners of the four printed intervals for c, J′, ψ and F. Their combined maximum lay within the computed radius to 10⁻¹² relative arithmetic precision. These checks cover the inversion and rounding estimate, conditional on the equilibrium model, contact speeds and location of the reported current.

## Three different right-hole responses

At the right electrode ψ = −1. Divide the predicted hole current by 1000 q S c. The reference drive E = 1 gives 1 − F. A fixed E = 0 gives 1 − F − c₀/c. Omitting the drive term proportional to the **operating** population gives −F. The latter two predictions coincide only at equilibrium. Their difference in current equals the rightward DC contact hole current for this boundary law.

Maximum absolute forward residuals using SI q were

| 100 kHz group | Driven | Fixed reservoir | Omitted surface term |
|---|---:|---:|---:|
| Five illuminated n-left | 1.00 | 5.12 × 10⁻⁷ | 3.02 × 10⁻⁶ |
| Five illuminated p-left | 4.37 × 10⁻⁷ | 4.37 × 10⁻⁷ | 1.00 |
| Two dark | 1.00 | 4.96 × 10⁻⁷ | 5.09 × 10⁻⁷ |

For the illuminated p-left fixtures the separation c₀/c between normal and fixed reservoir drive is at most 1.90 × 10⁻⁷. Even half of the last printed place of F is 5 × 10⁻⁷. The reflected illuminated minority holes therefore cannot identify which reservoir condition applies. They do rule out omission of the surface term in this interpretation. All six original cases and the mirrored dark case reject ordinary driving of the right hole. The [full comparison](../validation/doped/illuminated_results.json) retains all four carrier channels, inverse conditioning and endpoint consistency. Small forward residuals can coexist with large reservoir errors. They do not lift any failed gate.

## DC sign and reporting position

In the ten illuminated exports the sign of each of the four printed DC currents is opposite to the rightward contact sign with n on the left. All four signs agree with rightward current in the mirrors. The bias selector also changes with orientation, so this comparison cannot isolate the cause of the reversal. The dark currents vanish. Even choosing the matching sign, the maximum absolute direct discrepancy is 9.60 mA/cm² and the maximum contribution from the printed density half-place is 0.801 mA/cm². The minority currents permit a separate diagnostic because their operating population greatly exceeds the target.

For stationary carrier continuity in this homojunction, dJₙ/dx = −1000 q (G − R) and dJₚ/dx = 1000 q (G − R). Moving from a contact to the adjacent half interval changes the outward excess flux S(c − c₀) by minus the integral of G − R. With h the distance in cm between the first two nodes and g = G − R, the linear interpolation integral is h(3g₀ + g₁)/8. This follows by integrating the line from 0 to h/2. Divide the absolute printed minority current by 1000 times the resulting excess flux.

| Integration convention | Maximum relative difference from SI q | Maximum relative difference from 1.602 × 10⁻¹⁹ C |
|---|---:|---:|
| Contact only | 7.17 × 10⁻⁴ | 6.07 × 10⁻⁴ |
| Constant g over half interval | 1.10 × 10⁻⁴ | 1.20 × 10⁻⁷ |
| Linear g over half interval | 1.10 × 10⁻⁴ | 7.67 × 10⁻⁹ |

This describes all 20 illuminated minority contacts. The numbers support testing the half-interval interpretation on independently varied meshes. Only one endpoint spacing, 10⁻⁸ cm, was present. The charge inferred here depends on the imposed velocity and the current scale. It cannot establish an internal constant. For majority carriers, reversing the same equation with the linear source and four-digit charge gives target populations between 3.85 × 10⁻⁸ and 6.19 × 10⁻⁸ below ideal neutrality in fractional terms. Even the dark silicon majority densities are about 4.2 × 10⁻⁸ below neutrality. This offset matters when subtracting large, nearly equal densities.

Repeating the AC forward calculation with a fixed right hole and ordinary other channels yields the following diagnostic over 48 channels. The four-digit sensitivity leaves the n-left silicon right-electron residual at 5.24 × 10⁻⁶ for full flux and 5.66 × 10⁻⁶ for half flux. It cannot explain all AC discrepancies.

| q choice | Maximum | Above 10⁻⁴ | Above 10⁻⁶ |
|---|---:|---:|---:|
| SI | 4.68 × 10⁻⁶ | 0 | 10 |
| Four digits | 5.66 × 10⁻⁶ | 0 | 2 |

## Auxiliary AC density columns

Interpreting the printed values literally as −z c (ψ + F) in cm⁻³ gives a maximum scaled discrepancy of 2.59 × 10⁴. A descriptive alternative, 10⁶ Vₜ [−z c ψ + c₀ F], gives 7.15 × 10⁻⁷. Reversing the hole F term in that alternative gives 5.80 × 10⁻⁶. The alternative uses a positive F term for both species and different density weights for the two potentials. This is an empirical observation about exported columns. The physical derivative above uses the operating density for both terms and opposite signs for the species. The columns remain excluded from the inference.

## Independent extraction of admittance

The decimal calculation forms |Z J / 25.9 − 1| with Z in Ω cm² and each complex total J in mA/cm². All positions contribute to the arithmetic mean, including the two material-side rows at a repeated interface coordinate. The results agree with the [spatial report](../validation/doped/spatial_results.json) and both endpoint reports to 3.56 × 10⁻¹⁵ absolute in relative error.

| Total current statistic | Maximum at 100 kHz, 12 paired cases | Maximum at 1 MHz, 16 dark holdouts |
|---|---:|---:|
| Left | 16.44 | 1.273 |
| Right | 0.900 | 0.0481 |
| Endpoint mean | 7.77 | 0.613 |
| Arithmetic node mean | 1.50 × 10⁻⁷ | 2.65 × 10⁻⁷ |
| Component median | 0.895 | 0.0481 |
| Spatial trapezoidal mean | 0.860 | 0.0484 |

Only the arithmetic mean meets 10⁻⁶ in every profile. All other choices miss six paired and five holdout comparisons. This independently confirms a reproducible output convention. Where total current varies with position, an unweighted mean depends on the distribution of mesh points. It cannot establish terminal conservation or serve as a physical remedy for imbalance.

Reproduce the checks from the repository root with `python -m pytest -q -s tests/test_illuminated_review.py`. No external executable is necessary.
