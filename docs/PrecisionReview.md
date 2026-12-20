# Independent DC current precision check

## Plan set before the slab runs

Use a dark homogeneous 4 µm silicon slab with ideal ohmic reservoirs, constant material parameters, no traps and no external resistance. Test uniform net doping +10¹⁴ cm⁻³ at +0.1 V and −10¹⁴ cm⁻³ at −0.1 V, each on a 320-cell grid with grading 1.6. Compare each current evaluation against a direct analytic current and slope, independent of the device Jacobian and small-signal solve.

For h = 0.5, 1 and 2 mV require each raw, rounded and linearized four-point derivative to agree with the analytic slope within 10⁻⁹ relative on every face. At h = 0.5 nV deliberately stress cancellation. Score all three against the original 10⁻⁵ relative slope limit and require the separate linearized estimate to pass. Preserve any raw or rounded misses. At all steps require the DC change and refined spread below 10⁻⁷ A/cm², the linear solve residual divided by row norm at most 10⁻¹², and no change to the actual stored state or terminal result. Also check rejection of a deliberately unconverged state. A pass would test the arithmetic on this family only. It cannot change any native comparison, validate a heterojunction slope or override previous failed observations.

## Analytic result

Charge neutrality gives n − p = N and Boltzmann statistics give np = Nc Nv exp(−Eg/VT). The positive root for the majority density is (|N| + √(N² + 4np))/2. The other carrier density follows by division. Both stay uniform under a linear potential profile when ideal contacts pin the carriers and mobilities are constant. Diffusion then vanishes. For the terminal sign convention of this model the exact per-area conductance is q(μn n + μp p)/L. Neither the small-signal implementation nor its outputs enter the calculation. The conductances are 54.0734617 and 19.2261199 S/cm² for n and p doping, respectively.

The [live check](../tests/test_precision_review.py) differences equal and opposite voltage offsets before combining the two pairs. This reduces rounding in the differentiation operation itself. The derivative is exact in real arithmetic for this linear law regardless of step. Every face including both endpoints is scored. The following values are the maximum relative errors on the Windows run. The millivolt rows take the worst of the three prescribed steps.

| Doping and step | Raw | After storing Newton update | Separate directional current |
|---|---:|---:|---:|
| n, millivolt steps | 3.16 × 10⁻¹¹ | 3.16 × 10⁻¹¹ | 1.28 × 10⁻¹⁴ |
| p, millivolt steps | 3.16 × 10⁻¹¹ | 3.16 × 10⁻¹¹ | 1.60 × 10⁻¹⁴ |
| n, 0.5 nV | 2.09 × 10⁻⁵ | 1.63 × 10⁻⁵ | 1.07 × 10⁻⁸ |
| p, 0.5 nV | 2.09 × 10⁻⁵ | 1.63 × 10⁻⁵ | 1.24 × 10⁻⁸ |

All millivolt comparisons passed. Both raw and rounded tiny-step slopes missed for both polarities. Both linearized tiny-step slopes passed. The DC, consistency and state-integrity checks passed. A 0.1 thermal-unit contact perturbation was rejected. The diagnostic has no authority to accept a previously failed steady state.

## Scope of the refinement

At fixed bias the diagnostic solves the existing linear system Aδ = −r. Adding δ to a stored quasi-Fermi level can lose a sub-unit-in-last-place increment. Evaluating the directional derivative of the carrier fluxes separately avoids this addition. The terminal current has a minus sign in front of both fluxes. A bias-fixed shunt term contributes zero to this directional correction. The resulting current estimates the flux at the updated state through first order in δ. The quantity r + Aδ measures a linear solve residual. It gives no bound on nonlinear remainder or forward error without additional conditioning information.

In the [joint device study](../validation/joint/precision_results.json), six of twelve raw maximum slope errors exceed 10⁻⁵. The same six miss after storing the update. All twelve directional estimates are within 4.21 × 10⁻¹⁰ of the small-signal slope in relative terms. The perturbation checks retain the physical charge and separate carrier balances of the original solutions. The linear and small-signal systems share the DC Jacobian and model, so common physical or derivative errors could survive this comparison. The [initial failures](../validation/joint/results.json) and [finer-grid failures](../validation/joint/fine_results.json) still apply. The slab test independently supports cancellation as a mechanism. It does not distinguish all error sources in a device with interface transfer and charged capture.

Run `python -m pytest -qs tests/test_precision_review.py` to repeat both polarities, display the tiny-step errors and test rejection of an unconverged state.
