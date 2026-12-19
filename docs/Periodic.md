# Periodic voltage checks of stationary admittance

**Four cycles failed one settling test.** At 0.32 Hz, the complex ion centroid response changed by 3.24 × 10⁻⁴ between cycles three and four, above the 10⁻⁴ relative limit. The current alone appeared settled, with a change of 1.37 × 10⁻⁵. A [six-cycle follow-up](../validation/periodic/six_cycles.json) at this frequency brought the centroid change to 5.27 × 10⁻⁷. The [original record](../validation/periodic/four_cycles.json) retains the miss. The [criteria](../validation/periodic/criteria.json) were set before the four-cycle run and applied unchanged to the follow-up.

| Film | Frequency | Cycles | Relative error in Y at 48 steps | Relative error in extrapolated Y | Absolute phase error after extrapolation | Relative error in extrapolated state |
|---|---:|---:|---:|---:|---:|---:|
| Mixed | 0.08 Hz | 4 | 1.04% | 0.078% | 0.038° | 0.200% |
| Mixed | 0.32 Hz | 4 | 2.68% | 0.234% | 0.114° | 0.281% |
| Mixed | 0.32 Hz | 6 | 2.68% | 0.234% | 0.114° | 0.280% |
| Electronic | 1 MHz | 4 | 5.08% | 0.438% | 0.129° | 0.064% |

The [driver](../validation/periodic/run.py) compares two ways to solve the same spatial model. It calls `simulate_transient(electronic=True)` on a sampled voltage sine wave and obtains the first harmonic from the nonlinear time series. Separately, `IonicResponse.response` or `LinearResponse.terminals` predicts the complex response directly at the stationary DC operating point. Both paths share the six-cell finite-volume mesh and electronic transport laws. This tests the linearization, temporal discretization and current accounting. It provides no experimental calibration or spatial convergence claim.

## Drive and observable

Both 1 µm intrinsic films are dark at 300 K with relative permittivity 12, no traps and no series or shunt losses. The internal and terminal voltages coincide. Each drive is a 0.2 mV peak sine about +12 mV. The mixed film has ohmic carrier contacts and one blocking positive species at 10¹⁴ cm⁻³ with diffusivity 10⁻⁹ cm²/s. Its electronic carriers also evolve in time. The electronic film uses 500 cm/s exchange for each carrier at both contacts so that the bias changes the local carrier densities.

For the convention exp(+iωt), subtract each cycle mean and take

```text
H(x) = (2/N) sum[k=1..N] (x[k] − mean(x)) exp(−2πik/N)
Y    = H(J) / H(V)                 in S/cm²
```

Current is positive into the right contact. Samples include step N and exclude the initial point, whose current omits displacement. The state observable is H(ion centroid in µm)/H(V) for the mixed film. Equal cell volumes and fixed inventory reduce the AC centroid derivative to the mean of position times the normalized concentration derivative. For the electronic film the observable stacks H(log n)/H(V) and H(log p)/H(V) at every node, including contacts. Relative errors use complex Euclidean distance divided by the reference norm. Phase error is the absolute argument of the ratio.

## Equation and sensitivity checks

* In thermal units, perturbations of log n and log p are δu + δfn and −δu − δfp. The electron and hole continuity storage terms have opposite signs before the density derivative, giving negative coefficients for both pairs of variables in the AC mass matrix. Backward Euler replaces iω with (1 − exp(−iωΔt))/Δt. This predicts a first-order error in the sampled response.
* At zero ionic flux, the two one-way particle fluxes have equal magnitude F. Differentiating their ratio gives the signed flux variation F(δlog c_left − δlog c_right − z Δδu). The fixed background has no perturbation. Ionic flux contributes to interior current and vanishes at the blocking boundaries. The right contact includes carrier conduction and the time derivative of the electric displacement. The maximum face-current spread divided by the final harmonic amplitude was 4.33 × 10⁻¹² or less. Ion inventory stayed within 6.67 × 10⁻¹⁶ relative to 10¹⁰ cm⁻².
* Doubling samples from 24 to 48 per cycle reduced complex Y error by factors of 1.99–2.01. The table reports the raw fine result and the first-order extrapolation 2Y₄₈ − Y₂₄. State extrapolation uses the same combination. Halving drive amplitude on the coarse grid changed Y by at most 8.02 × 10⁻⁷ relative. The extrapolated mixed-film parallel capacitance Im(Y)/ω fell about 18.2% from 0.08 to 0.32 Hz.
* The mixed film starts with uniform ions and holds +12 mV for twelve 5 s steps. Its final centroid agrees with the stationary distribution within 6 × 10⁻¹² µm. For the 0.08 Hz history check the alternative hold is −12 mV followed by a single 0.01 s step to +12 mV. The initial centroids differed by 0.0659 µm. The first-cycle current-to-voltage ratios differed by 170% relative to the positive hold, then agreed within 2 × 10⁻¹⁴ by cycle four. The first cycle contains the relaxation current and cannot be interpreted as stationary admittance.

## Replay

Run from the repository root. The first command exits 1 for the retained settling miss. The second runs only the six-cycle follow-up. The tests replay one live coarse drive per case, recompute the AC references, check the Fourier sign, and verify both archived outcomes.

```sh
python -m validation.periodic.run
python -m validation.periodic.run --extended
python -m pytest -q tests/test_periodic.py
```
