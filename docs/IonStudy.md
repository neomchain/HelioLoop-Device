# Why four drive cycles miss the ionic settling criterion

**The initial state is stationary under DC, but has no sinusoidal lag.** Switching on the sine excites a slowly decaying component. At 0.32 Hz its contribution to the fourth-cycle change in centroid exceeds the original 10⁻⁴ relative limit even with exact time integration of the linearized equations. Both spatial meshes reproduce this effect. The terminal current meets its own settling limit earlier.

The [original four-cycle failure](../validation/periodic/four_cycles.json) and [six-cycle follow-up](../validation/periodic/six_cycles.json) stand. The new [predeclared checks](../validation/ionstudy/criteria.json) cover insulating and mixed-conducting films. A [separate time-continuous check](../validation/ionstudy/continuous_criteria.json) followed the sampled runs. The [new results](../validation/ionstudy/results.json) preserve six failed comparisons for the same four-cycle observable, four sampled and two continuous.

## Cycle history on the mixed film

The [protocol](Periodic.md) holds an intrinsic 1 µm slab at 12 mV for 60 s, then applies a 0.2 mV peak sinusoid. Let Hₖ denote the complex first harmonic divided by the voltage harmonic in cycle k. Each settling test uses |Hₖ₋₁/Hₖ − 1|. The nonlinear runs include electron, hole, displacement and ionic currents, and both electronic and ionic storage. The time-continuous rows solve a separate linearized system with the same spatial resolution.

| Cells | Samples per cycle | Y change at 4 | Centroid change at 4 | Centroid change at 6 |
|---:|---:|---:|---:|---:|
| 6 | 24 | 1.371 × 10⁻⁵ | 3.237 × 10⁻⁴ | 5.268 × 10⁻⁷ |
| 6 | 48 | 1.234 × 10⁻⁵ | 2.788 × 10⁻⁴ | 3.661 × 10⁻⁷ |
| 6 | Continuous | 1.091 × 10⁻⁵ | 2.351 × 10⁻⁴ | 2.442 × 10⁻⁷ |
| 12 | 24 | 1.423 × 10⁻⁵ | 3.219 × 10⁻⁴ | 5.236 × 10⁻⁷ |
| 12 | 48 | 1.280 × 10⁻⁵ | 2.774 × 10⁻⁴ | 3.640 × 10⁻⁷ |
| 12 | Continuous | 1.131 × 10⁻⁵ | 2.340 × 10⁻⁴ | 2.429 × 10⁻⁷ |

The slowest linear relaxation rate on six cells is 1.0992 s⁻¹. For a backward Euler calculation with m samples per period T, its attenuation per period is (1 + 1.0992 T/m)⁻ᵐ. At m = 24 the unrounded calculation predicts 0.04034155. The real part of (H₆ − H₅)/(H₅ − H₄) for the nonlinear centroid is 0.04034149, with imaginary part −3.4 × 10⁻⁸. The maximum relative discrepancy between the predicted and observed complex decay across all four sampled runs is below 1.6 × 10⁻⁶. The initial centroid after the DC hold was already within 6.1 × 10⁻¹² µm of the stationary value. The small charge motion is more visible in the centroid than in the sum of terminal currents.

Six periods suffice for the two measured observables under this specific protocol. A different material, ionic diffusivity, voltage history or frequency can require a different duration. A centroid alone can hide higher spatial modes or opposite motion of multiple species. Periodic equilibrium of all internal degrees of freedom remains unproven.

## Independent density-space calculation

The [reference module](../validation/ionstudy/reference.py) imports NumPy and SciPy only. It eliminates the electric field and one conserved ion density instead of solving for quasi-Fermi variables at each node. It shares uniform cells and the same physical transport assumptions with HelioLoop. This tests a discretized model independently of its implementation.

* Let ξ = x/L and u = φ/Vₜ. Normalize electron and hole densities by nᵢ and positive ion concentration by N. The dimensionless charge is ρ = (p − n)nᵢ/N + c − 1. For M equal cells use the Dirichlet Green function Gᵢⱼ = min(ξᵢ,ξⱼ) − ξᵢξⱼ. The potential is u = ξV/Vₜ + (L/λ)² Gρ/M, where λ² = εVₜ/(qN). The final ion concentration follows from Σc = M.
* For a species of valence z, integrate exp(z u) over each linear potential segment. The normalized particle flux equals −D/L² times the difference in activity c exp(z u) divided by this integral in ξ. At stationarity the electronic activities interpolate between contact values in cumulative resistance coordinates. The blocked species follows exp(−u) normalized to mean one. A nonlinear solve for u sets the operating point independently.
* Flux differences determine the density derivatives. The right surface charge per area follows directly from Gauss's law as εV/L − qNL Σξᵢρᵢ/M. Adding its derivative to the right electronic current gives positive current into the right contact. The centroid in µm is 10⁴ L Σξᵢcᵢ/M with L in cm.
* Differentiate these density equations to obtain ẋ = Ax + bv. For s = iω and unit sine forcing, the stationary phasor is w = (sI − A)⁻¹b. Starting at the DC point gives x(t) = Im(w exp(st)) − exp(At) Im(w). The latter term causes the observed cycle drift. Integrating the homogeneous term against exp(−st) uses (sI − A)⁻¹[I − exp(AT)]. The integral of the charge derivative includes the change in charge at the period boundaries. A scalar control checks this formula by numerical quadrature.
* In the sampled comparison a least-squares sine, cosine and constant fit extracts the harmonic independently of the earlier discrete Fourier code. The maximum errors in the nonlinear versus linear harmonics were 1.27 × 10⁻⁶ for Y and 1.98 × 10⁻⁵ for the centroid. Inventory drift stayed below 7 × 10⁻¹⁶ relative and maximum face spread below 1.1 × 10⁻¹² of signal. The linear backward Euler response at 96, 192 and 384 samples per cycle approached the continuous harmonic with minimum order 0.990.
* At 0.08 and 0.32 Hz on 6, 12, 24 and 48 cells the stationary complex Y and centroid agreed with the production solver to within 4 × 10⁻¹⁴ relative on the recorded run. The 24-to-48-cell changes reached 0.0231% and 0.269% respectively. The minimum ratio of successive absolute mesh changes was 3.88. Temporal convergence on six cells does not establish spatial accuracy.

## Insulating film at finite frequency

An additional closed-form solution tests the [blocking limit](IonicAC.md) away from zero frequency. Use a dark insulating slab at zero bias with one positive mobile species, a uniform fixed background and identical dielectric permittivity throughout. In dimensional coordinates centered at the midplane, the normalized concentration perturbation obeys c″ = κ²c, κ² = λ⁻² + s/D. Poisson's equation gives u″ = −c/λ². Symmetry gives c = A sinh(κx), u = Bx − c/(κλ)². Setting c′ + u′ = 0 at both contacts and fixing their voltage difference yields

```text
a = κL/2                 b = tanh(a)/a
C* = Y/s = (ε/L) (1 + sλ²/D)/(b + sλ²/D)
δcentroid/δV = −10⁴ (C* − ε/L)/(qN)    in µm/V
```

The centroid identity follows from the electrode charge moment. In the static limit C* tends to ε coth(L/(2λ))/(2λ). At high frequency it tends to ε/L. The solver uses the existing high-bandgap film to approximate the insulating limit. For 0.001, 0.08, 0.32, 1 and 2 Hz on 16 through 128 cells the minimum order was 1.995. Maximum errors on the finest grid were 3.805 × 10⁻⁵ relative for Y, 1.956 × 10⁻⁴ relative for the complex centroid and 0.000907° for the phase of Y.

## Replay and open evidence

```sh
python -m validation.ionstudy.run
python -m pytest -q tests/test_ionstudy.py tests/test_periodic.py tests/test_ionic_response.py tests/test_spectroscopy.py
```

The first command exits 1 for the retained four-cycle misses. Tests explicitly check for those misses and repeat both stationary mesh studies, the continuous calculation and a nonlinear six-cycle case on twelve cells. The original criteria for [periodic response](../validation/periodic/criteria.json), [ions](../validation/ions/criteria.json) and [spectroscopy](../validation/spectroscopy/criteria.json) are unchanged.

H098, H107 and H132 remain partial. The study does not supply a calibrated experimental relaxation trajectory, illuminated impedance, a comparison to an independent instrument, microscopic species identification or a general response about an evolving bias history. The analytical continuum control excludes electronic conduction. The mixed study retains the same assumptions about blocking, ideal dilute species, trap-free homogeneous transport and constant temperature.
