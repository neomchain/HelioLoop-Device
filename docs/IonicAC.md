# Impedance of blocking layers

Use the **Ionic impedance** protocol or `ionic_admittance(project, species, frequencies, bias, light)`. Voltages are internal DC biases. Frequencies are in Hz. The complex admittance and impedance include the external shunt and series network. The model assumes fixed temperature, stationary mobile ions, one blocking layer per species and an immobile compensating background. It excludes creation, finite-site saturation, ion transfer and irreversible aging. Frequency response around a partially relaxed or scanning state remains open.

## Stationary state and small signals

The zero-flux distribution is c = exp(−zψ/VT) divided by its volume-weighted mean for each species. c is concentration relative to the initial mean. Each species has a separate electrochemical potential. The stationary Newton step solves electronic transport and Poisson together with the variation of these normalized weights. No long arbitrary preconditioning duration enters the calculation.

The incident and reverse ionic particle fluxes are equal at stationarity. Differentiating the Scharfetter–Gummel law gives the change in diffusion from the two concentration variations and the drift term −z times the one-way flux times the change in thermal voltage drop. We add iω times the species storage and retain the coupling between ionic charge and the electronic Poisson rows. One redundant balance per species is replaced by the zero change of total inventory. The remaining equations contain the full electronic AC operator, including dynamic defect charge when enabled. Ionic flux vanishes through both terminal boundaries. The displacement contribution carries the terminal effect of screening. Two voltage references allow a current-balance check.

[Bennett's impedance study](https://eprints.soton.ac.uk/471272/1/Laurence_Bennett_Thesis_FINAL.pdf) describes coupled ionic and electronic drift–diffusion in perovskites. The [implementation](../helioloop_device/impedance.py) here uses an independent finite-volume calculation. No direct numerical agreement with IonMonger is claimed.

## Independent limits

For an insulating film of length L with two equal cells of width a, one positive species at concentration N and diffusivity D, define b = qNa²/(εVT). The antisymmetric concentrations and the two discrete Poisson balances reduce to

```text
Y/(iω) = (ε/L) [1 + (b/2)/(2 + b/2 + iωa²/D)].
```

The continuum low-frequency limit with Debye length λ = √(εVT/qN) is ε coth(L/(2λ))/(2λ). These expressions use the same physical dimensions but independent solution methods. The two-cell formula was cross-reviewed by reducing the antisymmetric Poisson and continuity system separately.

[Results](../validation/ions/results.json) meet the [prespecified limits](../validation/ions/criteria.json). Across 28 frequencies the two-cell error was below 5 × 10⁻¹⁶ relative. At 128 cells the low-frequency relative continuum error was 3.805 × 10⁻⁵, with a minimum observed order above 1.99. Two overlapping species under bias preserved oscillatory inventory within 3.2 × 10⁻¹⁵ per volt. The tests cover the stated limiting cases. Independent calibration of a mixed conductor under illumination remains outstanding.

```sh
python -m validation.ions.run
python -m pytest -q tests/test_ionic_response.py tests/test_spectroscopy.py
```

## Signed spectra and identifiability

The **Admittance spectrum** protocol fits a passive circuit to a simulated or supplied spectrum. For measured impedance, use a request like the following. Positive imaginary frequency corresponds to exp(+jωt). The opposite convention is also supported.

```json
{"kind":"relaxation","times_s":[0.001],"measurement":{"frequencies":[10,100,1000],"real_ohm":[900,600,200],"imag_ohm":[-100,-210,-90],"area_cm2":0.5,"convention":"exp(+jwt)"}}
```

`impedance_data` preserves signed conductance. `relaxation_spectrum` uses nonnegative least squares for G₀ + iωC∞ + Σ iωΔC/(1+iωτ) at user-specified τ. The summary reports residuals, singular values, normalized condition number, rank and weakest parameter direction. Repeated times are not independently identifiable. Near-collinear responses can have full numerical rank yet still be uninformative. With known independent Gaussian errors in each quadrature, `sigma_S_cm2` supplies weights and a linearized uncertainty estimate. This estimate ignores active bounds and errors in assumed times. A passive fit cannot represent arbitrary negative conductance, distinguish microscopic causes or identify a defect energy uniquely. [Synthetic circuit tests](../tests/test_spectroscopy.py) verify area conversion, sign, known-branch recovery and rank loss.
