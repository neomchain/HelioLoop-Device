# Independent checks of thin barriers and charged defects

All ten [prospective limits](../validation/extensions/criteria.json) passed
on the three synthetic experiments below. The [reference calculation](../validation/extensions/run.py)
uses the public simulation functions and derives its own comparisons from
closed forms or conservation laws. These checks extend the [0.3 transport
tests](Transport.md) within the models' stated assumptions. They supply no
measured material parameters or native SCAPS comparison.

| Maximum discrepancy | [Recorded](../validation/extensions/results.json) | Limit |
|---|---:|---:|
| Two-peak transmission, relative | 1.78 × 10⁻¹⁵ | 10⁻¹¹ |
| Thermal transmission, relative | 2.00 × 10⁻¹⁵ | 10⁻⁹ |
| Structural rates, relative | 1.21 × 10⁻¹⁴ | 10⁻¹⁰ |
| Acceptor fraction, absolute | 7.77 × 10⁻¹⁶ | 10⁻¹⁰ |
| Site inventory, fraction of all sites | 7.77 × 10⁻¹⁶ | 10⁻¹³ |
| Transmitted fraction per wavelength, absolute | 3.33 × 10⁻¹⁶ | 10⁻⁹ |
| Optical excitation per channel, relative | 1.48 × 10⁻¹³ | 10⁻⁸ |
| Photon imbalance relative to total incident flux | 2.29 × 10⁻¹⁶ | 10⁻⁹ |
| Local carrier imbalance relative to total local excitation | 7.25 × 10⁻¹⁴ | 10⁻⁸ |
| Total current spread, A/cm² | 2.54 × 10⁻²⁰ | 10⁻⁹ |

## Thermal transmission

For two separated triangular peaks with base widths L and heights U,
the forbidden-region integrals add. Each contributes
`2 L max(U − E, 0)^(3/2) / (3 U)` to the integral of √(U − E) along
the path. The test covers 81 incident energies across both maxima. This
checks moving turning points and the WKB approximation without interference.

For a rectangular barrier the Maxwell average has a closed form. With
U and thermal voltage VT numerically in eV and V respectively, L in metres,
and F the Dawson integral, define

```text
a = √(U/VT)                        c = L √(2m* q VT) / ℏ
T₀ = exp(−2ac)
mean transmission = T₀ + 2c [T₀ F(a−c) + exp(−a²) F(c)]
```

This follows by substituting `t = √((U−E)/VT)` in the below-barrier
integral, completing the square and adding the Maxwell tail above U.
The test exercises three widths at each of three thermal voltages.

## Structural conversion

At dark equilibrium `np/(Nc Nv) = exp(−Eg/VT)` even as electrostatic
potential varies across a graded doping profile. A forward channel of
order one in each carrier therefore has effective activation energy
0.8 + 0.035 eV. The reverse channel has activation energy 0.12 eV and
zero carrier order. A two-state matrix exponential propagates donor and
acceptor populations through consecutive stages at 275, 340 and 300 K.
The test checks every reported rate and fraction, the conserved inventory
and the two final frozen concentrations. This equilibrium case leaves
time discretization under changing injection untested.

## Subgap optical excitation

The 1.2 eV film has equal effective densities of states. The two trials
place a donor level 0.16 eV above and below midgap, interchanging its
0.44 and 0.76 eV optical thresholds. Photons at 4000 nm activate neither
channel, 2000 nm activates one and 1300 nm activates both. The test
reconstructs photon fluxes at cell faces using the returned occupation.
It apportions each wavelength's loss between occupied and empty sites by
their respective absorption coefficients. For each cell, subtracting
thermal and optical emission from capture must give the reported net
recombination independently for electrons and holes. These checks reuse
the computed electronic state, so they establish internal balance only.

Run `python -m validation.extensions.run` to print the current errors and
fail on a missed limit. Run `python -m pytest -q tests/test_extension_limits.py`
to check both the saved and current results against all ten criteria.
