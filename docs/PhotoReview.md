# Independent checks of shared-beam photoionization

The [two calculations](../validation/photoreview/run.py) met all 11 [predefined limits](../validation/photoreview/criteria.json) on Windows. The [recorded values](../validation/photoreview/results.json) use prescribed synthetic parameters. No fits or external device data enter the comparison.

```sh
python -m validation.photoreview.run
python -m pytest -q tests/test_photo_review.py
```

| Maximum error | Observed | Limit |
|---|---:|---:|
| Analytic transmitted fraction | 0 | 2e-12 |
| Disabled channel, cm⁻³ s⁻¹ | 0 | 0 |
| Transmitted fraction vs. numerical integration | 5.73e-14 | 2e-9 |
| Excitation relative to peak per channel | 1.90e-14 | 2e-8 |
| Photon budget relative to incident flux | 5.80e-14 | 2e-9 |
| Occupation, absolute | 1.20e-14 | 2e-9 |
| Charge per nominal site in units of q | 3.68e-15 | 2e-9 |
| Electron and hole net rates relative to peak pair rate | 3.40e-15 | 2e-7 |
| Carrier continuity, A/cm² | 8.87e-20 | 1e-10 |
| Terminal current, A/cm² | 6.96e-20 | 1e-10 |
| Current change on reversing species order, A/cm² | 0 | 1e-10 |

## Shared flux and thresholds

A 1.2 µm film at 15 mV has ten unequal cells, equal conduction and valence densities of states and a gap increasing linearly from 0.95 to 1.15 eV. Ordinary illumination is off. The first calculation adds the same donor object twice, with distinct optical cross sections for each copy. For 0.77 eV photons each copy has equal electron and hole cross sections, making absorption independent of occupation. Transmission is the exponential of the negative sum of both cross sections times the shared sheet density. Occupations must still separate by more than 10⁻⁵. A 0.29 eV probe alone must give exactly zero excitation.

The second calculation uses a donor 0.065 eV above the intrinsic level and an acceptor 0.085 eV below it. The two profiles differ. Adaptive integration gives their cell means. The incident energies are 0.29, 0.45, 0.59 and 0.77 eV. A [separate threshold test](../tests/test_photo_review.py) isolates 0.45 eV. At this energy donor electrons can reach the conduction band through the first 40% of the film. Valence electrons can enter the acceptor through the first 60%. The check uses cell centers and requires exact zeros for inactive channels.

For each cell the reference integrates the photon equation and the running integral of flux with DOP853. It uses the returned occupations and reconstructs attenuation from the two populations and four local cross sections. Flux leaving each cell enters the next. The total number of optical transitions integrated over thickness must equal the incident photons lost. A second balance checks each wavelength against the reported absorption. Reversing species and their columns must preserve terminal current.

## Electrical checks and scope

The reference adds optical excitation to thermal emission separately for each carrier. For electron and hole capture coefficients cₙ and cₚ and total emission rates eₙ and eₚ, it evaluates the expected occupation and two local net rates per site.

```text
f = (cₙ n + eₚ) / (cₙ n + cₚ p + eₙ + eₚ)
Uₙ = (1 − f) cₙ n − f eₙ
Uₚ = f cₚ p − (1 − f) eₚ
```

Both density-weighted sums must reproduce net recombination. Independent ten-point quadrature integrates inverse conductance in each half cell using profile potentials and carrier densities. The resulting electron and hole current differences must balance their respective sources. The sum at every face must match the reported terminal current with its sign convention.

These checks share the solved electrical state and piecewise-constant optical cells. They verify local balances and transport consistency for a single forward beam. Independent device calibration, scattering, reflections and time-dependent impurity populations remain outside this comparison.
