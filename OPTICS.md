# Optical model and validation

Version 0.3.0 adds [simultaneous counterpropagating beams, depth-resolved absorption and a subgap defect probe](docs/Transport.md), [analytical absorption edges](docs/Grading.md) and an [independent field calculation](docs/CrossReview.md).

## Verification criteria

The optical tests use fixed inputs. The analytical slab and reversed-stack checks require relative errors below 10⁻¹². The ASTM G173 integrals must agree within 0.1 W/m² of 1347.93, 1000.37 and 900.14 W/m² over 280–4000 nm. Per-wavelength closure must be within 2 × 10⁻¹³ for the standard-spectrum silicon test. Independent thin-film reference values for two absorbing films between air half-spaces are compared with absolute tolerance 2 × 10⁻¹¹ for both polarizations, including absorption in each film. Re-run with `python -m pytest -q tests/test_optics.py`.

The Windows x64 Python 3.12 test run gave a maximum absolute standard-spectrum balance residual of 1.57 × 10⁻¹⁷ or less. Across the film tests, the maximum deviation from the embedded reference values was 1.11 × 10⁻¹⁵ for s and 8.89 × 10⁻¹⁶ or less for p. These are numerical checks of the specified idealized geometries.

## Sources and units

The bundled table `helioloop_device/data/astmg173.csv` contains the [ASTM G173-03 reference spectra](https://www.nlr.gov/grid/solar-resource/spectra-am1.5) calculated with SMARTS 2.9.2. The CSV copy comes from Solcore 5.10.1, `solcore/light_source/astmg173.csv`, SHA-256 `b48a6635ce398f7e0fa392150d68b5793ed7f2a65d9e2406bec7e6be9fb20954`. Solcore is unnecessary at runtime. The API preserves all 2,002 samples on the original nonuniform 280–4000 nm grid. Each irradiance in W m⁻² nm⁻¹ is multiplied by its trapezoidal weight in nm and divided by 10⁴ and photon energy hc/λ to give a bin in photons cm⁻² s⁻¹.

| `standard_spectrum` name | Column | Integrated W/m² |
|---|---|---:|
| AM0 | Gueymard extraterrestrial spectrum within G173's finite wavelength range, distinct from ASTM E490 | 1347.934320 |
| AM1.5G | Global 37° tilt | 1000.370656 |
| AM1.5D | Direct plus circumsolar | 900.139329 |

```python
from dataclasses import replace
from helioloop_device import Device, silicon
from helioloop_device.optics import standard_spectrum, trace, filter_spectrum

source = standard_spectrum("AM1.5G")
filtered = filter_spectrum(source, [(350., .6), (650., .95), (1200., .8)])
project = replace(silicon(), spectrum=filtered, front_transmission=.96,
                  front_reflection=.1, rear_reflection=.85)
device = Device(project)
budget = trace(device)
print(budget.incident, max(abs(budget.residual)))
print(device.generation @ device.width)
```

`filter_spectrum` applies scalar or linearly interpolated attenuation and inclusive `minimum_nm` and `maximum_nm` cutoffs. The returned bins define a new source, so the efficiency denominator uses the filtered power. In contrast, the project parameter `front_transmission` specifies coupling into the device from the illuminated side, preserving incident power before this loss. It applies to the injected beam once. `blackbody_spectrum(temperature_K, incident_W_cm2, wavelengths_nm)` normalizes λ⁻⁵ / [exp(hc/λkT) − 1] over the selected grid.

## Incoherent absorption and round trips

At each control volume, the optical depth is τᵢ = αᵢ Δxᵢ. The default coefficient in cm⁻¹ applies above the local gap, with spatial profiles for α and band gap evaluated on the electrical mesh. An explicit `absorption_table` overrides the step model and defines all absorption, including any subgap absorption. It interpolates linearly and vanishes outside the table. The helper `absorption_table(wavelengths_nm, gap_eV, coefficient_cm, exponent=0.5)` samples α = A max(E/Eg − 1, 0)ᵖ. Include the exact band edge on the supplied grid to avoid smoothing it by interpolation.

Let t = exp(−Σ τᵢ), f the injection transmission, and R₁, R₂ the internal reflectivities at the illuminated and opposite surfaces. Relative to the incident beam the summed forward intensity at entry is f/(1 − R₁R₂t²) and the returning intensity at the opposite boundary is that forward intensity multiplied by tR₂. Cell absorption from each direction equals the incoming intensity times 1 − exp(−τᵢ). Choosing `rear_illumination` reverses propagation and exchanges R₁ and R₂. This model assumes index-matched internal interfaces. A fully reflecting lossless cavity with input coupling has no steady state.

## Coherent transfer matrix

Set `refractive_index` on every layer to an increasing sequence of (wavelength in nm, n, k) triples. A single row means constant n and k. Multirow tables must cover source and probe wavelengths. Complex indices interpolate linearly. The coherent calculation uses the optical constants in place of α. Both contact reflectivities must be zero since the Fresnel interfaces now determine reflection. The angle is measured in air from the surface normal. Supplied photons are already incident per device area. Polarization may be `s`, `p` or the equal-intensity mean `unpolarized`.

```python
from helioloop_device import Layer, Project
layers = (
    Layer("A", .12, 1e16, refractive_index=((550., 2.01, .1),)),
    Layer("B", .25, -1e16, refractive_index=((550., 1.73, .025),)),
)
film = Project("Two films", layers, angle_deg=51., polarization="s",
               spectrum=((550., 1e17),))
print(trace(Device(film)).absorptance)
```

The method follows the Fresnel and Poynting equations described in [Byrnes, *Multilayer optical calculations*](https://arxiv.org/abs/1603.02720). It uses a scattering recursion so propagation factors decay away from their reference planes even in opaque layers. For N = n + ik and q = √(N² − sin²θ), the tangential admittances are q for s and N²/q for p. Each interface has r = (Y₁ − Y₂)/(Y₁ + Y₂). A film of thickness d with downstream reflection ρ contributes a delayed amplitude D = ρ exp(4πiqd/λ), giving effective reflection (r + D)/(1 + rD). The forward and backward tangential fields give normalized flux Re[(F+B) conj(Y(F−B))]/Y₀. Its decrease across each volume gives absorption, including interference.

The model assumes isotropic, passive, planar films with air on both sides. It rejects exact critical incidence. Thick films require adequate spectral sampling. Mixed coherent and incoherent layers, surface scattering, photon recycling, luminescence transport and ray tracing remain outside its scope.

## Accounting and independent reproduction

All spectral fractions use the initial incident beam. Check `absorptance.sum(axis=0) + transmittance + reflectance + filter_loss` against unity. Because the calculation has no wavelength conversion, weighting this identity by photon count or energy checks both budgets. The layer parameter `pair_yield` sets the fraction of absorbed photons producing carriers. Coherent-film absorption below the local gap is always parasitic. For the legacy absorption-table model every tabulated absorption contributes according to the layer yield, so supply an appropriate edge. The reported `parasitic` array is a subset of `absorptance`. The integrated pair source divided by each cell width gives the solver's generation in cm⁻³ s⁻¹. An imported generation profile overrides this DC source. A separate `trace` call always evaluates the optical model.

The independent test values in `tests/test_optics.py` were calculated using [tmm 0.2.0](https://pypi.org/project/tmm/0.2.0/). The following optional reference script returns R, absorption in each film, T, and net flux at 60 nm into film A. Only the numerical results are used by the automated tests.

```python
import numpy as np
import tmm
for pol in ("s", "p"):
    for wavelength in (410., 550., 810.):
        fields = tmm.coh_tmm(pol, [1, 2.01+.1j, 1.73+.025j, 1],
                             [np.inf, 120., 250., np.inf], np.deg2rad(51.), wavelength)
        print(tmm.absorp_in_each_layer(fields),
              tmm.position_resolved(1, 60., fields)["poyn"])
```
