# Independent transport checks for 0.4.0

Run `python -m pytest -q -s tests/test_evolution04.py`. These controls use
synthetic inputs and SI constants. The limits below were set before running
the tests.

## Carrier diffusion after an illumination ramp

Use a 2 µm intrinsic slab with ideal contacts at zero bias, equal mobilities
and no recombination. Pair generation is G₀ sin(πx/L) times a light factor.
The two excess densities coincide, leaving the field zero. For either
carrier, the diffusion equation with zero excess at both ends gives

```text
D = μ kT/q                  τ = L²/(π²D)
s = t/τ                     Δn = Δp = G₀ τ sin(πx/L) a(s)
da/ds = light(s) − a(s)
a(s) = 2 − s − exp(−s)                   for 0 ≤ s ≤ 1
a(s) = (1 − exp(−1)) exp(1 − s)          for s ≥ 1
```

Start from the illuminated steady state, ramp light from 1 to 0 over τ
and remain in darkness for another τ. Compare both carrier densities in
every cell with analytic cell averages. Normalize maximum absolute errors
by G₀τ. The input table samples the sine on 2048 equal intervals. The
linear interpolation error is bounded by π²/(8 × 2048²) of the peak.

* At s = 0, require error reduction factors between 3.8 and 4.2 for 8, 16
  and 32 cells, with final error below 0.001.
* At s = 1 and 2, take the larger error on 64 cells. Require reduction
  factors between 1.7 and 2.3 for 4, 8 and 16 steps per τ and a final
  error below 0.012. Compare directly to continuous time.

## Thermionic interface

Numerically integrate one-way Maxwell fluxes in momentum space. Require
relative error below 10⁻⁸ for both carrier currents at 270 and 375 K,
with both layer orders and both signs of the quasi-Fermi differences.
Use unequal densities of states and high mobilities to isolate interface
exchange. This probes the local constitutive law on prescribed states.
It does not establish the accuracy of a complete heterojunction solution,
measured transient behavior or material parameters.

For one direction, let E₁ and E₂ be source and target band energies and F
the source quasi-Fermi energy. For holes, reverse the signs of the valence
band and electron-energy quasi-Fermi level. With energies in joules the
one-way number flux per m² is

```text
(2/h³) ∫ (pₓ/m) exp[(F − E₁ − |p|²/(2m))/(kT)] d³p
pₓ ≥ sqrt(2m max(0, E₂ − E₁))
```

The test integrates over normal and transverse momenta separately after
scaling by √(2mkT). It subtracts the reverse flux, multiplies by the
signed carrier charge and converts m⁻² to cm⁻². It uses neither the
solver's transfer coefficients nor a tabulated Richardson constant.

## Local results

All three tests passed. The steady errors were 0.01262025, 0.00319813
and 0.00080209 for 8, 16 and 32 cells. The transient errors below use
64 cells and include both spatial and temporal discretization.

| Steps per τ | End of ramp | End of dark hold |
|---:|---:|---:|
| 4 | 0.04153266 | 0.00938890 |
| 8 | 0.02168078 | 0.00540819 |
| 16 | 0.01102384 | 0.00294613 |

The largest relative error across 16 signed interface currents was
3.28 × 10⁻¹⁰. The diffusion case has no space charge or ionic motion and
does not test field-driven transients.
