# Optional semiconductor models

These options extend the [baseline equations](MODEL.md). All energies are in eV, lengths in cm internally, densities in cm⁻³ for bulk and cm⁻² for sheets, velocities in cm/s, and temperatures in K. All choices are explicit inputs. The defaults preserve the earlier material and transport laws.

## Spatial grading

A layer accepts a tuple of `Profile(parameter, points, kind="linear", center=0.5, sigma=0.1)` objects. The points are pairs of fractional layer depth and value spanning 0 to 1. The solver samples the function at cell centers and boundary contacts. Linear interpolation is piecewise. Exponential interpolation is linear in log value. A Gaussian uses exactly two entries, the first supplying the baseline b and the second the peak p. Its value is b + (p − b) exp[−(x − center)²/(2 sigma²)]. Center and sigma are fractions of the layer width. Resolve narrow features with a locally refined mesh.

```python
from dataclasses import replace
from helioloop_device import Device, Profile, Trap, silicon

p = silicon()
emitter = replace(p.layers[0], doping=0, profiles=(
    Profile("donors", ((0, 1e17), (1, 1e16)), "exponential"),
    Profile("acceptors", ((0, 1e13), (1, 1e15)), "gaussian", 0.8, 0.15),
    Profile("mu_n", ((0, 900), (1, 1200))),
))
level = Trap(2e-6, 5e-6, 0.03, 3e14, "acceptor", "gaussian", 0.012, bins=24)
base = replace(p.layers[1], traps=(level,))
d = Device(replace(p, layers=(emitter, base), thermionic=((1e6, 1e6),)))
nodes, faces = d.profile(d.solve(0.1, 0.3))
```

| Parameter | Unit and interpretation |
|---|---|
| donors, acceptors | Positive concentrations in cm⁻³, fully ionized. Omitted species default to zero. Set net doping to 0 and omit doping_end. |
| eg, chi | Band gap and electron affinity in eV |
| eps | Relative dielectric permittivity |
| nc, nv | Effective conduction and valence densities of states in cm⁻³ |
| mu_n, mu_p | Low-field mobilities in cm²/(V s) |
| radiative, auger_n, auger_p | B in cm³/s, Cn and Cp in cm⁶/s |
| alpha | Above-gap absorption in cm⁻¹, mutually exclusive with optical tables |
| trap_scale | Positive dimensionless local multiplier on all bulk trap densities and inverse capture lifetimes in this layer |

The profile overrides the scalar, except that independent donors and acceptors replace net doping as described above. Tabulated JSON points can also be supplied in a layer CSV. Grading describes sampled material properties. Composition-specific bowing and alloy mixing require external property data.

## Thermal, high-field and interface transport

Setting `Project.reference_temperature` treats the effective densities of states as values at T₀. For a parabolic band with temperature-independent effective mass, Nc and Nv scale as (T/T₀)³ᐟ². Bulk inverse capture lifetimes, interface capture speeds and thermionic transfer speeds scale as √(T/T₀) at fixed cross section. With no reference temperature, material values apply at the simulated temperature. Contact speeds, band gap, low-field mobility, Auger and radiative parameters remain user inputs.

A positive `Layer.vsat_n` or `vsat_p` selects the empirical velocity law μ(E) = μ₀ / √[1 + (μ₀ E / vsat)²] for that carrier. Each half-cell uses its own potential drop to calculate E. The same mobility enters drift and diffusion. This local law omits hot-carrier energy transport.

The optional `Project.thermionic` is one positive pair of effective normal electron and hole emission speeds per interface. In a Maxwell–Boltzmann emission model, the unidirectional density factor at the face uses the larger conduction edge for electrons and smaller valence edge for holes. We use the smaller of the two densities of states for each band as a common emission prefactor. The same prefactor in both directions enforces detailed balance. It is a modeling choice requiring calibration. With potential and quasi-Fermi energies in thermal units, the electron current expression becomes

```text
n* = min(NcL,NcR) exp[(FnL − max(EcL,EcR))/kT]
Rn = RnL + VT/(Sn n*) + RnR
Jn = q VT expm1(fnR − fnL) / Rn
```

The first line evaluates the face edges using the common electrostatic potential and the left cell's quasi-Fermi energy. The half-cell resistances refer to the same activity. The analogous hole expression uses p* = min(NvL,NvR) exp[(min(EvL,EvR) − FpL)/kT] and −expm1(fpL − fpR). The added transfer resistance permits a quasi-Fermi jump. The two-sided neutral or charged interface trap law assumes a shared quasi-Fermi level and cannot be combined with this option. [Optional extra WKB barriers](docs/Transport.md) can attenuate this transfer. [Richardson emission](docs/Defects.md) provides an alternative prefactor. For background see [thermionic flux and carrier activities](https://ir.lib.nycu.edu.tw/bitstream/11536/2971/1/A1993LL51100008.pdf) and the [SCAPS manual](https://scaps.elis.ugent.be/SCAPS%20manual%20most%20recent.pdf).

An optional signed `Project.sheet_charge` specifies fixed elementary charges per cm² at every internal boundary. Define rL and rR as half-cell width divided by dielectric permittivity and w = rL/(rL + rR). The solver eliminates the interface potential in Poisson's equation. Charge qNs enters the neighboring volumes in fractions 1 − w and w. The interpolated face potential gains qNs rL rR/(rL + rR). This is a fixed sheet. Its charge has no occupancy response. The exported face field is the mean over the center-to-center interval.

## Trap distributions and observables

A `Trap` represents independent levels. `offset_ev` measures the center or tail origin relative to the local intrinsic energy. The dimensionless displacement z = (E − offset)/width_ev follows one of the distributions below. Each is normalized on the indicated finite interval.

| distribution | weight | z range |
|---|---|---|
| single | discrete level, zero width | 0 |
| uniform | 1 | −1 to 1 |
| gaussian | exp(−z²/2) | −4 to 4 |
| exponential | exp(−abs(z)) | −6 to 6 |
| tail | exp(z) | −6 to 0 |
| tail_up | exp(−z) | 0 to 6 |

Gauss–Legendre quadrature uses `bins` nodes per interval, with each half integrated separately for the symmetric exponential. Each level receives its normalized fraction of total density and inverse lifetime. Positive `trap_scale` multiplies both locally. Trap occupation and relaxation rate per site stay unchanged at fixed carrier densities. The coupled Poisson and continuity equations include each level's own contribution, including dynamic charged-trap modes in the small-signal calculation. Sampled distributed levels outside the local gap are rejected. Increase the quadrature order until each observable converges.

`Device.profile` separates SRH, radiative, Auger and interface rates in cm⁻³ s⁻¹. Interface rates are distributed over neighboring finite volumes. Integrate against `d.width` to obtain sheet rates. The occupation columns number the local bulk trap groups starting at 1 and contain their weighted occupation probabilities, with zero where the group is absent. Signed bulk trap and equivalent fixed sheet charges are reported separately in units of elementary charges per cm³. These distributions model independent one-electron centers. [Coupled multivalent centers and charged sheets](docs/Defects.md) and [two-configuration kinetics](docs/Transport.md) use separate inputs.

## Verification

Run `python -m pytest -q tests/test_physics.py`. The 12 cases passed locally, including equivalence of left and right small-signal voltage references with unequal contacts. The numerical checks include an independent adaptive quadrature of five distributions at 24 nodes per interval (relative tolerance 10⁻¹⁰), the thermionic Boltzmann penalty of an 80 meV barrier (10⁻⁹ relative), slab conductance (2 × 10⁻¹⁰ relative), saturated velocity and differential conductance (2 × 10⁻⁸ relative), integrated Gauss-law error below 10⁻¹⁵ C/cm² and current spread below 10⁻⁸ A/cm² on the charged-sheet control. Other checks cover serialized grading, DC and AC equivalence of density scaling, and invalid combinations. Quantitative agreement with independent full-device experiments or SCAPS for these optional laws has yet to be established.
