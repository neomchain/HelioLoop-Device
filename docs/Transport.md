# New transport experiments in 0.3.0

The desktop workbench, Python API and command line use the same measurement protocols. All new physical assumptions are explicit inputs. Examples illustrate numerical behavior. The coefficients are not fitted material data.

## Command-line examples

After installing the wheel, use new output directories for each measurement.

```sh
helioloop-sim example silicon.json
helioloop-sim templates protocols
helioloop-sim measure silicon.json protocols/barrier-transmission.json barrier
helioloop-sim measure silicon.json protocols/optical-defect-excitation.json impurity
helioloop-sim measure silicon.json protocols/defect-conditioning.json soak
helioloop-sim measure soak/conditioned.json protocols/admittance.json frozen
helioloop-sim measure silicon.json protocols/electronic-transient.json pulse
```

The frozen measurement uses the charged defects from the conditioning stage. Electronic storage currently requires neutral recombination centers, so the pulse uses the original project.

## Thin barriers

A `Barrier` describes a separate thin potential step in **addition** to the band offsets of the semiconductor layers. Supply an ordered sequence of distance in nm along positive x and potential energy in eV. The first position is zero. Use one path per channel, carrier and internal boundary index. Use a finite bare contact speed with `left_contact` or `right_contact`, explicit bare `thermionic` speeds for `intraband`, or an interface trap for `capture_left` and `capture_right`. Reusing a semiconductor offset as an extra barrier would count it twice.

```python
from dataclasses import replace
from helioloop_device import Barrier, Device, field_emission, silicon

film = Barrier("intraband", "n", 0.25, ((0, 0.15), (1.5, 0.15)))
model = replace(silicon(), thermionic=((1e7, 1e7),), barriers=(film,))
fixed = Device(model)
print(fixed.terminal(fixed.solve(0.2)))
device, state, diagnostics = field_emission(model, bias_V=0.2)
print(device.terminal(state), diagnostics)
```

For normal energy E the exponent is −2 times the integral of √(2m* max(U−E,0)) divided by ℏ in SI units. The code locates crossings on every linear segment and integrates each square root analytically. It integrates the incident Maxwell flux exp(−E/VT) dE/VT by quadrature below the peak and analytically above it. Both exchange directions carry the same factor to preserve equilibrium. See [Verschraegen and Burgelman](https://scaps.elis.ugent.be/Verschraegen%20TSF%202007.pdf) for background on thermal and tunneling exchange.

The default DC and AC solver holds the supplied barrier fixed. The separate DC protocol `{"kind":"field_emission","bias_V":0.2}` iterates after every field update until the maximum absolute change of log transmission falls below 10⁻⁸. Each update tilts the extra potential by the mean face field and references it to the higher reservoir edge, preserving turning points. Rerun at each bias. The returned device freezes the final potential. The field inside a real insulating film may differ from the mean face field. Arbitrary nonlocal paths through the resolved space charge, resonant transmission, band-to-band tunneling, microscopic contact parameters and the AC derivative of the field-dependent path remain outside this model.

## Impurity photovoltaic excitation

`photoionization` adds a single discrete charged level to a selected layer. Each auxiliary beam row specifies wavelength in nm, photons cm⁻² s⁻¹, occupied-to-conduction cross section in cm² and valence-to-empty cross section in cm². This single-pass beam starts at the left face of the layer. Supply only **additional** subgap photons entering there. The ordinary illumination remains separate. This protocol measures internal bias and reports DC current and terminal voltage.

With fractional occupation f and site density N, the attenuation coefficient is N[f σn + (1−f) σp]. Each cross section vanishes below its local optical threshold. The code integrates attenuation through every volume, folds cell-mean photon flux into the two emission rates and solves Poisson and both continuity equations again. The SRH numerator uses the product of the new emission densities. Both trapped charge and net recombination respond to occupation. The optical iteration checks occupation change and photon closure. The output separates conduction and valence excitation and reports the optical reduction of net SRH loss. This follows the two optical channels described in the [SCAPS manual](https://scaps.elis.ugent.be/SCAPS%20manual%20most%20recent.pdf). Independent agreement with native impurity spectra, coherent pump fields, optical AC response and multiple coupled optically active levels remain unverified.

## Metastable conditioning

`condition` requires one donor and one acceptor level at the same total site density. Each input lifetime describes the whole population in that configuration. The frozen concentrations are (1−f)N and fN. The corresponding lifetimes vary inversely with the fraction so that the capture coefficients stay fixed. A zero-population species is absent. The original project is immutable.

Each forward or reverse channel has a rate A exp(−Ea/VT) (n/Nc)ᵃ (p/Nv)ᵇ in s⁻¹, with zero, first or second order in each activity. Volume and site-density weighting give one rate in the chosen layer. Every step recomputes carrier concentrations, recombination and space charge. For fixed rates during the step the update integrates df/dt = kf(1−f) − kr f exactly. Repeat with shorter steps to check carrier feedback. Shared timestamps at stage boundaries contain the responses before and after changing bias, illumination or temperature.

The final project restores the original measurement temperature and retains the frozen structural populations. The electronic occupation of each configuration can still relax. The model assumes uniform conversion fraction within one layer and user-specified kinetic channels. It supplies no automatic configuration energies, thermodynamic rate constraints, mobile species conversion, material calibration or lifetime prediction. A known-rate control checks mass conservation and exponential kinetics.

## Electronic storage and ion motion

`simulate_transient(..., electronic=True)` uses backward Euler on n and p together with Poisson and optional blocking ions, including the storage Jacobian. Carrier fluxes use the DC spatial discretization. The terminal sign convention is the same as a J–V sweep. The right terminal current contains electron, hole, shunt and displacement terms. Ionic conduction contributes to the interior current balance and vanishes at blocking boundaries. The output gives right conduction and displacement separately. A sampled current corresponds to the last internal time step. The first point is an equilibrated electronic state with uniform ions and zero initial displacement current.

Voltage schedules prescribe internal bias. This implementation permits neutral effective recombination and fixed charge. It rejects dynamic charged defects in electronic mode. Quasistatic ionic simulations remain the default. There is no automatic open-circuit transient, dynamic external circuit or time-domain multistate capture model. Use temporal and spatial refinement for new experiments.

## Two beams and spatial absorption

`opposite_spectrum` adds a counterpropagating beam. The sources add incoherently, even when each individual beam uses the coherent film solver. They share front transmission, incident angle and polarization. `trace(d, opposite=True)` returns the second budget. The optical protocol reports per-beam closure and total generation. Tandems still require single-sided input.

Set `Layer.absorption_grid` to depth and spectrum pairs, for example `((0, ((500,1e4),(700,2e3))), (1, ((500,3e4),(700,8e3))))`. Depth runs from 0 to 1. Wavelength interpolation at each depth uses zero outside the table. The incoherent solver integrates the piecewise-linear depth dependence over every cell before applying Beer–Lambert attenuation. This table supplies the absorption edge itself, including any intended subgap absorption. Do not combine this law with coherent indices or a second absorption table.

The [analytical tests](../tests/test_transport03.py) cover rectangular and triangular barrier actions, thermal quadrature, turning points, reciprocity, subgap photon accounting, structural populations, displacement response, the uniform SRH storage equation and spatially integrated optical depth. [Independent verification](CrossReview.md) describes additional field, ion and fitting checks. These limited tests do not establish agreement with all SCAPS models.
