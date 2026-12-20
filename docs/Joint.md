# Finite thermionic transfer with a charged interface

H184 now has a partial implementation for a single local charged level per material boundary. Set either explicit electron and hole velocities or Richardson effective masses, and supply a charged donor or acceptor state on every interface. Speeds use cm/s, energies use eV above the higher valence edge and densities use cm⁻². Neutral effective capture speeds without a site population remain unsupported in this combination.

```python
from dataclasses import replace
from helioloop_device import Device, InterfaceTrap, LinearResponse, silicon

p = replace(silicon(), thermionic=((2e5, 5e5),),
            interface_traps=(InterfaceTrap(1000, 2000, 300, 500, 0.55, 1e11, "donor"),),
            sheet_charge=(1e10,))
device = Device(p)
state = device.solve(0.10, 0.25)
profile, edges = device.profile(state)
response = LinearResponse(device, state).terminals(1e4)
precision = device.current_precision(state)
```

The existing project serialization, workbench, CLI and Python API use the same model fields. The numerical precision diagnostic is a Python method. It requires a converged DC solution at fixed internal bias.

## Equations

The physical starting point is two-sided exchange between an interface center and the adjacent conduction and valence bands as described by [Burgelman, Nollet and Degrave, section 2.2](https://scaps.elis.ugent.be/Burgelman%20TSF%202000a.pdf#page=2). The [implementation](../helioloop_device/joint.py) is derived independently. It reuses the existing [thermionic barrier and sheet electrostatics](Defects.md). Each carrier has two independent interfacial activities sharing one electrostatic potential. A kinetic level with common occupation f exchanges with all four populations.

For one carrier, use particle flow directed from right to left and normalize the left cell activity to one. Let Δ be the right activity minus one. The two half-cell resistances are rL and rR and the transfer resistance is rT. At fixed f let bL and bR be net capture rates evaluated at the two adjacent cell activities transported to the common potential, dL and dR their derivatives with respect to the normalized activities. Electron capture is proportional to 1−f, hole capture to f. Thermal emission follows detailed balance. Define Xᵢ = 1 + rᵢ dᵢ. Solving the two interface balances eliminates both face activities.

```text
T  = (Δ + rL bL/XL − rR bR/XR)/(rT + rL/XL + rR/XR)
CL = (bL + dL rL T)/XL
CR = (bR − dR rR T)/XR
```

T is the transfer rate. CL and CR are the two net captures. The electron continuity contributions in particle units are T−CL and −T−CR. The hole contributions have the opposite signs. At DC require the sums of electron and hole capture to agree. Bracket the trap chemical potential by the four cell quasi-Fermi levels, solving the dielectric feedback at each evaluation. At equilibrium the common chemical potential gives zero transfer and capture. A shared DC sink is distributed over the adjacent volumes with the corresponding face correction. The physical balance on each side is independent of that bookkeeping choice.

For the Jacobian, differentiate the steady rate constraint implicitly. For AC, retain the difference of electron and hole captures as the rate of stored electrons. Eliminate the occupation response with a scalar Schur complement. The dynamic coordinate is log(f/(1−f)), keeping the vacancy population available close to saturation. Both the charge and particle balances respond to that mode. Dynamic electronic transients with charged populations are still excluded.

## Evidence and limitations

The [independent review](JointReview.md) solved the seven local unknowns explicitly and checked a separate full device reference. The largest complex Y difference in its 12 synthetic biased-device cases was 2.26 × 10⁻¹² relative. Those examples cover two charge signs and a limited set of barrier, temperature and bias conditions. They do not calibrate a material or test the microscopic momentum distribution.

The [initial study](../validation/joint/results.json) uses the [original plan](../validation/joint/criteria.json). Charge, carrier balance, zero equilibrium loss, opposite orientation, terminal Y and separate-model limits passed. The 40 to 80 cell change was 1.9743%, above 0.5%. Early step ratios also missed. On [40 to 320 cells](../validation/joint/fine_results.json) the final step was 0.16084% and the minimum successive difference ratio was 3.305. The original 80-cell right-contact DC slope missed the 10⁻⁵ relative target. The same test missed at 160 cells. Every interior interface slope was within 4.13 × 10⁻¹⁰ relative in the three-step sweep.

For a conductive contact, a tiny voltage difference between nearly equal floating-point quasi-Fermi levels can limit the accuracy of a second numerical differentiation. The [precision experiment](../validation/joint/precision_results.json) solves J δy = −R for one further Newton increment at each perturbed bias. It compares the raw face currents, currents after rounding y + δy, and I(y) + I′(y)δy using a complex-step directional derivative. This separates representability of the state update from its physical current effect. Maximum relative slope errors were 6.94 × 10⁻⁵, 6.94 × 10⁻⁵ and 4.21 × 10⁻¹⁰ respectively. The largest current increment was 4.14 × 10⁻¹¹ A/cm². Raw perturbed charge residuals were below 9.13 × 10⁻²¹ C/cm² and carrier errors below 6.24 × 10⁻¹¹ A/cm². The linear residual tests the additional solve only. Default currents, archived misses and original scientific gates are unchanged. See the [independent precision check](PrecisionReview.md).

Run each command separately. The first two reports intentionally exit 1. The [refinement](../validation/joint/fine_criteria.json) and [precision](../validation/joint/precision_criteria.json) follow-ups retain the original thresholds.

```sh
python -m validation.joint.run
python -m validation.joint.fine
python -m validation.joint.precision
python -m pytest -q tests/test_joint.py tests/test_joint_review.py tests/test_precision_review.py
```

Open work includes experimental interface parameters and spectra, microscopic transmission and momentum selection, strong injection and offset sweeps, multiple simultaneous charged states, nonlocal tunneling and time-domain site kinetics. Keep H184 partial.
