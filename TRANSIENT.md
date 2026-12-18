# Blocking ionic transport and voltage scans

The transient solver couples one or more mobile species to the electronic [drift–diffusion model](MODEL.md) through Poisson's equation. In the default mode electrons and holes reach steady state at every step. Pass `electronic=True` for [coupled carrier storage and displacement](docs/Transport.md). This approximation targets slow ionic motion when electronic relaxation is much faster. An early coupled vacancy and carrier model is described by [Courtier et al. (2019)](https://doi.org/10.1007/s10825-019-01396-2). The following discussion describes the default quasistatic mode.

## Run the example

```python
from helioloop_device.transient import example, simulate

project, options = example()
profiles = []
result = simulate(project, snapshots=profiles, **options)
print(result["terminal_V"], result["J_A_cm2"])
print(profiles[-1]["x_um"], profiles[-1]["ion_1_cm3"])
```

The example uses an illustrative perovskite n–i–p structure, one positive mobile species in the central film and the default 650 nm illumination. The protocol starts from a uniform concentration, holds 0 V for 2 s, ramps to 1.1 V over 4 s, then returns to 0 V over 4 s. The initial hold preconditions the device. For an equal preconditioning history when changing scan rate, hold the first two times fixed and scale elapsed time after the hold. The supplied parameters demonstrate the equations and carry no experimental calibration.

| Argument | Meaning |
|---|---|
| times_s | Strictly increasing finite sample times, in seconds |
| biases | Scalar or array of internal right-contact potentials, in V |
| light | Nonnegative scalar or array multiplying the project's generation profile |
| species | One or more dictionaries or `Ion` objects with the fields below |
| max_step_s | Optional positive integration step limit. Without one, each sample interval is one step. |
| snapshots | Optional empty list. Receives one dictionary of equal-length depth arrays per requested time. |

Each species has a zero-based `layer`, a nonzero signed integer `charge` in units of q, a positive initial `density_cm3` and a constant positive `diffusivity_cm2_s`. Layers are impermeable to ions. Multiple species can occupy one layer. For example, two mobile species can have opposite charge, different concentrations and different diffusivities.

```python
options["species"] = [
    dict(layer=1, charge=1, density_cm3=2e15, diffusivity_cm2_s=2e-11),
    dict(layer=1, charge=-1, density_cm3=1e15, diffusivity_cm2_s=1e-11),
]
options["max_step_s"] = 0.1
result = simulate(project, **options)
```

Schedules interpolate linearly between sample times. Consecutive equal values model a hold. Use a short ramp to specify a rapid change and refine until results converge. Recovery can be modeled by a final dark or low-bias dwell. Illumination changes scale the existing source, preserving its spectral shape.

Returned columns include time, voltage before and after series resistance, light multiplier, electronic terminal current including shunt, its across-device spread, and the areal inventory and centroid of each species. The mobile densities in snapshots are zero outside their layers and at zero-volume contact sites. The signed `ion_charge_cm3` includes the compensating background.

## Equations and numerical solution

Write u = ψ/VT, c = N/N₀ and w = z(uᵣ − uₗ). With B(w) = w/expm1(w), B(0) = 1, the normalized flux on an interior face is

```text
F = (D / Δx) [B(w)cₗ − B(−w)cᵣ]
hᵢ (cᵢ,new − cᵢ,old) + Δt (Fᵣ,new − Fₗ,new) = 0
ρion = q Σ z N₀ (c − 1)
```

Here Δx is center separation and hᵢ is the cell width. At zero flux the neighboring concentration ratio is exp(−w). Boundary fluxes vanish. Summing all rows cancels the internal fluxes exactly. The background cancels the initial uniform ionic charge. Redistribution alters the local potential and hence electronic transport, capture and recombination.

The solver uses backward Euler and a sparse coupled Newton system for the three electronic variables per node and the normalized mobile densities. A fixed-ion electronic predictor handles illumination and large voltage changes. The simultaneous Newton correction includes derivatives of ionic flux with respect to potential and of Poisson charge with respect to ionic concentration. Each accepted step requires nonnegative concentrations and relative inventory error ≤ 10⁻⁸. Only normalized negative roundoff within 10⁻¹⁴ of zero is set to zero. Failed checks raise `ConvergenceError`. Decrease the step size and resolve both boundaries with the mesh when charge accumulates strongly.

## Local checks

Reproduce with `python -m pytest -q tests/test_transient.py`. Six tests passed on Windows. Acceptance criteria are in the tests.

* In the dilute two-volume slab at 40 mV, the analytical concentration ratio at 1 s is 1.20940072. The absolute error decreased from 0.0236584 to 0.0128182, 0.0066950 and 0.0034248 as Δt decreased from 0.5 s to 0.0625 s by factors of two. The discrete solution agreed with the independently evaluated backward Euler formula within 2 × 10⁻⁹.
* For blocking equilibrium under a linear potential, absolute centroid errors against the continuous exponential distribution were 0.00201342, 0.000503590 and 0.000125912 µm for 8, 16 and 32 cells.
* Two oppositely charged species drifted in opposite directions and altered the potential. Tests require each inventory within 10⁻¹¹ relative and local Gauss-law residual below 10⁻¹⁵ C/cm². A separate test covers a light ramp followed by recovery.
* In the illustrative scan, current at 0 V after the hold and after the return was −38.4781 and −38.6616 mA/cm² at the 0.4 s step limit. Refining to 0.1 s gave −38.5019 and −38.6636 mA/cm². Peak electronic current spread was below 1.5 × 10⁻¹⁰ A/cm². The rate-dependence test accelerates the entire schedule including preconditioning.

## Scope

The default quasistatic current omits displacement current and electronic storage. Do not interpret it as the full high-frequency response, transient photocurrent or open-circuit photovoltage. The model assumes dilute ions, ideal blocking boundaries, constant temperature, no site saturation, no creation or loss of species, and no direct ion–trap reactions or degradation. Dense interface layers may violate the dilute assumption. Time convergence on analytical controls does not establish agreement with measured hysteresis. [Independent controls](docs/CrossReview.md) include a dilute drift transient. Full measured trajectories remain unverified.
