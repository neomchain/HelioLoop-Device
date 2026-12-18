# Measurement protocols and interpretation

## Coordinate and sign conventions

The model uses centimetres, seconds and electronvolts internally. Enter layer thicknesses and profile depth in µm, free and bound volume populations in cm⁻³, sheet densities in cm⁻² and mobilities in cm²/(V s). A positive value of the scalar net doping denotes donors. Terminal J in A/cm² is positive into the right contact. Illuminated power delivery is −VJ. The model solves for internal voltage. Distinguish this from a prescribed external bias whenever series resistance is finite.

Inspect [the DC equations](../MODEL.md), [grading and defects](../PHYSICS.md), [optical conventions](../OPTICS.md), [tandem composition](../TANDEM.md) and [ionic dynamics](../TRANSIENT.md) before assigning physical meaning to an output. Inputs to a protocol use exactly the same units as the Python functions.

## Measurements

A JSON request specifies `kind` plus keyword arguments. The returned object has a `summary` and named column-oriented `tables`. The command line writes the summary, project, original request and each table in its own CSV. An invalid request raises an error. JSON contains data and does not invoke a user-provided Python function. Use the command `helioloop-sim templates protocols` to obtain complete inputs. The curve-fitting template needs data.

| Kind | Quantity | Interpretation |
|---|---|---|
| eqe | EQE, responsivity | Differential probe at fixed external voltage about the DC bias-light state. Current responsivity in A/W equals EQE times qλ/(hc). |
| admittance | G, B, C | One row for every internal voltage and frequency. Y = G + iB, with parallel C = B/(2πf). G and B in S/cm², C in F/cm². |
| mott | 1/C², apparent doping, depth | Positive capacitance on a strictly monotonic terminal-voltage grid with three or more values. A single constant dielectric is assumed. |
| optics | Spectral fractions, generation, input | Energy and photon fractions at each wavelength. Parasitic absorption is a subset of absorption. |
| limit | Jsc, J0, Voc, FF, MPP and efficiency vs gap | Ideal single junction, step absorptance, prescribed cell temperature, one emitting hemisphere. |
| refine | Mesh sequence and current | Stop when the absolute change is at most atol + rtol × absolute current. Failure at the maximum level raises an error. |
| tandem | Subcell curves and differential EQE | Use an ordered list of project dictionaries in `cells`. The string `current` inside this list uses the active project. Source from the first cell. The string `demo` in place of the list selects the included pair. |
| transient | Time trace and depth profiles | The example owns its project and waveform. For custom use, open the generated ion-device.json and ion-protocol.json as a pair. |
| scan | Parameters, metrics and full curves | Grid, paired or seeded uniform trials. Inclusive numerical bounds for grid values and continuous intervals for uniform trials. |
| optimize | Local power maximum | L-BFGS-B over parameters normalized to the unit cube. Inspect convergence status and message. |
| fit | Observed and predicted current | Bounded least squares on an interpolated terminal curve. No extrapolation. |
| sobol | First and total indices, standard errors | Independent uniform inputs, variance of peak power. Parameter numbers start at 1 in the order of the bounds. |
| yield | Cumulative kWh/m² | Sum steady-state maximum power over successive intervals at given temperature and light. Ideal instantaneous tracking, no temporal memory. |

### Apparent doping

For a one-sided abrupt junction with permittivity ε and positive forward voltage V, use depth ε/C and density −2/[q ε d(C⁻²)/dV]. The derivative uses second-order endpoint differences and centered interior differences on the specified voltage grid. Slopes that are nonnegative or indistinguishable from roundoff are flagged with null in JSON and NaN in CSV. Injection, interfaces, mobile ions, distributed traps, finite thickness or several dielectric layers can produce apparent profiles unrelated to the dopants. [Discussion of capacitance artifacts](https://doi.org/10.1002/pip.3196)

### Radiative limit

The calculation sums incident photon bins with energy ≥ Eg for Jsc/q. The dark saturation current density in A/cm² is

```text
J0 = 10⁻⁴ · 2πq (kT)³/(h³c²) · ∫[Eg/(kT), ∞] x²/(exp(x)−1) dx
Voc = VT ln(1 + Jsc/J0)
u + ln(1 + u) = Voc/VT,   Vmp = u VT
Jdelivered(V) = Jsc − J0 expm1(V/VT)
```

The code shifts the integral to resolve small dark currents. Photons are counted at bin centres without interpolating a partially covered boundary bin. The full input spectrum sets the incident power. The shared temperature is the cell temperature. With a 0.02 eV grid at 300 K the default AM1.5G template reaches about 33.69% near 1.34 eV. This is a numerical check on an ideal diode. Optical interference, parasitics, a measured absorptance and nonradiative recombination are absent from this ideal limit. See [Rühle's detailed-balance study](https://www.sciencedirect.com/science/article/pii/S0038092X16001110).

## Research operations

Use `series`, `shunt_conductance` and `temperature` for project parameters. Name a layer parameter with a zero-based prefix such as `1.width_um` or `0.mu_n`. The electronic state at fixed internal voltage is independent of terminal parasitics, so evaluations reuse that curve while only these two quantities vary. When any other input changes the solver recomputes the curve. Use enough voltage points that interpolation error is smaller than the differences being studied.

A fit takes rows of measured terminal V and signed J in A/cm². Supply a broader internal grid to cover the data at every trial. Singular values describe the local Jacobian in mA/cm² per normalized unit of parameter. Small singular values indicate poor local identifiability. They are not confidence intervals. Compare mesh, bias step, initial guess, bounds and repeat measurements. The included inverse test recovers known synthetic values. It does not establish a material parameter from experimental evidence.

For Sobol analysis, each of four independent scrambled designs samples A and B and replaces one column of A with the corresponding column of B. The Jansen estimator of total effect is mean[(f(A)−f(ABᵢ))²]/(2 Var f). First-order effect is 1 − mean[(f(B)−f(ABᵢ))²]/(2 Var f). The standard errors derive from the four replicates. Numerical estimates may leave [0,1]. Increase the sample budget and vary the seed. A power of two of at least 16 samples costs samples × (number of inputs + 2) evaluations before reuse. [Tests of analytical indices](../tests/test_sensitivity.py)

A yield interval uses `hours`, `light`, optional `temperature` in K and optional photon-bin `spectrum`. Each contributes 10 × Pmp in W/cm² × hours to kWh/m². Supply all intervals for a daily or annual estimate. No weather series, inverter efficiency, shading network or degradation history is built in.

The SQLite queue stores the project, request, status and completed result or error inside a single file. A worker claims a write transaction for one whole job. An interrupted job rolls back to pending. Another writer can time out while it runs. Use a single worker, keep grid sizes modest and save the database with your protocol and package version. For larger campaigns the Python generator `scan` yields one evaluation at a time.

In the desktop workbench, choose the measurement, edit its JSON, and run it. Table and axis selectors expose each result column. For a fit, load a two-column CSV with a header. For a custom tandem, select cell files starting on the illuminated side and cancel the file dialog after the last cell. Save a session for the inputs used and calculated tables. Use **Open / new** to select a queue or cancel to create a new one. Double-click a job to restore it.
