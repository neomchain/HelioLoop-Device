# SCAPS-1D feature investigation and evidence

The [mesh and selector study](MeshReview.md) adds 16 profiles. Across all 44 profiles the node mean is consistent with 1/Z and 19 fail the spatial criterion. These are black-box findings about the observable.

The [contact study](ContactAudit.md) reproduced the exported admittance convention across 28 profiles. Eleven fail spatial current consistency. The [paired DC study](DCStudy.md) isolates thermal effects. All six strict physical AC comparisons remain open.

The 0.5.0.dev0 [selective-contact controls](SelectiveReview.md) confirm an effective fixed right-hole drive under the stated exchange model at 1 MHz. All 12 native probes miss the physical complex-admittance limit. The six original targets stay open. Consult the [full task register](../MASTER_TASK_CHECKLIST.md) for implementation and validation boundaries.

**Full parity remains open.** This review covers the requested capabilities against [Ghent University's feature list and dated release history](https://scaps.elis.ugent.be/), the publications linked below, independently implemented Python code, and controlled outputs of SCAPS 3.3.12. The website's introductory version label and release history differ. The executable's own result headers identify the reference run. Requirements in the tables include the engineering brief's extensions. They do not imply that every item belongs to SCAPS.

We used only public model descriptions, input and output files and the normal external scripting interface. The [fresh silicon replay](Verification.md#fresh-external-black-box-replay) describes the authorized behavioral check, REA comparison and numerical evidence. The simulator and regression tests run independently of any external installation.

| Status | Meaning in this report |
|---|---|
| V | Scientifically validated **only for the stated test or analytical limit**. External data or an analytical identity establishes a quantitative bound. |
| U | Implemented but unverified against a suitable independent scientific reference. Functional tests may exist. |
| P | Partially implemented, restricted scope or unresolved discrepancies. |
| M | Missing. A different approximation or adjacent workflow cannot establish this capability. |

Update a status alongside a model or evidence change. To promote an entry to V, add a documented reference, a prespecified error bound and a reproducible passing test. [Regression results](Verification.md) and the [strict failures](../validation/audit.json) take precedence over broader historical descriptions.

The 0.3.0 evidence covers [control probes](Controls.md), [transport experiments](Transport.md), [charged defects](Defects.md), [grading](Grading.md) and [independent checks](CrossReview.md). The [advanced matrix](../PARITY.md) records additional research features and omissions.

For 0.4.0, see the [complete master register](../MASTER.md), [independent flux calculation](Flux.md), [uniform-film comparison](NativeAC.md), [AC conservation and convergence](Admittance.md) and [experimental replays](Experimental.md). The validation labels below refer to the stated cases only.

## 1. Electrical transport

The [original SCAPS model paper](https://doi.org/10.1016/S0040-6090(99)00825-1) describes the coupled electrostatics and carrier balances. [Verschraegen and Burgelman](https://doi.org/10.1016/j.tsf.2006.12.049) distinguish interface barrier tunneling from thermionic transfer. Relevant implementations are [engine.py](../helioloop_device/engine.py) and [model.py](../helioloop_device/model.py).

| Capability | Status | Evidence and boundary |
|---|---|---|
| Self-consistent Poisson solution | V | Built-in potential, discrete Gauss law and integrated charge in [tests](../tests/test_device.py) and the audit. |
| Electron and hole continuity | V | Both signed integrated carrier balances and terminal current conservation, including the six numerical stress cases. |
| Drift–diffusion | V | Isothermal nondegenerate 1D model. Uniform slab and independent Sesame CdS/CdTe J–V regression. |
| Heterojunctions and advanced boundary laws | P | Separate half-cell transport, band offsets, charge and sheet capture. No complete simultaneous treatment of transfer barriers and trap-assisted paths. |
| Thermionic emission | P | [Richardson masses or explicit velocities](Defects.md). Two-way detailed balance and temperature scaling verified on idealized structures. No measured heterobarrier sweep. |
| Intraband tunneling | P | [WKB exchange](Transport.md) on a specified additional barrier with thermal averaging and optional DC field feedback. No general nonlocal band-edge search. |
| Contact tunneling | P | Finite exchange at either contact with reciprocal WKB transport. No image-force lowering or calibrated metal model. |
| Interface-state tunneling | P | Separate WKB paths can attenuate left and right electron or hole capture and emission. No self-consistent nonlocal capture spectrum. |
| Field-dependent transport | P | Saturating drift speed checked in a slab. No field-enhanced trap emission or avalanche model. |
| Ohmic contacts | V | Fixed carrier exchange, dark resistor conductance. |
| Schottky contacts, work function and finite surface velocities | P | Prescribed metal work function and independent velocities. Sesame exercises one back barrier. Image-force lowering and a microscopic contact model remain open. |
| Area-normalized series resistance and shunt conductance | V | DC and complex small-signal terminal relations, analytical resistor check. |
| Temperature-dependent statistics, densities of states and thermal speeds | P | Boltzmann statistics. Optional reference-temperature scaling of densities and capture rates. Missing material-specific calibration and degenerate statistics. |
| Semiconductor grading | P | Parameter-by-parameter coverage in section 4. |
| Interface charge and transport | P | Fixed charge, charged two-sided capture, DC electrostatics and AC relaxation. [Joint transfer and capture](Joint.md) supports one charged population per boundary. |

## 2. Defects and recombination

[Decock, Khelifi and Burgelman](https://doi.org/10.1016/j.tsf.2010.12.039) formulate coupled charge states. [Burgelman et al.](https://www.sciencedirect.com/science/article/pii/S0040609012013028) discuss grading and metastability. See [defect and interface checks](../tests/test_physics.py), [charged-trap checks](../tests/test_extended.py) and the [archived sheet diagnostic](../VALIDATION.md#saygili-baseline-diagnostics).

| Capability | Status | Evidence and boundary |
|---|---|---|
| Bulk neutral SRH centers | V | Effective lifetimes. Homojunction integrated recombination error below 0.55% on the illuminated controls. |
| Donor and acceptor monovalent bulk defects | P | Occupancy charge and AC relaxation. Charge and DC derivative tests, no measured trap spectroscopy. |
| Multiple independent bulk levels | U | Sum separate charge and capture contributions. |
| Divalent, amphoteric and custom multivalent centers | P | [Coupled charge ladders](Defects.md) with stationary and small-signal populations. [Independent master-equation checks](CrossReview.md). No correlated two-electron jumps or distributed multivalent interface levels. |
| Gaussian, uniform, exponential and one-sided band tails | P | Finite energy quadrature of independent bulk levels. No distributed interface levels or universal tail calibration. |
| Spatial defect concentration | P | [Species-specific piecewise linear profiles](CaptureReview.md) for bulk centers, integrated over each cell. The common layer multiplier still uses midpoint values. |
| Capture cross-sections varying with energy | P | [Tabulated electron and hole cross sections](CaptureReview.md) and explicit thermal speeds. Finite support and independent SRH levels. Material-specific calibration remains open. |
| Occupations and charge states | P | Single-level and distributed bulk occupations, multivalent state probabilities, interface occupation and integrated charge. Limited to the specified transitions. |
| Optical excitation of traps and impurity photovoltaic response | P | [Multiple competing discrete species](PhotoReview.md) under one subgap beam in a single layer. External impurity spectrum validation remains open. |
| Structural metastability and state transitions | P | [Two-configuration kinetics](Transport.md) with a shared site inventory and activated carrier-dependent rates. Conversion fraction is uniform in one layer. |
| Bias, thermal and illumination preconditioning of metastable defects | P | Timed stages produce a frozen project for subsequent measurement. No validated material-specific rate network. |
| Interface SRH and capture from both materials | P | Neutral or charged sheet with four capture speeds. Legacy single-sided speed also available. The Saygili comparison checks a local rate only. |
| Charged interface defects | P | [One donor or acceptor level per boundary](Defects.md), including AC charge and carrier sinks. Analytic pole, DC derivative and terminal conservation tests. Multiple charge states per sheet remain open. |
| Radiative and Auger recombination | V | Analytical excess-carrier rate law checked against a perturbed homogeneous slab. |
| Recombination component profiles | P | Bulk SRH, radiative, Auger and sheet contributions are available. Independent spatial validation covers total recombination in the controls. |

## 3. Optical calculation

Ghent's [generation note](https://scaps.elis.ugent.be/SCAPS%20Application%20Note%20Generation%20Models.pdf) and [absorption note](https://scaps.elis.ugent.be/SCAPS%20Application%20Note%20Absorption%20Models.pdf) describe broader source and absorption choices. HelioLoop's [optical models](../OPTICS.md) and [optical tests](../tests/test_optics.py) use independent equations and source tables.

| Capability | Status | Evidence and boundary |
|---|---|---|
| AM0, AM1.5G and AM1.5D | V | ASTM G173-03 extraterrestrial, global tilted and direct columns over 280–4000 nm. Integrated-power tests cover the distributed band. These bins can differ from SCAPS editions. |
| User and analytical illumination | P | Integrated bins, CSV irradiance, monochromatic and normalized Planck sources. No full catalog of source geometries. |
| Front transmission and optical filters | P | Entry factor and preprocessing of incident spectral bins. Filter preprocessing changes the incident power denominator. |
| Rear reflection and internal passes | V | Exact geometric sum for a planar attenuating stack with scalar boundary reflectances. Check against an analytical slab. |
| Front and rear illumination | V | Reversed-stack symmetry and [independent two-sided Maxwell calculation](CrossReview.md). Beams add incoherently. |
| Spectral cutoffs and attenuation | V | Explicit zeroing beyond endpoints and interpolation in a tabulated transmission test. |
| Wavelength- and depth-dependent absorption | P | [Piecewise-linear α(x,λ)](Transport.md) with integration over every cell. Both beam directions tested. No graded coherent optical constants. |
| Analytical absorption | P | Step, power law, [Urbach tails and multiple transitions](Grading.md). No independent material calibration. |
| External generation G(x) | V | Piecewise-linear volume integration with an analytical ramp and the Sesame example. |
| Optical generation and absorption visualization | U | Experiment output includes depth G and resolved spectral balance. |
| Photon and optical energy conservation | V | Exact single-pass monochromatic accounting and per-wavelength multipass tests. Full operating-device energy and thermal balance remain open. |

## 4. Materials and device editing

| Capability | Status | Evidence and boundary |
|---|---|---|
| Material library | P | Editable illustrative inputs including silicon, CdTe, CIGS and perovskite. No comprehensive, calibrated property database. |
| Donors and acceptors | U | Independent fully ionized concentration profiles. Net doping is their difference. |
| Composition dependence | P | Tabulated y(x) and property versus y via [read_grd](../helioloop_device/interchange.py), plus [quadratic alloy bowing](Grading.md). No multicomponent phase model. |
| Gap, affinity, mobility, permittivity, densities of states | U | Independent spatial profiles evaluated at mesh sites. |
| Recombination coefficients and defect grading | P | Radiative and both Auger coefficients, common and per-species trap scaling. |
| Linear, exponential, Gaussian and file-based grading | P | Single-layer profiles include error and complementary error functions. No shared coordinates across several layers. |
| Layer editing and reordering | P | Layer editor and ordered project tuple. Boundary-dependent data need review whenever geometry changes. |
| Duplication and splitting | P | Desktop duplication and equal half-width splits. Splitting interpolates linear net doping. Spatial profiles require explicit subdivision. Check boundary data and any imported G(x) after a geometry change. |
| Reusable material files | P | Save and import individual layer JSON files, project JSON and layer CSV. Full legacy materials-file support is absent. |
| Contacts and interface editors | P | Device settings expose parameters. Unsupported physics cannot be edited into existence. |
| Physical units and automatic conversion | P | Fixed internal conventions and format-specific conversions below. No dimensional parser for arbitrary expressions. |

## 5. Measurements

The [analysis routines](../helioloop_device/analysis.py), [measurement functions](../helioloop_device/measurements.py) and [measurement tests](../tests/test_research.py) share the same state linearization. Ghent's [version history](https://scaps.elis.ugent.be/) documents the separate AC, apparent doping, spectral response and radiative-limit workflows.

| Capability | Status | Evidence and boundary |
|---|---|---|
| Dark and illuminated J–V | P | [All six controls](Verification.md) pass the 1% peak-current target using measured thermal statistics. SI still misses this target. Homojunctions only. |
| Voc, Jsc, FF, PCE and MPP | V | Piecewise-linear interpolation and exact segment maxima. Five light controls and the independent heterojunction within the stated limits. [Three measured module traces](../validation/sandia/README.md) independently check Isc, Voc, FF, Imp, Vmp and Pmp. |
| Band and quasi-Fermi energies | V | Short-circuit and equilibrium RMS thresholds in the audit. |
| Electron and hole distributions | V | RMS log-density limits on the six controls. |
| Electric field and potential | V | [Field profiles](Verification.md#electric-field-and-component-currents) agreed within 0.37% peak-normalized RMS in six zero-bias controls. Potential difference checked by integration and at equilibrium. |
| Separate electron and hole currents | V | [Face comparisons](Verification.md#electric-field-and-component-currents) at short circuit or in the dark. Both component RMS errors were below 0.18% of the short-circuit magnitude on illuminated controls. |
| Recombination components and trap occupancy | P | See section 2. |
| Dark EQE | V | Maximum error below 0.000515 on step absorbers, 19 wavelengths per case. |
| Bias-light and voltage-biased EQE | P | DC perturbation test at a single bias and wavelength. No broadband calibrated bias scan. |
| Spectral responsivity | U | Converts differential EQE by qλ/(hc), with the same operating point. |
| C–V and C–f | P | [All six native mismatches](NativeAC.md) reproduced on a separate flux system. Opposite orientations contradict physical reflection symmetry. Native control accuracy remains open. |
| G–V and G–f | P | [Signed impedance](Flux.md) exposes a reporting floor. The original C and G columns and limits remain unchanged. Native G–V fails all six. |
| Complex admittance | V | Homogeneous slab limit, finite surface exchange and [independent mixed-variable checks](Flux.md) for 84 AC points. Native SCAPS discrepancies remain separately listed. |
| Admittance spectroscopy | P | [Stationary blocking ions, passive RC spectra, conditioning and rank diagnostics](IonicAC.md). No unique inversion for microscopic trap populations. |
| Mott–Schottky and apparent doping | P | Analytical uniform depletion test. Requires a positive capacitance, suitable slope and specified constant dielectric. No multilayer dielectric inversion. |
| Shockley–Queisser limit | P | Step absorber, ideal radiative diode, fixed emission geometry. Peak sanity checks only. |
| Measurement comparison and overlays | P | J–V fit returns observed and predicted data. No universal instrument reader or full multiprotocol comparison. |
| Series tandem operation | P | [Experimental measurements](Experimental.md) expose Voc, coupling and file pairing limitations. [Independent 2T, 3T and 4T checks](../TANDEM.md) passed. The published series efficiency misses by 0.4062 points. Independent tracking of the rounded piecewise-linear subcell curves still falls below the minimum required efficiency. |

## 6. Research automation and data interchange

| Capability | Status | Evidence and boundary |
|---|---|---|
| Multiple parameter sweeps, nested and simultaneous | U | Cartesian and paired modes in [research.py](../helioloop_device/research.py). |
| Automatic recording, measurement sessions and queue | P | SQLite requests, status, results and replayable project data. No distributed scheduler or complete legacy session migration. |
| Experimental curve fitting | P | Synthetic J–V and [independent resistor recovery](CrossReview.md). No cross-observable uncertainty model. |
| Multivariable optimization | P | [Independent maximum-power bound](CrossReview.md) on the test device. No general global optimality guarantee. |
| Plotting and export | P | Matplotlib, CSV, project and measurement JSON. Arbitrary synchronized plot layouts remain open. |
| SCAPS definitions | P | [Electrical importer](../helioloop_device/scaps_input.py) accepts a dark, uniform subset. Unsupported active tunneling, complex profiles, complete settings and unsupported sections raise errors. Some unused fields remain unchecked. |
| Spectra, absorption, grading and generation imports | P | Restricted formats below. No implicit library search, multi-layer grading or general deck translation. |
| Validation of imported parameters | P | Core model validation and [malformed table tests](../tests/test_interchange.py). Confirm source units before import. |
| Headless execution, scripting and Python | U | Python API, CLI, data-only protocols and [agent adapter](../helioloop_device/agent.py). No interpreter for SCAPS scripts or custom DLLs. |
| Desktop exposure | P | Shared numerical engine and experiment requests. Coverage of every Python call and every model combination has not been verified. |

### Missing parts of partially implemented models

| Subproblem | Status | Required evidence |
|---|---|---|
| General nonlocal tunneling through a resolved multilayer potential | M | Compare turning points, both directional fluxes and field derivatives with an independent nonlocal transport solver. |
| Joint thermionic discontinuity and two-sided trapped sheet capture | P | [Independent local and device checks](JointReview.md) for one level. Need microscopic transport, high injection and calibrated experiments. |
| Distributed or multivalent charged sheets | M | Simultaneous occupation and charge for multiple coupled interface transitions. |
| Spatially varying metastable conversion inside one layer | M | Resolve local structural populations over a full bias and temperature history. |
| Full optical transitions for several charged centers at once | P | [Photon and carrier controls](PhotoReview.md) pass in one layer. Independent coupled electrical solutions, distributed energies, multilayer competition and measurements remain open. |
| Full SCAPS project, script and result interchange | M | Reproduce legacy session settings, action sequences and file semantics across versions. Only the documented subset is supported. |

The current evidence cannot certify those subproblems. Further validation needs prospective reference decks and criteria for each declared operating range. No populated status in this table grants device-level predictive accuracy.

### Optical and grading readers

```python
from dataclasses import replace
from helioloop_device import silicon
from helioloop_device.interchange import read_spe, read_abs, read_grd

project = silicon()
first = project.layers[0]
gap = read_grd("gap-vs-composition.grd", "eg", first.width_um,
               composition="fraction-vs-depth.grd")
first = replace(first, absorption_table=read_abs("film.abs"), profiles=(gap,))
project = replace(project, layers=(first, *project.layers[1:]),
                  spectrum=read_spe("illumination.spe"))
```

| File | Input convention and checks |
|---|---|
| `.spe` | Increasing nm and integrated W/m² per bin. Multiply by 10⁻⁴λ/(hc) with λ in metres. Spectral density per nm belongs in the separate CSV irradiance reader. |
| `.abs` | Increasing nm and absorption in m⁻¹. Divide the second column by 100 for cm⁻¹. |
| `.gen` | Micrometres and m⁻³ s⁻¹. The [generation reader](../helioloop_device/io.py) converts to cm⁻³ s⁻¹. Span both contacts. |
| `.grd` | Position defaults to µm. Explicit relative position or thickness selects x/d. Pass `position="relative"` for headerless fractions. Property interpolation accepts linear and logarithmic. Shared-layer ranges and extrapolation are rejected. |
| Graded property | Use `donors`, `acceptors`, `nc`, `nv` in m⁻³, `mu_n` and `mu_p` in m²/(V·s), `radiative` in m³/s, `auger_n` and `auger_p` in m⁶/s, `alpha` in m⁻¹, `eg` and `chi` in eV, or dimensionless `eps` and `trap_scale`. Normalize absolute trap profiles first. When using donors or acceptors, set signed doping to zero and remove its end value. |
| Composition | Supply a separate piecewise-linear composition file bounded in [0,1]. Each crossing of a property knot adds a depth knot. The result can represent nonmonotone composition profiles. |

The optical and grading tables can begin with a descriptive header. They must contain two finite numeric columns with strictly increasing first coordinates. The caller selects the physical property and is responsible for matching its expected SI units. A declared conflicting unit may raise an error, but no automatic unit inference is attempted. Local behavioral checks read 100 Si absorption points, 120 legacy and 2,002 newer global spectrum bins, logarithmic acceptor grading and a linked composition/gap pair. The repository uses original synthetic fixtures for these tests.
