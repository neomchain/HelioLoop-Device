# HelioLoop Device 0.5.0.dev0

The new [joint interface model](docs/Joint.md) combines finite transfer with a charged state and includes DC and small-signal checks. Read the [spatial AC](docs/ContactAudit.md), [DC collocation](docs/DCStudy.md), [ionic settling](docs/IonStudy.md) and [MR281](docs/Pairing.md) reports before using these results as benchmarks.

**Development snapshot.** [Last published research preview 0.4.0](https://github.com/neomchain/HelioLoop-Device/releases/tag/v0.4.0) · [Development setup](docs/Development.md) · [Master handover](HELIOLOOP_MASTER_HANDOVER.txt) · [State](DEVELOPMENT_STATE.json) · [Task checklist](MASTER_TASK_CHECKLIST.md) · [Continuation prompt](NEXT_AGENT_PROMPT.txt)

This branch adds [energy and depth dependent capture](docs/CaptureReview.md), [competing optical traps](docs/PhotoReview.md) and [measured tandem maps](docs/PortMaps.md). [Selective contacts](docs/SelectiveReview.md), [periodic transients](docs/Periodic.md) and [the source archive investigation](docs/Reconstruction.md) narrow the remaining discrepancies. [Current native build records](docs/checkpoints/README.md) include the five expected failures. [New spectral comparisons](docs/Spectral.md) preserve two additional scientific discrepancies.

HelioLoop Device is a Python application for solving one-dimensional photovoltaic devices and comparing simulations with measurements. The desktop application, command line, batch protocols and agent API share the same NumPy/SciPy engine. They run offline. No SCAPS installation, HelioLoop campaign checkout, API key or proprietary runtime is required.

**Research preview.** The core has quantitative reference tests. The six SCAPS cases still miss stricter agreement targets and a published tandem peak-efficiency comparison exceeds tolerance. Read the [verification report](docs/Verification.md) before interpreting a prediction. [Feature matrix](docs/SCAPS.md) · [Advanced models and limitations](PARITY.md) · [Performance](docs/Performance.md) · [API compatibility](docs/Agent.md)

## Changes in 0.4.0

The admittance solver resolves electron, hole and displacement currents at both contacts. An [independent AC calculation](docs/Flux.md) covers all 84 control points. [Native experiments](docs/NativeAC.md) reproduce the contact anomaly on uniform films. A physical two-terminal response still misses native targets. The diagnostic drive remains outside the simulator.

New [ionic impedance and relaxation spectroscopy](docs/IonicAC.md) protocols support blocking ions, signed impedance, area normalization and tests of parameter identifiability. [Experimental tandem replays](docs/Experimental.md) expose four additional discrepancies. Consult the [master checklist](MASTER.md) and [checkpoint](docs/Checkpoint.md) for all outstanding work.

## Changes in 0.3.0

The [six controls](docs/Controls.md) meet the 1% peak-current criterion when using the independently measured SCAPS thermal convention. SI constants remain the default. The strict native AC targets remain unresolved. [Independent tandem checks](TANDEM.md) include a bound on what can be inferred from the published subcell curves.

Use the [new protocols](docs/Transport.md) for thin barriers, optical defect excitation, structural conditioning and electronic transients. See [coupled defects](docs/Defects.md), [optics and grading](docs/Grading.md) and [independent checks](docs/CrossReview.md) for scope and evidence.

## Standalone desktop

Download the [0.4.0 research preview](https://github.com/neomchain/HelioLoop-Device/releases/tag/v0.4.0) and see [native test results](docs/Release.md) for platform and signing details.

Extract the entire matching archive. The executable needs its companion files. The desktop uses Tk and Matplotlib and includes the interpreter, numerical libraries and spectrum data. Native packages are unsigned by a commercial publisher and the Mac bundle is not notarized. Check the supplied checksums. Use source installation if local policy prevents running the bundle.

| Target | Launch after extraction |
|---|---|
| Windows x64 | Open `HelioLoop-Device/HelioLoop-Device.exe`. |
| Linux x64 | Extract with `tar xzf HelioLoop-Device-Linux-x64.tar.gz`. Run `./HelioLoop-Device/HelioLoop-Device` in a desktop session. |
| macOS Apple Silicon | Open `HelioLoop-Device.app`. Terminal users can extract the archive with `ditto -x -k HelioLoop-Device-macOS-arm64.zip .`. |

The [native build workflow](.github/workflows/native.yml) uses Windows Server 2022, Ubuntu 22.04 and macOS 15 ARM64 with Python 3.12. These are the tested configurations. Intel macOS, Monterey and other OS versions have no release claim. The separate Python wheel provides both command-line and importable APIs.

## Python installation

Use a fresh Python 3.12 environment. The core dependencies are NumPy and SciPy. The optional desktop needs Python with Tcl/Tk and Matplotlib. On Debian or Ubuntu with distribution Python, install `python3-tk` for the desktop. Headless jobs need no display.

```sh
python -m venv .venv
# Activate in PowerShell
.venv\Scripts\Activate.ps1
# Or activate in a macOS/Linux shell
source .venv/bin/activate
```

From the folder containing the wheel, choose one installation.

```sh
python -m pip install helioloop_device-0.4.0-py3-none-any.whl
python -m pip install "helioloop_device-0.4.0-py3-none-any.whl[desktop]"
```

For development from the source directory, run `python -m pip install -e ".[desktop,test]"`. Launch with `helioloop-device` or `python -m helioloop_device desktop`.

## A first measurement

The starting project is a silicon n–p junction under monochromatic 650 nm light. The preview shows input band edges at zero electrostatic potential. Select **J–V curve** and **Run measurement** to solve the device. Select **Illumination** for a reference spectrum. Choose **Energy bands** or **Recombination channels** to inspect the calculated profile at the specified internal voltage.

Double-click a layer to edit it. The device settings include contacts, interfaces, optics and numerical controls. Complex values use JSON. Exported single-layer JSON can be reimported as a material. The library includes two CdS and CdTe entries from the NIST Sesame example, plus illustrative semiconductor values. Check profiles and interface data when changing geometry. For a graded stack, edit the normalized coordinates explicitly before splitting a layer.

The **Research workbench** opens a snapshot of the current project. Choose a protocol to load editable settings. Select axes and tables after running. **Save session** preserves the inputs, summary and tables. The tandem and ion demos use their own examples. [Workbench and protocol reference](docs/Methods.md)

## Command line

Use a new directory for each export. The first measurement writes J–V, node and face CSV files, a project snapshot and summary JSON. The templates command includes complete protocols for optics, AC, tandem, transient, sensitivity and yield studies.

```sh
helioloop-sim example silicon.json
helioloop-sim run silicon.json dc --points 81 --profile-bias 0.4
helioloop-sim templates protocols
helioloop-sim measure silicon.json protocols/optical-balance.json light
helioloop-sim measure silicon.json protocols/tandem-series.json stack
helioloop-sim measure protocols/ion-device.json protocols/ion-protocol.json ions
helioloop-sim enqueue jobs.sqlite silicon.json protocols/parameter-grid.json
helioloop-sim work jobs.sqlite
helioloop-sim records jobs.sqlite
```

Use `helioloop-sim import-def device.def electrical.json --temperature 300` for the supported dark electrical subset. The [import matrix](docs/SCAPS.md) gives the accepted units and important exclusions.

## Python API

```python
import numpy as np
from helioloop_device import Device, Project, LinearResponse, metrics, sweep

project = Project.load("silicon.json")
device = Device(project)
curve, states = sweep(device, np.linspace(0.0, 0.62, 81))
result = metrics(curve, device.incident)
nodes, faces = device.profile(states[0])
small_signal = LinearResponse(device, states[0])
eqe = small_signal.eqe([450., 650., 850.])
admittance = small_signal.admittance(1e5)
capacitance_F_cm2 = admittance.imag / (2 * np.pi * 1e5)
```

| API | Inputs and returned quantities |
|---|---|
| `Project.from_dict`, `to_dict`, `load`, `save` | Version 1 JSON projects. A layer holds geometry, band parameters, doping, transport and recombination constants. |
| `Device.solve(voltage, light, previous)` | Internal voltage in V, nonnegative optical multiplier and an optional previous state from the same device. Returns the converged state or raises `ConvergenceError`. |
| `sweep(device, biases, light)` | Internal bias sequence. Returns an array of external voltage in V and current into the right contact in A/cm², plus the corresponding states. |
| `metrics(curve, incident)` | Interpolates Jsc and Voc and finds the maximum delivered power on the piecewise-linear curve. Requires coverage through short and open circuit. Incident power uses W/cm². A coarse voltage grid can bias the result. |
| `device.profile(state)` | Node arrays contain depth, potential, band edges, quasi-Fermi levels, free carriers, generation and recombination. Face arrays contain depth, field and carrier currents in the increasing-depth direction. |
| `LinearResponse` | Complex terminal admittance in S/cm² at a frequency in Hz, or differential EQE in collected electrons per incident photon at specified wavelengths in nm. |
| `batch`, `sensitivity`, `optimize` | One project or layer parameter at a time. Supply biases, zero-based layer index or `None` for a project parameter, then values, a centered finite-difference interval, or bounded power-optimization limits. Endpoints participate in optimization. |
| `refine`, `adapt` | Global current-convergence checks or local subdivision using curvature of the dimensionless solution variables. Solve the returned adaptive device to obtain its new state. |
| `helioloop_device.simulate` | Optional HelioLoop agent tool. Pass a project dictionary and a list of internal voltages. Returns JSON-compatible terminal data, power density, metrics and a conservation diagnostic. |

```python
from helioloop_device import batch
from helioloop_device import simulate

observation = simulate(project.to_dict(), np.linspace(0, 0.62, 81).tolist())
for resistance, result in batch(project, np.linspace(-0.05, 0.65, 81),
                                None, "series", [0., 0.5, 1.]):
    print(resistance, result["Pmp_W_cm2"])
```

For independent projects, the caller can dispatch one project per worker process. Each solver instance owns its mesh and state. The existing HelioLoop research campaigns retain their locked solver identities and acceptance criteria.

## Input formats

| Input | Convention |
|---|---|
| Layer CSV | Header includes `name,width_um,doping`. Optional columns use other `Layer` field names. Donor doping is positive in cm⁻³. A different `doping_end` specifies a linear profile. |
| Irradiance CSV | Header `wavelength_nm,irradiance_W_m2_nm`. Increasing wavelengths, nonnegative spectral irradiance. Trapezoidal wavelength weights convert the samples into photon bins. |
| Project spectrum | Each pair is wavelength in nm and **integrated photons per cm² per second in that bin**. Light enters at the first layer unless rear illumination is enabled. |
| Absorption | A table of wavelength in nm and coefficient in cm⁻¹. Linear interpolation within its span, zero outside. A constant `alpha` with a band-gap cutoff is the simple alternative. |
| External generation | SCAPS `.gen` uses µm and m⁻³ s⁻¹. Native JSON uses µm and cm⁻³ s⁻¹. Supply the whole device depth. The solver integrates the piecewise-linear profile over each volume. Set `profile_incident_power` in W/cm² to calculate PCE. |
| SCAPS electrical definition | Separate `.def`, uniform pure-A layers, single-level homogeneous bulk traps, flat-band or specified work-function contacts, right-contact bias and consumer current sign. The conversion translates SI inputs, neutral and charged lifetimes, and supported terminal resistances. Optical settings and action lists require separate configuration. Active tunneling, unsupported grading and interface-recombination sections raise errors. |

## Models and evidence

| Topic | Reference |
|---|---|
| Governing equations and discretization | [DC and AC](MODEL.md), [defects, contacts and grading](PHYSICS.md) |
| Optical source and film interference | [Optics and spectrum attribution](OPTICS.md) |
| Two, three and four terminals, larger stacks | [Tandem circuits and independent comparison](TANDEM.md) |
| Time evolution | [Blocking ions](TRANSIENT.md) and [electronic storage with displacement current](docs/Transport.md) |
| Reproducibility | [Audit](docs/Verification.md), [historical reference runs](VALIDATION.md), [measured module curves](validation/sandia/README.md) |

Run `python -m pytest -q` from the source root. The published tandem efficiency test has a strict expected failure so the discrepancy remains visible. Run `python -m validation.audit --output audit.local.json` for current numerical bounds. Add `--strict` to check the stronger scientific targets, which currently fail. With a display, run `python launch.py --smoke-test` for desktop J–V, spectrum, workbench and tandem checks. Use the [workflow](.github/workflows/native.yml) to reproduce the native bundles.

## Origin and license

This separate repository extends the Apache-licensed `device_simulator` subtree of the local HelioLoop checkout at `b4a7765` (last simulator change `cc76a35`) and adapts its Python research bridge. The parent repositories and studies remain separate. See [LICENSE](LICENSE). Third-party data and publications retain their own terms. Attribution is included with the [spectra](OPTICS.md), [tandem data](validation/tandem/README.md) and [Sandia measurements](validation/sandia/README.md).
