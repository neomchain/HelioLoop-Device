# HelioLoop Device master checklist

The 166 primary feature and delivery entries follow the original brief in order. Subsequent entries cover acceptance conditions and additional unimplemented parts of broader requirements. A row stays open until its whole scope meets the declared criteria under independent review. The narrower quantitative results in [SCAPS coverage](docs/SCAPS.md) and [advanced coverage](PARITY.md) do not close an entire row.

M means missing, P means partial, U means implemented with full independent evidence outstanding. V requires completed evidence and independent review for the full row. Only rows labelled optional are outside the mandatory release gate. The source for this register is this file. See [the current checkpoint](docs/Checkpoint.md) for the next actions. Run `python -m validation.checklist` to audit the ledger or add `--release` to require complete evidence.



## Electrical transport

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H001 | mandatory | P | Poisson equation and self-consistent electrostatic calculations | [Record](PHYSICS.md) | Check device profiles, current continuity and independent parameter sweeps |
| H002 | mandatory | P | Electron and hole continuity equations | [Record](PHYSICS.md) | Check device profiles, current continuity and independent parameter sweeps |
| H003 | mandatory | P | Drift–diffusion transport | [Record](PHYSICS.md) | Check device profiles, current continuity and independent parameter sweeps |

## Boundary transport

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H004 | mandatory | P | Thermionic emission across heterojunctions | [Record](docs/Joint.md) | Benchmark activated and reflected transport over offsets and temperatures |

## Barrier transport

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H005 | mandatory | P | Intra-band tunneling | [Record](docs/Transport.md) | Compare flux spectra and turning points to nonlocal reference |
| H006 | mandatory | P | Contact tunneling | [Record](docs/Transport.md) | Compare flux spectra and turning points to nonlocal reference |
| H007 | mandatory | P | Tunneling through interface states | [Record](docs/Transport.md) | Compare flux spectra and turning points to nonlocal reference |

## Fields and contacts

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H008 | mandatory | P | Field-dependent transport mechanisms where supported | [Record](docs/SCAPS.md) | Separate field, barrier, contact and high-injection effects in calibrated structures |
| H009 | mandatory | P | Advanced heterojunction boundary conditions | [Record](docs/SCAPS.md) | Separate field, barrier, contact and high-injection effects in calibrated structures |
| H010 | mandatory | P | Ohmic and Schottky contacts | [Record](docs/SCAPS.md) | Separate field, barrier, contact and high-injection effects in calibrated structures |
| H011 | mandatory | P | Contact work functions and surface recombination velocities | [Record](docs/SCAPS.md) | Separate field, barrier, contact and high-injection effects in calibrated structures |
| H012 | mandatory | P | Series resistance and shunt conductance | [Record](docs/SCAPS.md) | Separate field, barrier, contact and high-injection effects in calibrated structures |
| H013 | mandatory | P | Temperature-dependent carrier statistics, density of states, and thermal velocities | [Record](docs/SCAPS.md) | Separate field, barrier, contact and high-injection effects in calibrated structures |
| H014 | mandatory | P | Comprehensive semiconductor material parameter grading | [Record](docs/SCAPS.md) | Separate field, barrier, contact and high-injection effects in calibrated structures |
| H015 | mandatory | P | Accurate interface charge and carrier transport models | [Record](docs/SCAPS.md) | Separate field, barrier, contact and high-injection effects in calibrated structures |

## Defects

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H016 | mandatory | P | Bulk and interface defects | [Record](docs/Defects.md) | Resolve charge populations and verify independent finite-rate transients |
| H017 | mandatory | P | Neutral, donor, and acceptor defects | [Record](docs/Defects.md) | Resolve charge populations and verify independent finite-rate transients |
| H018 | mandatory | P | Charged interface defects | [Record](docs/Joint.md) | Resolve charge populations and verify independent finite-rate transients |
| H019 | mandatory | P | Monovalent, divalent, amphoteric, and multivalent defects | [Record](docs/Defects.md) | Resolve charge populations and verify independent finite-rate transients |
| H020 | mandatory | U | Multiple defect energy levels | [Record](docs/Defects.md) | Resolve charge populations and verify independent finite-rate transients |
| H021 | mandatory | P | Gaussian, uniform, exponential, and band-tail defect distributions | [Record](docs/Defects.md) | Resolve charge populations and verify independent finite-rate transients |
| H022 | mandatory | P | Spatially distributed defect concentrations | [Record](docs/CaptureReview.md) | Check combined depth laws under local conversion and nonuniform refinement |
| H023 | mandatory | P | Energy-dependent capture cross-sections | [Record](docs/CaptureReview.md) | Compare calibrated cross sections over temperature and excitation |
| H024 | mandatory | P | Defect occupation and charge-state calculations | [Record](docs/Defects.md) | Resolve charge populations and verify independent finite-rate transients |

## Optical and structural conversion

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H025 | mandatory | P | Optically active defects and impurity photovoltaic effects | [Record](docs/PhotoReview.md) | Acquire controlled subgap and temperature-history measurements |
| H026 | mandatory | P | Metastable defect configurations and transitions | [Record](docs/Transport.md) | Acquire controlled subgap and temperature-history measurements |
| H027 | mandatory | P | Defect preconditioning under illumination, temperature, and electrical bias | [Record](docs/Transport.md) | Acquire controlled subgap and temperature-history measurements |

## Recombination

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H028 | mandatory | P | Interface-specific recombination and carrier capture from both neighboring semiconductor layers | [Record](docs/Joint.md) | Verify integrated and spatial sinks independently at both interfaces |
| H029 | mandatory | P | Full SRH, radiative, and Auger recombination analysis | [Record](docs/Defects.md) | Verify integrated and spatial sinks independently at both interfaces |

## Optical budget

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H030 | mandatory | P | Built-in standard solar spectra, including AM0, AM1.5G, and AM1.5D | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H031 | mandatory | P | Custom and analytical illumination spectra | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H032 | mandatory | P | Front-contact transmission and optical filtering | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H033 | mandatory | P | Rear-contact reflection | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H034 | mandatory | P | Internal reflections and multiple optical passes | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H035 | mandatory | P | Front-side and rear-side illumination | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H036 | mandatory | P | Spectral cutoff and attenuation | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H037 | mandatory | P | Wavelength-dependent and position-dependent absorption coefficients | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H038 | mandatory | P | Analytical absorption models | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H039 | mandatory | P | External generation-profile import | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H040 | mandatory | U | Optical generation and absorption visualization | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |
| H041 | mandatory | P | Consistent photon and energy conservation | [Record](OPTICS.md) | Check absolute calibration, spectral boundaries and measured absorption |

## Materials and editing

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H042 | mandatory | P | Extend the existing semiconductor material library | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |
| H043 | mandatory | U | Independent donor and acceptor concentration profiles | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |
| H044 | mandatory | P | Composition-dependent material properties | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |
| H045 | mandatory | P | Spatial grading of band gaps, electron affinities, mobility, permittivity, defect concentrations, and recombination coefficients | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |
| H046 | mandatory | P | Linear, exponential, Gaussian, and file-based grading | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |
| H047 | mandatory | P | Layer duplication, splitting, editing, and reordering | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |
| H048 | mandatory | U | Reusable material definition files | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |
| H049 | mandatory | P | Comprehensive contact and interface editors | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |
| H050 | mandatory | P | Clearly documented physical units and automatic unit conversion | [Record](docs/Grading.md) | Test device and material round trips including graded edges and units |

## Electrical observables

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H051 | mandatory | P | Dark and illuminated J–V characteristics | [Record](docs/DCStudy.md) | Check full sweeps and spatial observables across independent heterostructures |
| H052 | mandatory | P | Voc, Jsc, FF, PCE, and maximum power point | [Record](docs/DCStudy.md) | Check full sweeps and spatial observables across independent heterostructures |
| H053 | mandatory | P | Energy-band and quasi-Fermi-level diagrams | [Record](docs/Verification.md) | Check full sweeps and spatial observables across independent heterostructures |
| H054 | mandatory | P | Electron and hole concentration profiles | [Record](docs/Verification.md) | Check full sweeps and spatial observables across independent heterostructures |
| H055 | mandatory | P | Electric-field and potential distributions | [Record](docs/Verification.md) | Check full sweeps and spatial observables across independent heterostructures |
| H056 | mandatory | P | Individual electron and hole current densities | [Record](docs/Verification.md) | Check full sweeps and spatial observables across independent heterostructures |
| H057 | mandatory | P | Detailed recombination-component analysis | [Record](docs/Verification.md) | Check full sweeps and spatial observables across independent heterostructures |
| H058 | mandatory | P | Defect occupation profiles | [Record](docs/Verification.md) | Check full sweeps and spatial observables across independent heterostructures |
| H059 | mandatory | P | EQE and spectral responsivity | [Record](docs/Verification.md) | Check full sweeps and spatial observables across independent heterostructures |
| H060 | mandatory | P | Voltage-biased and light-biased EQE | [Record](docs/Verification.md) | Check full sweeps and spatial observables across independent heterostructures |

## Admittance

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H061 | mandatory | P | C–V and C–f characteristics | [Record](docs/ContactAudit.md) | Retain original C targets. Reconcile independent electrode excitation and measured current |
| H062 | mandatory | P | G–V and G–f characteristics | [Record](docs/ContactAudit.md) | Compare signed impedance with exported G and test gain and phase calibration |
| H063 | mandatory | P | Complex admittance analysis | [Record](docs/ContactAudit.md) | Compare physical complex currents and calibrated terminal conditions |
| H064 | mandatory | P | Admittance spectroscopy | [Record](docs/Flux.md) | Compare physical complex currents and calibrated terminal conditions |

## Measurement interpretation

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H065 | mandatory | P | Mott–Schottky analysis | [Record](docs/Methods.md) | Use independently calibrated observations with uncertainty |
| H066 | mandatory | P | Apparent doping profile extraction | [Record](docs/Methods.md) | Use independently calibrated observations with uncertainty |
| H067 | mandatory | P | Shockley–Queisser efficiency-limit calculations | [Record](docs/Methods.md) | Use independently calibrated observations with uncertainty |
| H068 | mandatory | P | Measurement comparison and experimental data overlays | [Record](docs/Methods.md) | Use independently calibrated observations with uncertainty |

## Automation

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H069 | mandatory | U | Multi-parameter batch simulations | [Record](docs/Methods.md) | Replay through Python, CLI and desktop including interruption and export |
| H070 | mandatory | U | Nested and simultaneous parameter sweeps | [Record](docs/Methods.md) | Replay through Python, CLI and desktop including interruption and export |
| H071 | mandatory | U | Automated measurement recording | [Record](docs/Methods.md) | Replay through Python, CLI and desktop including interruption and export |
| H072 | mandatory | P | Experimental curve fitting | [Record](docs/Methods.md) | Replay through Python, CLI and desktop including interruption and export |
| H073 | mandatory | P | Multi-parameter optimization | [Record](docs/Methods.md) | Replay through Python, CLI and desktop including interruption and export |
| H074 | mandatory | U | Measurement session management | [Record](docs/Methods.md) | Replay through Python, CLI and desktop including interruption and export |
| H075 | mandatory | U | Persistent simulation queues | [Record](docs/Methods.md) | Replay through Python, CLI and desktop including interruption and export |
| H076 | mandatory | P | Advanced plotting and scientific data export | [Record](docs/Methods.md) | Replay through Python, CLI and desktop including interruption and export |

## Interchange and APIs

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H077 | mandatory | P | Comprehensive SCAPS definition-file compatibility, where lawfully documented | [Record](docs/SCAPS.md) | Verify documented interchange and explicitly reject unsupported settings |
| H078 | mandatory | P | Import of supported SCAPS spectra, absorption, grading, and generation files | [Record](docs/SCAPS.md) | Verify documented interchange and explicitly reject unsupported settings |
| H079 | mandatory | P | Validation of imported parameters and explicit reporting of unsupported features | [Record](docs/SCAPS.md) | Verify documented interchange and explicitly reject unsupported settings |
| H080 | mandatory | U | Script-based and headless execution | [Record](docs/SCAPS.md) | Verify documented interchange and explicitly reject unsupported settings |
| H081 | mandatory | U | Native Python API | [Record](docs/SCAPS.md) | Verify documented interchange and explicitly reject unsupported settings |
| H082 | mandatory | P | GUI access to every implemented user-facing scientific capability | [Record](docs/SCAPS.md) | Verify documented interchange and explicitly reject unsupported settings |

## Tandems

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H083 | mandatory | P | Dedicated monolithic two-terminal tandem simulation | [Record](TANDEM.md) | Establish stage-7 inputs and validate physical 2T devices |
| H084 | mandatory | P | Four-terminal tandem simulation | [Record](docs/Spectral.md) | Check independent four-terminal outputs under a common calibrated illuminated aperture |
| H085 | mandatory | P | Three-terminal tandem architectures | [Record](docs/PortMaps.md) | Test inverse branches against finer synchronized maps with instrument uncertainty |
| H086 | mandatory | P | Triple-junction and higher multijunction structures | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H087 | mandatory | P | Perovskite–silicon tandem devices | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H088 | mandatory | U | All-perovskite tandem devices | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H089 | mandatory | U | Perovskite–CIGS tandem devices | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H090 | mandatory | P | Spectral splitting and current matching | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H091 | mandatory | P | Tunnel and recombination junctions | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H092 | mandatory | P | Electrical and optical coupling between subcells | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H093 | mandatory | P | Subcell-resolved J–V and EQE | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H094 | mandatory | M | Luminescent coupling | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |
| H095 | mandatory | M | Interconnect optimization | [Record](TANDEM.md) | Test independent instruments and matched spectra, areas and temperature |

## Ions and transients

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H096 | mandatory | P | Time-dependent ionic drift–diffusion | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H097 | mandatory | P | Multiple mobile-ion species | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H098 | mandatory | P | Coupled ionic and electronic transport | [Record](docs/IonStudy.md) | Refine spatial mesh and compare phase and history to independent measurements |
| H099 | mandatory | P | Ion accumulation at interfaces | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H100 | mandatory | P | Ion-induced electric-field redistribution | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H101 | mandatory | P | Ion–defect and ion–recombination coupling | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H102 | mandatory | U | Forward and reverse J–V hysteresis | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H103 | mandatory | U | Scan-rate-dependent measurements | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H104 | mandatory | P | Transient photocurrent and photovoltage | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H105 | mandatory | U | Illumination history and temporal memory | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H106 | mandatory | P | Light soaking and bias preconditioning | [Record](TRANSIENT.md) | Verify time refinement and bias history against independent measurements |
| H107 | mandatory | P | Ion relaxation and recovery dynamics | [Record](docs/IonStudy.md) | Verify time refinement and bias history against independent measurements |

## Stability

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H108 | mandatory | M | Time-dependent degradation models | [Record](PARITY.md) | Acquire rate data and blind lifetime sequences |
| H109 | mandatory | M | Composition-dependent phase segregation models where supported by scientific evidence | [Record](PARITY.md) | Acquire rate data and blind lifetime sequences |

## Optical extensions

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H110 | mandatory | P | Coherent and incoherent transfer matrix methods | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H111 | mandatory | P | Thin-film optical interference | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H112 | mandatory | P | Wavelength-dependent complex refractive indices | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H113 | mandatory | P | Layer-resolved parasitic absorption | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H114 | mandatory | M | Textured surfaces and optical scattering | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H115 | mandatory | P | Light trapping | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H116 | mandatory | P | Angular-dependent illumination | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H117 | mandatory | P | Polarization-dependent optical response | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H118 | mandatory | M | Ray-tracing integration | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H119 | mandatory | M | Photon recycling | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H120 | mandatory | M | Luminescence transport | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |
| H121 | mandatory | P | Bifacial photovoltaic simulation | [Record](docs/CrossReview.md) | Compare spectral fields and energy closure against independent optical solutions |

## Extended physics

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H122 | mandatory | M | Fermi–Dirac carrier statistics | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H123 | mandatory | M | Incomplete dopant ionization | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H124 | mandatory | P | Field-dependent mobility | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H125 | mandatory | P | Temperature-dependent material properties | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H126 | mandatory | P | High-injection transport | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H127 | mandatory | M | Electrothermal coupling | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H128 | mandatory | M | Spatially varying temperature | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H129 | mandatory | M | Joule heating | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H130 | mandatory | P | Nonradiative energy losses | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |
| H131 | mandatory | P | Transient charge extraction | [Record](PARITY.md) | Implement missing physics and check analytic and experimental limits |

## Advanced response

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H132 | mandatory | P | Advanced impedance spectroscopy | [Record](docs/IonStudy.md) | Compare measured mobile-ion impedance trajectories and unsteady initial states |
| H133 | optional | P | Optional multidimensional simulation extensions | [Record](docs/IonicAC.md) | Check low and high frequency limits, independently measured phase and bias |

## Operation

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H134 | mandatory | U | Dynamic sunlight and changing irradiance | [Record](docs/Methods.md) | Replay calibrated weather and electrical tracking sequences |
| H135 | mandatory | U | Time-dependent spectral variation | [Record](docs/Methods.md) | Replay calibrated weather and electrical tracking sequences |
| H136 | mandatory | U | Daily and annual energy-yield simulation | [Record](docs/Methods.md) | Replay calibrated weather and electrical tracking sequences |
| H137 | mandatory | U | Temperature and environmental profiles | [Record](docs/Methods.md) | Replay calibrated weather and electrical tracking sequences |
| H138 | mandatory | P | Partial shading and current mismatch | [Record](docs/Methods.md) | Replay calibrated weather and electrical tracking sequences |
| H139 | mandatory | M | Dynamic maximum power point tracking | [Record](docs/Methods.md) | Replay calibrated weather and electrical tracking sequences |
| H140 | mandatory | U | Experimental illumination sequence reproduction | [Record](docs/Methods.md) | Replay calibrated weather and electrical tracking sequences |
| H141 | mandatory | P | Operational stability and degradation studies | [Record](docs/Methods.md) | Replay calibrated weather and electrical tracking sequences |

## Inverse design

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H142 | mandatory | M | Multi-objective optimization | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H143 | mandatory | M | Bayesian optimization | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H144 | mandatory | U | Global sensitivity analysis | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H145 | mandatory | P | Parameter identifiability analysis | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H146 | mandatory | P | Uncertainty quantification | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H147 | mandatory | U | Monte Carlo simulation | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H148 | mandatory | P | Inverse parameter extraction from experimental measurements | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H149 | mandatory | M | Automated literature-parameter ingestion with source provenance | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H150 | mandatory | U | Reproducible research protocols | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H151 | mandatory | U | Automated benchmark reproduction | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H152 | mandatory | M | Physics-constrained surrogate models | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H153 | mandatory | P | Integration with Solcore, SIMsalabim, Sesame, and other scientifically relevant tools | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |
| H154 | mandatory | U | Agent-compatible simulation and analysis APIs | [Record](PARITY.md) | Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty |

## Distribution

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H155 | mandatory | U | Complete source code | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H156 | mandatory | U | Independent repository structure | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H157 | mandatory | U | SCAPS-1D feature-parity report | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H158 | mandatory | U | Advanced-feature implementation report | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H159 | mandatory | U | Scientific equations and model documentation | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H160 | mandatory | U | Reproducible benchmark results | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H161 | mandatory | U | Automated test suite | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H162 | mandatory | U | Performance and convergence reports | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H163 | mandatory | U | Desktop application and command-line tools | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H164 | mandatory | U | Python API documentation | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H165 | mandatory | U | Cross-platform installation instructions | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |
| H166 | mandatory | U | Explicit list of remaining scientific and technical limitations | [Record](docs/Release.md) | Confirm coverage and reproducibility from release archives |

## Scientific acceptance

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H167 | mandatory | P | SCAPS physical AC, all six native orientations at the original limits | [Record](docs/MeshReview.md) | Obtain independently calibrated AC or a corrected reference. Retain local current and electrodynamic tests |
| H168 | mandatory | P | Reproduce the original series tandem efficiency with frozen stage-6 branches | [Record](docs/Reconstruction.md) | Obtain original branch construction and interpolation metadata |
| H169 | mandatory | P | Independent experimental tandem prediction, including uncertainty | [Record](docs/Spectral.md) | Resolve standalone and filtered injection changes using matched bias-dependent collection and dark curves |
| H170 | mandatory | P | Spatial and temporal convergence of every coupled model | [Record](docs/Verification.md) | Require independent results within prespecified bounds and retain every miss |
| H171 | mandatory | P | Carrier and charge conservation over bias, temperature and injection | [Record](docs/DCStudy.md) | Require independent results within prespecified bounds and retain every miss |
| H172 | mandatory | P | Photon and full device energy closure | [Record](docs/Verification.md) | Require independent results within prespecified bounds and retain every miss |
| H173 | mandatory | P | Independent silicon, CdTe, CIGS, perovskite and heterojunction controls | [Record](docs/DCStudy.md) | Require independent results within prespecified bounds and retain every miss |
| H174 | mandatory | P | Operator independence, identifiability and experimental uncertainties | [Record](docs/Verification.md) | Require independent results within prespecified bounds and retain every miss |

## Release assurance

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H175 | mandatory | U | Windows x64, Linux x64 and macOS arm64 clean install and launch | [Record](docs/Release.md) | Verify target hardware and trace the exact tested revision |
| H176 | mandatory | P | Two CPU and 8 GB resource envelope | [Record](docs/Performance.md) | Recheck peak RSS and elapsed time on representative coupled workloads |
| H177 | mandatory | U | Pure Python public interfaces and freedom from proprietary runtime | [Record](docs/Release.md) | Verify target hardware and trace the exact tested revision |
| H178 | mandatory | U | Stable parent simulation adapter and no migration of parent campaigns | [Record](docs/Agent.md) | Replay the parent compatibility fixtures with fresh projects |
| H179 | mandatory | P | Independent review and reproducibility of every positive scientific claim | [Record](docs/Release.md) | Verify target hardware and trace the exact tested revision |
| H180 | optional | M | Optional Intel macOS Monterey compatibility | [Record](docs/Release.md) | Verify target hardware and trace the exact tested revision |
| H181 | mandatory | P | Conditioning, reproducible random states and numerical failure diagnostics | [Record](docs/Release.md) | Verify target hardware and trace the exact tested revision |
| H182 | mandatory | P | Extreme traps, high injection, offsets, temperature and reverse bias | [Record](docs/Release.md) | Verify target hardware and trace the exact tested revision |

## Outstanding SCAPS subproblems

| ID | Scope | State | Requirement | Evidence or gap | Next check |
|---|---|---|---|---|---|
| H183 | mandatory | M | Nonlocal tunneling on the resolved device potential | [Record](docs/SCAPS.md) | Require an independent full-problem reference and verify limiting behavior |
| H184 | mandatory | P | Joint thermionic transfer and charged boundary capture | [Record](docs/Joint.md) | Check momentum selection, stronger offsets and measured interface spectra |
| H185 | mandatory | M | Multiple coupled interface states and their energy distributions | [Record](docs/InterfacePlan.md) | Require an independent full-problem reference and verify limiting behavior |
| H186 | mandatory | M | Self-consistent spatial conversion of metastable centers | [Record](docs/SCAPS.md) | Require an independent full-problem reference and verify limiting behavior |
| H187 | mandatory | P | Multiple competing optical impurity transitions | [Record](docs/PhotoReview.md) | Verify the full coupled field solution on independent multi-level subgap data |
| H188 | mandatory | M | Lawfully documented SCAPS deck and session round trips | [Record](docs/SCAPS.md) | Require an independent full-problem reference and verify limiting behavior |
