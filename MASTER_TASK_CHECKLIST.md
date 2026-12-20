# Master task checklist

This is the continuation view of [MASTER.md](MASTER.md). Each H number keeps its original text and scope. A checked C item is a delivered milestone. An open H item still needs full-scope review even where a subset passed. No H row is closed in this snapshot. [State](DEVELOPMENT_STATE.json) contains the corresponding machine-readable work and test identifiers. The [handover](HELIOLOOP_MASTER_HANDOVER.txt) specifies methods, responsibilities and evidence.

**Resume first** — P1-04 / H185. Derive coupled occupation equations for multiple interface states with a shared dielectric potential. Start with the single-level, equilibrium, split-density and permutation limits, then compare DC and AC against an explicit independent kinetic reference. Keep the two CISe spectral and six native AC misses open pending controlled evidence.

## Delivered work

- [x] C01 Extract standalone Python simulator and isolate parent API
- [x] C02 Package 0.2.0 and preserve SI audit
- [x] C03 Publish 0.3.0 and pair thermal conventions
- [x] C04 Publish 0.4.0 and preserve independent AC and experimental evidence
- [x] C05 Implement and cross-check graded capture and shared optical excitation
- [x] C06 Review port interpolation and bound series reconstruction
- [x] C07 Archive periodic transport and selective-contact diagnostics
- [x] C08 Verify 0.5.0.dev0 native jobs and collect test and audit records
- [x] C09 Synchronize checkpoint and write continuation artifacts
- [x] C10 Repeat paired DC and AC controls and independently identify the spatial current average on 28 profiles
- [x] C11 Compare 48 DC sweeps with two-layer continuous collocation and record grid and convention effects
- [x] C12 Audit MR281 workbook and bound 56 pairings without changing the measured benchmark
- [x] C13 Resolve the four-cycle ionic miss with independent continuous and sampled transient solutions
- [x] C14 Implement joint charged capture and thermionic transport and test steady and dynamic limits and current precision
- [x] C15 Separate selector, flux, orientation and mesh changes on 16 new profiles with independent rounding review
- [x] C16 Replay 1,529 pairs in two tandem datasets and reject unchanged injection on the filtered CISe pair
- [x] C17 Verify native wheel installation, regressions, control reports and extracted applications after the joint and spectral studies

## External dependencies and release holds

- [ ] B01 Independent calibrated electrode excitation or documented corrected native reference missing. H167 remains open. Archived analysis can proceed.
- [ ] B02 H168 exact matched stage-6 exports, top definition and stage-7 assembly script unavailable. Original data conflict under monotonicity and stated rounding.
- [ ] B03 H169 requires matched CISe injection and collection, Zhuang device and calibration records, finer independent measurements, port branch selection evidence, active area and matched MR281 IV/STC states.
- [ ] B04 Material-specific defect rates, optical coupling, ionic history, thermal and degradation measurements and rights must be established per study.
- [ ] B05 Stable release depends on all mandatory scientific gates. Distribution signing credentials and Apple notarization are not supplied.

## P0 Scientific discrepancies

### P0-01 Calibrate the electrode and current observable after the spatial studies

**Owner** AC and independent boundary reviewer. **Dependencies** Existing 12 films, 16 original probes, per-face signs and thermal convention. External calibration needed for physical closure.

**Acceptance** All original native C errors ≤0.30 nF/cm² and G errors ≤0.0001 S/cm² under physical excitation. Retain reflected regression and strict G criteria. Require conserved complex current, symmetry and a calibrated independently matched electrode experiment.

- [ ] H061 C–V and C–f characteristics · mandatory · REFERENCE_DISCREPANCY · [Evidence](docs/ContactAudit.md) · Retain original C targets. Reconcile independent electrode excitation and measured current
  - [ ] H061.1 C–V · REFERENCE_DISCREPANCY
  - [ ] H061.2 C–f · REFERENCE_DISCREPANCY
- [ ] H062 G–V and G–f characteristics · mandatory · REFERENCE_DISCREPANCY · [Evidence](docs/ContactAudit.md) · Compare signed impedance with exported G and test gain and phase calibration
  - [ ] H062.1 G–V · REFERENCE_DISCREPANCY
  - [ ] H062.2 G–f · REFERENCE_DISCREPANCY
- [ ] H063 Complex admittance analysis · mandatory · REFERENCE_DISCREPANCY · [Evidence](docs/ContactAudit.md) · Compare physical complex currents and calibrated terminal conditions
- [ ] H167 SCAPS physical AC, all six native orientations at the original limits · mandatory · REFERENCE_DISCREPANCY · [Evidence](docs/MeshReview.md) · Obtain independently calibrated AC or a corrected reference. Retain local current and electrodynamic tests

### P0-02 Separate thermal statistics from DC discretization

**Owner** semiconductor physics and numerical analysis. **Dependencies** P0-01 normalization, existing six reference projects, independent junction inputs

**Acceptance** Use every applicable validation/criteria.json gate, including 1% peak-normalized current and full conservation checks. Record grid changes and isolated parameter sensitivity separately.

- [ ] H051 Dark and illuminated J–V characteristics · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/DCStudy.md) · Check full sweeps and spatial observables across independent heterostructures
- [ ] H052 Voc, Jsc, FF, PCE, and maximum power point · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/DCStudy.md) · Check full sweeps and spatial observables across independent heterostructures
  - [ ] H052.1 Open-circuit voltage · PARTIALLY_IMPLEMENTED
  - [ ] H052.2 Short-circuit current · PARTIALLY_IMPLEMENTED
  - [ ] H052.3 Fill factor · PARTIALLY_IMPLEMENTED
  - [ ] H052.4 Efficiency · PARTIALLY_IMPLEMENTED
  - [ ] H052.5 Maximum power · PARTIALLY_IMPLEMENTED
- [ ] H171 Carrier and charge conservation over bias, temperature and injection · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/DCStudy.md) · Require independent results within prespecified bounds and retain every miss
- [ ] H173 Independent silicon, CdTe, CIGS, perovskite and heterojunction controls · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/DCStudy.md) · Require independent results within prespecified bounds and retain every miss

### P0-03 Recover the exact published series construction

**Owner** tandem physics and data provenance. **Dependencies** Exact matched subcell exports, interpolation script and voltage convention remain unavailable

**Acceptance** Keep all five original validation/tandem/check.py quantities, especially |ΔPCE| ≤0.25 percentage point. Reproduce measured branch and junction voltage loss independently. Leave the original discrepancy open if inconsistent.

- [ ] H083 Dedicated monolithic two-terminal tandem simulation · mandatory · REFERENCE_DISCREPANCY · [Evidence](TANDEM.md) · Establish stage-7 inputs and validate physical 2T devices
- [ ] H168 Reproduce the original series tandem efficiency with frozen stage-6 branches · mandatory · REFERENCE_DISCREPANCY · [Evidence](docs/Reconstruction.md) · Obtain original branch construction and interpolation metadata

### P0-04 Resolve measured load and state discrepancies

**Owner** experimental tandem and independent instruments. **Dependencies** Independently matched IV, STC and spectrum, calibration and current-source branch information

**Acceptance** All 13 existing experimental limits and full unique coverage for the map protocol. Keep all four xfails visible. Report uncertainty, unsampled maxima and all rejected queries.

- [ ] H084 Four-terminal tandem simulation · mandatory · REFERENCE_DISCREPANCY · [Evidence](docs/Spectral.md) · Check independent four-terminal outputs under a common calibrated illuminated aperture
- [ ] H085 Three-terminal tandem architectures · mandatory · REFERENCE_DISCREPANCY · [Evidence](docs/PortMaps.md) · Test inverse branches against finer synchronized maps with instrument uncertainty
- [ ] H169 Independent experimental tandem prediction, including uncertainty · mandatory · REFERENCE_DISCREPANCY · [Evidence](docs/Spectral.md) · Resolve standalone and filtered injection changes using matched bias-dependent collection and dark curves

### P0-05 Verify phase, conditioning and settling

**Owner** ionic and frequency analysis. **Dependencies** P0-01 signs and independent measured relaxation sequences

**Acceptance** Keep validation/periodic, ions and spectroscopy criteria. Demand periodic internal state and terminal settling, conservation and a separately calibrated response. No microscopic identification from a spectrum alone.

- [ ] H098 Coupled ionic and electronic transport · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/IonStudy.md) · Refine spatial mesh and compare phase and history to independent measurements
- [ ] H107 Ion relaxation and recovery dynamics · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/IonStudy.md) · Verify time refinement and bias history against independent measurements
- [ ] H132 Advanced impedance spectroscopy · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/IonStudy.md) · Compare measured mobile-ion impedance trajectories and unsteady initial states


## P1 Core and SCAPS coverage

### P1-01 Close heterostructure transport limits

**Owner** transport physicist. **Dependencies** P0-02, independent material and surface data

**Acceptance** Preserve DC, stress and mesh gates. Check zero equilibrium current, contact sign, normal displacement jump, analytic low-field limit, convergence of resolved profiles and independent barrier IV.

- [ ] H001 Poisson equation and self-consistent electrostatic calculations · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PHYSICS.md) · Check device profiles, current continuity and independent parameter sweeps
- [ ] H002 Electron and hole continuity equations · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PHYSICS.md) · Check device profiles, current continuity and independent parameter sweeps
  - [ ] H002.1 Steady electron balance · PARTIALLY_IMPLEMENTED
  - [ ] H002.2 Electron storage and finite-time conservation · PARTIALLY_IMPLEMENTED
- [ ] H003 Drift–diffusion transport · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PHYSICS.md) · Check device profiles, current continuity and independent parameter sweeps
  - [ ] H003.1 Electron drift and diffusion · PARTIALLY_IMPLEMENTED
  - [ ] H003.2 Hole drift and diffusion · PARTIALLY_IMPLEMENTED
- [ ] H008 Field-dependent transport mechanisms where supported · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Separate field, barrier, contact and high-injection effects in calibrated structures
- [ ] H009 Advanced heterojunction boundary conditions · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Separate field, barrier, contact and high-injection effects in calibrated structures
- [ ] H010 Ohmic and Schottky contacts · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Separate field, barrier, contact and high-injection effects in calibrated structures
  - [ ] H010.1 Ohmic reservoirs · PARTIALLY_IMPLEMENTED
  - [ ] H010.2 Schottky work-function boundaries · PARTIALLY_IMPLEMENTED
- [ ] H011 Contact work functions and surface recombination velocities · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Separate field, barrier, contact and high-injection effects in calibrated structures
- [ ] H012 Series resistance and shunt conductance · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Separate field, barrier, contact and high-injection effects in calibrated structures
  - [ ] H012.1 Series resistance · PARTIALLY_IMPLEMENTED
  - [ ] H012.2 Shunt conductance · PARTIALLY_IMPLEMENTED
- [ ] H013 Temperature-dependent carrier statistics, density of states, and thermal velocities · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Separate field, barrier, contact and high-injection effects in calibrated structures
- [ ] H014 Comprehensive semiconductor material parameter grading · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Separate field, barrier, contact and high-injection effects in calibrated structures
- [ ] H015 Accurate interface charge and carrier transport models · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Separate field, barrier, contact and high-injection effects in calibrated structures
- [ ] H124 Field-dependent mobility · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits
- [ ] H125 Temperature-dependent material properties · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits
- [ ] H126 High-injection transport · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits

### P1-02 Combine transfer and two-sided charged capture

**Owner** interface physics. **Dependencies** P1-01, P0-01, resolved interface state and normal flux conventions

**Acceptance** Recover both separate models and detailed balance. Match independent two-reservoir master equations, momentum flux and terminal AC. Verify recombination consumes one particle of each sign.

- [ ] H004 Thermionic emission across heterojunctions · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Joint.md) · Benchmark activated and reflected transport over offsets and temperatures
- [ ] H018 Charged interface defects · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Joint.md) · Resolve charge populations and verify independent finite-rate transients
- [ ] H028 Interface-specific recombination and carrier capture from both neighboring semiconductor layers · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Joint.md) · Verify integrated and spatial sinks independently at both interfaces
- [ ] H184 Joint thermionic transfer and charged boundary capture · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Joint.md) · Check momentum selection, stronger offsets and measured interface spectra

### P1-03 Resolve nonlocal barriers

**Owner** tunneling and numerical analysis. **Dependencies** P1-01 and P1-02 for sheet paths, barrier mass and band offsets

**Acceptance** Compare rectangular and triangular analytical actions and independent transmission over multiple fields. Require zero net equilibrium transfer, current continuity, grid and energy convergence. Quantify limits near resonance.

- [ ] H005 Intra-band tunneling · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Transport.md) · Compare flux spectra and turning points to nonlocal reference
- [ ] H006 Contact tunneling · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Transport.md) · Compare flux spectra and turning points to nonlocal reference
- [ ] H007 Tunneling through interface states · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Transport.md) · Compare flux spectra and turning points to nonlocal reference
- [ ] H183 Nonlocal tunneling on the resolved device potential · mandatory · NOT_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Require an independent full-problem reference and verify limiting behavior

### P1-04 Resolve distributed capture and correlated traps

**Owner** defect kinetics. **Dependencies** P1-02 for coupled sheets, independent capture spectra and transient data

**Acceptance** Keep all 15 capture limits, state sums, independent full-generator comparison, equal carrier losses in steady state, equilibrium balance and distributed mesh convergence. Obtain spectroscopic constraints before material claims.

- [ ] H016 Bulk and interface defects · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Defects.md) · Resolve charge populations and verify independent finite-rate transients
  - [ ] H016.1 Bulk capture centers · PARTIALLY_IMPLEMENTED
  - [ ] H016.2 Interface capture centers · PARTIALLY_IMPLEMENTED
- [ ] H017 Neutral, donor, and acceptor defects · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Defects.md) · Resolve charge populations and verify independent finite-rate transients
  - [ ] H017.1 Effective neutral lifetime centers · PARTIALLY_IMPLEMENTED
  - [ ] H017.2 Donor charge and occupancy · PARTIALLY_IMPLEMENTED
  - [ ] H017.3 Acceptor charge and occupancy · PARTIALLY_IMPLEMENTED
- [ ] H019 Monovalent, divalent, amphoteric, and multivalent defects · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Defects.md) · Resolve charge populations and verify independent finite-rate transients
  - [ ] H019.1 Divalent transitions · PARTIALLY_IMPLEMENTED
  - [ ] H019.2 Amphoteric charge ladders · PARTIALLY_IMPLEMENTED
  - [ ] H019.3 Multivalent transitions · PARTIALLY_IMPLEMENTED
- [ ] H020 Multiple defect energy levels · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Defects.md) · Resolve charge populations and verify independent finite-rate transients
- [ ] H021 Gaussian, uniform, exponential, and band-tail defect distributions · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Defects.md) · Resolve charge populations and verify independent finite-rate transients
  - [ ] H021.1 Gaussian distribution · PARTIALLY_IMPLEMENTED
  - [ ] H021.2 Uniform distribution · PARTIALLY_IMPLEMENTED
  - [ ] H021.3 Symmetric exponential distribution · PARTIALLY_IMPLEMENTED
  - [ ] H021.4 Downward band tail · PARTIALLY_IMPLEMENTED
  - [ ] H021.5 Upward band tail · PARTIALLY_IMPLEMENTED
- [ ] H022 Spatially distributed defect concentrations · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CaptureReview.md) · Check combined depth laws under local conversion and nonuniform refinement
- [ ] H023 Energy-dependent capture cross-sections · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CaptureReview.md) · Compare calibrated cross sections over temperature and excitation
- [ ] H024 Defect occupation and charge-state calculations · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Defects.md) · Resolve charge populations and verify independent finite-rate transients
- [ ] H029 Full SRH, radiative, and Auger recombination analysis · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Defects.md) · Verify integrated and spatial sinks independently at both interfaces
  - [ ] H029.1 Shockley–Read–Hall recombination · PARTIALLY_IMPLEMENTED
  - [ ] H029.2 Radiative recombination · PARTIALLY_IMPLEMENTED
  - [ ] H029.3 Electron and hole Auger channels · PARTIALLY_IMPLEMENTED
- [ ] H058 Defect occupation profiles · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Check full sweeps and spatial observables across independent heterostructures
- [ ] H185 Multiple coupled interface states and their energy distributions · mandatory · NOT_IMPLEMENTED · [Evidence](docs/InterfacePlan.md) · Require an independent full-problem reference and verify limiting behavior

### P1-05 Verify competing optical impurity transitions

**Owner** optical defect physics. **Dependencies** P1-04, traceable subgap photon flux and absorption cross sections

**Acceptance** Retain 11 photoreview limits. Close budgets per wavelength, account separately for conduction and valence excitation, and test ordered, permuted, duplicate and disabled species. Require independent subgap spectra.

- [ ] H025 Optically active defects and impurity photovoltaic effects · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/PhotoReview.md) · Acquire controlled subgap and temperature-history measurements
- [ ] H187 Multiple competing optical impurity transitions · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/PhotoReview.md) · Verify the full coupled field solution on independent multi-level subgap data

### P1-06 Resolve local metastable conversion

**Owner** structural defect dynamics. **Dependencies** P1-04 and existing per-species scale, kinetic measurements

**Acceptance** Recover exact uniform Arrhenius solution and original project round trip. Bound f in [0,1], conserve each cell inventory and contact charge, and verify local trajectories by independent integration under temporal and spatial refinement.

- [ ] H026 Metastable defect configurations and transitions · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Transport.md) · Acquire controlled subgap and temperature-history measurements
- [ ] H027 Defect preconditioning under illumination, temperature, and electrical bias · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Transport.md) · Acquire controlled subgap and temperature-history measurements
- [ ] H186 Self-consistent spatial conversion of metastable centers · mandatory · NOT_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Require an independent full-problem reference and verify limiting behavior

### P1-07 Validate illumination, generation and energy balance

**Owner** optical physics. **Dependencies** Traceable spectra, refractive indices, absorption and generation coordinates

**Acceptance** Require nonnegative flux, layer-resolved photon closure, exact analytical limits and applicable 1e-11 relative balance gates. Test wavelength and depth refinement plus measured front and rear spectra.

- [ ] H030 Built-in standard solar spectra, including AM0, AM1.5G, and AM1.5D · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
  - [ ] H030.1 AM0 · PARTIALLY_IMPLEMENTED
  - [ ] H030.2 AM1.5 global · PARTIALLY_IMPLEMENTED
  - [ ] H030.3 AM1.5 direct · PARTIALLY_IMPLEMENTED
- [ ] H031 Custom and analytical illumination spectra · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H032 Front-contact transmission and optical filtering · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H033 Rear-contact reflection · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H034 Internal reflections and multiple optical passes · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H035 Front-side and rear-side illumination · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
  - [ ] H035.1 Front illumination · PARTIALLY_IMPLEMENTED
  - [ ] H035.2 Rear illumination · PARTIALLY_IMPLEMENTED
- [ ] H036 Spectral cutoff and attenuation · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H037 Wavelength-dependent and position-dependent absorption coefficients · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H038 Analytical absorption models · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H039 External generation-profile import · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H040 Optical generation and absorption visualization · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H041 Consistent photon and energy conservation · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](OPTICS.md) · Check absolute calibration, spectral boundaries and measured absorption
- [ ] H121 Bifacial photovoltaic simulation · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions

### P1-08 Preserve material definitions and editing semantics

**Owner** materials and desktop. **Dependencies** Validated property units, sources and operating ranges

**Acceptance** Round-trip every supported property with documented precision. Report every unsupported field. Equal-material split must converge to the original solution without losing centers or layers.

- [ ] H042 Extend the existing semiconductor material library · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units
- [ ] H043 Independent donor and acceptor concentration profiles · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units
  - [ ] H043.1 Donor profiles · IMPLEMENTED_UNVERIFIED
  - [ ] H043.2 Acceptor profiles · IMPLEMENTED_UNVERIFIED
- [ ] H044 Composition-dependent material properties · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units
- [ ] H045 Spatial grading of band gaps, electron affinities, mobility, permittivity, defect concentrations, and recombination coefficients · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units
- [ ] H046 Linear, exponential, Gaussian, and file-based grading · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units
- [ ] H047 Layer duplication, splitting, editing, and reordering · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units
- [ ] H048 Reusable material definition files · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units
- [ ] H049 Comprehensive contact and interface editors · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units
- [ ] H050 Clearly documented physical units and automatic unit conversion · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Grading.md) · Test device and material round trips including graded edges and units

### P1-09 Verify spatial and extracted observables

**Owner** measurement and calibration. **Dependencies** P0-01/02 and calibrated spectral, capacitance and profile data

**Acceptance** Use existing spatial and EQE thresholds plus independently set derivative and bias-light limits. Reproduce Sandia extraction. Retain raw signed values, units and warnings.

- [ ] H053 Energy-band and quasi-Fermi-level diagrams · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Check full sweeps and spatial observables across independent heterostructures
  - [ ] H053.1 Conduction and valence edges · PARTIALLY_IMPLEMENTED
  - [ ] H053.2 Electron and hole quasi-Fermi levels · PARTIALLY_IMPLEMENTED
- [ ] H054 Electron and hole concentration profiles · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Check full sweeps and spatial observables across independent heterostructures
  - [ ] H054.1 Electron concentration · PARTIALLY_IMPLEMENTED
  - [ ] H054.2 Hole concentration · PARTIALLY_IMPLEMENTED
- [ ] H055 Electric-field and potential distributions · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Check full sweeps and spatial observables across independent heterostructures
  - [ ] H055.1 Electric field · PARTIALLY_IMPLEMENTED
  - [ ] H055.2 Electrostatic potential · PARTIALLY_IMPLEMENTED
- [ ] H056 Individual electron and hole current densities · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Check full sweeps and spatial observables across independent heterostructures
- [ ] H057 Detailed recombination-component analysis · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Check full sweeps and spatial observables across independent heterostructures
- [ ] H059 EQE and spectral responsivity · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Check full sweeps and spatial observables across independent heterostructures
  - [ ] H059.1 Differential external quantum efficiency · PARTIALLY_IMPLEMENTED
  - [ ] H059.2 Spectral responsivity · PARTIALLY_IMPLEMENTED
- [ ] H060 Voltage-biased and light-biased EQE · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Check full sweeps and spatial observables across independent heterostructures
  - [ ] H060.1 Voltage-biased EQE · PARTIALLY_IMPLEMENTED
  - [ ] H060.2 Light-biased EQE · PARTIALLY_IMPLEMENTED
- [ ] H064 Admittance spectroscopy · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Flux.md) · Compare physical complex currents and calibrated terminal conditions
- [ ] H065 Mott–Schottky analysis · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Use independently calibrated observations with uncertainty
- [ ] H066 Apparent doping profile extraction · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Use independently calibrated observations with uncertainty
- [ ] H067 Shockley–Queisser efficiency-limit calculations · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Use independently calibrated observations with uncertainty
- [ ] H068 Measurement comparison and experimental data overlays · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Use independently calibrated observations with uncertainty

### P1-10 Make measurements reproducible through all interfaces

**Owner** research automation and desktop. **Dependencies** Validated underlying measurements and serialized project schema

**Acceptance** Require equivalent numerical results and failure labels across API, CLI, saved replay and desktop. Test deterministic queue recovery and accessible plots on all three platforms.

- [ ] H069 Multi-parameter batch simulations · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay through Python, CLI and desktop including interruption and export
- [ ] H070 Nested and simultaneous parameter sweeps · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay through Python, CLI and desktop including interruption and export
- [ ] H071 Automated measurement recording · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay through Python, CLI and desktop including interruption and export
- [ ] H072 Experimental curve fitting · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Replay through Python, CLI and desktop including interruption and export
- [ ] H073 Multi-parameter optimization · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Replay through Python, CLI and desktop including interruption and export
- [ ] H074 Measurement session management · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay through Python, CLI and desktop including interruption and export
- [ ] H075 Persistent simulation queues · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay through Python, CLI and desktop including interruption and export
- [ ] H076 Advanced plotting and scientific data export · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Replay through Python, CLI and desktop including interruption and export
- [ ] H080 Script-based and headless execution · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/SCAPS.md) · Verify documented interchange and explicitly reject unsupported settings
- [ ] H081 Native Python API · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/SCAPS.md) · Verify documented interchange and explicitly reject unsupported settings
- [ ] H082 GUI access to every implemented user-facing scientific capability · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Verify documented interchange and explicitly reject unsupported settings

### P1-11 Extend documented interchange safely

**Owner** compatibility and external behavior. **Dependencies** Published field definitions, permitted synthetic decks, version metadata

**Acceptance** Require semantic round trips for documented supported decks and explicit diagnostics for every omission. Never embed an executable, restricted input, proprietary source or runtime requirement.

- [ ] H077 Comprehensive SCAPS definition-file compatibility, where lawfully documented · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Verify documented interchange and explicitly reject unsupported settings
- [ ] H078 Import of supported SCAPS spectra, absorption, grading, and generation files · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Verify documented interchange and explicitly reject unsupported settings
  - [ ] H078.1 SCAPS spectrum import · PARTIALLY_IMPLEMENTED
  - [ ] H078.2 Absorption import · PARTIALLY_IMPLEMENTED
  - [ ] H078.3 Grading import · PARTIALLY_IMPLEMENTED
  - [ ] H078.4 Generation profile import · PARTIALLY_IMPLEMENTED
- [ ] H079 Validation of imported parameters and explicit reporting of unsupported features · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Verify documented interchange and explicitly reject unsupported settings
- [ ] H188 Lawfully documented SCAPS deck and session round trips · mandatory · NOT_IMPLEMENTED · [Evidence](docs/SCAPS.md) · Require an independent full-problem reference and verify limiting behavior


## P2 Independent validation

### P2-01 Validate multijunction stacks and subcell response

**Owner** tandem and optical physics. **Dependencies** P0-03/04, P1-07, independent stack data including spectra and illuminated areas

**Acceptance** Recover closed-form networks, match independent J–V and maximum-power measurements and predeclare uncertainty for each architecture. Separate full-device prediction from terminal reconstruction.

- [ ] H086 Triple-junction and higher multijunction structures · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
- [ ] H087 Perovskite–silicon tandem devices · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
- [ ] H088 All-perovskite tandem devices · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
- [ ] H089 Perovskite–CIGS tandem devices · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
- [ ] H090 Spectral splitting and current matching · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
  - [ ] H090.1 Spectral splitting · PARTIALLY_IMPLEMENTED
  - [ ] H090.2 Current matching · PARTIALLY_IMPLEMENTED
- [ ] H092 Electrical and optical coupling between subcells · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
  - [ ] H092.1 Electrical port coupling · PARTIALLY_IMPLEMENTED
  - [ ] H092.2 Optical transmission coupling · PARTIALLY_IMPLEMENTED
- [ ] H093 Subcell-resolved J–V and EQE · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature

### P2-02 Verify electronic storage, mobile ions and histories

**Owner** transients and dynamic measurements. **Dependencies** P0-05, P1-04, independently known ion concentrations and bias waveforms

**Acceptance** Require species inventory or explicit reaction ledger, total current including ionic and displacement terms, and convergence to independent diffusion and periodic controls. Test published history-dependent sequences without refitting.

- [ ] H096 Time-dependent ionic drift–diffusion · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
- [ ] H097 Multiple mobile-ion species · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
- [ ] H099 Ion accumulation at interfaces · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
- [ ] H100 Ion-induced electric-field redistribution · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
- [ ] H101 Ion–defect and ion–recombination coupling · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
  - [ ] H101.1 Direct ion–defect chemistry · NOT_IMPLEMENTED
  - [ ] H101.2 Ion feedback through carrier recombination · PARTIALLY_IMPLEMENTED
- [ ] H102 Forward and reverse J–V hysteresis · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
- [ ] H103 Scan-rate-dependent measurements · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
- [ ] H104 Transient photocurrent and photovoltage · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
  - [ ] H104.1 Transient photocurrent · PARTIALLY_IMPLEMENTED
  - [ ] H104.2 Self-consistent open-circuit photovoltage · NOT_IMPLEMENTED
- [ ] H105 Illumination history and temporal memory · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
- [ ] H106 Light soaking and bias preconditioning · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TRANSIENT.md) · Verify time refinement and bias history against independent measurements
  - [ ] H106.1 Light soaking · PARTIALLY_IMPLEMENTED
  - [ ] H106.2 Bias preconditioning · PARTIALLY_IMPLEMENTED
- Shared dependency H107 · Ion relaxation and recovery dynamics · tracked under P0-05
- [ ] H131 Transient charge extraction · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits

### P2-03 Validate optical interference and layer losses

**Owner** wave optics. **Dependencies** P1-07 and independent complex indices, geometry and polarization

**Acceptance** Obtain independent R,T,A by layer and polarization. Require passive energy closure, no growing-wave instability and spectral, angle and depth refinement including fringe locations.

- [ ] H110 Coherent and incoherent transfer matrix methods · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions
  - [ ] H110.1 Coherent transfer matrices · PARTIALLY_IMPLEMENTED
  - [ ] H110.2 Incoherent intensity propagation · PARTIALLY_IMPLEMENTED
- [ ] H111 Thin-film optical interference · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions
- [ ] H112 Wavelength-dependent complex refractive indices · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions
- [ ] H113 Layer-resolved parasitic absorption · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions
- [ ] H116 Angular-dependent illumination · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions
- [ ] H117 Polarization-dependent optical response · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions

### P2-04 Identify recoverable parameters and quantify uncertainty

**Owner** statistics and inverse methods. **Dependencies** Independent measured replicates with noise and held-out regimes

**Acceptance** Keep existing review and spectroscopy gates. Predeclare parameter interval coverage and out-of-sample errors. Reject false uniqueness. Report uncertainty on held-out power and sensitivity indices.

- [ ] H144 Global sensitivity analysis · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H145 Parameter identifiability analysis · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H146 Uncertainty quantification · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H147 Monte Carlo simulation · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H148 Inverse parameter extraction from experimental measurements · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H174 Operator independence, identifiability and experimental uncertainties · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Require independent results within prespecified bounds and retain every miss

### P2-05 Close model-wide conservation and convergence

**Owner** independent numerical verification. **Dependencies** P0-02, P1-07 and each new coupled model

**Acceptance** Require original gates plus prospective full balances. Reject stagnation, sign-dependent cancellation and changes caused by a drifting physical domain. Archive refined trajectories and residual ledgers.

- [ ] H170 Spatial and temporal convergence of every coupled model · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Require independent results within prespecified bounds and retain every miss
- Shared dependency H171 · Carrier and charge conservation over bias, temperature and injection · tracked under P0-02
- [ ] H172 Photon and full device energy closure · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Verification.md) · Require independent results within prespecified bounds and retain every miss


## P3 Next-generation models

### P3-01 Develop physical interconnects and emission transport

**Owner** radiative coupling and tandem circuits. **Dependencies** P2-01/03, optical transfer probabilities and calibrated luminescent coupling data

**Acceptance** Require no spurious dark generation, exact decoupled limit, charge and photon closure, measured cross-port response and independent finite-current losses. Do not infer microscopic causality from interpolation.

- [ ] H091 Tunnel and recombination junctions · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
  - [ ] H091.1 Microscopic tunnel junction · NOT_IMPLEMENTED
  - [ ] H091.2 Effective recombination junction and interconnect loss · PARTIALLY_IMPLEMENTED
- [ ] H094 Luminescent coupling · mandatory · NOT_IMPLEMENTED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
- [ ] H095 Interconnect optimization · mandatory · NOT_IMPLEMENTED · [Evidence](TANDEM.md) · Test independent instruments and matched spectra, areas and temperature
- [ ] H119 Photon recycling · mandatory · NOT_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions
- [ ] H120 Luminescence transport · mandatory · NOT_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions

### P3-02 Develop stability and phase evolution

**Owner** materials kinetics. **Dependencies** P2-02, composition-resolved experimental histories and source rates

**Acceptance** Recover zero-stress and mass-conserving limits. Validate against time-separated held-out aging and recovery data with uncertainty. Do not extrapolate short scans to lifetime.

- [ ] H108 Time-dependent degradation models · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Acquire rate data and blind lifetime sequences
- [ ] H109 Composition-dependent phase segregation models where supported by scientific evidence · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Acquire rate data and blind lifetime sequences
- [ ] H141 Operational stability and degradation studies · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Replay calibrated weather and electrical tracking sequences

### P3-03 Resolve scattering, textured surfaces and trapping

**Owner** optical transport. **Dependencies** P2-03, angular scattering kernels and measured geometry

**Acceptance** Recover planar and Lambertian controls, conserve energy and report angle, ray count, wavelength and seed uncertainty against measured reflectance.

- [ ] H114 Textured surfaces and optical scattering · mandatory · NOT_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions
  - [ ] H114.1 Textured surfaces · NOT_IMPLEMENTED
  - [ ] H114.2 Diffuse optical scattering · NOT_IMPLEMENTED
- [ ] H115 Light trapping · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions
- [ ] H118 Ray-tracing integration · mandatory · NOT_IMPLEMENTED · [Evidence](docs/CrossReview.md) · Compare spectral fields and energy closure against independent optical solutions

### P3-04 Add degenerate carriers and incomplete ionization

**Owner** carrier statistics. **Dependencies** P1-01, independently sourced dopant energies and densities of states

**Acceptance** Check analytic dilute and freeze-out limits, monotone derivatives against quadrature, intrinsic neutrality and measured high-doping transport. Keep Boltzmann compatibility tests intact.

- [ ] H122 Fermi–Dirac carrier statistics · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits
- [ ] H123 Incomplete dopant ionization · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits

### P3-05 Complete heat accounting and optional dimensional extensions

**Owner** thermal transport. **Dependencies** P2-05, thermal data and energy boundary conditions. H133 optional.

**Acceptance** Verify analytical heat slab and adiabatic integral limits and independent spatial temperatures. Require current and energy convergence. Recover the 1D solution in any optional extension.

- [ ] H127 Electrothermal coupling · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits
- [ ] H128 Spatially varying temperature · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits
- [ ] H129 Joule heating · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits
- [ ] H130 Nonradiative energy losses · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Implement missing physics and check analytic and experimental limits
- [ ] H133 Optional multidimensional simulation extensions · optional · NOT_IMPLEMENTED · [Evidence](docs/IonicAC.md) · Check low and high frequency limits, independently measured phase and bias

### P3-06 Validate operational conditions and tracking

**Owner** system simulation. **Dependencies** P2-01/02, timestamped irradiance, temperature, shading and measured tracker output

**Acceptance** Recover steady-state energy exactly, distinguish ideal from tracked yield, bound time-step error, and meet independent predeclared yield, shading and tracking tolerances.

- [ ] H134 Dynamic sunlight and changing irradiance · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay calibrated weather and electrical tracking sequences
- [ ] H135 Time-dependent spectral variation · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay calibrated weather and electrical tracking sequences
- [ ] H136 Daily and annual energy-yield simulation · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay calibrated weather and electrical tracking sequences
  - [ ] H136.1 Daily yield · IMPLEMENTED_UNVERIFIED
  - [ ] H136.2 Annual yield · IMPLEMENTED_UNVERIFIED
- [ ] H137 Temperature and environmental profiles · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay calibrated weather and electrical tracking sequences
- [ ] H138 Partial shading and current mismatch · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Methods.md) · Replay calibrated weather and electrical tracking sequences
  - [ ] H138.1 Partial shading · PARTIALLY_IMPLEMENTED
  - [ ] H138.2 Subcell current mismatch · PARTIALLY_IMPLEMENTED
- [ ] H139 Dynamic maximum power point tracking · mandatory · NOT_IMPLEMENTED · [Evidence](docs/Methods.md) · Replay calibrated weather and electrical tracking sequences
- [ ] H140 Experimental illumination sequence reproduction · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Methods.md) · Replay calibrated weather and electrical tracking sequences

### P3-07 Build research extensions and simulator adapters

**Owner** scientific computing and provenance. **Dependencies** P2-04, independent data rights, fixed interfaces and external version metadata

**Acceptance** Check known Pareto fronts, fixed-budget baselines, held-out physics and surrogate conservation. Verify every adapter against canonical unit and sign fixtures, with explicit unsupported physics and version hashes.

- [ ] H142 Multi-objective optimization · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H143 Bayesian optimization · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H149 Automated literature-parameter ingestion with source provenance · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
  - [ ] H149.1 Literature parameter ingestion · NOT_IMPLEMENTED
  - [ ] H149.2 Manual source provenance · PARTIALLY_IMPLEMENTED
- [ ] H152 Physics-constrained surrogate models · mandatory · NOT_IMPLEMENTED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H153 Integration with Solcore, SIMsalabim, Sesame, and other scientifically relevant tools · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
  - [ ] H153.1 Live Solcore adapter · NOT_IMPLEMENTED
  - [ ] H153.2 Live SIMsalabim adapter · NOT_IMPLEMENTED
  - [ ] H153.3 Live Sesame adapter · NOT_IMPLEMENTED
  - [ ] H153.4 Offline Sesame CdS/CdTe IV fixture · BENCHMARK_VALIDATED
  - [ ] H153.5 General additional simulator plug-in interface · NOT_IMPLEMENTED


## P4 Reliability and automation

### P4-01 Harden runtime, deterministic protocols and resource controls

**Owner** runtime and reproducibility. **Dependencies** Recorded API fixtures, 2 logical CPUs, 8 GB RAM and isolated processes

**Acceptance** Keep strict stress and resource limits. Reproduce seeded runs and independent adapter comparisons. Every divergence must surface a diagnostic. No quiet fallbacks, clipping into a pass or parent migration.

- [ ] H150 Reproducible research protocols · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H151 Automated benchmark reproduction · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H154 Agent-compatible simulation and analysis APIs · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](PARITY.md) · Verify identifiability, synthetic recovery, hold-out accuracy and uncertainty
- [ ] H176 Two CPU and 8 GB resource envelope · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Performance.md) · Recheck peak RSS and elapsed time on representative coupled workloads
- [ ] H177 Pure Python public interfaces and freedom from proprietary runtime · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Verify target hardware and trace the exact tested revision
- [ ] H178 Stable parent simulation adapter and no migration of parent campaigns · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Agent.md) · Replay the parent compatibility fixtures with fresh projects
- [ ] H181 Conditioning, reproducible random states and numerical failure diagnostics · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Release.md) · Verify target hardware and trace the exact tested revision
- [ ] H182 Extreme traps, high injection, offsets, temperature and reverse bias · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Release.md) · Verify target hardware and trace the exact tested revision


## P5 Release readiness

### P5-01 Verify release evidence, interfaces and delivery

**Owner** release engineering plus independent critic. **Dependencies** All mandatory science tasks and separate reviewers. Intel macOS optional.

**Acceptance** Require individual release proof for every mandatory H row, successful strict comparisons and independent review, clean installs and launch after extraction. Keep unavailable signing and optional targets explicit. No v1.0.0 until all release conditions hold.

- [ ] H155 Complete source code · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H156 Independent repository structure · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H157 SCAPS-1D feature-parity report · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H158 Advanced-feature implementation report · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H159 Scientific equations and model documentation · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H160 Reproducible benchmark results · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H161 Automated test suite · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H162 Performance and convergence reports · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H163 Desktop application and command-line tools · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
  - [ ] H163.1 Native desktop · IMPLEMENTED_UNVERIFIED
  - [ ] H163.2 Command line · IMPLEMENTED_UNVERIFIED
- [ ] H164 Python API documentation · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H165 Cross-platform installation instructions · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H166 Explicit list of remaining scientific and technical limitations · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Confirm coverage and reproducibility from release archives
- [ ] H175 Windows x64, Linux x64 and macOS arm64 clean install and launch · mandatory · IMPLEMENTED_UNVERIFIED · [Evidence](docs/Release.md) · Verify target hardware and trace the exact tested revision
- [ ] H179 Independent review and reproducibility of every positive scientific claim · mandatory · PARTIALLY_IMPLEMENTED · [Evidence](docs/Release.md) · Verify target hardware and trace the exact tested revision
- [ ] H180 Optional Intel macOS Monterey compatibility · optional · NOT_IMPLEMENTED · [Evidence](docs/Release.md) · Verify target hardware and trace the exact tested revision

## Scientific outcomes requiring resolution

Preserve the exact original pointwise and aggregate checks. Green regression runs can include documented misses.

- [ ] TANDEM-PCE-STAGE7
- [ ] MAP-MS874-COVERAGE
- [ ] PERIODIC-4-CENTROID
- [ ] REFLECTED-GF-FINE-SILICON
- [ ] REFLECTED-GF-FINE-HALF
- [ ] NATIVE-INTRINSIC-DC
- [ ] NATIVE-INTRINSIC-AC
- [ ] SELECTIVE-DC
- [ ] SELECTIVE-AC
- [ ] SELECTIVE-MIRROR
- [ ] SELECTIVE-LOWF-DC
- [ ] REF-silicon-native_Cv_nF_cm2
- [ ] REF-silicon-native_Cf_nF_cm2
- [ ] REF-silicon-native_Gv_S_cm2
- [ ] REF-silicon-native_Gf_S_cm2
- [ ] SI-silicon-max_current_over_peak
- [ ] SI-silicon-native_Cv_nF_cm2
- [ ] SI-silicon-native_Cf_nF_cm2
- [ ] SI-silicon-native_Gv_S_cm2
- [ ] SI-silicon-native_Gf_S_cm2
- [ ] SI-silicon-reflected_Gv_S_cm2
- [ ] REF-silicon-dark-native_Cv_nF_cm2
- [ ] REF-silicon-dark-native_Cf_nF_cm2
- [ ] REF-silicon-dark-native_Gv_S_cm2
- [ ] SI-silicon-dark-max_current_over_peak
- [ ] SI-silicon-dark-native_Cv_nF_cm2
- [ ] SI-silicon-dark-native_Cf_nF_cm2
- [ ] SI-silicon-dark-native_Gv_S_cm2
- [ ] SI-silicon-dark-reflected_Gv_S_cm2
- [ ] REF-silicon-half-flux-native_Cv_nF_cm2
- [ ] REF-silicon-half-flux-native_Cf_nF_cm2
- [ ] REF-silicon-half-flux-native_Gv_S_cm2
- [ ] REF-silicon-half-flux-native_Gf_S_cm2
- [ ] SI-silicon-half-flux-max_current_over_peak
- [ ] SI-silicon-half-flux-native_Cv_nF_cm2
- [ ] SI-silicon-half-flux-native_Cf_nF_cm2
- [ ] SI-silicon-half-flux-native_Gv_S_cm2
- [ ] SI-silicon-half-flux-native_Gf_S_cm2
- [ ] SI-silicon-half-flux-reflected_Gv_S_cm2
- [ ] REF-cdte-native_Cv_nF_cm2
- [ ] REF-cdte-native_Cf_nF_cm2
- [ ] REF-cdte-native_Gv_S_cm2
- [ ] REF-cdte-native_Gf_S_cm2
- [ ] SI-cdte-max_current_over_peak
- [ ] SI-cdte-native_Cv_nF_cm2
- [ ] SI-cdte-native_Cf_nF_cm2
- [ ] SI-cdte-native_Gv_S_cm2
- [ ] SI-cdte-native_Gf_S_cm2
- [ ] REF-cigs-native_Cv_nF_cm2
- [ ] REF-cigs-native_Cf_nF_cm2
- [ ] REF-cigs-native_Gv_S_cm2
- [ ] REF-cigs-native_Gf_S_cm2
- [ ] SI-cigs-max_current_over_peak
- [ ] SI-cigs-native_Cv_nF_cm2
- [ ] SI-cigs-native_Cf_nF_cm2
- [ ] SI-cigs-native_Gv_S_cm2
- [ ] SI-cigs-native_Gf_S_cm2
- [ ] REF-perovskite-native_Cv_nF_cm2
- [ ] REF-perovskite-native_Cf_nF_cm2
- [ ] REF-perovskite-native_Gv_S_cm2
- [ ] REF-perovskite-native_Gf_S_cm2
- [ ] SI-perovskite-max_current_over_peak
- [ ] SI-perovskite-native_Cv_nF_cm2
- [ ] SI-perovskite-native_Cf_nF_cm2
- [ ] SI-perovskite-native_Gv_S_cm2
- [ ] SI-perovskite-native_Gf_S_cm2
- [ ] MEAS-two_terminal-Voc_V
- [ ] MEAS-three_terminal-VA_rmse_V
- [ ] MEAS-four_terminal-max_Jsc_mA_cm2
- [ ] MEAS-four_terminal-PCE_pp

## Release verification

- [ ] Independent evidence for every mandatory H row, including the five strict expected failures and six native comparisons.
- [ ] Release gate and strict numerical comparisons pass without modifying acceptance criteria.
- [ ] Clean source, wheel and standalone installs on the three candidate architectures. Verify extracted applications, numerical agreement, provenance, licensing, signatures or disclosed signing status, remote tag and checksums.
- [ ] Update state and reports at the candidate revision. Obtain an independent review of scope and evidence before v1.0.0.
