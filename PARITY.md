# Verification status and advanced features

The [two additional tandem datasets](docs/Spectral.md) support three conditional numerical matches in five Jsc comparisons. The [16-case mesh experiment](docs/MeshReview.md) confirms the node-mean convention. Eight more profiles fail the spatial test. These results remain separate from physical acceptance.

**Current development evidence.** [Thermionic transfer and charged interface capture](docs/Joint.md) now work together for one discrete population. [Spatial AC](docs/ContactAudit.md), [independent DC](docs/DCStudy.md), [ionic settling](docs/IonStudy.md) and [MR281 source checks](docs/Pairing.md) retain their failures. No full-scope requirement has passed independent review.

**Development changes after 0.4.0.** [Measured tandem voltage maps](docs/PortMaps.md) meet the WB417 interpolation criteria. MS874 has 761 unique solutions among 764 generating current pairs. [Archive inspection](docs/Reconstruction.md) rules out a common series adjustment. [Periodic AC](docs/Periodic.md) exposed a four-cycle settling miss and a successful six-cycle follow-up. The [selective-contact tests](docs/SelectiveReview.md), [capture review](docs/CaptureReview.md) and [shared-beam tests](docs/PhotoReview.md) cover limited model problems. No new device-level scientific parity is claimed.

**Version 0.4.0 is a research preview.** See the [detailed SCAPS-1D feature matrix](docs/SCAPS.md) for electrical transport, defects, optics, material editing, measurement and scripting support. Each entry distinguishes missing capability, partial implementation, unverified implementation and validation for a stated case. The [independent audit](docs/Verification.md) reports both regression bounds and stricter scientific criteria. A passing build does not grant scientific equivalence.

The [master register](MASTER.md) lists every primary requirement and records incomplete work. [Experimental replays](docs/Experimental.md) use measured 2T operating paths, 3T maps and 4T branch data. These tests leave open four discrepancies and full-device prediction.

## Advanced capabilities

V denotes a quantitative check for the specified case. U denotes implemented but without independent scientific confirmation. P denotes partial coverage. M denotes missing. The advanced modules were developed alongside the reference work so their availability does not imply that parity has been established. Models run deterministically given inputs, including a specified seed where sampling is used.

| Area | Status | Available scope and evidence |
|---|---|---|
| Two-terminal equal-area tandems | P | Subcell drift–diffusion, sequential spectral transmission, current matching, optional series interconnect, subcell J–V and differential EQE. [Analytical validation and failed published PCE comparison](TANDEM.md). |
| Three-terminal common return | P | Two like-polarity subcells, two independent loads, resistive shared electrode. [Analytical power maximum and Kirchhoff tests](tests/test_tandem.py). No lateral transport or transistor action. |
| Four-terminal independent loads | P | Independent maxima, transmitted spectrum and nonlinear [2T/3T/4T controls](TANDEM.md). [Measured MR281 replay](docs/Experimental.md) misses short-circuit current and efficiency limits. |
| Three or more junctions | P | Arbitrary N series or 2N independent ports. Exact three-source circuit test. Full multi-junction material stacks need validation. |
| Perovskite/silicon, perovskite/perovskite, perovskite/CIGS | P | Illustrative perovskite/silicon pair. Other material combinations can be composed from separate projects. No calibrated all-perovskite or perovskite/CIGS reference case. |
| Interconnect and luminescence | P | Lumped ohmic loss and ideal recombination connection. Microscopic tunnel/recombination junctions, interconnect optimization and luminescent coupling remain missing. |
| Multiple mobile ions, charge and field feedback | P | Conservative blocking ions with Poisson feedback. [Independent transient drift and equilibrium screening](docs/CrossReview.md) in the dilute model. [Ionic AC limit](docs/IonicAC.md) and equilibrium inventory verified. No site saturation or ion creation. |
| Hysteresis, scan rate, light and bias history | P | Timed voltage and light waveforms, holds, forward/reverse scans, recovery and ionic depth snapshots. Recombination responds through carrier densities. No direct ion–defect reaction law. |
| Photocurrent, photovoltage, extraction | P | [Optional electronic storage](docs/Transport.md), displacement and ionic currents. Uniform SRH transient, field-ramp and conservation tests. No self-consistent open-circuit or extraction experiment. |
| Degradation, metastability and phase segregation | P | [Two-state conditioning](docs/Transport.md) with bias, temperature and light. No degradation or phase segregation model. |
| Coherent interference, complex n and k, angle, polarization | V | Planar films in air, two polarizations and resolved absorption. [Independent tmm control](OPTICS.md) and [two-sided Maxwell calculation](docs/CrossReview.md). |
| Incoherent optics and rear illumination | P | Beer–Lambert round trips, simultaneous two-sided sources, depth-dependent absorption and parasitic fractions. No mixed coherent/incoherent matrix stack. |
| Texturing, scattering, light trapping, ray tracing | P | Specular mirror passes only. No texture or ray solver. |
| Photon recycling and luminescence transport | M | Radiative recombination removes carriers without reradiated optical generation. |
| Thermal statistics, field mobility and high injection | P | Optional reference-temperature scaling, saturation velocities, coupled carrier equations. [A separate SCAPS thermal convention](docs/Controls.md) meets all six 1% current targets. [Equations and tests](PHYSICS.md). |
| Fermi–Dirac populations, incomplete ionization | M | Uses Boltzmann populations and complete ionization. |
| Electrothermal and multidimensional transport | M | Isothermal 1D. No spatial heat equation, Joule heating or nonradiative heat balance. |
| Advanced impedance spectroscopy | P | [Dual terminal AC](docs/Admittance.md) and [stationary blocking-ion response](docs/IonicAC.md), including Debye and circuit checks. Native AC mismatches and calibration of mixed conductors remain open. |
| Weather, spectral changes and energy yield | P | Arbitrary duration intervals, irradiance, temperature and spectrum, ideal MPP energy integration. [Methods](docs/Methods.md). No built-in weather importer, partial-shading circuit or dynamic tracker. |
| Bounded fitting and inverse extraction | P | Multivariable terminal J–V fit, observed/predicted overlays and normalized Jacobian singular values. [Independent mobility recovery and power bound](docs/CrossReview.md). [Passive spectral decompositions](docs/IonicAC.md) expose numerical rank and weak directions. No global identifiability guarantee. |
| Local and global sensitivity, Monte Carlo | P | Finite differences, Sobol variance estimates, seeded uniform sampling. [Analytical variance tests](tests/test_sensitivity.py). No Bayesian posterior inference or correlated uncertainty model. |
| Multi-objective and Bayesian optimization, surrogate models | M | Local bounded single-objective power maximization is implemented. |
| Literature and external solvers | P | Explicit data provenance, NIST Sesame, tmm, published circuit and authorized SCAPS comparisons. No general live adapters to Solcore, SIMsalabim or Sesame. No automated ingestion of literature. |
| Reproducible protocols and agent use | P | JSON templates, persistent jobs, result tables, session files, [agent replay](docs/Agent.md) and independent benchmark scripts. The parent campaigns remain external. |

## Quantitative exceptions

The six archived SCAPS controls fail at least one stricter criterion each. [Orientation-sensitive native AC results](docs/Controls.md) remain unresolved. The [grid study](docs/Verification.md) reports both thermal conventions and the fine-grid conductance failures. The [published tandem reconstruction](validation/tandem/README.md) misses efficiency by 0.4062 percentage points against a 0.25-point limit. The 0.1562-point excess remains an expected test failure. [Independent bounds](TANDEM.md) constrain the result obtainable from the source tables. The three measured [Sandia I–V traces](validation/sandia/README.md) validate operating-point extraction only. No blind prediction of a fabricated multilayer stack has been established.

## Updating this report

Keep the thresholds with their test or [criteria file](validation/criteria.json). Record new reference provenance, assumptions, mesh, operating point, sign and units. Report all failed checks. Re-run the analytical suite and independent audit when a model changes and update the corresponding row and evidence links. Keep new physical models opt-in while their assumptions and effect on previous projects are under investigation.
