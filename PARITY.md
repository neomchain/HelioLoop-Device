# Verification status and advanced features

**Version 0.2.0 is a research preview.** See the [detailed SCAPS-1D feature matrix](docs/SCAPS.md) for electrical transport, defects, optics, material editing, measurement and scripting support. Each entry distinguishes missing capability, partial implementation, unverified implementation and validation for a stated case. The [independent audit](docs/Verification.md) reports both regression bounds and stricter scientific criteria. A passing build does not grant scientific equivalence.

## Advanced capabilities

V denotes a quantitative check for the specified case. U denotes implemented but without independent scientific confirmation. P denotes partial coverage. M denotes missing. The advanced modules were developed alongside the reference work so their availability does not imply that parity has been established. Models run deterministically given inputs, including a specified seed where sampling is used.

| Area | Status | Available scope and evidence |
|---|---|---|
| Two-terminal equal-area tandems | P | Subcell drift–diffusion, sequential spectral transmission, current matching, optional series interconnect, subcell J–V and differential EQE. [Analytical validation and failed published PCE comparison](TANDEM.md). |
| Three-terminal common return | P | Two like-polarity subcells, two independent loads, resistive shared electrode. [Analytical power maximum and Kirchhoff tests](tests/test_tandem.py). No lateral transport or transistor action. |
| Four-terminal independent loads | U | Sum of two individually optimized powers, transmission of the top spectrum to the bottom. |
| Three or more junctions | P | Arbitrary N series or 2N independent ports. Exact three-source circuit test. Full multi-junction material stacks need validation. |
| Perovskite/silicon, perovskite/perovskite, perovskite/CIGS | P | Illustrative perovskite/silicon pair. Other material combinations can be composed from separate projects. No calibrated all-perovskite or perovskite/CIGS reference case. |
| Interconnect and luminescence | P | Lumped ohmic loss and ideal recombination connection. Microscopic tunnel/recombination junctions, interconnect optimization and luminescent coupling remain missing. |
| Multiple mobile ions, charge and field feedback | P | Conservative, blocking, layer-confined drift–diffusion with an immobile compensator. [Analytical conservation, refinement and relaxation tests](TRANSIENT.md). Electronic transport follows the evolving field quasistatically. |
| Hysteresis, scan rate, light and bias history | P | Timed voltage and light waveforms, holds, forward/reverse scans, recovery and ionic depth snapshots. Recombination responds through carrier densities. No direct ion–defect reaction law. |
| Photocurrent, photovoltage, extraction | P | Time-resolved conduction and shunt current after electronic equilibration. Missing fast electronic storage, ionic displacement current in the terminal transient, true open-circuit transients and charge extraction. |
| Degradation, metastability and phase segregation | M | No structural kinetics or validated aging model. |
| Coherent interference, complex n and k, angle, polarization | V | Planar films in air, two polarizations and resolved absorption. [Independent tmm control](OPTICS.md). |
| Incoherent optics and rear illumination | P | Beer–Lambert round trips, front **or** rear illumination, tabulated absorption and parasitic fraction. No mixed coherent/incoherent matrix stack or simultaneous two-sided illumination. |
| Texturing, scattering, light trapping, ray tracing | P | Specular mirror passes only. No texture or ray solver. |
| Photon recycling and luminescence transport | M | Radiative recombination removes carriers without reradiated optical generation. |
| Thermal statistics, field mobility and high injection | P | Optional reference-temperature scaling, saturation velocities, coupled carrier equations. High-bias discrepancies remain. [Equations and tests](PHYSICS.md). |
| Fermi–Dirac populations, incomplete ionization | M | Uses Boltzmann populations and complete ionization. |
| Electrothermal and multidimensional transport | M | Isothermal 1D. No spatial heat equation, Joule heating or nonradiative heat balance. |
| Advanced impedance spectroscopy | P | Complex frequency response with displacement and charged trap modes. Unresolved SCAPS orientation differences and missing ion-dependent AC. |
| Weather, spectral changes and energy yield | P | Arbitrary duration intervals, irradiance, temperature and spectrum, ideal MPP energy integration. [Methods](docs/Methods.md). No built-in weather importer, partial-shading circuit or dynamic tracker. |
| Bounded fitting and inverse extraction | P | Multivariable terminal J–V fit, observed/predicted overlays and normalized Jacobian singular values. Synthetic recovery tests. No formal identifiability guarantee. |
| Local and global sensitivity, Monte Carlo | P | Finite differences, Sobol variance estimates, seeded uniform sampling. [Analytical variance tests](tests/test_sensitivity.py). No Bayesian posterior inference or correlated uncertainty model. |
| Multi-objective and Bayesian optimization, surrogate models | M | Local bounded single-objective power maximization is implemented. |
| Literature and external solvers | P | Explicit data provenance, NIST Sesame, tmm, published circuit and authorized SCAPS comparisons. No general live adapters to Solcore, SIMsalabim or Sesame. No automated ingestion of literature. |
| Reproducible protocols and agent use | P | JSON templates, persistent jobs, result tables, session files, [agent replay](docs/Agent.md) and independent benchmark scripts. The parent campaigns remain external. |

## Quantitative exceptions

The six archived SCAPS controls fail at least one stricter criterion each. In particular, capacitance changes strongly with native orientation and high-forward current differences persist after mesh refinement. The [published tandem reconstruction](validation/tandem/README.md) misses efficiency by 0.4062 percentage points against a 0.25-point limit. Regression tests retain both discrepancies. The three measured [Sandia I–V traces](validation/sandia/README.md) validate operating-point extraction only. No blind prediction of a fabricated multilayer stack has been established.

## Updating this report

Keep the thresholds with their test or [criteria file](validation/criteria.json). Record new reference provenance, assumptions, mesh, operating point, sign and units. Report all failed checks. Re-run the analytical suite and independent audit when a model changes and update the corresponding row and evidence links. Keep new physical models opt-in while their assumptions and effect on previous projects are under investigation.
