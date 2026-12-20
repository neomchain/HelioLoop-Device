# Development checkpoint

## Post-transfer development cycle

Development resumed from `df8a68a`. See [current evidence](checkpoints/README.md) and [the open task register](../MASTER_TASK_CHECKLIST.md). Continue P1-04 with the [coupled interface criteria](InterfacePlan.md) and the existing [single charged sheet with simultaneous transfer](Joint.md). H184 is partial. H185 remains missing.

* [44 spatial profiles](MeshReview.md) support a node-mean current convention. [The contact investigation](ContactAudit.md) and [DC study](DCStudy.md) explain distinct parts of the output. Keep all six original failures.
* [Independent ionic calculations](IonStudy.md) explain the settling miss. [MR281 pairing](Pairing.md) and [spectral controls](Spectral.md) exclude several simple hypotheses. The eight new J–V traces include one repeated top curve. Five spectral tests retain two misses and gaps in measurement linkage.
* The [historical transfer](https://github.com/neomchain/HelioLoop-Device/tree/df8a68a) remains accessible. Run its verifier at that revision only. Use `python docs/checkpoints/verify_cycle.py` from the completed cycle revision. Run `python -m validation.checklist --release` separately. All 186 mandatory requirements still need full-scope verification.

## Historical transfer at 0.5.0.dev0

The tested source at transfer was `6ab0547`. The earlier list below records the starting conditions of that transfer.

Reproduce the earlier positive checks with `python -m validation.capture.run`, `python -m validation.photoreview.run`, `python -m validation.periodic.run --extended` and `python -m validation.reconstruction.check`. Commands `python -m validation.selective.check`, `python -m validation.periodic.run` and `python -m validation.coupled.evaluate` report remaining failures and exit nonzero.

## Earlier resume instructions

1. Check the working tree, current branch, remote HEAD, existing native jobs and release assets. Preserve local edits. Use the latest verified checkpoint. Do not repeat uploads or active CI jobs.
2. Run `python -m validation.checklist` to confirm the master scope and 85 locked files from v0.3.0. `python -m validation.checklist --release` returns nonzero on outstanding mandatory items. The checker validates evidence structure. Reviewers must independently assess the scientific content.
3. Review [AC](Flux.md), [native experiments](NativeAC.md), [tandems](Experimental.md) and [model scope](SCAPS.md). Keep the [original numerical audit](Verification.md), [series benchmark](../TANDEM.md) and new raw measurements available. The strict commands intentionally fail while their targets are missed.
4. Select the first actionable problem below. Preserve prospective bounds, use separate implementation and verification reviews, run focused checks and the full suite, then update the evidence and affected rows. Keep independent numerical methods separate from production paths.
5. For releases run the full native workflow from source on all three targets. Verify signed numerical quantities, exact expected failures, installer smoke checks, code identity and downloaded artifact hashes. Archive benchmark inputs, results, source and distributions separately. Never replace a published release to conceal a discrepancy.

## Current evidence and next investigations

* **H061–H063, H167.** The independent AC and terminal checks support the physical solver. The reference orientation contradicts its mirror and uniform films miss their own DC derivatives. Preserve the original comparisons. Further resolution needs a measured device with known contact excitation and impedance calibration or a separately versioned corrected reference. New lawful probes can test temperature, contact selectivity and independent electrodes.
* **H083–H085, H094, H168–H169.** The original published efficiency remains outside tolerance. Requesting author input would require separate authorization. Keep the original source data and comparison intact. Investigate emission-mediated subcell coupling using measured voltage-driven maps for model development, retain current-driven maps for testing, and quantify sampling and held-out error. Do not infer physical efficiencies from arbitrary curve corrections. Seek matched states for MR281 and a separate monolithic 2T experiment.
* **H018–H027, H183–H187.** New barrier, optical defect and metastability checks are summarized in [independent limits](ExtensionLimits.md). [Transient and Richardson controls](Evolution.md) test idealized laws. Field-dependent nonlocal barriers, discontinuous transfer with trapped sheets, several active levels and local structural conversion remain open.
* **H096–H107, H132.** [Ionic impedance](IonicAC.md) is stationary. Next compare the phase and amplitude to fully time-resolved periodic transport, check sensitivity to bias history, and seek independently measured relaxation sequences. Test alternative charge and mobility combinations for degeneracy.
* **H145–H153.** Require predeclared recovery and identifiability checks on independent datasets. Include off-grid relaxation times and correlated errors. Spectral decomposition on its own cannot establish microscopic causes.
* **H175–H182.** Keep compatibility, reproducibility, native release and [cost](Performance.md) checks current. New changes must retain the existing agent API and independent package.

## Verification commands

```sh
python -m pytest -q -rx
python -m validation.flux.run
python -m validation.ions.run
python -m validation.extensions.run
python -m validation.review.run
python -m validation.tandem.independent
python -m validation.performance --repeats 3 --output performance.local.json
```

Run these separately to see remaining scientific gaps. Exit code 1 currently indicates unmet acceptance criteria. See the reports for prerequisites.

```sh
python -m validation.audit --strict --statistics legacy-25.9mV --output strict.json
python -m validation.tandem.check
python -m validation.experimental.check
python -m validation.checklist --release
```
