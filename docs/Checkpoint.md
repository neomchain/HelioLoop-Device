# Development checkpoint

## Handover at 0.5.0.dev0

The tested source is `6ab0547`. [All three native jobs](checkpoints/README.md) passed with 246 passes and five expected failures each. The [master handover](../HELIOLOOP_MASTER_HANDOVER.txt), [structured state](../DEVELOPMENT_STATE.json), [task checklist](../MASTER_TASK_CHECKLIST.md) and [next agent prompt](../NEXT_AGENT_PROMPT.txt) take precedence over the earlier work list below. Development was suspended for transfer. Preserve the last published 0.4.0 tag.

Begin with P0-01 on the archived spatial outputs. [Selective-contact inversion](SelectiveReview.md) resolved the effective drive in 12 intrinsic fixtures at 1 MHz. Doped films and actual junctions require separate normalization. [Reconstruction](Reconstruction.md) and [port maps](PortMaps.md) already tested series resistance and measured coupling. [Periodic checks](Periodic.md) already compared ionic and electronic transients. [Graded capture](CaptureReview.md) and [competing absorbers](PhotoReview.md) are implemented. H186 and H094 remain proposals.

Reproduce the new positive checks with `python -m validation.capture.run`, `python -m validation.photoreview.run`, `python -m validation.periodic.run --extended` and `python -m validation.reconstruction.check`. Commands `python -m validation.selective.check`, `python -m validation.periodic.run` and `python -m validation.coupled.evaluate` report remaining failures and exit nonzero.

The [master checklist](../MASTER.md) covers 166 items in the original brief and 22 additional acceptance, compatibility and physics requirements. The broader item stays open if a narrower limiting case passes. The 0.4.0 evidence is a research milestone. It is insufficient for v1.0.0.

## Resume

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
