# Preserved evidence

## First post-transfer cycle

Run `python docs/checkpoints/verify_cycle.py` from this cycle's repository root. It checks both CI snapshots, the frozen baseline, integrated source, task register and matching test and measurement outcomes. Use a clone with the tested commits in history to include source comparisons. The script checks evidence identity. Scientific acceptance still requires the strict study commands and the release gate.

| Tested commit | GitHub run | Passed per target | Expected failures per target | Manifest |
|---|---|---:|---:|---|
| `b5daa40` | [50599410778](https://github.com/neomchain/HelioLoop-Device/actions/runs/50599410778) | 335 | 5 | [Build records](50599410778/manifest.json) |
| `6db6864` | [50600394113](https://github.com/neomchain/HelioLoop-Device/actions/runs/50600394113) | 340 | 5 | [Build records](50600394113/manifest.json) |

Each run built and installed a Python wheel outside the checkout, tested numerical controls and launched the extracted Windows x64, Linux x64 and macOS arm64 desktop applications. The later run adds five spectral tests, with identical simulator, packaging and workflow sources. The Actions bundles expire. The b5daa40 development desktop archives were extracted locally and the three included wheels were checked against their installation hashes. The Linux runner's platform-independent wheel accompanies the local packages. No tag, signing or notarization is implied.

The records omit runner host names and local install paths. Saved XML contains the individual test outcomes, JSON includes each control, and digest comparisons use LF line endings for the exported current curve. All six strict control failures and the five pre-existing expected failures remain. The added scientific probes are separate replay commands. Regressions check preservation of failed observations without treating them as passed physical gates.

## Historical handover at df8a68a

From the handover revision, run `python docs/checkpoints/verify_handover.py` in the repository root to check the two task registers, evidence paths, archived outcomes and tested source identity without rerunning simulations. A later source revision is expected to differ. For this check use a full clone with the tested commit in history.

[Native run 50448312986](https://github.com/neomchain/HelioLoop-Device/actions/runs/50448312986) tested source revision `6ab0547330ef8a201c6644d80b4080c425dd8a1a` on all three targets. The [manifest](50448312986/manifest.json) includes job outcomes, Actions archive digests and expiry dates supplied by GitHub. The desktop downloads were not re-fetched for handover. Use the release page for durable 0.4.0 builds.

The Evidence and Measurements artifacts were downloaded. Each runner reported 246 passes, zero unexpected failures and the same five pytest.xfail results. The installed CLI silicon curves agree byte for byte after newline normalization. Each audit reports zero regression gate failures and six strict-target failures. The recorded scope precedes the post-review H187 update. GitHub Actions checks and the scientific release gate are independent.

The retained XML contains the test suite with the ephemeral host removed and whitespace normalized. The package lock observations replace the runner-specific installed file URL with the version. The original wheel digest is in the manifest. JSON is reserialized and line endings in text files are normalized. The manifest digests cover the original Actions artifact containers, not the extracted files.

[Historical inventory](historical/inventory.json) preserves developmental calculations, source hashes and discarded or superseded approaches. A matching repository file is referenced where sufficient. Early analysis, unpublished two-port draft, old packaging, release and external-probe helpers are non-executable text for provenance. Host-specific path literals were replaced with placeholders. They assume an old workspace layout and can have side effects when executed. Do not run them as a current pipeline. The working implementations and criteria in the source tree take precedence. No external simulator, original third-party projects, credentials or licensed archive are included here.
