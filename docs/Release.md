# HelioLoop Device 0.4.0 · Native release verification

[Download the research preview](https://github.com/neomchain/HelioLoop-Device/releases/tag/v0.4.0) · [Installation](../README.md) · [Workflow run](https://github.com/neomchain/HelioLoop-Device/actions/runs/50351998303) · [Machine-readable evidence](native-builds.json) · [Scientific verification](Verification.md)

On 18 December 2026 all [three native jobs](../.github/workflows/native.yml) succeeded for source revision `aaa56be279090c72cf412be685fbf86964867192`. The release tag includes subsequent documentation and evidence. The packaged code and tests are identical to that revision.

| Operating system and architecture | Wheel install and CLI | Numerical and integration tests | Extracted desktop |
|---|---|---|---|
| [Windows Server 2022 x64](https://github.com/neomchain/HelioLoop-Device/actions/runs/50351998303/job/155331422587) | Passed | 194 passed, 5 expected failures | Passed |
| [Ubuntu 22.04 x64](https://github.com/neomchain/HelioLoop-Device/actions/runs/50351998303/job/155331422793) | Passed | 194 passed, 5 expected failures | Passed under Xvfb |
| [macOS 15 ARM64](https://github.com/neomchain/HelioLoop-Device/actions/runs/50351998303/job/155331422145) | Passed | 194 passed, 5 expected failures | Passed |

Each job built a Python 3.12 wheel, installed it with the desktop and test dependencies, checked dependency consistency and used the installed CLI from a temporary directory. The workflows also ran the source tests, built a standalone PyInstaller application, unpacked it into a fresh location and launched the extracted executable. The desktop smoke test creates the real Tk and Matplotlib components, runs a 41-point silicon sweep, plots 2,002 spectral bins in the workbench and checks the two-terminal example. The standalone Windows archive was also extracted and launched again on the development host.

The source tree and spectrum in all three wheels matched the delivered wheel after newline normalization. A separate headless wheel installation with NumPy and SciPy completed outside the repository. The local CLI ran a silicon sweep, stationary ionic impedance and passive relaxation spectrum. Each CI job also exercised shared-return tandem, optical defect excitation, electronic transients and conditioning. The release checks verified all nine downloaded Actions artifact digests, archive integrity, the bundled spectrum, and the PE x64, ELF x86-64 and Mach-O arm64 launcher headers. The Linux launcher retained executable permissions. See [native-builds.json](native-builds.json) for SHA-256 values, dependency versions, metrics, job identifiers and artifact digests.

## Numerical comparison

The three installed CLIs produced identical 21-point silicon terminal voltages and currents at the 12-significant-digit CSV precision. The maximum spatial current spread across these jobs was 3.52 × 10⁻¹¹ A/cm² or less. This coarse grid is an installation control. Use a converged sweep for parameter extraction. The 3T shared-contact example returned 23.55386364% on all three platforms. It is an illustrative circuit test.

The standalone verification archive contains native JUnit files, dependency lists, exported measurements, native control audits, reference data and validation scripts. Use the matching source archive for the package and complete tests. Verify SHA256SUMS.txt before extracting. The [previous build report](https://github.com/neomchain/HelioLoop-Device/blob/5743529/docs/Release.md) records the 0.3.0 results.

## Limits

All three platforms passed all 14 regression cases with the measured reference statistics. Each met the 1% peak-current criterion and missed strict native AC targets in [all six controls](Verification.md). The five strict expected test failures include four [additional experimental discrepancies](Experimental.md) and the [published tandem efficiency](../TANDEM.md). The difference of 0.4062 percentage points exceeds the 0.25-point tolerance by 0.1562 points. The benchmark and original thresholds remain in force.

The jobs establish native execution on the named runner images. They do not certify every Linux distribution, Intel or earlier macOS, Windows desktop release, display scaling, signing policy or physical hardware variant. The Mac app is not notarized. No Developer ID or Windows publisher certificate was applied. The desktop packages include their own Python runtime. The CLI is installed separately through the wheel.
