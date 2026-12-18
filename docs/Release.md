# HelioLoop Device 0.2.0 · Native release verification

[Installation](../README.md) · [Workflow run](https://github.com/neomchain/HelioLoop-Device/actions/runs/50200151185) · [Machine-readable evidence](native-builds.json) · [Scientific verification](Verification.md)

On 18 December 2026 the [three native jobs](../.github/workflows/native.yml) completed successfully for source revision `b91b39b470efa8626a38024f1ab3df03b57a078e`. The following documentation commit records these results. The packaged application code comes from the tested revision.

| Operating system and architecture | Wheel install and CLI | Numerical and integration tests | Extracted desktop |
|---|---|---|---|
| [Windows Server 2022 x64](https://github.com/neomchain/HelioLoop-Device/actions/runs/50200151185/job/154819185103) | Passed | 99 passed, 1 expected failure | Passed |
| [Ubuntu 22.04 x64](https://github.com/neomchain/HelioLoop-Device/actions/runs/50200151185/job/154819185599) | Passed | 99 passed, 1 expected failure | Passed under Xvfb |
| [macOS 15 ARM64](https://github.com/neomchain/HelioLoop-Device/actions/runs/50200151185/job/154819185647) | Passed | 99 passed, 1 expected failure | Passed |

Each job built a Python 3.12 wheel, installed it with the desktop and test dependencies, checked dependency consistency and used the installed CLI from a temporary directory. The workflows also ran the source tests, built a standalone PyInstaller application, unpacked it into a fresh location and launched the extracted executable. The desktop smoke test creates the real Tk and Matplotlib components, runs a 41-point silicon sweep, plots 2,002 spectral bins in the workbench and checks the two-terminal example. The standalone Windows archive was also extracted and launched again on the development host.

The source tree and spectrum in all three wheels matched the delivered wheel after newline normalization. The local wheel also passed a separate headless installation with only NumPy and SciPy as direct dependencies. Its AC protocol and silicon sweep completed outside the repository. The release checks verified all nine downloaded Actions artifact digests, archive integrity, the bundled spectrum, and the PE x64, ELF x86-64 and Mach-O arm64 launcher headers. The Linux launcher retained executable permissions. See [native-builds.json](native-builds.json) for the archive SHA-256 values, dependency versions, metrics, job identifiers and artifact digests.

## Numerical comparison

The three installed CLIs produced identical 21-point silicon terminal voltages and currents at the 12-significant-digit CSV precision. The maximum spatial current spread across these jobs was 3.52 × 10⁻¹¹ A/cm² or less. This coarse grid is an installation control. Use a converged sweep for parameter extraction. The 3T shared-contact example returned 23.55386364% on all three platforms. It is an illustrative circuit test.

Two failures during development changed the release. The initial high-forward-bias installation check exceeded 10⁻⁷ A/cm² spatial current spread. Tightening the default Newton tolerance to 10⁻⁹ resolved the issue. A later Linux check identified a 4.37 × 10⁻¹¹ S/cm² difference between two mathematically equivalent representations of a distributed defect. Fixing the AC voltage reference at the measured contact avoids cancellation. Both original checks pass without loosening their limits. A macOS 26 job previously expired for lack of runner capacity. All final macOS measurements used the native macOS 15 ARM64 runner.

## Limits

The strict expected failure on every platform is the [published tandem efficiency comparison](../TANDEM.md). It missed by 0.4062 percentage points against a 0.25-point tolerance. The [six SCAPS controls](Verification.md) each missed at least one additional scientific target. The automated regression suite distinguishes these scientific gaps from changes in previously measured numerical behavior.

The jobs establish native execution on the named runner images. They do not certify every Linux distribution, Intel or earlier macOS, Windows desktop release, display scaling, signing policy or physical hardware variant. The Mac app is not notarized. No Developer ID or Windows publisher certificate was applied. The desktop packages include their own Python runtime. The CLI is installed separately through the wheel.
