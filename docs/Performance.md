# Solver cost and convergence

The [0.4.0 rerun](../validation/performance04.json) used a Windows x64 host with two logical CPUs and 7,932 MiB physical memory. The three-repeat benchmark passed the existing conservation, mesh and resource checks with peak resident memory 83.69 MiB or less. Other validation jobs ran concurrently, so these wall times are descriptive. There is no speedup claim. The baseline measures the scenarios below and does not bound memory for every supported sweep or mesh.

[Raw samples and environment](../validation/performance.json) · [Benchmark script](../validation/performance.py) · [Independent measurements](Verification.md)

## Reproduce the run

Use a clean source checkout and run these commands from its root in an activated Python environment.

```sh
python -m pip install . psutil==7.2.2 threadpoolctl==3.8.0
python -m validation.performance --repeats 3 --output performance.local.json
```

The two extra packages instrument this benchmark. They have no role in the desktop or headless solver. The script limits detected numerical libraries to one thread, uses one worker and restricts its own process to two eligible logical CPUs where process affinity is available. On hosts without that API, the JSON affinity entry is null. A separate process is recommended because these limits last until exit.

The measured Windows Server 2025 x64 host exposed two logical CPUs and 7.75 GiB of physical RAM. Python 3.12.16, NumPy 2.5.5 and SciPy 1.18.1 ran with process affinity [0, 1]. Both detected OpenBLAS libraries reported one thread. The highest process working set across all cases was **82.84 MiB**.

## Refining the silicon mesh

The [silicon control](../validation/data/silicon/project.json) uses two semiconductor layers and finite contact velocities. Each trial creates the device, solves the entire illuminated 40-point sweep at 0.02 V spacing through 0.78 V, extracts operating points, and evaluates face-current spread and deviations from [archived SCAPS samples](../validation/data/silicon/native.npz). The solver uses the current project defaults for fields omitted by the archived input.

| Cells per layer | Unknowns | Median wall (s) | Wall range (s) | Median CPU (s) | Jsc error (mA/cm²) | Max generating error (mA/cm²) | Error at 0.78 V (A/cm²) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 66 | 1.193 | 1.136–1.343 | 0.938 | 0.15653 | 0.9392 | 0.805 |
| 20 | 126 | 1.153 | 1.105–1.236 | 0.984 | 0.07616 | 1.0072 | 3.234 |
| 40 | 246 | 2.220 | 2.034–2.551 | 1.141 | 0.00291 | 1.0071 | 4.009 |
| 80 | 486 | 3.358 | 2.549–3.651 | 1.438 | 0.02277 | 1.0092 | 4.249 |
| 160 | 966 | 2.852 | 2.329–3.233 | 1.438 | 0.02780 | 1.0102 | 4.315 |

All error columns are absolute differences against SCAPS. The generating range contains native samples with signed current at or below zero. A coarse grid may accidentally approach a reference value more closely than a finer grid. At 0.78 V the numerical solution moves away from the native result under refinement. The full-range RMS, dominated by forward injection, remains available in the JSON.

Only the 80 → 160 refinement met all three predeclared convergence criteria. The change in Jsc was 5.03 µA/cm², and at 0.4 V the change was 2.02 µA/cm². The limit for each was 10 µA/cm². At 0.78 V the relative change was 0.01994% against 0.05%. The worst face-current spread over all five meshes was 2.99 × 10⁻⁷ A/cm².

The 40-cell run is a useful starting point for interactive exploration. For the stated current tolerances this case needed 160 cells per layer. Neither setting establishes convergence for a different stack or observable.

## Workbench protocols

These timings include calls to the same experiment function as the desktop workbench, including conversion to JSON-compatible data. They exclude drawing, queue operations, disk exports and desktop startup. The EQE, admittance and parameter runs use the built-in silicon example, which has different contacts from the comparison deck. The tandem and ionic examples supply their own materials and schedules.

| Calculation | Median wall (s) | Wall range (s) | Median CPU (s) |
|---|---:|---:|---:|
| Dark EQE, 91 wavelengths | 0.120 | 0.110–0.124 | 0.078 |
| Dark admittance, 31 frequencies | 0.029 | 0.029–0.035 | 0.031 |
| 32 seeded series and shunt pairs, 25 biases | 1.577 | 1.525–1.608 | 0.859 |
| 4 base thicknesses, 25 biases | 6.955 | 5.633–8.063 | 3.359 |
| 2T series tandem with 46 EQE wavelengths | 5.012 | 4.434–5.505 | 2.969 |
| 4T independent tandem with 46 EQE wavelengths | 2.979 | 2.519–3.807 | 2.359 |
| 22 ionic outputs including depth profiles | 1.479 | 1.152–1.556 | 1.422 |

The illustrative series and independent stacks yielded 23.9104% and 24.0010% efficiency, respectively. The series calculation solved additional reverse biases on the lower subcell. The ion example retained its initial integrated inventory at all reported times to the measured precision. Its peak electronic current spread was 1.38 × 10⁻¹⁰ A/cm².

Network-only sweeps reuse one electronic curve at fixed internal voltages and reconstruct terminal voltage and current. A thickness change requires a separate electrostatic and transport solve. The 32-sample timing therefore cannot predict throughput for 32 independent devices. Keep circuit parameters as inner axes for grid scans to benefit from reuse. The transient workbench stores every requested profile, and the scan workbench retains every curve. These arrays can dominate memory in long sessions. Call the streaming `scan` API or omit transient snapshots for large headless studies.

## Interpretation

Each case has one untimed warm-up and three measured repetitions in the same process. Each timed call constructs a fresh device. The script checks exact repeatability of the reported scalar summaries within this run. It records individual wall and process CPU times, excluding imports, input loading, explicit garbage collection between runs and repeat checks. Other processes competed for these two CPUs. Wall-time ranges describe only these observations and do not establish a speed guarantee or a scaling law. Processor time excludes scheduler waits. Windows process-time resolution is coarse on the shortest runs.

The reported peak covers the Python process from startup through all workloads, including dependencies and warm-up. It excludes other programs and the graphical shell. The 8 GiB memory check applies only to the measured process and inputs. Linux and macOS performance require separate runs. The script exits with an error for a failed final mesh check, a detected library thread count above the limit, excessive process memory, a maximum current spread above 10⁻⁵ A/cm², or relative ionic inventory drift above 10⁻⁸. These benchmark limits supplement the stricter case-specific criteria in [the verification suite](../validation/criteria.json).
