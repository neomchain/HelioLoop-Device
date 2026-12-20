# Development installation and recovery

Use [the main branch](https://github.com/neomchain/HelioLoop-Device) for 0.5.0.dev0. Use [v0.4.0](https://github.com/neomchain/HelioLoop-Device/releases/tag/v0.4.0) for the last published standalone apps and wheel. These identify different snapshots. The repository was public at the 20 December 2026 handover check. Confirm visibility and distribution rights before pushing.

## Clean source installation

Use an authenticated Git client. On Windows with Python 3.12 and Tcl/Tk installed, in PowerShell run

```powershell
git clone https://github.com/neomchain/HelioLoop-Device.git
Set-Location HelioLoop-Device
py -3.12 -m venv .venv
$env:Path = "$PWD\.venv\Scripts;$env:Path"
$env:OPENBLAS_NUM_THREADS = "1"
$env:OMP_NUM_THREADS = "1"
$env:PYTHONUTF8 = "1"
```

On Linux x64 or Apple Silicon use native Python with Tk, a graphical display and venv support. For headless Linux desktop checks install Xvfb and xauth. Match the Tk package to the interpreter.

```sh
git clone https://github.com/neomchain/HelioLoop-Device.git
cd HelioLoop-Device
python3.12 -m venv .venv
. .venv/bin/activate
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 PYTHONUTF8=1
```

For both shells from the repository root run

```sh
python -m pip install -e ".[desktop,test]" build pyinstaller
python -m pip check
python -c "import sys,platform,tkinter,helioloop_device as hd,importlib.metadata as m; print(sys.executable,platform.machine(),hd.__file__,m.version('helioloop-device'))"
python -m validation.checklist
python -m pytest -q tests/test_scope.py tests/test_selective.py tests/test_selective_review.py
helioloop-sim example demo.json
helioloop-sim run demo.json demo-run --points 21
helioloop-sim templates demo-protocols
helioloop-sim measure demo.json demo-protocols/competing-optical-defects.json demo-optical
helioloop-sim measure demo.json demo-protocols/measured-tandem-map.json demo-map
helioloop-device
```

Use fresh output names. The Python minimum is 3.10. Tested versions are in [the native records](checkpoints/README.md). Distribution metadata may be stale when importing from an earlier editable install. A clean environment resolves this. Core installation uses `python -m pip install .` with NumPy and SciPy. Only the desktop needs Tk and Matplotlib. No external simulator, private credential or network access is needed for normal local simulations once installed.

## Verification and packaging

```sh
python -m pytest -q -rx --junitxml=results.xml
python -m validation.audit --statistics legacy-25.9mV --output audit.local.json
python -m build
python -m PyInstaller --noconfirm --windowed --onedir --hidden-import PIL._tkinter_finder --collect-data helioloop_device --name HelioLoop-Device launch.py
```

Use a clean checkout for building. Build once per native architecture. Check the wheel in a fresh venv from outside the source tree with `python -I`. Follow [the native workflow](../.github/workflows/native.yml) for platform packaging, extraction and GUI smoke tests. Apple Silicon requires an arm64 interpreter and dependencies. The published bundles are unsigned and the macOS build is not notarized. There is no verified Intel macOS distribution. Review [strict checks and remaining work](Checkpoint.md) separately.

Do not check in local venvs, credentials, restricted data, proprietary simulator files, build trees or caches. Use Git credential management or the authenticated GitHub CLI. Validate the current worktree before writing generated files. The original Windows workstation uses an rtk shell prefix. It is not a package dependency.
