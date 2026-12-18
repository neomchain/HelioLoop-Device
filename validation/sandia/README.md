# Sandia flash-test operating points

This experiment checks HelioLoop's extraction of **six operating quantities from three measured I–V curves**. The layer compositions, cell interconnections and transport parameters of the anonymized modules are unknown. The experiment establishes no predictive agreement for drift–diffusion, materials or aging.

The three original CSV traces and selected laboratory metadata are from B. Byford, J. Braid, M. Theristis, C. Robinson, W. Snyder, K. Santistevan, N. Jost and B. King (2015), [Photovoltaic Module Current-Voltage and Electroluminescence Image Data (PV-IV-EL)](https://data.openei.org/submissions/8378), Sandia National Laboratories, distributed by the Open Energy Data Initiative, updated July 21, 2026. The [dataset license](https://creativecommons.org/licenses/by/4.0/) is CC BY 4.0. The files were accessed December 17, 2026. CSV data were extracted unmodified from the archive. Fields in [sources.json](sources.json) were selected and renamed. The analysis and result JSON are new. The data providers have not endorsed this analysis.

## Selection and method

We used rows 0–2 in the published database order. These are three forward flash measurements of two crystalline silicon modules. The laboratory specifies nominal 1000 W/m² illumination and 25 °C conditioning using a Spire 4600SLP simulator. The database records actual back temperatures between 25.0 and 25.4 °C. See the [DOE catalog](https://catalog.data.gov/dataset/photovoltaic-module-current-voltage-and-electroluminescence-image-data-pv-iv-el) for the acquisition method.

We declared the absolute limits in [check.py](check.py) before the first extraction. The calculation collapses open-circuit readings to the median voltage of the raw zero-current samples, averages duplicate voltage readings below that point and uses the measured positive delivered currents in that range. It divides by the tabulated module area in cm² and reverses the sign for the solver convention. The standard piecewise-linear `metrics` routine then computes the operating points. Conversion back to module current and power uses the same area. The reference scalar values are used only to calculate discrepancies.

| Quantity | Maximum absolute error | Acceptance bound |
|---|---:|---:|
| Isc | 0.00467 A | 0.025 A |
| Voc | 0.00450 V | 0.060 V |
| Imp | 0.0443 A | 0.120 A |
| Vmp | 0.130 V | 0.500 V |
| Pmp | 0.278 W | 2.000 W |
| Fill factor | 0.1172 percentage points | 0.500 percentage points |

All 18 comparisons passed. All three extracted peak powers are slightly higher than the corresponding laboratory numbers. A peak selected from noisy observations can overestimate the underlying curve. The operating-point extraction details used by the laboratory were unavailable.

## Reproduce

From the repository root, run `python -m validation.sandia.check` or `python -m pytest -q tests/test_sandia.py`. Compare with [results.json](results.json). To independently extract the fixtures, obtain [AnonDB.csv](https://data.openei.org/files/8378/AnonDB.csv) and [IV.zip](https://data.openei.org/files/8378/IV.zip), then run

```python
from validation.sandia.check import prepare
prepare("AnonDB.csv", "IV.zip", "fresh-sandia")
```

Compare the new manifest's SHA-256 values with the archived manifest before treating a later release as the same data.
