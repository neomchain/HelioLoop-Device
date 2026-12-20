# Data attribution and extraction

The 1,529 coordinate pairs in [curves.csv](curves.csv) retain the numeric workbook values, source row index, scan order and unit scale. They are adapted from the following datasets under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Their authors do not endorse these tests.

* Kulwinder Kaur, [Experimental Dataset for Tandem solar cells based on Si and stable Cu(In,Ga)S2 with efficiency beyond the bottom cell](https://doi.org/10.5281/zenodo.24201181), main workbook figures 6b and 6c and supplement S16a.
* Zhuang, Xinmeng · Zhongyang, Zhang · Chen, Yihua, [Bridging soft and rigid lattices for durable, lightweight perovskite-silicon tandem solar cells](https://doi.org/10.5281/zenodo.24419766), Figure 4 workbook C and D. [Deposited name strings](sources.json) are authoritative.

Each trace is identified in [the range list](extract.py) by workbook index, sheet, two columns, inclusive start and end rows and label. J–V axes are V and mA/cm². Wavelengths are in nm. The response columns are interpreted as percent, subject to the [provenance limitations](../../docs/TandemProvenance.md). Labels starting with eqe denote the assumed quantity, including the estimated CISe product. Two top traces are repeated by the source. Headers, notes, empty cells and dashes outside the ranges are omitted. No formula is executed. Files are read by digest. See [sources.json](sources.json) for original names, download links, authors, licenses and SHA-256.

The verifier accepts original files in manifest order. Offline replay requires only the committed CSV and the package's existing ASTM spectrum.

```text
python -m validation.spectral.extract <main.xlsx> <supplement.xlsx> <Fig.4.xlsx>
python -m validation.spectral.check
python -m validation.spectral.superposition
python -m pytest -q tests/test_spectral.py tests/test_spectral_review.py
```

Both scientific commands retain a nonzero exit on incomplete agreement. The [analysis](../../docs/Spectral.md) defines the difference between these tests and an independent full-device prediction.
