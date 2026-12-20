# What the two new tandem datasets can establish

Only the Kaur publication explicitly identifies the deposited measurements and the four-terminal wiring. The Zhuang workbook supports two voltage sweeps and two wavelength-dependent series. A device identifier linking those measurements and a test protocol for them remain missing.

## Source records and reuse

The dates below are publication dates. They do not timestamp individual scans. The MD5 values are Zenodo's file identifiers, checked against the retrieved workbook bytes.

| Deposited data and attribution | Workbook | MD5 |
|---|---|---|
| Kulwinder Kaur, 26 November 2026, [experimental tandem data](https://zenodo.org/records/24201181) | [Main manuscript Figures data.xlsx](https://zenodo.org/records/24201181/files/Main%20manuscript%20Figures%20data.xlsx) | `96bce88aac2b1ab6137960f53e712002` |
| Same deposit | [Figures Data Supplementary Material.xlsx](https://zenodo.org/records/24201181/files/Figures%20Data%20Supplementary%20Material.xlsx) | `bac79e481869ef319a797d9714fcfe52` |
| Zhuang, Xinmeng · Zhongyang, Zhang · Chen, Yihua, 21 November 2026, [lightweight perovskite–silicon tandem data](https://zenodo.org/records/24419766) | [Fig.4.xlsx](https://zenodo.org/records/24419766/files/Fig.4.xlsx) | `708e00a75fcbd37b20960435f9fd345f` |

The [Kaur metadata](https://api.datacite.org/dois/10.5281/zenodo.24201181) and [Zhuang metadata](https://api.datacite.org/dois/10.5281/zenodo.24419766) both specify [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). The license allows redistribution and adaptation with attribution, a license link and disclosure of changes. Keep the attribution and license with extracted data, retain supplied notices and avoid implying endorsement. The datasets retain their own license. Here numeric columns were selected, signs and voltage units compared, and power and spectral products computed. The checks below are reviewer calculations unless explicitly attributed to the publication.

## Kaur and colleagues, 4T

The data availability statement in [Kaur et al., Advanced Energy Materials, e71860](https://advanced.onlinelibrary.wiley.com/doi/10.1002/aenm.71860) explicitly identifies [the versioned dataset](https://doi.org/10.5281/zenodo.24201181). Section 2.4 and Figure 6 describe a semitransparent Ag-alloyed sulfide chalcopyrite top cell filtering light for either a silicon heterojunction or a CuInSe₂ (CISe) bottom cell. The two electrical maxima are independent. The reported tandem values sum the top and filtered bottom efficiencies.

[Sections 2.3, 4.1 and 4.2.7](https://doi.org/10.1002/aenm.71860) distinguish the Fraunhofer ISE CalLab top-cell result of 15.52% at 0.49 cm² designated area from the 16.1% active-area estimate. Laboratory J–V characterization used a class AAA simulator, certified silicon reference RQN3154, 100 mW/cm², room temperature and 50 mV/s forward bias scans. The bottom cells were tested with the top filter in place. The reported Si and CISe device areas were 2.28 and approximately 0.45 cm² respectively. The separate ten-month storage comparison is in Figure 5b.

These statements do not supply a simultaneous four-terminal aperture measurement, a common scan timestamp, a particular aging state for Figure 6, the simulator's spectral irradiance trace or a mismatch correction for each filtered device. No tandem certificate was identified. The cited characterization conditions should not be assigned automatically to the independent top-cell certification.

### Trace association and numerical checks

In the [main workbook](https://zenodo.org/records/24201181/files/Main%20manuscript%20Figures%20data.xlsx), sheet `Fig. 6 b` covers Si and `Fig. 6 c` covers CISe. C–D contain the filtered bottom trace, E–F the top and G–H the standalone bottom. The top traces reuse all 145 current densities from certified `Fig. 4 c` column F with the sign reversed. Voltages agree with column C converted from mV to V to within 5 µV. Count the top once per assembly. These two pairings share a top measurement. They are not independent replications of the full device.

For each bottom trace there are 140 complete numeric pairs. Ignore tail annotations with missing current marked `--`. The table compares the magnitudes at zero volts and the largest sampled −VJ with [the paper's §2.4](https://doi.org/10.1002/aenm.71860). At the stated incident power, the numerical value in mW/cm² equals the percentage efficiency. No interpolation or fitted curve enters the sampled checks.

| Bottom trace | J at zero, sheet / article (mA/cm²) | Sampled peak (mW/cm²) | Article efficiency (%) |
|---|---:|---:|---:|
| Si standalone | 42.14990 / 42.1 | 20.304361 | 20.4 |
| Si filtered | 15.83644 / 15.8 | 7.481994 | 7.5 |
| CISe standalone | 41.24573 / 41.2 | 15.135334 | 15.1 |
| CISe filtered | 13.93996 / 13.9 | 5.086696 | 5.1 |

The sampled top peak is 15.511844 mW/cm². Adding the filtered peaks yields 22.993838 and 20.598539 mW/cm² respectively, consistent with the reported 23.0% and 20.6% to one decimal. The standalone Si sampled peak rounds to 20.3%, leaving a 0.095639 percentage-point difference from the reported 20.4%. The peak estimator and any higher-resolution trace used by the authors remain undetermined. Preserve both numbers. This check reproduces aggregation of measured curves without testing a first-principles optical or transport prediction.

### Optical dependence

[Section 2.4](https://doi.org/10.1002/aenm.71860) reports no Si EQE measurement. For CISe it describes an unfiltered measurement and an estimated filtered spectrum. The [supplementary workbook](https://zenodo.org/records/24201181/files/Figures%20Data%20Supplementary%20Material.xlsx) supports this distinction numerically. At each common wavelength between 300 and 1400 nm, multiply `Fig. S16 a` column F by the matching `Fig. S16 b` column C divided by 100. Match wavelengths explicitly, since the transmittance table descends in 5 nm increments. The product differs from `Fig. S16 a` column H by at most 0.000007984 percentage points across all 111 rows. This checks a tabulated product. Treating it as a second independent filtered EQE experiment would count the same information twice. A comparison with the measured filtered J–V current also needs justified spectral and area conventions.

## Zhuang and colleagues, unresolved topology

The [public record](https://doi.org/10.5281/zenodo.24419766) identifies perovskite and silicon tandem cells. Its [DataCite entry](https://api.datacite.org/dois/10.5281/zenodo.24419766) lists only a version relationship, with no linked article or measurement description. An exact-title and DOI search did not identify a matching paper with a verifiable link to these traces. A [separate restricted deposit](https://zenodo.org/records/24397629) is not a basis for transferring measurement details.

* In [Fig.4.xlsx](https://zenodo.org/records/24419766/files/Fig.4.xlsx), `Fig.4C` A–B contain 110 descending J–V pairs and C–D contain 110 ascending pairs. The current density is positive near zero volts. At zero volts the traces give 19.89543 and 19.89450 mA/cm². Sampled maxima of VJ are 30.342097 and 30.353831 mW/cm². These are power densities. A certified incident irradiance for these scans was not established.
* F–G provide 303 time and current pairs over 0–302 s with current in amperes. No bias, aperture or explicit synchronization with either sweep is given there. Separate normalized tracking, thermal cycles and aging sheets cannot establish a common device state for the sweeps.
* `Fig.4D` supplies 88 wavelengths from 330 through 1200 nm at 10 nm intervals. Its other headings identify Si and PVSK without specifying the observable or its units. Using these values as percent EQE, matching the spectra to the J–V device and assuming a series connection are three distinct hypotheses.
* [S52-v2.xlsx](https://zenodo.org/records/24419766/files/S52-v2.xlsx) lists both AM0 and AM1.5G spectra. Their presence cannot select a calibration for Figure 4. [S51-v2.xlsx](https://zenodo.org/records/24419766/files/S51-v2.xlsx) labels forward and reverse scans, but neither 101-point trace shares even one exact voltage–current pair with either Figure 4 sweep.

A caption or laboratory record linking sheet, device, terminals, measurement sequence, illumination spectrum, calibrated power, area, temperature and bias-light conditions would be needed for a direct physical comparison. Retain the data as a conditional consistency test. The source does not establish verified two-terminal efficiency or independent agreement between EQE and J–V.
