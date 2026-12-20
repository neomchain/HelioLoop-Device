# Conditional tandem spectral comparisons

The two new external datasets supply 13 traces with 1,529 numeric pairs. The [source manifest](../validation/spectral/README.md), [association and calibration audit](TandemProvenance.md) and [independent calculation](SpectralReview.md) describe the provenance. All five new comparisons use the [unchanged short-circuit limit](../validation/spectral/criteria.json) of 0.55 mA/cm². These tests supplement the [original 13](Experimental.md) and the separate stage-7 reconstruction. They do not modify either set of references.

## Spectral prediction

Compute charge times the sum of collected photon fluxes in the existing AM1.5G bins. Linearly interpolate the response and assign zero outside its observed band for this calculation. No current scale has been estimated. The [results](../validation/spectral/results.json) include a deliberately conservative out-of-band contribution at unity collection. It bounds a missing contribution only conditional on 0 ≤ EQE ≤ 1. It is not a realistic uncertainty estimate. The production operating-point routine interpolates every J–V segment and checks its interior power optimum. All curves bracket short and open circuit.

| Input and target | Calculated Jsc | Observed Jsc | Difference in mA/cm² | Numerical result |
|---|---:|---:|---:|---|
| Zhuang Fig. 4C A–B, ideal series assumption | 19.69915 | 19.89543 | −0.19628 | Within limit |
| Zhuang Fig. 4C C–D, same assumption | 19.69915 | 19.89450 | −0.19535 | Within limit |
| Kaur Fig. 6c top | 20.98655 | 19.95720 | +1.02936 | Miss |
| CISe standalone | 39.96451 | 41.24573 | −1.28122 | Miss |
| CISe filtered | 14.24600 | 13.93996 | +0.30604 | Within limit |

The Zhuang comparison assumes a series stack whose lower collected current limits the short circuit. No confirmed correspondence of Figure 4C and 4D, spectrum, topology or EQE units has been established. The two traversals share one assumed response. They cannot establish a 2T validation. Kaur's filtered EQE is an estimate from transmission times standalone EQE. Its comparison with the measured current is informative but does not constitute an independent measurement of that spectrum. The top uses a certified current trace and a separate optical experiment. Differences in illuminated area, state and calibration remain possible. An independent integration using continuous linear interpolation changes the five integrals by at most 0.00117 mA/cm², insufficient to explain either miss.

## Independent four-terminal operation

From [Kaur et al.](https://doi.org/10.1002/aenm.71860), the four-terminal configurations use the top and a separately operated filtered bottom. The top peak is 15.51184 mW/cm². Adding the interpolated Si and CISe filtered peaks separately gives 22.99384 and 20.59883 mW/cm². These agree with the rounded reported sums for 100 mW/cm². The standalone Si interpolated peak gives 20.30547% versus the published 20.4%. Retain this residual and distinguish interpolated maxima from the discrete samples in the provenance review. An arithmetic sum from measured inputs tests the independent power aggregation only.

## Test of the unchanged injection branch

The [exploratory follow-up](../validation/spectral/superposition_criteria.json) was defined after seeing the Jsc residuals. For a negative delivered-current convention, linear superposition predicts filtered J(V) = standalone J(V) + Jph,standalone − Jph,filtered. Its inputs are the unfiltered electrical branch and two spectra. The measured filtered branch is used only for evaluation. The [result](../validation/spectral/superposition_results.json) misses Jsc by +1.58726 mA/cm², Voc by −33.987 mV and FF by −4.72281 percentage points. The independent power sum differs by −0.14747 percentage point at 100 mW/cm². A pass on power hides failures in three other quantities.

A post hoc necessary-condition test removes spectral quadrature from this question. The Jsc tolerance requires a hypothetical constant offset between 26.75577 and 27.85577 mA/cm². To bring the current to zero within ±15 mV of the measured filtered Voc, the offset must lie in the range of minus the standalone current across that voltage window. Evaluating both ends and all interior knots bounds it between 8.09222 and 20.09775 mA/cm². The intervals are separated by **6.65802 mA/cm²**. Under the declared piecewise-linear model, no change to a single constant photocurrent can reconcile both electrical observations. This does not identify a specific material mechanism. Bias-dependent collection, altered injection or unmatched measurement conditions require separate evidence.

The next discriminating measurement would be synchronized dark and illuminated curves, operating point, area and calibrated photon flux for the same bottom cell with and without the top filter, plus directly measured voltage-dependent collection. Neither new study establishes full predictive accuracy for drift–diffusion, 2T or 4T devices.

## Identifiability after the failed superposition test

The supplementary workbook has a dark and fitted pair in Fig. S9 without a matched CISe bottom-cell identifier. Fig. S10a labels its dark and illuminated pairs by Ag thickness in series A2. Neither label documents a dark trace for the Fig. 6c bottom device. Assigning one of those curves to the CISe cell would introduce an unsupported identification.

Even if both states share a single dark function D(V), the two measured traces constrain the combinations D − L₁ and D − L₂. Their difference identifies L₁ − L₂. Adding any common function g(V) to D, L₁ and L₂ preserves both observations. If spectral measurements fixed both collection terms at zero voltage, functions satisfying g(0) = 0 would remain. Allowing the injection branch itself to vary introduces further ambiguity. The measured curves therefore reject a constant difference but cannot attribute the change uniquely to injection, collection or a different experimental state.
