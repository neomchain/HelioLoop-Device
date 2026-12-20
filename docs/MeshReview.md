# Independent finite-precision review of the silicon mesh experiment

## Protocol

The [investigators' plan](../validation/doped/mesh_criteria.json) covers 16 cases at 100 kHz. The earlier [paired measurements](IlluminatedReview.md) established a candidate current statistic. Before looking at the new results, specify these independent tests.

* Reconstruct the full factorial design from the printed metadata. Require the expected incident generation and orientation. Inspect physical coordinates, endpoint spacings, repeated interface rows and counts in each profile.
* Use decimal arithmetic for complex products involving each printed total current, arithmetic node mean and signed impedance. Compare independent relative errors with the recorded results to 10⁻¹² absolute. A pair of admittances is compared using the impedance difference divided by the larger impedance magnitude. Verify this invariant independently of the complex reciprocal calculation.
* Use half a last place for seven significant current digits and nine significant DC and impedance digits. Retain the original 10⁻⁶ individual or mean current and DC reversal limits and 10⁻⁴ AC pair limit. For each test report whether the entire rounding envelope passes, the entire envelope fails or it straddles the limit.
* Compare both DC terminal totals across a bias-selector change with a sign reversal. Check the carrier terms separately. Report whether an apparent discrepancy can be explained by printed precision even when smaller than the acceptance limit.
* Test for a common spatial total current using exact decimal rectangles. Disjoint components of at least one pair rule out constancy at printed precision. Also check the sums of the carrier and displacement currents against each printed total. These two checks probe different claims.

## Observations

The [archived results](../validation/doped/mesh_results.json) and [decimal tests](../tests/test_mesh_review.py) cover 3,684 rows. The independent reviewer supplied the test implementation and protocol before the review session ended at a usage limit. The integrating author ran that implementation, added assertions on the interval endpoints, repeated the analysis and wrote these findings. The reviewer subsequently reran all four tests and independently confirmed the decisions, including two nonzero adaptive n-left selector effects within tolerance and a largest mean upper bound of 5.63 × 10⁻⁷.

| Change | Pairs | Range of relative changes in signed Y | Decision at 10⁻⁴ |
|---|---:|---:|---|
| Select fixed instead of adaptive mesh | 8 | 0.00024119 to 0.00186576 | All miss |
| Reverse the device and optical generation | 8 | 1.00018 to 1.01083 | All miss |
| Exchange the bias reference at zero DC bias | 8 | 0 to 0.00001912 | All pass |
| Reduce photon flux eightfold | 8 | 0.06275 to 0.87502 | Deliberate perturbation |

Each decision holds over the entire rounding interval. The selector reverses the reported DC electron, hole and total signs within the 10⁻⁶ reversal bound. This comparison does not require exact bitwise identity. The AC response changes by less than the relative limit when switching selector. Exchanging the physical stack affects Y by orders of magnitude more than either a grid or selector change. Neither intervention alone explains the orientation discrepancy.

For every profile the node mean still predicts signed Y to within 10⁻⁶ including rounding. All eight n-left profiles fail the individual-point test beyond rounding. All eight reflected profiles pass. The component sums are compatible with the reported totals. The adaptive meshes have 260 or 261 nodes and the fixed meshes have 200. The end spacings remained 0.000100 µm at both contacts. Thus this experiment cannot separate a half-cell correction from another model that also scales with local generation at this spacing. Changing both grid and field solution also fails to isolate the effect of weighting alone.

## Reproduction

The [native archive](../validation/doped/mesh_native.json) and [profiles](../validation/doped/mesh_profiles.npz) use the same columns as the [paired experiment](ContactAudit.md). Labels consist of m and four binary flags in the order fixed grid, physical reflection, reversed bias selector and one-eighth flux. The optional Windows script makes a temporary copy, exports only numerical columns, and runs four Reverse Engineering Anything artifact comparisons with one factor changed in each. No executable or template is distributed. Run each command separately, with a fresh output directory for the optional capture. The analysis exits 1 on the retained scientific discrepancies.

```text
python -m validation.doped.mesh_probe --exe <local-exe> --template <local-def> --rea <local-rea.mjs> --output <new-folder>/mesh_native.json
python -m validation.doped.mesh
python -m pytest -q -s tests/test_mesh_review.py
```

The remaining external requirement is a calibrated electrode and current-location reference. Further work can test a physically documented electrode response without changing the six controls.
