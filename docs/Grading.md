# Graded materials and spectral edges

The following examples use illustrative coefficients. They exercise spatial and spectral laws over one layer. Material-specific parameters require independent measurements.

## Diffusion profiles and binary alloys

```python
from helioloop_device import Layer, Profile

donors = Profile("donors", ((0, 0), (1, 1e17)), "erfc", center=0.35, sigma=0.1)
gap = Profile(
    "eg", ((0, 1.1), (1, 1.7)), "alloy", bowing=0.2,
    composition=((0, 0), (0.5, 1), (1, 0.25)),
)
layer = Layer("graded", width_um=2.0, doping=0.0, profiles=(donors, gap))
```

Let x span normalized layer depth from 0 to 1. For the error-function laws, center and sigma are in these same units. The two supplied values A and B are asymptotic levels. The layer ends can fall short of them. In particular, the center value is (A+B)/2.

* `erf` interpolates from A toward B with weight Φ((x−center)/sigma) on B, where Φ is the standard normal cumulative distribution.
* `erfc` puts the complementary weight on B. Both tails are evaluated directly to preserve small concentrations.

For `alloy`, the two properties describe pure end members. The mole fraction y is piecewise linear through the supplied depth and composition pairs. If omitted, y=x. The property is (1−y)A+yB−b y(1−y). The bowing parameter b uses the same units as the property, such as eV for the band gap. Validation checks interior extrema over the full binary composition range. Each property has its own profile. Reuse the same composition table for linked properties. The mesh samples each law at cell centers and external contacts. Check mesh convergence for steep gradients.

## Summing independent optical transitions

```python
from helioloop_device import Layer
from helioloop_device.optics import transition_table

edges = [
    {"gap_eV": 1.3, "coefficient_cm": 8e3, "exponent": 0.5, "urbach_eV": 0.025},
    {"gap_eV": 2.2, "coefficient_cm": 3e4, "exponent": 2.0},
]
table = transition_table(range(300, 1301), edges)
film = Layer("film", width_um=0.7, doping=0.0, eg=1.3, absorption_table=table)
```

Each term starts with α=A max(E/Eg−1,0)ᵖ in cm⁻¹ for photon energy E in eV. A positive Urbach energy Eu matches the logarithmic slope p/(E−Eg) to 1/Eu. This fixes the joining energy Ej=Eg+p Eu without a free amplitude. Below Ej the term is α(Ej) exp((E−Ej)/Eu), preserving value and first derivative. Zero Eu retains the original sharp edge.

The generator sums coefficients at each supplied wavelength. The project stores the resulting table. Save the generating parameters alongside it for reproducibility. The incoherent optical solver interpolates that table in wavelength and uses zero absorption outside its support. Sample densely near every edge. Its layer-wide `pair_yield` applies to **all** tabulated absorption, including subgap tails. A tail alone cannot distinguish parasitic loss from carrier generation or resolve defect-specific optical excitation.

## Evidence and limits

[The analytical checks](../tests/test_grading03.py) compare the profiles with numerical Gaussian integrals, an explicit quadratic alloy example and its integrated donor sheet density. Spectral checks cover the Urbach slope, value and both derivatives at the join, Beer–Lambert transmission and photon balance. Run `python -m pytest -q tests/test_grading03.py`. These checks establish the formulas in the examples. Independent SCAPS deck comparisons, microscopic transition rates and calibrated material data remain open.
