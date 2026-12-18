# Dark terminal checks against SCAPS 3.3.12

**The native AC discrepancy persists in a uniform film without a junction.**
At zero bias and 1 kHz, the intrinsic film's native conductance is half its
own DC slope at all three contact speeds. The physical HelioLoop response
agrees with the continuum solution. Native DC also misses the prespecified
limit by a small margin. These results leave native AC parity open.

The [Ghent SCAPS manual](https://scaps.elis.ugent.be/SCAPS%20manual%20most%20recent.pdf#page=68)
defines parallel admittance in §5.1.3. Section 5.4 (printed p. 60, PDF p. 68
in the June 2025 edition) warns that an imbalance between real and imaginary
current can produce spurious negative or increasing capacitance. It recommends
placing p on the left and n on the right because reversing the order can
degrade current uniformity. These cautions motivate the mirror checks. They
do not explain the size of the uniform-film error.

## Experiment

The [probe](../validation/acprobe/probe.py) used the external scripting
interface with a temporary installation copy. The [archive](../validation/acprobe/native.json)
contains executable, template, script and definition hashes, 16 dark sweeps
at 300 K and 0 V, spatial endpoints at 1 MHz and six small DC sweeps.
Each frequency sweep has seven samples from 1 kHz to 1 MHz. Compute signed
admittance as `Y = 1/(Zre + i Zim)` in S/cm². In all 30 samples with negative
Re(Y), the exported G is 10⁻¹² S/cm². All 30 belong to n-left junctions.
The exported C agrees with Im(Y)/ω within printed precision. The two
spatial terminal currents divided by 25.9 mV agree with Y at 1 MHz within
10⁻⁶ relative on all six films.

Reverse Engineering Anything compared the five printed numerical C–f columns
after formatting each as a TSV. Direct comparison of the archived rows
confirms all four statuses. Changing only the positive voltage contact on
the fast intrinsic film gives identical data. Exchanging p and n in a doped
film, fixing both metal work functions on the silicon junction, and mirroring
the flat-band junction each change the data. The evidence IDs in the archive
identify these artifact comparisons. Physical interpretation requires
separate checks.

## Independent intrinsic solution

The film is 1 µm thick with relative permittivity 11.7, gap 0.8 eV,
equal densities of states 10¹⁸ cm⁻³ and equal mobilities 100 cm²/(V s).
Both work functions are 4.45 eV, at midgap. All four contact exchange speeds
equal S. The thermal voltage is 0.0259 V, following the
[temperature controls](Controls.md). Take L in cm, ε in F/cm and
`D = μ VT`. The physical DC conductance includes both contact resistances.

```text
ni = Nc exp(−Eg / (2 VT))        σ = 2 q μ ni
r  = SL / D                     Gdc = σ / (L + 2D/S)
α  = iω ε / σ                   k² = (1 + α) σ L² / (ε D)
h  = (1 + α) / [2 + (1 + α) r + α k coth(k/2)]
Y  = (σ/L) (1 + α − 2h)
```

The [offline tests](../tests/test_native_ac.py) check this formula by
propagating a linear system with a matrix exponential. With derivatives
in x/L, let u be the potential perturbation in thermal units, g = u′,
w = δln(n) − δln(p), and F the sum of the two conduction currents in units
of q D ni/L. Pair recombination cancels from the charge balance. Equal
mobilities and exchange speeds decouple it from the pair-density mode.

```text
b = q ni L² / (ε VT)            s = iω L² / D
w′ = 2g + F                     g′ = b w
F′ = s w                        u′ = g
u(0) = 0                        u(1) = 1
F(0) = r w(0)                   F(1) = −r w(1)
Y = (q μ ni/L) [(s/b) g − F]
```

The diagnostic changes only the last exchange condition to
`F(1) = −r w(1) + r`, equivalent to multiplying h by `1 + r/4`.
This holds the right hole reservoir fixed during the electrical drive.
It gives exactly half the DC conductance. Both expressions agree with the
independent propagation within 10⁻¹² relative at DC and the seven AC points.
Only the equipotential contact law describes the intended two-terminal device.

## Results against the [prespecified limits](../validation/acprobe/criteria.json)

DC slopes use centered differences over ±0.1 and ±0.2 mV. The table lists
the narrower slope and the worst relative DC error over both steps.
The final column is the maximum of |Ynative/Yphysical − 1| over the sweep.
Conductances are in S/cm².

| S (cm/s) | Physical DC | Native DC | Native 1 kHz G | DC error | AC error |
|---:|---:|---:|---:|---:|---:|
| 10⁴ | 0.01017422 | 0.01017309 | 0.00508655 | 1.144 × 10⁻⁴ | 0.500045 |
| 10⁵ | 0.04142075 | 0.04141566 | 0.02070809 | 1.227 × 10⁻⁴ | 0.500055 |
| 10⁷ | 0.06255267 | 0.06254576 | 0.03127289 | 1.104 × 10⁻⁴ | 0.500055 |

- All four intrinsic runs, including the reversed voltage reference, fail
  the native DC and complex limits of 10⁻⁴ and the low-frequency versus DC
  limit of 5 × 10⁻⁴. Scaling q by the narrower slope ratio gives about
  1.602 × 10⁻¹⁹ C. This is consistent with rounding but cannot establish
  internal constants. No coefficient was adjusted.
- Across the 20, 40, 80 and 160 cell refinements, the worst final
  HelioLoop error is 5.31 × 10⁻⁸. The worst 80 versus 160 cell change
  is 1.60 × 10⁻⁷. Both pass their respective 10⁻⁴ limits.
- The omitted-drive diagnostic differs from the native Y by at most
  1.11 × 10⁻⁴ relative to the diagnostic, below its separate 0.005 limit.
  Agreement supports a contact-drive hypothesis. It cannot identify the
  external program's implementation or count toward physical acceptance.
- With flat-band contacts and doping ±10¹⁵ cm⁻³, both native DC slopes
  coincide under carrier exchange. The narrower slope is 159.374449 S/cm².
  At 1 kHz, Re(Y) is 159.374448 for n and 6.13645 × 10⁻⁶ S/cm² for p.
  The maximum complex exchange error |Yp/Yn − 1| is 0.99999996 for the
  native runs and 1.34 × 10⁻¹³ for HelioLoop against a 10⁻⁴ limit.

### Contact controls on the dark silicon junction

The five junction pairs are exploratory. Fixed metal work functions use
majority-density Boltzmann estimates (4.19594 eV at n and 4.99007 eV at p).
The barrier trial lowers the p-side value by 0.1 eV. At 100 kHz the
five p-left mirrors all give 31.9349 nF/cm². The n-left values range from
−1.41 × 10⁻⁹ to 2.61 × 10⁻⁷ nF/cm². Explicit contact energies therefore
do not remove the orientation effect. At 1 MHz the flat n-left file gives
real endpoint currents of −1.368 × 10⁻⁴ and −5.730 × 10⁻⁵ mA/cm².
The mirrored pair both read 5.082 × 10⁻⁴ mA/cm². Cancellation and unequal
endpoints limit conclusions from tiny junction signals. The single-layer
checks isolate the conductance discrepancy without relying on these signals.

## Reproduction

From the repository root with test dependencies installed, these commands
use only the archived data.

```sh
python -m pytest -q tests/test_native_ac.py
python -m validation.acprobe.slab
python -m validation.acprobe.slab --strict
```

The tests verify the recorded successes and failures. The default analysis
requires physical solver checks to pass. Strict mode also requires native
agreement and exits unsuccessfully for this archive. The diagnostic never
affects either exit code. The [saved report](../validation/acprobe/measurements.json)
includes every threshold and refinement. The [separate flux study](Flux.md)
checks the junction equations using shared DC states.

To collect new data from an authorized Windows installation, use the same
template and executable as the archive. Omit `--rea` to skip artifact comparisons.

```text
python -m validation.acprobe.probe --exe "path/to/scaps3312.exe" --template "path/to/Silicon Bottom subcell.def" --rea "path/to/scripts/rea.mjs" --output fresh-native.json
```
