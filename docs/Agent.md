# Research-agent interface

The standalone adapter is available from `helioloop_device`. Existing HelioLoop campaigns can keep using their pinned checkout. A new caller can use the following code after installing the wheel.

```python
import json
import numpy as np
from helioloop_device import simulate, silicon

request = {
    "project": silicon().to_dict(),
    "internal_voltages": np.linspace(-0.05, 0.62, 68).tolist(),
    "illumination_scale": 0.75,
    "light_ramp": [1e-8, 1e-4, 0.1, 0.5],
}
wire = json.dumps(request, allow_nan=False)
response = simulate(**json.loads(wire))
print(json.dumps(response, allow_nan=False))
```

The callable accepts the same four arguments as the parent’s `pvagent.device_simulator.simulate`. The final two default to `1.0` and an empty sequence. A schema-1 project dictionary can come directly from an older project file. For reproducibility, record the installed version, complete input dictionary and terminal data along with each journal entry. New project fields may be unknown to an older parent reader.

## Calling convention

- `internal_voltages` specifies the right-contact electrical bias in V. The adapter preserves the caller's point order.
- Each `light_ramp` entry is a dimensionless illumination multiplier solved at zero internal bias. This is numerical continuation to initialize a steady-state sweep. Use the [transient solver](../TRANSIENT.md) to model elapsed time or ion motion.
- `illumination_scale` sets the multiplier during the sweep. The measurement returns `incident_W_cm2` after scaling. For imported generation profiles without declared incident power, the model reports zero incident power and leaves efficiency unavailable.
- `current_density_A_cm2` is positive into the right contact. The shunt contributes to this current. The returned `terminal_voltage_V` equals internal bias plus current density times area-specific series resistance. With the standard polarity, generating current is negative at positive voltage.
- `max_current_spread_A_cm2` is the maximum over sweep states of the peak-to-peak spatial variation of total current density. Check it alongside mesh convergence.
- `metrics` includes `Jsc_A_cm2`, `Voc_V`, `Vmp_V`, `Jmp_delivered_A_cm2`, `Pmp_W_cm2`, fractional `FF` and `PCE_percent`. A dark, truncated or opposite-polarity sweep can yield a valid curve with `operating_points_unavailable` in place of `metrics`. Propagate numerical or input errors to the journal and keep failed measurements separate from successful curves.

## Compatibility evidence

The [self-contained test](../tests/test_agent.py) exercises serialization, contact loss, dark operation, unbracketed sweeps, invalid inputs and seven metrics from the earlier adapter. It uses the archived silicon project with 0.45 Ω cm² series resistance, 0.0002 S/cm² shunt conductance, 0.75 illumination, four initial light steps and 31 biases. The input omits a solver tolerance, so the two releases use their respective defaults.

The optional [comparison script](../validation/agent_compat.py) runs both adapters on the same serialized request. It accepts a trusted local parent checkout and reads its existing campaign records when requested. It requires no SCAPS executable. Run it from the standalone repository root.

```sh
python -B -m validation.agent_compat /path/to/HelioLoop
python -B -m validation.agent_compat /path/to/HelioLoop --campaign
```

The predeclared bounds are 10⁻⁶ V terminal voltage, 10⁻⁷ A/cm² current density and current spread, 10⁻¹² W/cm² incident power, and 10⁻⁵ relative error on each available metric. The script also checks signature, keys, array shapes and diagnostic text. Against parent revision `b4a7765`, the silicon maximum absolute differences were 5.08 × 10⁻¹² V or less, 1.13 × 10⁻¹¹ A/cm² or less and 1.39 × 10⁻¹⁷ W/cm² or less. All seven metrics passed.

The optional campaign check uses the two `saygili-screening-20261214` records with the parent’s original 141 biases, 90-step light ramp and declared solver tolerances. These projects apply voltage at the left contact. For the parent’s published convention use the negative of the returned terminal voltage and 1000 times the signed current density for delivered mA/cm². The campaign’s own operating point reducer uses a sampled power maximum. Keep its polarity conversion, reducer, checksums and acceptance gates unchanged for replay.

Both campaign replays returned identical terminal arrays from the two adapters in the same Windows Python 3.12 environment. The saved campaign records were also checked separately.

| Record | Series resistance (Ω cm²) | Maximum voltage difference from archive (V) | Maximum current difference from archive (A/cm²) |
|---|---:|---:|---:|
| 0035 | 3.67 | 2.94 × 10⁻⁹ | 8.01 × 10⁻¹⁰ |
| 0053 | 1.56 | 1.25 × 10⁻⁹ | 8.01 × 10⁻¹⁰ |

The maximum current spread in the fresh replays was 1.13 × 10⁻⁹ A/cm². Both preserved the original opposite-polarity diagnostic and the 0.1 W/cm² incident power. This comparison checks numerical and serialization compatibility for the measured inputs. Independent scientific agreement is evaluated [separately](Verification.md). The standalone wheel does not include the parent journal, credentials, literature retrieval or campaign selection logic.
