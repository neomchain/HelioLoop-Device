import json
import numpy as np
import pytest
from helioloop_device import IonicResponse, ionic_admittance, silicon
from helioloop_device.experiment import experiment, templates
from validation.ions.run import run, film, Ion, N, D, LIMITS


def test_two_cell_and_continuum_limits():
    result = run()
    assert not result["failures"], result
    assert set(result["errors"]) == set(LIMITS) - {"scope"}


def test_biased_response_and_workbench():
    response = IonicResponse(film(12), [Ion(0, 1, N, D)], bias=0.02)
    assert abs(response.admittance(0.0)) < 1e-12
    assert response.admittance(100.0).imag > 0
    result = experiment(silicon(), templates()["Ionic impedance"])
    json.dumps(result, allow_nan=False)
    t = result["tables"]["impedance"]
    y = np.asarray(t["G_S_cm2"]) + 1j * np.asarray(t["B_S_cm2"])
    z = np.asarray(t["Z_real_ohm_cm2"]) + 1j * np.asarray(t["Z_imag_ohm_cm2"])
    np.testing.assert_allclose(y * z, 1, rtol=1e-12)
    assert max(t["ion_inventory_error_per_V"]) < 1e-9
    assert max(t["terminal_error_S_cm2"]) < 1e-8
    with pytest.raises(ValueError):
        ionic_admittance(film(6), [Ion(0, 1, N, D)], [0])
    with pytest.raises(ValueError):
        IonicResponse(film(6), [])


def test_light_biased_relaxed_dc_and_frozen_limit():
    # Prospective 10⁻⁶ relative, 10⁻⁹ S/cm² absolute derivative check.
    from helioloop_device.transient import example

    p, args = example()
    center = 0.3

    def solve(v):
        return IonicResponse(p, args["species"], bias=v, light=1.0)

    def current(v):
        z = solve(v)
        return z.device.terminal(z.state)[1]

    h = 0.0001
    differential = (current(center + h) - current(center - h)) / (2 * h)
    problem = solve(center)
    assert problem.admittance(0.0) == pytest.approx(differential, rel=1e-6, abs=1e-9)
    # At high frequency the fixed charge remains, while mobile perturbations vanish.
    assert problem.admittance(1.0e7) == pytest.approx(
        problem.ac.admittance(1.0e7), rel=1e-6
    )
