import json
import numpy as np
import pytest
from helioloop_device import impedance_data, relaxation_spectrum, silicon
from helioloop_device.experiment import experiment, templates
from validation.audit import HERE

LIMITS = json.loads((HERE / "spectroscopy" / "criteria.json").read_text())


def test_two_independent_series_rc_branches():
    f = np.logspace(-2, 7, 100)
    s = 2j * np.pi * f
    # Sum the currents of four independent physical circuit elements.
    area = 0.37
    y = (
        1 / 2000
        + s * 2e-9
        + 1 / (1.0e4 + 1 / (s * 3.0e-8))
        + 1 / (5.0e3 + 1 / (s * 4.0e-6))
    )
    z = 1 / (y * area)
    for sign, convention in [(1, "exp(+jwt)"), (-1, "exp(-jwt)")]:
        sample = dict(
            frequencies=f,
            real_ohm=z.real,
            imag_ohm=sign * z.imag,
            area_cm2=area,
            convention=convention,
        )
        data = impedance_data(**sample)
        actual = data["G_S_cm2"] + 1j * data["B_S_cm2"]
        assert max(abs(1 - actual / y)) < LIMITS["complex_conversion_relative"]
        fit = experiment(
            silicon(),
            dict(
                kind="relaxation",
                measurement=sample,
                times_s=[0.0003, 0.02],
                sigma_S_cm2=1.0e-9,
            ),
        )
        stats = fit["summary"]
        assert stats["full_rank"]
        assert (
            abs(stats["G_dc_S_cm2"] * 2000 - 1)
            < LIMITS["resistor_conductance_relative"]
        )
        assert (
            abs(stats["C_infinity_F_cm2"] / 2.0e-9 - 1) < LIMITS["capacitance_relative"]
        )
        branches = fit["tables"]["relaxation"]
        assert (
            max(abs(np.array(branches["delta_C_F_cm2"]) / [3.0e-8, 4.0e-6] - 1))
            < LIMITS["capacitance_relative"]
        )
        assert min(branches["linear_delta_C_std_F_cm2"]) > 0


def test_rank_loss_narrow_band_and_signed_conductance():
    for times in ([0.01, 0.01], [1.0e-12, 1.0e-8]):
        stats, _ = relaxation_spectrum(
            [1.0, 2.0, 3.0, 4.0], [0.1] * 4, [0.0] * 4, times
        )
        if times[0] == times[1]:
            assert not stats["full_rank"] and stats["normalized_condition"] is None
        else:
            assert (
                not stats["full_rank"]
                or stats["normalized_condition"]
                > LIMITS["low_bandwidth_condition_minimum"]
            )
    assert impedance_data([1.0], [-1.0], [0.0], 1.0)["G_S_cm2"][0] == -1
    with pytest.raises(ValueError):
        impedance_data([1.0], [0.0], [0.0], 1.0)
    for f in [1.0e-310, 1.0e308]:
        with pytest.raises(ValueError):
            impedance_data([f], [0.0], [-1.0], 1.0)
    json.dumps(
        experiment(silicon(), templates()["Admittance spectrum"]), allow_nan=False
    )
