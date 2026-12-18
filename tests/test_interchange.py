from dataclasses import replace

import numpy as np
import pytest

from helioloop_device import Device, silicon
from helioloop_device.interchange import read_abs, read_grd, read_spe


def test_optical_tables_with_integrated_bins(tmp_path):
    spectrum, absorption = tmp_path / "laser.spe", tmp_path / "film.abs"
    spectrum.write_text("> wavelength (nm) P(W/m2)\n450 200\n700 800\n")
    absorption.write_bytes(b"/lambda nm alpha[m^-1]\n400 1e6\n800 1e6\n\x1a")
    table = read_abs(absorption)
    assert table == ((400, 1e4), (800, 1e4))
    p = silicon()
    d = Device(
        replace(
            p,
            spectrum=read_spe(spectrum),
            layers=tuple(replace(layer, absorption_table=table) for layer in p.layers),
        )
    )
    assert d.incident == pytest.approx(0.1, rel=1e-12)
    assert d.generation @ d.width == pytest.approx(
        sum(y for _, y in d.project.spectrum) * (1 - np.exp(-4.4)), rel=1e-12
    )


@pytest.mark.parametrize(
    "text",
    [
        "100 1\n100 2",
        "1 1\n2 nan",
        "1 0 2",
        "x y\n",
        "1 0\nbad",
        "0 1\n1 1",
        "1 -1\n2 3",
    ],
)
def test_optical_tables_reject_ambiguous_data(tmp_path, text):
    path = tmp_path / "bad"
    path.write_text(text)
    for reader in (read_spe, read_abs):
        with pytest.raises(ValueError):
            reader(path)


def test_grading_units_interpolation_and_composition(tmp_path):
    layer, composition = tmp_path / "p.grd", tmp_path / "fraction.grd"
    layer.write_text("Thickness: relative\nInterpolation: logarithmic\n0 1e20\n1 1e24")
    profile = read_grd(layer, "donors", 5)
    assert profile.at(0.5) == pytest.approx(1e16)
    layer.write_text("y (composition) Eg(y)\n0 1.1\n0.4 1.2\n1 2")
    with pytest.raises(ValueError, match="composition"):
        read_grd(layer, "eg", 1)
    composition.write_text("position: absolute\n-1 0\n0 0\n2 1\n4 0\n5 0")
    gap = read_grd(layer, "eg", 4, composition=composition)
    np.testing.assert_allclose(gap.at([0, 0.2, 0.5, 0.8, 1]), [1.1, 1.2, 2.0, 1.2, 1.1])
    layer.write_text("0 1.1\n1 1.2")
    with pytest.raises(ValueError, match="cover"):
        read_grd(layer, "eg", 3)
    layer.write_text("range: shared\n0 1\n1 2")
    with pytest.raises(ValueError, match="one layer"):
        read_grd(layer, "eg", 1)
    layer.write_text("x/d Nt (1/m3)\n0 1e20\n1 1e24")
    with pytest.raises(ValueError, match="dimensionless"):
        read_grd(layer, "trap_scale", 1)
