"""Predeclared integral, closure and symmetry tests for spectral transport."""

from dataclasses import replace

import numpy as np
import pytest

from helioloop_device import Device, Layer, Project, silicon
from helioloop_device.engine import HC, Q
from helioloop_device.optics import (
    absorption_table,
    blackbody_spectrum,
    filter_spectrum,
    standard_spectrum,
    trace,
)


@pytest.mark.parametrize(
    "name,total", [("AM1.5G", 1000.37), ("AM1.5D", 900.14), ("AM0", 1347.93)]
)
def test_standard_spectra(name, total):
    # ASTM G173-03 integrals over the distributed wavelength range only.
    s = standard_spectrum(name)
    assert len(s) == 2002 and s[0][0] == 280 and s[-1][0] == 4000
    device = Device(replace(silicon(), spectrum=s))
    assert device.incident * 1e4 == pytest.approx(total, abs=0.1)
    budget = trace(device)
    assert np.max(abs(budget.residual)) < 2e-13
    assert device.width @ device.generation == pytest.approx(
        budget.absorptance.sum(axis=0) @ budget.photon_flux, rel=1e-12
    )


def test_multipass_integrated_absorption_and_reverse_symmetry():
    # Nonuniform mesh, arbitrary optical depths and a downstream reflecting mirror.
    a, b = Layer("a", 0.6, 1e16, alpha=2e3), Layer("b", 1.2, -1e16, alpha=3e3)
    p = Project(
        "slab",
        (a, b),
        mesh_grading=1.3,
        front_transmission=0.8,
        front_reflection=0.4,
        rear_reflection=0.9,
        spectrum=((500.0, 1e17),),
    )
    d = Device(p)
    t = np.exp(-0.48)
    factor = 0.8 / (1 - 0.4 * 0.9 * t**2)
    bgt = trace(d)
    assert bgt.transmittance[0] == pytest.approx(factor * t * 0.1, rel=1e-12)
    assert bgt.reflectance[0] == pytest.approx(factor * t**2 * 0.9 * 0.6, rel=1e-12)
    assert d.generation @ d.width == pytest.approx(
        1e17 * factor * (1 - t) * (1 + 0.9 * t), rel=1e-12
    )
    r = Device(
        replace(
            p,
            layers=(b, a),
            front_reflection=0.9,
            rear_reflection=0.4,
            rear_illumination=True,
        )
    )
    np.testing.assert_allclose(r.generation[::-1], d.generation, rtol=1e-12)
    np.testing.assert_allclose(trace(r).absorptance[::-1], bgt.absorptance, rtol=1e-12)


def test_source_filter_edges_power_and_dark():
    wavelengths = np.arange(280, 2501, 1.0)
    spectrum = blackbody_spectrum(5778.0, 0.1, wavelengths)
    wl, flux = np.array(spectrum).T
    assert (HC / wl) @ flux == pytest.approx(0.1, rel=1e-13)
    # Wien displacement in wavelength-domain spectral irradiance.
    assert wl[np.argmax(flux / wl)] == pytest.approx(2.89777e6 / 5778, abs=0.51)
    filtered = filter_spectrum(spectrum, [(400.0, 0.0), (600.0, 1.0)], maximum_nm=550.0)
    assert filtered[220][1] == pytest.approx(spectrum[220][1] / 2)
    assert not any(n for x, n in filtered if x > 550 or x < 400)
    table = absorption_table([HC / Q / 2, HC / Q, HC / Q * 2], 1.0, 1e4)
    np.testing.assert_allclose(np.array(table)[:, 1], [1e4, 0, 0], atol=1e-8)
    d = Device(replace(silicon(), spectrum=()))
    assert d.incident == 0 and not np.any(d.generation)
    assert trace(d).absorptance.shape == (2, 0)


def test_closed_cavity_and_invalid_sources():
    p = replace(
        silicon(), spectrum=((2500.0, 1e15),), front_reflection=1.0, rear_reflection=1.0
    )
    with pytest.raises(ValueError, match="lossless"):
        Device(p)
    with pytest.raises(ValueError):
        Device(replace(p, front_reflection=-1.0))
    with pytest.raises(ValueError):
        filter_spectrum(p.spectrum, transmission=1.1)
    with pytest.raises(ValueError):
        standard_spectrum("unknown")
    with pytest.raises(ValueError):
        blackbody_spectrum(300.0, 1.0, [420.0, 400.0])


def films(pol):
    a = Layer("a", 0.12, 1e16, refractive_index=((550.0, 2.01, 0.1),))
    b = Layer(
        "b", 0.25, -1e16, refractive_index=((410.0, 1.73, 0.025), (810.0, 1.73, 0.025))
    )
    return Project(
        "two films",
        (a, b),
        cells_per_layer=2,
        angle_deg=51.0,
        polarization=pol,
        spectrum=((410.0, 1e17), (550.0, 1e17), (810.0, 1e17)),
    )


# Independent tmm 0.2.0 reference. See OPTICS.md for the reproduction recipe.
@pytest.mark.parametrize(
    "pol,expected",
    [
        (
            "s",
            [
                [
                    0.070549051076075,
                    0.377911340013042,
                    0.133708089443282,
                    0.417831519467601,
                    0.740051812234509,
                ],
                [
                    0.206561383768234,
                    0.229035388858059,
                    0.113741184266521,
                    0.450662043107186,
                    0.631923146792078,
                ],
                [
                    0.531807091355034,
                    0.116549500398898,
                    0.047525274345927,
                    0.304118133900142,
                    0.434660673217970,
                ],
            ],
        ),
        (
            "p",
            [
                [
                    0.005825903808639,
                    0.335833998368046,
                    0.128230685574430,
                    0.530109412248885,
                    0.810164701452280,
                ],
                [
                    0.014520324878471,
                    0.252521084780381,
                    0.110456648204689,
                    0.622501942136460,
                    0.843742501690956,
                ],
                [
                    0.073538834245077,
                    0.173006417413958,
                    0.078402707268184,
                    0.675052041072782,
                    0.846183419955004,
                ],
            ],
        ),
    ],
)
def test_oblique_films_and_depth_vs_tmm(pol, expected):
    p = films(pol)
    assert Project.from_dict(p.to_dict()) == p
    d = Device(p)
    b = trace(d)
    flux = [
        1.0 - r - trace(d, [(w, 1.0)]).generation[1] * d.width[1]
        for (w, _), r in zip(p.spectrum, b.reflectance)
    ]
    actual = np.column_stack([b.reflectance, *b.absorptance, b.transmittance, flux])
    np.testing.assert_allclose(actual, expected, rtol=0.0, atol=2e-11)
    assert np.max(abs(b.residual)) < 2e-13
    assert d.generation @ d.width == pytest.approx(
        np.sum(b.absorptance) * 1e17, rel=1e-12
    )


def test_unpolarized_reverse_and_parasitics():
    u = films("unpolarized")
    s, p = (trace(Device(films(pol))) for pol in ("s", "p"))
    d = Device(u)
    np.testing.assert_allclose(
        d.generation, (s.generation + p.generation) / 2, rtol=1e-12
    )
    reverse = replace(u, layers=u.layers[::-1], rear_illumination=True)
    np.testing.assert_allclose(
        d.generation, Device(reverse).generation[::-1], rtol=1e-12
    )
    a, b = u.layers
    d = Device(replace(u, layers=(replace(a, pair_yield=0.0), replace(b, eg=1.6))))
    result = trace(d)
    assert np.all(d.generation[d.owner == 0] == 0)
    assert result.parasitic[1, -1] == result.absorptance[1, -1] > 0
    np.testing.assert_allclose(
        d.generation @ d.width,
        np.sum(result.absorptance - result.parasitic) * 1e17,
        rtol=1e-12,
    )
    with pytest.raises(ValueError, match="span"):
        trace(d, [(1200.0, 1.0)])
    with pytest.raises(ValueError, match="Fresnel"):
        replace(u, rear_reflection=0.2)


def test_interference_and_opaque_limit():
    # A lossless half-wave film between identical media has unit transmission.
    film = Layer("half-wave", 0.125, 0.0, refractive_index=((500.0, 2.0, 0.0),))
    d = Device(Project("film", (film,), spectrum=((500.0, 1e17),)))
    b = trace(d)
    assert b.transmittance[0] == pytest.approx(1.0, abs=1e-13)
    assert b.reflectance[0] < 1e-26 and np.all(d.generation == 0)
    # A very thick, opaque film approaches a single Fresnel interface.
    film = replace(film, width_um=500.0, refractive_index=((500.0, 2.0, 2.0),))
    b = trace(Device(replace(d.project, layers=(film,))))
    assert b.reflectance[0] == pytest.approx(5.0 / 13, abs=1e-13)
    assert b.transmittance[0] < 1e-30
    assert b.absorptance[0, 0] == pytest.approx(8.0 / 13, abs=1e-13)
