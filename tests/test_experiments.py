"""Check that user paths and queue results reproduce the numerical API."""

import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np
import pytest
from helioloop_device import Project, MATERIALS, silicon
from helioloop_device.cli import main
from helioloop_device.experiment import experiment, templates, export_experiment


def test_protocol_cli_and_recording(tmp_path, monkeypatch, capsys):
    def run(*args):
        monkeypatch.setattr(sys, "argv", ["helioloop-sim", *map(str, args)])
        main()
        return capsys.readouterr().out

    project = tmp_path / "silicon.json"
    run("example", project)
    folder = tmp_path / "protocols"
    run("templates", folder)
    assert Project.load(folder / "cell-1.json").spectrum
    assert Project.load(folder / "ion-device.json").layers
    request = folder / "radiative-limit.json"
    out = tmp_path / "out"
    direct = json.loads(run("measure", project, request, out))
    db = tmp_path / "studies.sqlite"
    assert run("enqueue", db, project, request).strip() == "1"
    assert run("work", db).strip() == "1 done"
    job = json.loads(run("records", db))
    assert job["result"]["summary"] == direct
    assert 33.0 < direct["peak_efficiency_percent"] < 34.0
    assert np.loadtxt(out / "radiative.csv", delimiter=",", skiprows=1).shape == (
        101,
        8,
    )


def test_jv_diagnostics_and_export(tmp_path):
    p = replace(silicon(), cells_per_layer=10)
    spec = dict(kind="jv", biases=[0.0, 0.1, 0.2], light=0.0)
    result = experiment(p, spec)
    assert "operating_points_unavailable" in result["summary"]
    assert result["summary"]["incident_W_cm2"] == 0
    export_experiment(tmp_path / "export", p, spec, result)
    assert Project.load(tmp_path / "export" / "project.json") == p
    assert (tmp_path / "export" / "nodes.csv").exists()
    with pytest.raises(FileExistsError):
        export_experiment(tmp_path / "export", p, spec, result)
    with pytest.raises(ValueError):
        experiment(p, dict(spec, unused=12))
    with pytest.raises(ValueError):
        experiment(p, dict(templates()["Tandem · series"], spectrum="AM0"))


def test_presets_match_reference():
    tutorial = Project.load(Path(__file__).parents[1] / "examples" / "cds-cdte.json")
    assert tutorial.layers == tuple(
        MATERIALS[name + " · Sesame"] for name in ("CdS", "CdTe")
    )


@pytest.mark.parametrize(
    "name",
    [
        "Ion scan · demo",
        "Tandem · shared contact",
        "Optical balance",
        "Blackbody illumination",
        "Mott–Schottky",
        "Global sensitivity",
    ],
)
def test_protocol_tables_are_finite_json_and_rectangular(name):
    result = experiment(silicon(), templates()[name])
    json.dumps(result, allow_nan=False)
    for table in result["tables"].values():
        assert len(table) >= 2
        assert len(set(map(len, table.values()))) == 1
        assert all(len(col) > 0 for col in table.values())
