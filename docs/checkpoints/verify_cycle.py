"""Offline evidence and integration check for the first post-transfer cycle.

Run from a clone with the two CI commits available. Scientific release checks
remain separate. The transfer revision retains its own independent verifier.
"""

import json
import re
import subprocess
import sys
from hashlib import sha256
from pathlib import Path
from xml.etree import ElementTree as ET

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from validation.checklist import audit


def require(condition, message):
    if not condition:
        raise ValueError(message)


def read(path):
    return (ROOT / path).read_text(encoding="utf8")


def record(path):
    return json.loads(read(path))


def verify_register(state):
    scope = audit()
    require(
        scope["status"] == state["scientific_validation_status"]["master_counts"],
        "Counts",
    )
    require(
        scope["requirements"] == 188 and scope["frozen_files"] == 85, "Original scope"
    )
    require(
        scope["open_mandatory"] == state["pending_requirement_identifiers"],
        "Open scope",
    )
    tasks = read("MASTER_TASK_CHECKLIST.md")
    doc = read("HELIOLOOP_MASTER_HANDOVER.txt")
    require(
        doc.rstrip().endswith("END OF HELIOLOOP DEVICE MASTER HANDOVER"), "Handover"
    )
    require(
        state["tested_source_commit"] in doc
        and "H185" in read("NEXT_AGENT_PROMPT.txt"),
        "Next work",
    )
    require(
        state["completed_task_identifiers"]
        == re.findall(r"(?m)^- \[x\] (C\d+) ", tasks),
        "Completed work",
    )
    require(
        not set(state["passed_benchmark_identifiers"])
        & set(state["failed_benchmark_identifiers"]),
        "Duplicate outcomes",
    )
    index = {k for row in state["roadmap"] for k in row["items"]}
    require(
        len(state["roadmap"]) == 30 and index == set(state["requirements"]), "Roadmap"
    )
    for packet in state["roadmap"]:
        for path in packet["source_paths"] + packet["test_paths"]:
            require((ROOT / path).is_file(), path)
    for line in read("MASTER.md").splitlines():
        if not line.startswith("| H"):
            continue
        key, scope, status, title, link, check = [
            v.strip() for v in line.strip("|").split("|")
        ]
        item = state["requirements"][key]
        require(
            [scope, status, title, check]
            == [item[k] for k in ("scope", "master", "title", "next_check")],
            key,
        )
        require(link == "[Record](" + item["record"] + ")", key)
        labels = [r for r in tasks.splitlines() if r.startswith("- [ ] " + key + " ")]
        require(
            len(labels) == 1
            and all(
                s in labels[0] for s in [title, item["record"], item["status"], check]
            ),
            key,
        )
    for code in state["detailed_features"]:
        require(code in doc and code in tasks, code)


def verify_run(state, run, count, commit):
    path = ROOT / "docs/checkpoints" / run
    ci = record(path / "manifest.json")
    require(ci["commit"] == commit, run)
    require(set(ci["platforms"]) == {"Linux-X64", "Windows-X64", "macOS-ARM64"}, run)
    expected = record("docs/checkpoints/50448312986/manifest.json")["platforms"][
        "Linux-X64"
    ]["expected_failures"]
    tests = []
    hashes = set()
    for platform, entry in ci["platforms"].items():
        folder = path / platform
        xml = ET.parse(folder / "results.xml").getroot()
        require(
            entry["conclusion"] == "success"
            and entry["tests"] == count
            and entry["passed"] == count - 5,
            platform,
        )
        require(
            [int(xml.get(k)) for k in ("tests", "failures", "errors", "skipped")]
            == [count, 0, 0, 5],
            platform,
        )
        suite = list(xml.iter("testcase"))
        require(
            len(suite) == count
            and all(n.get("type") == "pytest.xfail" for n in xml.iter("skipped")),
            platform,
        )
        require(
            sorted(n.get("name") for n in suite if n.find("skipped") is not None)
            == sorted(expected),
            platform,
        )
        tests.append(sorted((n.get("classname"), n.get("name")) for n in suite))
        native = record(folder / "native-audit.json")
        require(
            not native["gate_failures"]
            and native["target_failures"]
            == state["scientific_validation_status"]["strict_native_failed"],
            platform,
        )
        require(record(folder / "scope.json") == audit(), platform)
        digest = sha256(read(folder / "measurement/jv.csv").encode()).hexdigest()
        require(entry["jv_normalized_sha256"] == digest, platform)
        hashes.add(digest)
        require(ci["artifacts"]["Desktop-" + platform]["size_in_bytes"] > 0, platform)
        require(
            any(
                name.startswith("Package and launch") and result == "success"
                for name, result in entry["steps"].items()
            ),
            platform,
        )
    require(tests[0] == tests[1] == tests[2] and len(hashes) == 1, run)


def main():
    state = record("DEVELOPMENT_STATE.json")
    verify_register(state)
    builds = [
        ("50599410778", 340, "b5daa4017802b52bf40fdf5ece9d9146a5177bf0"),
        ("50600394113", 345, "6db6864659355af6e6d99cd58968a092d3e04315"),
    ]
    for args in builds:
        verify_run(state, *args)
    latest = builds[-1][-1]
    require(
        latest
        == state["tested_source_commit"]
        == state["cross_platform_build_status"]["source"],
        "Snapshot",
    )
    if (ROOT / ".git").exists():
        app = ["helioloop_device", "launch.py", "pyproject.toml", ".github/workflows"]
        for comparison in (
            [builds[0][-1], latest, "--", *app],
            [latest, "--", *app, "tests", "validation"],
        ):
            subprocess.run(
                ["git", "diff", "--exit-code", "--stat", *comparison],
                check=True,
                cwd=ROOT,
            )
    print(
        "Two native runs verified. Six strict native failures and five expected failures remain."
    )


if __name__ == "__main__":
    main()
