"""Check the 0.5.0.dev0 transfer offline. Run from its repository root.

Use the archived commit when auditing this particular snapshot later.
This checks records and identity, without simulating new device data.
"""

import hashlib
import json
import re
import subprocess
import sys
from pathlib import Path
from xml.etree import ElementTree

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT))
from validation.checklist import audit


def read(path):
    return (ROOT / path).read_text(encoding="utf-8-sig")


def require(condition, message):
    if not condition:
        raise ValueError(message)


def main():
    state = json.loads(read("DEVELOPMENT_STATE.json"))
    scope = audit()
    doc = read("HELIOLOOP_MASTER_HANDOVER.txt")
    checklist = read("MASTER_TASK_CHECKLIST.md")
    require(read("NEXT_AGENT_PROMPT.txt").strip(), "Missing continuation prompt")
    require(
        scope["open_mandatory"] == state["pending_requirement_identifiers"],
        "Scope drift",
    )
    require(
        scope["frozen_files"] == 85 and scope["requirements"] == 188, "Baseline drift"
    )
    require(
        scope["status"] == state["scientific_validation_status"]["master_counts"],
        "Status drift",
    )
    rows = re.findall(r"(?m)^- \[ \] (H\d{3}) ", checklist)
    require(
        sorted(rows) == sorted(state["requirements"]),
        "Missing or duplicate checklist items",
    )
    require(len(state["roadmap"]) == 30, "Work packet count")
    require(
        {i for p in state["roadmap"] for i in p["items"]} == set(rows),
        "Work packet coverage",
    )
    require(
        not set(state["failed_benchmark_identifiers"]).intersection(
            state["passed_benchmark_identifiers"]
        ),
        "Contradictory benchmark results",
    )
    for p in state["roadmap"]:
        for name in p["source_paths"] + p["test_paths"]:
            require((ROOT / name).is_file(), name)
    for key, feature in (state["requirements"] | state["detailed_features"]).items():
        require(key in doc and key in checklist, key)
        if "record" in feature:
            require((ROOT / feature["record"]).is_file(), feature["record"])
    sections = re.findall(r"(?m)^  +(\d+)    ((?:\d+  |Appendix ).+)$", doc)
    body = doc.splitlines()
    require(
        len(sections) == 17 and all(body[int(i) - 1] == title for i, title in sections),
        "Line locator mismatch",
    )
    require(
        doc.rstrip().endswith("END OF HELIOLOOP DEVICE MASTER HANDOVER"),
        "Truncated transfer",
    )
    ci = state["cross_platform_build_status"]
    manifest = json.loads(read(ci["manifest"]))
    require(manifest["commit"] == state["tested_source_commit"], "Unmatched source")
    cases = []
    for platform, result in ci["targets"].items():
        directory = (ROOT / ci["manifest"]).parent / platform
        suite = ElementTree.parse(directory / "results.xml").getroot()
        require(
            [int(suite.get(k)) for k in ("tests", "errors", "failures", "skipped")]
            == [251, 0, 0, 5],
            platform,
        )
        require(
            all(x.get("type") == "pytest.xfail" for x in suite.iter("skipped")),
            platform,
        )
        tests = sorted(
            (r.get("classname"), r.get("name"), r.find("skipped") is not None)
            for r in suite.iter("testcase")
        )
        require(
            sorted(k for _, k, x in tests if x) == sorted(result["expected_failures"]),
            platform,
        )
        cases.append(tests)
        control = json.loads(read(directory / "native-audit.json"))
        require(
            not control["gate_failures"]
            and control["target_failures"]
            == state["scientific_validation_status"]["strict_native_failed"],
            platform,
        )
        curve = (directory / "measurement/jv.csv").read_bytes().replace(b"\r\n", b"\n")
        require(
            hashlib.sha256(curve).hexdigest()
            == manifest["platforms"][platform]["jv_normalized_sha256"],
            platform,
        )
    require(
        len(cases) == 3 and cases[0] == cases[1] == cases[2],
        "Test names or outcomes differ",
    )
    if (ROOT / ".git").exists():
        subprocess.run(
            [
                "git",
                "diff",
                "--exit-code",
                "--stat",
                manifest["commit"],
                "--",
                "helioloop_device",
                "tests",
                "validation",
                ".github/workflows",
                "pyproject.toml",
                "launch.py",
            ],
            check=True,
            cwd=ROOT,
        )
    print(
        "Transfer verified. 188 requirements, 85 locked files, 3 matching native outcome lists."
    )
    print(
        "The original six strict native failures and five expected failures remain open."
    )


if __name__ == "__main__":
    main()
