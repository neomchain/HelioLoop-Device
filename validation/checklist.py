"""Audit the master scope, release evidence and frozen reference inputs."""

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HERE = ROOT / "validation"


def audit():
    manifest = json.loads((HERE / "baseline.json").read_text(encoding="utf8"))
    for file, digest in manifest["files"].items():
        contents = (ROOT / file).read_bytes()
        if file in manifest["normalize_crlf"]:
            contents = contents.replace(b"\r\n", b"\n")
        actual = hashlib.sha256(contents).hexdigest()
        if actual != digest:
            raise ValueError(f"Reference changed: {file}")
    records = []
    for line in (ROOT / "MASTER.md").read_text(encoding="utf8").splitlines():
        if not line.startswith("| H"):
            continue
        code, scope, status, requirement, link, check = map(
            str.strip, line.strip("|").split("|")
        )
        if code != f"H{len(records) + 1:03d}" or status not in ("P", "U", "V", "M"):
            raise ValueError(f"Invalid row: {code}")
        if scope != ("optional" if code in ("H133", "H180") else "mandatory"):
            raise ValueError(f"Unexpected scope: {code}")
        path = re.fullmatch(r"\[Record\]\(([^()]+)\)", link)
        if not path or not (ROOT / path.group(1)).is_file() or not check:
            raise ValueError(f"Missing record or next check: {code}")
        if status == "V":
            proof = json.loads(
                (HERE / "reviews" / (code + ".json")).read_text(encoding="utf8")
            )
            if not (
                proof["criterion"]
                and proof["method"]
                and proof["review"]
                and proof["reviewer"]
                and proof["author"] != proof["reviewer"]
                and proof["independent_pass"] is True
                and proof["test_pass"] is True
                and (ROOT / proof["criterion"]).is_file()
                and (ROOT / proof["review"]).is_file()
            ):
                raise ValueError(f"Incomplete review: {code}")
        records.append((code, scope, status, requirement))
    if len(records) < 188:
        raise ValueError("Master scope incomplete")
    scope_text = "\n".join(row[3] for row in records[:188])
    if hashlib.sha256(scope_text.encode()).hexdigest() != manifest["scope_sha256"]:
        raise ValueError("Original scope changed")
    return dict(
        requirements=len(records),
        status=dict(Counter(r[2] for r in records)),
        frozen_files=len(manifest["files"]),
        open_mandatory=[r[0] for r in records if r[1] == "mandatory" and r[2] != "V"],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--release", action="store_true", help="Fail on open mandatory scope"
    )
    args = parser.parse_args()
    result = audit()
    print(json.dumps(result, indent=2))
    raise SystemExit(int(args.release and bool(result["open_mandatory"])))
