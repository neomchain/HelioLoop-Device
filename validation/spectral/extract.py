"""Recover only documented numeric ranges from three pinned public workbooks."""

import argparse
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path
from xml.etree import ElementTree as ET

HERE = Path(__file__).resolve().parent
FILES = json.loads((HERE / "sources.json").read_text(encoding="utf8"))
RANGES = [
    (0, "Fig. 6 b", "CD", 5, 144, "si_bottom"),
    (0, "Fig. 6 b", "EF", 5, 149, "si_top"),
    (0, "Fig. 6 b", "GH", 5, 144, "si_alone"),
    (0, "Fig. 6 c", "CD", 6, 145, "cise_bottom"),
    (0, "Fig. 6 c", "EF", 6, 150, "cise_top"),
    (0, "Fig. 6 c", "GH", 6, 145, "cise_alone"),
    (1, "Fig. S16 a", "CD", 4, 64, "eqe_acigs"),
    (1, "Fig. S16 a", "EF", 4, 114, "eqe_cise_alone"),
    (1, "Fig. S16 a", "GH", 4, 114, "eqe_cise_bottom"),
    (2, "Fig.4C", "AB", 2, 111, "scan_ab"),
    (2, "Fig.4C", "CD", 2, 111, "scan_cd"),
    (2, "Fig.4D", "AB", 2, 89, "eqe_si"),
    (2, "Fig.4D", "AC", 2, 89, "eqe_pvsk"),
]


def recover(paths):
    out = io.StringIO()
    writer = csv.writer(out, lineterminator="\n")
    writer.writerow(["curve", "row", "x", "y"])
    for i, (path, meta) in enumerate(zip(paths, FILES, strict=True)):
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != meta["sha256"]:
            raise ValueError("Expected the exact Zenodo workbook " + meta["name"])
        with zipfile.ZipFile(io.BytesIO(data)) as book:
            listing = ET.fromstring(book.read("xl/workbook.xml")).findall(".//{*}sheet")
            for pos, sheet in enumerate(listing, 1):
                ranges = [s for s in RANGES if s[:2] == (i, sheet.get("name"))]
                if not ranges:
                    continue
                xml = ET.fromstring(book.read(f"xl/worksheets/sheet{pos}.xml"))
                numeric = {
                    c.get("r"): float(c.findtext("{*}v"))
                    for c in xml.findall(".//{*}c")
                    if c.get("t", "n") == "n"
                    and c.findtext("{*}v")
                    and c.find("{*}f") is None
                }
                for _, _, cols, start, stop, key in ranges:
                    for row in range(start, stop + 1):
                        writer.writerow(
                            [key, row, *(numeric[col + str(row)] for col in cols)]
                        )
    return out.getvalue()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("workbooks", type=Path, nargs=3)
    args = parser.parse_args()
    if recover(args.workbooks) != (HERE / "curves.csv").read_text(encoding="utf8"):
        raise SystemExit("Numeric extraction differs")
    print("All source hashes and tabulated numbers match.")
