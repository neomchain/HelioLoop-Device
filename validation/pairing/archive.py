"""Optional offline comparison with the pinned NLR v1 workbook. No extraction."""

import argparse
import csv
import json
from hashlib import sha256
from io import BytesIO
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

from .check import HERE, source_files

# The first 206970 bytes include all lab entries; the ZIP central directory
# is in the last 65536 bytes. Accept either these ranges or the original ZIP.
SIZE = 2208325458
HEAD = "c5a1acf8496083a863fffc3b12ba37e4d55d267983a2e58e91d80f5b7816139f"
TAIL = "ad52ed81f26c57817c7bb96cd344584653ba1fb9b2a9d9308ce64280413cb557"
LAB = "data/lab_reference/"


class Ranges:
    def __init__(self, head, tail):
        if sha256(head).hexdigest() != HEAD or sha256(tail).hexdigest() != TAIL:
            raise ValueError("MR281 archive v1 byte ranges changed")
        self.parts = [(0, head), (SIZE - len(tail), tail)]
        self.pos = 0

    def seekable(self):
        return True

    def seek(self, n, whence=0):
        self.pos = (0, self.pos, SIZE)[whence] + n
        return self.pos

    def tell(self):
        return self.pos

    def read(self, n=-1):
        start = self.pos
        end = SIZE if n < 0 else min(SIZE, start + n)
        for offset, block in self.parts:
            if offset <= start <= end <= offset + len(block):
                self.pos = end
                return block[start - offset : end - offset]
        raise OSError("Uncached ZIP range requested")


def audit(head, tail):
    files = source_files()
    with ZipFile(Ranges(head, tail)) as z:
        for k, v in files.items():
            if z.read(f"{LAB}MR281_igor_{k}.csv") != v:
                raise ValueError("Mismatch between archive and repository CSV")
        manifest = json.loads(z.read("data/manifest.json"))
        lab_files = sorted(p[len(LAB) :] for p in z.namelist() if p.startswith(LAB))
        payload = z.read(LAB + "MR281_igor.xlsx")
    result = {
        "aperture_area_cm2": manifest["device"]["aperture_area_cm2"],
        "lab_files": lab_files,
        "workbook_sha256": sha256(payload).hexdigest(),
        "sheets": {},
    }
    with ZipFile(BytesIO(payload)) as wb:

        def root(name):
            return ET.fromstring(wb.read("xl/" + name + ".xml"))

        shared = [
            "".join(t.text or "" for t in item.findall(".//{*}t"))
            for item in root("sharedStrings").findall("{*}si")
        ]
        sheets = [s.attrib["name"] for s in root("workbook").findall(".//{*}sheet")]
        if sheets != ["IV", "EQE", "STC"]:
            raise ValueError("Unexpected worksheet order")
        for i, k in enumerate(sheets, 1):
            sheet = root("worksheets/sheet" + str(i))
            csvrows = list(csv.reader(files[k].decode().splitlines()))
            expected = {
                chr(65 + j) + str(r): value
                for r, row in enumerate(csvrows, 1)
                for j, value in enumerate(row)
                if value and not (r == 1 and value == f"Unnamed: {j}")
            }
            numbers = 0
            formulas = []
            for c in sheet.findall(".//{*}c"):
                key = c.attrib["r"]
                if c.find("{*}f") is not None:
                    formulas.append(key[0])
                x = c.findtext("{*}v")
                if x is None:
                    continue
                csvvalue = expected.pop(key)
                if c.attrib.get("t") == "s":
                    same = csvvalue == shared[int(x)]
                else:
                    same = float(csvvalue) == float(x)
                    numbers += 1
                if not same:
                    raise ValueError(f"Workbook {k} cell {key} differs from CSV")
            if expected:
                raise ValueError("CSV has unmatched cells")
            result["sheets"][k] = {
                "matching_binary64_numbers": numbers,
                "formula_count": len(formulas),
                "formula_columns": sorted(set(formulas)),
            }
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "archive", type=Path, help="Version 1 ZIP or initial byte range"
    )
    parser.add_argument(
        "--tail", type=Path, help="Final byte range when using a partial ZIP"
    )
    args = parser.parse_args()
    with args.archive.open("rb") as f:
        head = f.read(206970)
        if args.tail:
            tail = args.tail.read_bytes()
        else:
            if f.seek(0, 2) != SIZE:
                raise ValueError("Unexpected archive size")
            f.seek(-65536, 2)
            tail = f.read()
    outcome = audit(head, tail)
    print(json.dumps(outcome, indent=2))
    if outcome != json.loads((HERE / "workbook.json").read_text(encoding="utf-8")):
        raise SystemExit("Unexpected workbook contents")


if __name__ == "__main__":
    main()
