"""Optional native reproducer. Supply --exe, --template, --rea and --output."""

from ..acprobe import probe
from .check import jobs

PAIRS = (
    ("ln4", "lp4"),
    ("ln4", "rn4"),
    ("lp4", "rp4"),
    ("rn5", "rp5"),
    ("lnrp", "lprn"),
    ("left", "right"),
)

if __name__ == "__main__":
    probe.main(jobs, PAIRS)
