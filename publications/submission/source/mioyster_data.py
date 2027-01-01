"""Shared paths and tabular data readers for the MiOyster distribution."""
import csv
import gzip
from collections import Counter, defaultdict
from pathlib import Path

base = Path(__file__).resolve().parent.parent
out = base.parents[1] / "Data_S1"
seq = out / "sequences"


def read(path):
    with (gzip.open(path, "rt") if path.suffix == ".gz" else path.open()) as f:
        yield from csv.DictReader(f, delimiter="\t")


def write(path, rows):
    rows = list(rows)
    with path.open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]),
                                delimiter="," if path.suffix == ".csv" else "\t",
                                lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


crosswalk = list(read(seq / "name_crosswalk.tsv"))
aliases = {r["archive"]: r["assay"] for r in crosswalk}
main = {r["archive"]: r["assay"] for r in crosswalk if r["role"] == "final"}


def name(code):
    return aliases.get(code, code)
