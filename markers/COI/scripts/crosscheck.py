"""Independent check of the frozen MiOyster WC2 and exact products (Python 3).

Run from markers/COI with python3 scripts/crosscheck.py, or add --self-test.
Only the standard library is used. No output from the main scanner is used to
choose sites or reconstruct products. The comparison preserves duplicates.
"""
import gzip
import argparse
import csv
import hashlib
import json
import re
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path


csv.field_size_limit(2_000_000)
PANEL = Path("data/panel.tsv")
ASSAYS = Path("sequences/assays.tsv")
PRODUCTS = Path("results/products.tsv.gz")
REPORT = Path("results/crosscheck.json")
BASES = dict(A="A", C="C", G="G", T="T", R="AG", Y="CT", S="CG", W="AT",
             K="GT", M="AC", B="CGT", D="AGT", H="ACT", V="ACG", N="ACGT")
COMP = str.maketrans("ACGTRYSWKMBDHVN", "TGCAYRSWMKVHDBN")
AMBIGUOUS = re.compile("[^ACGT]")


def rc(s):
    return s.translate(COMP)[::-1]


@lru_cache(None)
def pattern(primer):
    # Scan on the opposite strand, so the first three characters always
    # correspond to the primer's 3' end. Of three disjoint remaining blocks
    # at least one must be perfect if there are at most two substitutions.
    allowed = [BASES[c] for c in rc(primer)]
    if len(allowed) < 6:
        raise ValueError("Unexpected primer length in MiOyster panel")
    code = [s if len(s) == 1 else "[" + s + "]" for s in allowed]
    cuts = [3 + (len(code) - 3) * i // 3 for i in range(4)]
    seeds = ["." * (i - 3) + "".join(code[i:j]) for i, j in zip(cuts, cuts[1:])]
    return re.compile("".join(code[:3]) + "(?=" + "|".join(seeds) + ")"), allowed


def sites(s, n, primer):
    search, allowed = pattern(primer)
    start = 0
    while (match := search.search(s, start)) is not None:
        i = match.start()
        if i >= n or i + len(primer) > len(s):
            break
        start = i + 1  # Do not lose overlapping sites.
        mismatches = 0
        for j, bases in enumerate(allowed):
            if s[i + j] not in bases:
                mismatches += 1
                if mismatches > 2:
                    break
        else:
            yield i, mismatches


def scan(seq, circular, assays):
    n = len(seq)
    if n < 70:
        return
    strands = (seq, rc(seq))
    if circular:
        strands = tuple(s + s[:min(n, 450) - 1] for s in strands)
    cache = {}

    def hits(side, primer):
        key = side, primer
        if key not in cache:
            cache[key] = list(sites(strands[side], n, primer))
        return cache[key]

    for side, strand in enumerate("+-"):
        for name, (f, r) in assays.items():
            for pos, mf in hits(1 - side, f):
                # Convert the reverse-complement hit to a forward 5' start.
                left = (n - pos - len(f)) % n
                f5 = n - left if side else left + 1
                for right, mr in hits(side, r):
                    offset = right - left
                    if circular:
                        offset %= n
                    length = offset + len(r)
                    if offset < len(f) or not 70 <= length <= min(450, n):
                        continue
                    region = strands[side][left:left + length]
                    if not AMBIGUOUS.search(region):
                        yield name, strand, f5, length, region[len(f):-len(r)], int(mf + mr == 0)


def self_test():
    assays = {"x": ("ACCGTGAARTCG", "TTCGCCATCCAG")}
    f, r = "ACCGTGAAGTCG", "CTGGATGGCGAA"
    mid = "AT" * 23
    x = f + mid + r
    expected = [("x", "+", 1, 70, mid, 1)]
    assert list(scan(x, False, assays)) == expected
    assert list(scan(rc(x), False, assays)) == [("x", "-", 70, 70, mid, 1)]
    for cut in (5, 28, 68):
        y = x[cut:] + x[:cut]
        assert not list(scan(y, False, assays))
        assert list(scan(y, True, assays)) == [("x", "+", 71 - cut, 70, mid, 1)]
        assert list(scan(rc(y), True, assays)) == [("x", "-", cut, 70, mid, 1)]
    assert list(scan("GG" + x[2:-2] + "TT", False, assays)) == [("x", "+", 1, 70, mid, 0)]
    for bad in ("GGA" + x[3:], f[:-1] + "A" + mid + r, f + mid + "A" + r[1:],
                f + "N" + mid + r, f + mid[:-1] + r, f + "A" * 427 + r):
        assert not list(scan(bad, False, assays))
    assert len(list(scan(f + "A" * 426 + r, False, assays))) == 1
    assert len(list(scan(x + r, False, assays))) == 2


def rows(path):
    with (gzip.open(path,"rt",encoding="utf-8-sig",newline="") if path.suffix==".gz" else path.open(encoding="utf-8-sig",newline="")) as handle:
        yield from csv.DictReader(handle, delimiter="\t")


def digest(path):
    h = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    assays = {}
    for row in rows(ASSAYS):
        name = row["assay"]
        if name in assays:
            raise ValueError(f"Duplicate assay {name}")
        assays[name] = row["F"].upper(), row["R"].upper()
    expected, observed = Counter(), Counter()
    accessions = set()
    for row in rows(PANEL):
        acc = row["accession"]
        if acc in accessions or row["circular"] not in ("0", "1"):
            raise ValueError(f"Duplicate accession or invalid topology for {acc}")
        accessions.add(acc)
        for name, *hit in scan(row["sequence"].upper(), row["circular"] == "1", assays):
            expected[(name, acc, *hit)] += 1
    if not assays or not accessions or not expected:
        raise ValueError("Empty assay, panel or predicted product set")
    for row in rows(PRODUCTS):
        if row["wc2"] == "1":
            key = (row["assay"], row["accession"], row["strand"], int(row["f5"]),
                   int(row["length"]), row["insert"], int(row["exact"]))
            observed[key] += 1
    missing, extra = expected - observed, observed - expected
    totals = defaultdict(Counter)
    for source, hits in (("independent", expected), ("reported", observed)):
        for key, count in hits.items():
            totals[key[0]][source + "_wc2"] += count
            totals[key[0]][source + "_exact"] += count * key[-1]
    summary = {
        "status": "PASS" if expected == observed else "FAIL",
        "method": "Independent Python regex block seeds with exhaustive mismatch and paired-site checks",
        "rule": "70-450 bp, both orientations, ACGT product, at most 2 substitutions per primer, last 3 compatible",
        "self_test": "PASS",
        "input_sha256": {str(p): digest(p) for p in (PANEL, ASSAYS, PRODUCTS)},
        "records": len(accessions), "assays": len(assays),
        "wc2_products": sum(expected.values()),
        "exact_products": sum(c for k, c in expected.items() if k[-1]),
        "per_assay": {name: {s + "_" + m: totals[name][s + "_" + m]
                             for s in ("independent", "reported") for m in ("wc2", "exact")}
                      for name in assays},
        "missing_from_products": sum(missing.values()),
        "extra_in_products": sum(extra.values()),
        "key": ["assay", "accession", "strand", "f5", "length", "insert", "exact"],
        "missing_examples": sorted(missing)[:10], "extra_examples": sorted(extra)[:10],
    }
    REPORT.write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    print(summary["status"], REPORT)
    return int(expected != observed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O for the built-in tests")
    self_test()
    if args.self_test:
        print("Self-test passed")
    else:
        raise SystemExit(main())
