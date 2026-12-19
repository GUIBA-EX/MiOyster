"""Draw the MiOyster-16S-S/SD comparison from frozen scan outputs. Run from repository root."""
from collections import defaultdict
import csv
from html import escape
from pathlib import Path
import xml.etree.ElementTree as ET


def read_tsv(path):
    with open(path, encoding="utf-8", newline="") as data:
        yield from csv.DictReader(data, delimiter="\t")


S, SD = "MiOyster-16S-S", "MiOyster-16S-SD"
GROUPS = [
    ("Indo-Pacific core", [
        "Magallana angulata", "Magallana ariakensis", "Magallana belcheri",
        "Magallana bilineata", "Magallana dianbaiensis", "Magallana gigas",
        "Magallana hongkongensis", "Magallana nippona", "Magallana saidii",
        "Magallana sikamea",
    ]),
    ("Atlantic core", ["Crassostrea tulipa", "Crassostrea virginica"]),
    ("Additional target species", [
        "Magallana gryphoides", "Crassostrea corteziensis", "Crassostrea mangle",
        "Crassostrea rhizophorae",
    ]),
    ("Talonostrea comparison", ["Talonostrea talonata"]),
    ("Other oysters", [
        "Saccostrea sp. 1", "Saccostrea sp. 2", "Ostrea edulis", "Alectryonella plicatula",
    ]),
]
PINNED = {"Magallana dianbaiensis": "AB971994.1",
          "Saccostrea sp. 1": "PQ459553.1", "Saccostrea sp. 2": "PQ459552.1"}


def select_examples():
    assays = {r["assay"]: r for r in read_tsv("sequences/assays.tsv")}
    primers = (assays[S]["F"], assays[SD]["F"], assays[S]["R"])
    assert assays[SD]["R"] == primers[2] and primers[1][1] == "R"
    assert primers[0] == primers[1].replace("R", "A")
    manifest = {r["accession"]: r for r in read_tsv("data/manifest.tsv")
                if r["layer"] in ("complete", "fragment")}
    products = defaultdict(dict)
    for rec in read_tsv("results/products.tsv"):
        acc, assay = rec["accession"], rec["assay"]
        if acc in manifest and assay in (S, SD):
            site = tuple(rec[k] for k in ("strand", "f5", "f3", "r5", "r3"))
            products[acc, assay][site] = rec

    def rank(acc):
        rec = manifest[acc]
        return (rec["layer"] != "complete", not acc.startswith("NC_"),
                rec["original_name"] != rec["label"], acc)

    examples = {}
    for _, labels in GROUPS:
        for label in labels:
            taxon = "Saccostrea sp." if label.startswith("Saccostrea sp.") else label
            candidates = [a for a, m in manifest.items() if m["label"] == taxon
                          and a == PINNED.get(label, a)
                          and products[a, S].keys() & products[a, SD].keys()]
            if not candidates:
                raise ValueError(f"No common binding coordinates for {label}")
            acc = min(candidates, key=rank)
            common = products[acc, S].keys() & products[acc, SD].keys()
            if len(common) != 1:
                raise ValueError(f"Check multiple example products for {acc}")
            site = next(iter(common))
            s, sd = (products[acc, assay][site] for assay in (S, SD))
            assert (s["F_template"], s["R_template"]) == (sd["F_template"], sd["R_template"])
            bases = (s["F_template"], sd["F_template"], s["R_template"])
            for template, primer, rec, direction in zip(bases, primers, (s, sd, s), "FFR"):
                assert len(template) == len(primer)
                mismatches = sum(b not in ("AG" if p == "R" else p)
                                 for b, p in zip(template, primer))
                assert mismatches == int(rec[direction + "_mismatch"])
            examples[label] = (acc, manifest[acc]["layer"], bases)
    return primers, examples


def draw(primers, examples):
    cell, step, x0, gap = 19, 27, 375, 30
    starts = [x0 + sum(map(len, primers[:i])) * cell + gap*i for i in range(3)]
    width = starts[-1] + len(primers[2])*cell + 30
    height = 197 + 31*len(GROUPS) + len(examples)*step + 92
    ink, muted, blue = "#17374c", "#476679", "#d7edf6"
    orange, green, outline = "#ffb179", "#96dfc6", "#28546e"
    svg = [f'<svg xmlns="http://www.w3.org/2000/svg" width="{width}" height="{height}" '
           f'viewBox="0 0 {width} {height}" role="img" aria-labelledby="title desc">',
           '<title id="title">MiOyster-16S-S and MiOyster-16S-SD binding sites</title>',
           '<desc id="desc">Twenty-one example records. The degenerate second forward base '
           'accepts G as well as A. Both Saccostrea examples and Ostrea edulis differ from '
           'both forward primers at the final base.</desc>',
           '<rect width="100%" height="100%" rx="16" fill="#f7fbff"/>',
           '<g font-family="Arial, Helvetica, sans-serif">']

    def rect(x, y, w, h, fill, border="none"):
        if border != "none":
            rect(x-1, y-1, w+2, 2, border)
            rect(x-1, y+h-1, w+2, 2, border)
            rect(x-1, y, 2, h, border)
            rect(x+w-1, y, 2, h, border)
            return
        svg.append(f'<rect x="{x}" y="{y}" width="{w}" height="{h}" fill="{fill}"/>')

    def text(x, y, line, size=15, color=ink, bold=False, center=False, italic=False):
        props = (' font-weight="bold"' if bold else '') + (' text-anchor="middle"' if center else '')
        props += ' font-style="italic"' if italic else ''
        svg.append(f'<text x="{x}" y="{y}" font-size="{size}" fill="{color}"{props}>'
                   f'{escape(line)}</text>')

    text(26, 40, "MiOyster  ·  16S primer binding sites", 28, bold=True)
    text(26, 68, "Selected reference sequences in primer orientation, 5′ to 3′. "
         "Each row shows the same forward site against S and SD, followed by the shared reverse site.", 17, muted)
    for x, fill, edge, caption in [
            (27, blue, "none", "Compatible base"), (228, green, "none", "G accepted by R (A or G)"),
            (503, orange, "none", "Mismatch"), (651, "none", outline, "Last three bases at the 3′ end")]:
        rect(x, 86, 18, 16, fill, edge)
        text(x + 27, 100, caption)
    text(990, 100, "•   Partial 16S record", color=muted)
    text(26, 141, "Reference taxon", 16, bold=True)
    text(236, 141, "Accession", 16, bold=True)
    text(26, 177, "Primer sequence", 16, bold=True)
    for x, title, primer in zip(starts, ("MiOyster-16S-S  ·  Forward", "MiOyster-16S-SD  ·  Forward",
                                         "S and SD  ·  Reverse"), primers):
        text(x, 141, title, 18, bold=True)
        for i, base in enumerate(primer):
            xx = x + i*cell
            rect(xx, 154, cell-1, 32, "#16745f" if base == "R" else ink)
            text(xx+9, 176, base, 16, "white", True, True)

    y = 197
    for group, labels in GROUPS:
        rect(19, y-3, width-38, 25, "#e7f0f6")
        text(26, y+15, group, 15, "#27546f", True)
        y += 27
        first_y = y
        for label in labels:
            acc, layer, templates = examples[label]
            svg.append(f'<g id="acc-{acc}"><title>{escape(label)} · {acc} · {layer}</title>')
            if " sp." in label:
                text(26, y+18, "Saccostrea", italic=True)
                text(108, y+18, label.split(" ", 1)[1])
            else:
                text(26, y+18, label, italic=True)
            svg.append(f'<a href="https://www.ncbi.nlm.nih.gov/nuccore/{acc}" target="_blank">')
            text(236, y+18, acc, 14, "#19658b")
            svg.append("</a>")
            if layer == "fragment":
                text(352, y+18, "•", 17, muted)
            for x, primer, template in zip(starts, primers, templates):
                for i, (p, b) in enumerate(zip(primer, template)):
                    if b == p or (p == "R" and b == "A"):
                        fill, color = blue, ink
                    elif p == "R" and b == "G":
                        fill, color = green, "#064336"
                    else:
                        fill, color = orange, "#742b05"
                    xx = x + i*cell
                    rect(xx, y, cell-1, step-1, fill)
                    text(xx+9, y+18, b, 15, color, fill != blue, True)
            svg.append("</g>")
            y += step
        for x, primer in zip(starts, primers):
            rect(x+(len(primer)-3)*cell-0.5, first_y-0.5, 3*cell, y-first_y, "none", outline)
        y += 4

    text(26, y+25, "These examples illustrate binding differences. They do not estimate species coverage or PCR efficiency.", 16, bold=True)
    text(26, y+52, "The two Guangdong Saccostrea accessions have identical sequence over the displayed sites. "
         "Both differ from S and SD at the 3′ end of the forward primer.", 15, muted)
    svg.append("</g></svg>")
    return "\n".join(svg) + "\n"


if __name__ == "__main__":
    primers, examples = select_examples()
    result = draw(primers, examples)
    root = ET.fromstring(result)
    assert len(examples) == len(root.findall(".//{*}a")) == 21
    out = Path("figures/base_matching.svg")
    out.parent.mkdir(exist_ok=True)
    out.write_text(result, encoding="utf-8")
    print(f"{out} · {len(examples)} examples · {sum(map(len, primers))} bases per row")
