#!/usr/bin/env python3
"""Endothelial CALCRL and RAMP overlap across oral tissues. Python 3.10+, standard library.

Use the two external input archives in this order.
    python3 endothelial_overlap.py data.zip inputs.zip --out ../overlap

Alternatively supply the paths of their extracted roots in the same order.
Use --out DIR to change the output directory. The script verifies all denominators,
sample labels and pair counts against D1 before writing two CSV files:
    endothelial_overlap.csv          64 samples at the primary detection rule
    endothelial_overlap_2counts.csv   63 samples at two counts per transcript

A sample is an identified donor or a library of unresolved donor identity. The
D1 tissue label 'gingiva' includes gingival and periodontal samples. 'pulp'
denotes healthy dental pulp. All percentages use every eligible sample's total
endothelial cell count as the denominator. The RAMP2_RAMP3 field requires all
three transcripts in one cell record. RAMP2_or_RAMP3 includes either or both
partners alongside CALCRL, counting each record once. These are descriptive
RNA detection frequencies. They do not measure assembled receptor complexes.
"""

import argparse
import csv
import gzip
import io
import math
import posixpath
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile


GENES = ("CALCRL", "RAMP1", "RAMP2", "RAMP3")
PAIRS = tuple("CALCRL_" + gene for gene in GENES[1:])
TRIPLE = "CALCRL_RAMP2_RAMP3"
UNION = "CALCRL_RAMP2_or_RAMP3"
EVENTS = (*PAIRS, TRIPLE, UNION)
LABELS = ("unit_key", "unit_type", "tissue", "cohort")
NORMALISED = "GSE185222"
MIN_CELLS = 20


def require(ok, message):
    if not ok:
        raise ValueError(message)


def read_member(source, path):
    if source.is_dir():
        return (source / path).read_bytes()
    with ZipFile(source) as archive:
        return archive.read(path)


def read_input(source, name):
    data = read_member(source, "01_Checks/inputs/" + name)
    if name.endswith(".gz"):
        data = gzip.decompress(data)
    return csv.DictReader(io.StringIO(data.decode("utf-8-sig")))


def worksheet(book, sheet_name):
    """Read the header and text/numeric cells of one D1 workbook sheet."""
    def text(cell):
        return "".join(s.text or "" for s in cell.iterfind(".//{*}t"))

    sheets = ET.fromstring(book.read("xl/workbook.xml")).find("{*}sheets")
    sheet, = [s for s in sheets if s.get("name") == sheet_name]
    rid = next(v for k, v in sheet.attrib.items() if k.endswith("}id"))
    rels = ET.fromstring(book.read("xl/_rels/workbook.xml.rels"))
    target, = [r.get("Target") for r in rels if r.get("Id") == rid]
    path = posixpath.normpath(posixpath.join("xl", target)).lstrip("/")
    shared = []
    if "xl/sharedStrings.xml" in book.namelist():
        shared = [text(t) for t in ET.fromstring(book.read("xl/sharedStrings.xml"))]
    header = None
    for row in ET.fromstring(book.read(path)).find("{*}sheetData"):
        cells = {}
        for c in row.findall("{*}c"):
            value = c.findtext("{*}v", "")
            if c.get("t") == "s":
                value = shared[int(value)]
            elif c.get("t") == "inlineStr":
                value = text(c)
            cells[c.get("r").rstrip("0123456789")] = value
        if header is None:
            header = cells
        else:
            yield {name: cells.get(col, "") for col, name in header.items()}


def index(rows, *keys):
    records = {}
    for row in rows:
        name = tuple(row[k] for k in keys)
        require(name not in records, f"Duplicate record {name}")
        records[name] = row
    return records


def sample_counts(software):
    meta = index(read_input(software, "units.csv"), "unit_key")
    n = Counter()
    counts = defaultdict(Counter)
    for row in read_input(software, "endothelial.csv.gz"):
        key = row["unit_key"]
        unit = meta[key,]
        n[key] += 1
        levels = tuple(float(row[gene]) for gene in GENES)
        require(all(math.isfinite(v) and v >= 0 for v in levels),
                f"{key}: negative or non-finite expression")
        normalised = unit["cohort"] == NORMALISED
        if not normalised:
            require(all(v.is_integer() for v in levels), f"{key}: non-integer count")
        # GSE185222 supplies normalised expression only. Other cohorts supply counts.
        for threshold in (("positive",) if normalised else ("1", "2")):
            detected = tuple(v > 0 if normalised else v >= int(threshold) for v in levels)
            c, r1, r2, r3 = detected
            flags = (*detected, c and r1, c and r2, c and r3,
                     c and r2 and r3, c and (r2 or r3))
            tally = counts[key, threshold]
            for gene, present in zip((*GENES, *EVENTS), flags, strict=True):
                tally[gene] += int(present)
    for (key,), unit in meta.items():
        require(n[key] == int(unit["endothelial_cells"]), f"{key}: input cell count")
    eligible = {key for key in n if n[key] >= MIN_CELLS}
    return meta, n, {k: v for k, v in counts.items() if k[0] in eligible}


def verified_tables(data, software):
    meta, n, counts = sample_counts(software)
    with ZipFile(io.BytesIO(read_member(data, "D1_Endothelial_detection.xlsx"))) as book:
        units = index(worksheet(book, "Endothelial units"), "unit_key")
        reference = index((r for r in worksheet(book, "Endothelial thresholds")
                           if r["threshold"] in {"positive", "1", "2"}),
                          "unit_key", "threshold")
    require(set(counts) == set(reference), "Sample/threshold set differs from D1")
    require({(k,) for k, t in counts if t != "2"} == set(units), "Sample set differs from D1")
    results = {1: [], 2: []}
    for (key, threshold), observed in sorted(counts.items()):
        unit = units[key,]
        ref = reference[key, threshold]
        for label in LABELS:
            require(unit[label] == meta[key,][label] == ref[label], f"{key}: {label}")
        require(n[key] == int(unit["n"]) == int(ref["cells"]), f"{key}: D1 denominator")
        for event in (*GENES[1:], *PAIRS):
            require(observed[event] == int(ref["n_" + event]),
                    f"{key}, threshold {threshold}: D1 count for {event}")
        if threshold != "2":
            for event in (*GENES, *PAIRS):
                require(abs(100 * observed[event] / n[key] - float(unit[event])) < 1e-7,
                        f"{key}: D1 percentage for {event}")
        # Directly counted union and intersection must also satisfy inclusion-exclusion.
        require(observed[TRIPLE] + observed[UNION] ==
                observed[PAIRS[1]] + observed[PAIRS[2]], f"{key}: overlap identity")
        row = {label: unit[label] for label in LABELS}
        row.update(cells=n[key], threshold=threshold)
        row.update({"n_" + e: observed[e] for e in EVENTS})
        row.update({"pct_" + e: f"{100 * observed[e] / n[key]:.10f}" for e in EVENTS})
        results[2 if threshold == "2" else 1].append(row)
    for level, rows in results.items():
        expected = (64, 55039) if level == 1 else (63, 54897)
        require((len(rows), sum(r["cells"] for r in rows)) == expected,
                f"Unexpected coverage at detection rule {level}")
    return results


def describe(rows):
    for tissue in ("all", "gingiva", "pulp"):
        group = [r for r in rows if tissue == "all" or r["tissue"] == tissue]
        overlap = [100 * r["n_" + TRIPLE] / r["cells"] for r in group]
        q1, median, q3 = statistics.quantiles(overlap, n=4, method="inclusive")
        pairs = [[r["n_" + event] for event in PAIRS] for r in group]
        both = sum(min(b, c) > a for a, b, c in pairs)
        higher = sum(b > c for _, b, c in pairs)
        tied = sum(b == c for _, b, c in pairs)
        print(f"{tissue}: samples={len(group)}, cells={sum(r['cells'] for r in group)}, "
              f"triple-positive samples={sum(x > 0 for x in overlap)}, "
              f"triple median %={median:.4f} (IQR {q1:.4f} to {q3:.4f}), "
              f"both pairs above CALCRL-RAMP1={both}, "
              f"CALCRL-RAMP2 vs CALCRL-RAMP3 higher/tied/lower="
              f"{higher}/{tied}/{len(group) - higher - tied}")


def main():
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("data", type=Path, help="External study data (ZIP or directory)")
    parser.add_argument("software", type=Path, help="External analysis inputs (ZIP or directory)")
    parser.add_argument("--out", type=Path, default=Path("."), help="Output directory")
    args = parser.parse_args()
    tables = verified_tables(args.data, args.software)
    args.out.mkdir(parents=True, exist_ok=True)
    for level, rows in tables.items():
        name = "endothelial_overlap" + ("_2counts" if level == 2 else "") + ".csv"
        with (args.out / name).open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(f, fieldnames=rows[0].keys(), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"{name}: D1 labels, denominators and individual pair counts verified")
        describe(rows)


if __name__ == "__main__":
    main()
