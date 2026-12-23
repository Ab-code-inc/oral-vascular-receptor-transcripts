"""Independent within-sample checks for the oral vascular study. Python 3.10+."""
import argparse
import csv
import hashlib
import io
import math
import posixpath
import statistics
from collections import Counter
from itertools import combinations
from pathlib import Path
from xml.etree import ElementTree as ET
from zipfile import ZipFile

EC, MC = "Endothelial", "Mural"
PAIR = "CALCRL + RAMP1"
UNION = "CALCRL + (RAMP2 or RAMP3)"
DIRECTION = "Mural minus endothelial"
INVERSE = "Endothelial minus mural"
RAW, STRICT, STD = "At least 1 each", "At least 2 each", "Expected at 1000 counts"


def require(test, message):
    if not test:
        raise ValueError(message)


def same(x, y):
    require(math.isclose(float(x), float(y), rel_tol=0, abs_tol=1e-6), f"{x} differs from {y}")


def one(rows, **filters):
    row, = [x for x in rows if all(x[key] == value for key, value in filters.items())]
    return row


def by_code(rows):
    out = {r["code"]: r for r in rows}
    require(len(out) == len(rows), "Repeated code within a comparison")
    return out


def csv_rows(data):
    return list(csv.DictReader(io.StringIO(data.decode("utf-8-sig"))))


def worksheet(data, name):
    """Read the selected named tab from a supplied input workbook without opening Excel."""
    with ZipFile(io.BytesIO(data)) as book:
        def xml(part):
            return ET.fromstring(book.read(part))

        def text(element):
            return "".join(t.text or "" for t in element.iterfind(".//{*}t"))

        sheets = xml("xl/workbook.xml").find("{*}sheets")
        sheet, = [s for s in sheets if s.get("name") == name]
        rel = next(v for k, v in sheet.attrib.items() if k.endswith("}id"))
        target, = [x.get("Target") for x in xml("xl/_rels/workbook.xml.rels") if x.get("Id") == rel]
        path = posixpath.join("xl", target).lstrip("/")
        strings = [text(s) for s in xml("xl/sharedStrings.xml")] if "xl/sharedStrings.xml" in book.namelist() else []
        rows = []
        for row in xml(path).find("{*}sheetData"):
            values = {}
            for cell in row.findall("{*}c"):
                col = cell.get("r").rstrip("0123456789")
                value = cell.findtext("{*}v", "")
                if cell.get("t") == "s":
                    value = strings[int(value)]
                elif cell.get("t") == "inlineStr":
                    value = text(cell)
                values[col] = value
            rows.append(values)
        headers = rows[0]
        return [{k: row.get(c, "") for c, k in headers.items()} for row in rows[1:]]


def summary(population, sample, endpoint, direction, rule, values):
    vals = list(values)
    require(len(vals) >= 2 and all(math.isfinite(x) for x in vals), "Incomplete comparison")
    higher = sum(x > 1e-8 for x in vals)
    lower = sum(x < -1e-8 for x in vals)
    quartiles = statistics.quantiles(vals, n=4, method="inclusive")
    return dict(population=population, sample=sample, endpoint=endpoint, contrast=direction,
                rule=rule, units=len(vals), higher=higher, tied=len(vals)-higher-lower,
                lower=lower, q25_pp=quartiles[0], median_pp=quartiles[1], q75_pp=quartiles[2])


def compare(data, reference):
    def read(key):
        if data.is_dir():
            return (data / key).read_bytes()
        with ZipFile(data) as archive:
            return archive.read(key)

    d5_root = "D5_Additional_source_tables/"
    index = {x["table"]: x for x in csv_rows(read(d5_root + "index.csv"))}

    def d5(stem):
        name = stem + ".csv"
        content = read(d5_root + name)
        require(hashlib.sha256(content).hexdigest() == index[name]["sha256"], "Digest mismatch for " + name)
        out = csv_rows(content)
        require(len(out) == int(index[name]["data_rows"]), "Unexpected table length")
        return out

    contrasts, retention, disease, counts = [], [], [], []

    def fraction(label, numerator, denominator):
        counts.append(dict(measure=label, numerator=numerator, denominator=denominator,
                           percent=100*numerator/denominator))

    # The original vascular atlas retains unresolved libraries. Recompute from integer events.
    wall = worksheet(read("D2_Tissue_and_cell_profiles.xlsx"), "Vessel wall pairs")
    for k, rule, results in [(1, RAW, (35, 32)), (2, STRICT, (22, 20))]:
        atlas = [r for r in wall if int(r["minimum_counts_each"]) == k]
        require(len({r["sample"] for r in atlas}) == len(atlas) == 41, "Atlas sample count")
        for r in atlas:
            n, m = int(r["endothelial_cells"]), int(r["mural_cells"])
            require(min(n, m) >= 20, "Cell minimum")
            r["gap"] = 100*(int(r["mural_pairs"])/m - int(r["endothelial_pairs"])/n)
            same(r["gap"], r["mural_minus_endothelial_pp"])
        donors = [r for r in atlas if r["unit_type"] == "donor"]
        for group, sample, n, h in [(atlas, "Donors and libraries", 41, results[0]),
                                    (donors, "Identified donors", 38, results[1])]:
            z = summary("Periodontal", sample, PAIR, DIRECTION, rule, [r["gap"] for r in group])
            require((z["units"], z["higher"]) == (n, h), "Atlas signs")
            contrasts.append(z)
        if k == 1:
            # Reconcile the eligible group in D3 against the D2 cell totals.
            # Neither sample codes nor outcome counts determine membership.
            group = one(worksheet(read("D3_Periodontal_expression.xlsx"), "Joint detection"),
                        series="GSE283882", definition="atlas", metric="pair")
            pool = [r for r in donors if r["cohort"] == "GSE283882"]
            size = int(group["healthy_n"]) + int(group["disease_n"])
            matches = [rows for rows in combinations(pool, size)
                       if sum(int(r["mural_cells"]) for r in rows) == int(group["cells"])]
            require(len(matches) == 1, "Missing or ambiguous GSE283882 group")
            require(sum(int(r["mural_pairs"]) for r in matches[0]) == int(group["pairs"]),
                    "GSE283882 event total")
            before = [r for r in donors if r["cohort"].split()[0] in {"GSE164241", "GSE299838"}]
            before.extend(matches[0])
            require(len(before) == 29, "Pre-linkage eligibility")

    design = by_code(d5("oral/01_design"))
    cells = d5("oral/02_compartment_units")
    linked = {c: by_code([r for r in cells if r["cell_class"] == c]) for c in [EC, MC]}
    composition = Counter(r["cohort"] for r in design.values())
    require(composition == {"GSE164241": 17, "GSE283882": 4, "GSE299838": 8}, "Cohort sizes")
    require(composition == Counter(r["cohort"].split()[0] for r in before), "Pre-linkage strata")
    require(all(min(int(r[c]) for c in (EC, MC, "Fibroblast")) >= 20 for r in design.values()), "Gingival eligibility")
    require(all((r["chemistry"] == "unknown") == (r["cohort"] != "GSE164241") for r in design.values()),
            "Chemistry pattern")
    fraction("Gingival codes with unknown kit", sum(r["chemistry"] == "unknown" for r in design.values()), len(design))
    for c in [EC, MC]:
        require(design.keys() == linked[c].keys(), "Linked codes")
        for code, row in design.items():
            same(row[c], linked[c][code]["cells"])
        fraction("Linked " + c.lower() + " cells in the three gingival cohorts",
                 sum(int(r[c]) for r in design.values()),
                 sum(int(r[c.lower()+"_cells"]) for r in before))

    for field, endpoint, rule, higher in [("r1", PAIR, RAW, 28), ("depth1000_r1", PAIR, STD, 27),
                                          ("k2_r1", PAIR, STRICT, 18), ("r1_alone", "RAMP1", RAW, 29)]:
        diff = [float(linked[MC][u][field]) - float(linked[EC][u][field]) for u in design]
        row = summary("Gingiva", "Linked donors", endpoint, DIRECTION, rule, diff)
        require(row["higher"] == higher, "Linked gingival signs")
        contrasts.append(row)

    # Build both pulp fractions from integer numerator and denominator columns.
    pulp = d5("pulp/pulp_units")
    pairs = [r for r in d5("pulp/pulp_compartment_pairs") if r["other"] == MC]
    for k, rule, signs in [("1", RAW, (1, 1)), ("2", STRICT, (0, 0))]:
        healthy = [r for r in pulp if r["condition"] == "healthy" and r["unit_type"] in ("donor", "library")
                   and r["k"] == k and int(r["n"]) >= 20]
        ec, mc = [by_code([r for r in healthy if r["cell_class"] == c]) for c in (EC, MC)]
        paired = by_code([r for r in pairs if r["condition"] == "healthy" and r["k"] == k and r["unit_type"] != "pool"])
        require(ec.keys() & mc.keys() == paired.keys(), "Pulp eligibility")
        gaps = {}
        for code, row in paired.items():
            e, m = ec[code], mc[code]
            gaps[code] = 100*(int(m["n_CLR1"])/int(m["n"]) - int(e["n_CLR1"])/int(e["n"]))
            same(gaps[code], row["CLR1_other_minus_EC"])
        resolved = [u for u in paired if paired[u]["unit_type"] == "donor"]
        for codes, sample, n, h in [(resolved, "Identified donors", 11, signs[0]),
                                     (paired, "Donors and libraries", 16, signs[1])]:
            z = summary("Healthy pulp", sample, PAIR, DIRECTION, rule, [gaps[u] for u in codes])
            require((z["units"], z["higher"]) == (n, h), "Pulp signs")
            contrasts.append(z)
        if k == "1":
            u, = [u for u in resolved if gaps[u] > 1e-8]
            for c, r in [(EC, ec[u]), (MC, mc[u])]:
                fraction("Sole pulp donor with a positive mural difference, " + c.lower(), int(r["n_CLR1"]), int(r["n"]))
            for field, endpoint, rule2, higher in [("thin_CLR1", PAIR, STD, 2), ("RAMP1", "RAMP1", RAW, 11)]:
                vals = [float(mc[u][field])-float(ec[u][field]) for u in resolved]
                for u, gap in zip(resolved, vals):
                    same(gap, paired[u][field+"_other_minus_EC"])
                z = summary("Healthy pulp", "Identified donors", endpoint, DIRECTION, rule2, vals)
                require(z["higher"] == higher, "Pulp sensitivity signs")
                contrasts.append(z)

    # Reconcile eligibility and the union endpoint independently across both sources.
    depth = d5("primary/paired_depth")
    for group, n in [("Gingiva", 29), ("Healthy pulp", 11), ("Pulpitis", 3)]:
        block = by_code([r for r in depth if r["group"] == group])
        require(len(block) == n, "Depth analysis size")
        if group == "Gingiva":
            matched, fields = linked, ["cells", "depth1000_n", "am", "depth1000_am"]
        else:
            condition = "healthy" if group == "Healthy pulp" else "pulpitis"
            eligible = [r for r in pulp if r["condition"] == condition and r["unit_type"] == "donor"
                        and r["k"] == "1" and int(r["n"]) >= 20]
            matched = {c: by_code([r for r in eligible if r["cell_class"] == c]) for c in [EC, MC]}
            fields = ["n", "n_1000", "CLR23", "thin_CLR23"]
        require(block.keys() == matched[EC].keys() & matched[MC].keys(), "Depth analysis membership")
        for code, row in block.items():
            e, m = matched[EC][code], matched[MC][code]
            for c, r in [("ec", e), ("mural", m)]:
                same(row["n_"+c], r[fields[0]])
                same(row["eligible_"+c], r[fields[1]])
                require(int(row["n_"+c]) >= int(row["eligible_"+c]) >= 20, "Depth eligibility")
            same(row["raw"], float(e[fields[2]])-float(m[fields[2]]))
            same(row["standardised"], float(e[fields[3]])-float(m[fields[3]]))
            same(row["restricted"], float(row["ec_restricted"])-float(row["mural_restricted"]))
        for c in ("ec", "mural"):
            total, retained = (sum(int(x[prefix+c]) for x in block.values()) for prefix in ("n_", "eligible_"))
            retention.append(dict(population=group, compartment=c, donor_codes=n, cells=total,
                                  cells_at_least_1000=retained, retained_pct=100*retained/total))
        for key, rule in [("raw", RAW), ("restricted", "At least 1 each in depth-eligible cells"), ("standardised", STD)]:
            z = summary(group, "Linked donors" if group == "Gingiva" else "Identified donors", UNION, INVERSE, rule,
                        [float(x[key]) for x in block.values()])
            require(z["higher"] == n, "Union direction")
            contrasts.append(z)

    ack = by_code([r for r in d5("oral/15_endothelial_subsets") if r["scenario"] == "ACKR1"])
    require(ack.keys() == design.keys(), "ACKR1 code set")
    for side in ["positive", "negative"]:
        ref = one(d5("oral/30_subtype_absolute"), type="gingiva_donors", gate="ACKR1", side=side)
        vals = [float(r[side+"_r3"])-float(r[side+"_r2"]) for r in ack.values()]
        z = summary("Gingiva", "ACKR1 " + side, "CALCRL co-detection", "RAMP3 minus RAMP2", "Depth matched", vals)
        for k, field in [("n","units"), ("positive","higher"), ("ties","tied"), ("fewer","lower"),
                         ("q25","q25_pp"), ("median","median_pp"), ("q75","q75_pp")]:
            same(ref[k], z[field])
        contrasts.append(z)

    # These disease contrasts are study-weighted, not paired within a donor.
    d3 = read("D3_Periodontal_expression.xlsx")
    joint = worksheet(d3, "Joint detection")
    markers = worksheet(d3, "Arterial and mural markers")
    for definition, tag, expected in [("atlas","Mural",(16,13,8689,336,58800)),
                                      ("EC_zero","Mural_EC0",(16,13,4871,104,58800)),
                                      ("receptor_blind","Mural_gate",(15,13,7048,116,25200))]:
        marker = one(markers, group=tag, series="Equal_study", metric="art_pct")
        for metric in ["pair", "pair2counts", "expected10", "excess10"]:
            rows = [x for x in joint if x["definition"] == definition and x["metric"] == metric]
            overall = one(rows, series="Equal_study")
            for key, count in zip(["healthy_n","disease_n","cells","pairs","permutations"], expected):
                same(overall[key], count)
                if key != "pairs":
                    same(marker[key], count)
            by_study = [x for x in rows if x["series"] in composition]
            require(len(by_study) == 3, "Three contributing cohorts")
            for field in ("health", "disease", "delta"):
                same(statistics.mean(float(x[field]) for x in by_study), overall[field])
            same(float(overall["disease"])-float(overall["health"]), overall["delta"])
            disease.append(dict(definition=definition, metric=metric, controls=expected[0], cases=expected[1],
                                mural_cells=expected[2], events_at_one_count=expected[3], health=float(overall["health"]),
                                periodontitis=float(overall["disease"]), difference_pp=float(overall["delta"]),
                                allocations=expected[4], nominal_p=float(overall["p"]), q_atlas=overall["q_atlas"]))

    # Compute discovery denominators only when the underlying counts are available.
    if reference:
        key = "inputs/discovery_classes.csv"
        with ZipFile(reference) as outer:
            if key in outer.namelist():
                raw = outer.read(key)
            else:
                with ZipFile(io.BytesIO(outer.read("oral-vascular-receptor-atlas/analysis.zip"))) as inner:
                    raw = inner.read(key)
        require(hashlib.sha256(raw).hexdigest() ==
                "e2b5d547a086c8ec260e63ab7083849cb3a0b6bab9741dc49b6917e671c47e90",
                "Discovery counts do not match the input manifest")
        classes = csv_rows(raw)
        for gene in ("RAMP2", "RAMP3"):
            selected = [x for x in classes if x["CALCRL"] == "1" and x[gene] == "1"]
            num = sum(int(x["n"]) for x in selected if x["class_group"] == EC)
            den = sum(int(x["n"]) for x in selected)
            require(0 <= num <= den and den > 0, "Invalid discovery counts")
            fraction("Discovery endothelial share of CALCRL + " + gene, num, den)
    else:
        print("Skipped two discovery fractions. Supply --reference to calculate them.")

    return {"paired_sensitivity.csv": contrasts, "depth_retention.csv": retention,
            "mural_disease.csv": disease, "denominators.csv": counts}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path, help="Data ZIP or extracted directory containing D2, D3 and D5")
    parser.add_argument("--reference", type=Path, help="Atlas input ZIP or its wrapper for the two discovery fractions")
    parser.add_argument("--output", type=Path, required=True, help="New directory for regenerated tables.")
    args = parser.parse_args()
    tables = compare(args.data, args.reference)
    args.output.mkdir(parents=True, exist_ok=False)
    for name, rows in tables.items():
        stream = io.StringIO()
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys(), lineterminator="\n")
        writer.writeheader()
        for row in rows:
            writer.writerow({k: format(v, ".9f") if isinstance(v, float) else v for k, v in row.items()})
        content = stream.getvalue()
        (args.output / name).write_bytes(content.encode())
        print(name, len(rows), "rows")


if __name__ == "__main__":
    main()
