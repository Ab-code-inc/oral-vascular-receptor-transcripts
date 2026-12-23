"""Co-detection at one, two and three counts in qualifying endothelial samples.
"""

from pathlib import Path
from collections import defaultdict
import gzip, csv

src = Path("inputs")
dest = Path("results/Endothelial_thresholds.csv")
with (src / "units.csv").open() as f:
    units = {r["unit_key"]: r for r in csv.DictReader(f) if int(r["endothelial_cells"]) >= 20}
assert len(units) == 64
counts = defaultdict(list)
genes = ["CALCRL", "RAMP1", "RAMP2", "RAMP3"]
with gzip.open(src / "endothelial.csv.gz", "rt") as f:
    for r in csv.DictReader(f):
        if r["unit_key"] in units:
            counts[r["unit_key"]].append(tuple(float(r[k]) for k in genes))
rows = []
for key, u in sorted(units.items()):
    cells = counts[key]
    assert len(cells) == int(u["endothelial_cells"])
    normalised = u["cohort"] == "GSE185222"
    for n in [1] if normalised else [1, 2, 3]:
        hits = [tuple(g > 0 if normalised else g >= n for g in cell) for cell in cells]
        singles = [sum(r[j] for r in hits) for j in (1, 2, 3)]
        pairs = [sum(r[0] and r[j] for r in hits) for j in (1, 2, 3)]

        def decision(k):
            return "higher" if min(k[1:]) > k[0] else "tie" if min(k[1:]) == k[0] else "reversal"

        rows.append(
            [
                key,
                u["unit_type"],
                u["tissue"],
                u["cohort"],
                len(cells),
                "positive" if normalised else n,
                *singles,
                *pairs,
                decision(singles),
                decision(pairs),
            ]
        )
with dest.open("x", newline="", encoding="utf-8") as f:
    w = csv.writer(f, lineterminator="\n")
    w.writerow(
        [
            "unit_key",
            "unit_type",
            "tissue",
            "cohort",
            "cells",
            "threshold",
            "n_RAMP1",
            "n_RAMP2",
            "n_RAMP3",
            "n_CALCRL_RAMP1",
            "n_CALCRL_RAMP2",
            "n_CALCRL_RAMP3",
            "individual_RAMP2_and_3_vs_1",
            "paired_RAMP2_and_3_vs_1",
        ]
    )
    w.writerows(rows)

from statistics import median

out = Path("results")
with (src / "units.csv").open() as file:
    units = {r["unit_key"]: r for r in csv.DictReader(file) if r["tissue"] == "gingiva"}
counts = defaultdict(lambda: [0, 0, 0])
with (src / "class_patterns.csv").open() as file:
    for r in csv.DictReader(file):
        k = r["unit_key"]
        c = r["cell_class"]
        if k not in units or c not in ("Mural", "Endothelial"):
            continue
        n = int(r["cells"])
        pair = min(float(r["RAMP1"]), float(r["CALCRL"]))
        for t in (0, 1, 2):
            if pair >= t:
                counts[k, c][t] += n

rows = []
for k, r in sorted(units.items()):
    m, e = counts[k, "Mural"], counts[k, "Endothelial"]
    assert e[0] == int(r["endothelial_cells"])
    if min(m[0], e[0]) < 20:
        continue
    for t in (1, 2):
        delta = 100 * (m[t] / m[0] - e[t] / e[0])
        rows.append([r["cohort"], k, r["unit_type"], t, m[0], m[t], e[0], e[t], delta])
with (out / "Vessel_wall_pairs.csv").open("w", newline="") as file:
    w = csv.writer(file)
    w.writerow(
        [
            "cohort",
            "sample",
            "unit_type",
            "minimum_counts_each",
            "mural_cells",
            "mural_pairs",
            "endothelial_cells",
            "endothelial_pairs",
            "mural_minus_endothelial_pp",
        ]
    )
    w.writerows(rows)

summary = []
for label in ["All", "Discovery", "Independent"] + sorted(set(r["cohort"] for r in units.values())):
    for t in (1, 2):
        disc = "GSE164241 + GSE152042"
        d = [a[-1] for a in rows if a[3] == t and
             (label in ["All", a[0]] or (label == "Discovery" and a[0] == disc)
              or (label == "Independent" and a[0] != disc))]
        if d:
            summary.append([label, t, len(d), sum(x > 0 for x in d), d.count(0),
                            sum(x < 0 for x in d), median(d)])
with (out / "Vessel_wall.csv").open("w", newline="") as file:
    w = csv.writer(file)
    w.writerow(["cohort", "threshold", "units", "higher", "equal", "lower", "median_difference_pp"])
    w.writerows(summary)

import pandas as pd
from scipy.stats import wilcoxon


x = pd.read_csv(src / "class_patterns.csv")
u = pd.read_csv(src / "units.csv").set_index("unit_key")
pairs = u.loc[u.endothelial_cells >= 20, ["tissue", "unit_type"]].copy()
for cell in ("Endothelial", "T_NK"):
    a = x.loc[x.cell_class == cell].copy()
    a["positive"] = a.cells * (a.RAMP1 > 0)
    g = a.groupby("unit_key")[["cells", "positive"]].sum()
    pairs[cell + "_n"] = g.cells
    pairs[cell + "_pct"] = 100 * g.positive / g.cells
pairs = pairs.loc[(pairs.Endothelial_n >= 20) & (pairs.T_NK_n >= 20)].copy()
pairs["difference_pp"] = pairs.Endothelial_pct - pairs.T_NK_pct
tests = []
for tissue, b in pairs.groupby("tissue"):
    d = b.difference_pp
    result = wilcoxon(d[d != 0], alternative="two-sided")

    tests.append(dict(tissue=tissue, units=len(b), Endothelial_pct=b.Endothelial_pct.median(),
                      T_NK_pct=b.T_NK_pct.median(), W=result.statistic, p=result.pvalue))
pairs.to_csv(out / "Paired_detection.csv", float_format="%.12g")
pd.DataFrame(tests).to_csv(out / "Paired_Wilcoxon.csv", index=False)
