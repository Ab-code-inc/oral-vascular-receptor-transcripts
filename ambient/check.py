"""Recalculate both DecontX tables from coded event counts and verify D1."""
import argparse
import io
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd

MODELS = ["raw", "separate", "grouped"]
ENDPOINTS = ["pair1", "pair2", "pair3", "triple"]
KEY = ["unit_key", "scope", "model"]
COUNTS = ["cells", "RAMP1", *ENDPOINTS]


def require(ok, message):
    if not ok:
        raise ValueError(message)


def indexed(df):
    require(list(df) == KEY + COUNTS, "Unexpected tally columns")
    t = df.set_index(KEY).sort_index()
    require(t.index.is_unique, "Duplicate tally rows")
    require(all(pd.api.types.is_integer_dtype(x) for x in t.dtypes), "Non-integer counts")
    require((t.cells >= 20).all() and (t >= 0).all().all(), "Invalid counts or denominators")
    require(t.iloc[:, 1:].le(t.cells, axis=0).all().all(), "Count exceeds denominator")
    require((t.pair1 <= t.RAMP1).all() and (t.triple <= t[["pair2", "pair3"]].min(axis=1)).all()
            and (t.pair2 + t.pair3 - t.triple <= t.cells).all(), "Inconsistent overlap")
    require(t.cells.groupby(level=[0, 1]).nunique().eq(1).all(), "Changing cell sets")
    return t


def check_raw(t, units, cells):
    # Recount primary events from the original measurements, excluding normalized data.
    u = units[(units.endothelial_cells >= 20) & (units.cohort != "GSE185222")].copy()
    v = cells[cells.unit_key.isin(u.index)]
    require(len(v) == 54897 and len(u) == 63 and u.cohort.nunique() == 9, "Eligibility mismatch")
    c, r1, r2, r3 = (v[k] >= 1 for k in ("CALCRL", "RAMP1", "RAMP2", "RAMP3"))
    flags = pd.DataFrame(dict(cells=1, RAMP1=r1, pair1=c & r1, pair2=c & r2,
                              pair3=c & r3, triple=c & r2 & r3))
    raw = flags.groupby(v.unit_key).sum().sort_index()
    pd.testing.assert_frame_equal(raw, t.xs(("endothelial", "raw"), level=(1, 2)))
    require(raw.cells.eq(u.endothelial_cells).all(), "Endothelial denominator mismatch")
    return u.sort_index()


def calculate(t, units):
    ec = t.xs("endothelial", level="scope")
    e = units[["tissue", "cohort", "endothelial_cells"]].copy()
    freq = ec[ENDPOINTS].div(ec.cells, axis=0) * 100
    require(len(freq) == 189 and not freq.unstack().isna().any().any(), "Missing estimates")
    for col, name in zip(ENDPOINTS, ["CALCRL_RAMP1", "CALCRL_RAMP2", "CALCRL_RAMP3", "triple"]):
        for model in MODELS:
            e[f"{name}_{model}_pct"] = freq[col].xs(model, level="model")

    def rates(scope):
        d = t.xs(scope, level="scope").copy()
        d["either"] = d.pair2 + d.pair3 - d.triple
        return d[["pair1", "either", "RAMP1"]].div(d.cells, axis=0) * 100

    # Positive differences favour mural cells for RAMP1 and endothelium for either RAMP2 or RAMP3.
    delta = rates("paired_mural") - rates("paired_ec")
    delta["either"] *= -1
    require(len(delta) == 126 and not delta.isna().any().any() and len(t) == 441,
            "Unexpected paired cell sets")
    ids = delta.index.get_level_values(0).unique()
    paired = pd.DataFrame(index=ids)
    paired["tissue"] = units.tissue.replace({"pulp": "healthy pulp"}).reindex(ids)
    extra = ["X01", "X02", "X03"]
    paired.loc[extra, "tissue"] = "pulpitis"
    require(paired.tissue.value_counts().to_dict() == {"gingiva": 29, "healthy pulp": 11,
                                                       "pulpitis": 3}, "Wrong paired samples")
    for col, name in zip(delta, ["CALCRL_RAMP1", "CALCRL_RAMP2or3", "RAMP1"]):
        for model in MODELS:
            values = delta[col].xs(model, level="model")
            absent = set(extra) if model == "grouped" else set()
            require(set(ids) - set(values.index) == absent, "Missing or extra paired estimates")
            paired[f"{name}_{model}_pp"] = values
    return e, paired, freq, delta


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("data", type=Path, help="Intact Supplementary Data ZIP")
    ap.add_argument("software", type=Path, help="Intact Supplementary Software ZIP")
    ap.add_argument("output", type=Path, help="New output directory")
    ap.add_argument("--refit", type=Path, help="Optional tallies from refit.R")
    args = ap.parse_args()
    with ZipFile(args.software) as z:
        def table(name):
            return pd.read_csv(io.BytesIO(z.read("01_Checks/inputs/" + name)),
                               compression="gzip" if name.endswith(".gz") else None)
        units = table("units.csv").set_index("unit_key")
        require(units.index.is_unique, "Duplicate sample codes")
        cells = table("endothelial.csv.gz")
        t = indexed(pd.read_csv(io.BytesIO(z.read("09_Ambient_RNA/events.csv"))))
    if args.refit:
        pd.testing.assert_frame_equal(t, indexed(pd.read_csv(args.refit)))
        print("All refitted counts match the distributed tallies.")
    u = check_raw(t, units, cells)
    e, paired, freq, delta = calculate(t, u)
    with ZipFile(args.data) as z:
        wb = io.BytesIO(z.read("D1_Endothelial_detection.xlsx"))
    for name, result in [("DecontX endothelial", e), ("DecontX paired", paired)]:
        source = pd.read_excel(wb, sheet_name=name, header=4, index_col=0, engine="openpyxl")
        pd.testing.assert_frame_equal(result.sort_index(), source.sort_index(), check_dtype=False,
                                      check_exact=False, rtol=0, atol=1e-8)
    summary = freq.groupby(level="model").median().loc[MODELS]
    summary["samples"] = freq.groupby(level="model").size()
    both = (freq.pair2 > freq.pair1) & (freq.pair3 > freq.pair1)
    summary["both_higher"] = both.groupby(level="model").sum()
    tissue = paired.tissue.reindex(delta.index.get_level_values(0)).to_numpy()
    signs = delta.gt(1e-9).groupby([tissue, delta.index.get_level_values(1)]).sum()
    signs.index.names = ["tissue", "model"]
    signs.insert(0, "donors_or_samples", delta.groupby([tissue, delta.index.get_level_values(1)]).size())
    args.output.mkdir(parents=True, exist_ok=False)
    for name, f in [("endothelial", e), ("paired", paired), ("medians_pct", summary),
                    ("positive_differences", signs)]:
        f.to_csv(args.output / (name + ".csv"), na_rep="NA")
    print(summary.round(5).to_string())
    print(signs.to_string())
    print("Both DecontX sheets verified.")


if __name__ == "__main__":
    main()
