"""RNA detection by sample, aggregate disease models, held-out interaction and calibration tests."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import spearmanr, pearsonr, false_discovery_control
from models import model
from sklearn.pipeline import make_pipeline
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score

ROOT = Path(__file__).resolve().parent
O = ROOT / "results"
O.mkdir(exist_ok=True)


def read(k):
    return pd.read_csv(ROOT / "inputs" / k)


def save(x, k):
    pd.DataFrame(x).to_csv(
        O / (k + ".csv"), index=False, float_format="%.12g", lineterminator="\n"
    )


def ratio(x, y):
    return x / y if y else np.nan


disc = "GSE164241 + GSE152042"
u = read("units.csv")
u["eligible"] = u.endothelial_cells.ge(20)
e = read("endothelial.csv.gz").merge(u, on="unit_key", validate="many_to_one")
assert len(u) == 67 and u.eligible.sum() == 64
e = e[e.eligible].copy()
ramps = ["RAMP1", "RAMP2", "RAMP3"]

# Independent co-detection by depth strata within each unit.
c = []
signatures = []
for unit, g in e.groupby("unit_key"):
    n = len(g)
    cohort = g.cohort.iloc[0]
    tissue = g.tissue.iloc[0]
    assert n == g.endothelial_cells.iloc[0]
    norm = cohort == "GSE185222"
    d = g.total_counts.to_numpy()
    nb = 1 if norm else min(10, max(1, n // 25))
    s = (
        np.searchsorted(np.quantile(d, np.linspace(0, 1, nb + 1)[1:-1]), d, side="right")
        if nb > 1 and np.unique(d).size > 1
        else np.zeros(n, dtype=int)
    )
    x = g[["CALCRL", *ramps]]
    present = x.gt(0) if norm else x.ge(1)
    row = dict(unit_key=unit, tissue=tissue, cohort=cohort, n=n)
    row.update(((k, 100 * present[k].mean()) for k in present.columns))
    a = present.CALCRL.to_numpy()
    for k in ramps:
        b = present[k].to_numpy()
        obs = int((a & b).sum())
        aa = np.bincount(s, weights=a)
        bb = np.bincount(s, weights=b)
        nn = np.bincount(s)
        f = nn > 0
        ed = sum(aa[f] * bb[f] / nn[f])
        er = a.sum() * b.sum() / n
        c.append(
            dict(
                tissue=tissue,
                cohort=cohort,
                unit_key=unit,
                pair="CALCRL+" + k,
                n_cells=n,
                bins=len(nn[f]),
                cells_with_pair=obs,
                expected_count=ed,
                pct_observed=100 * obs / n,
                pct_marginal_expected=100 * er / n,
                pct_expected_within_depth_bins=100 * ed / n,
                observed_over_expected=ratio(obs, ed),
            )
        )
        row["CALCRL_" + k] = 100 * obs / n
    signatures.append(row)
d = pd.DataFrame(c)
save(d, "Depth_by_unit")
o = []
for levels in [["tissue", "pair"], ["tissue", "cohort", "pair"]]:
    for key, g in d.groupby(levels):
        row = dict(zip(levels, key))
        row.setdefault("cohort", "All")
        row.update(
            units=len(g),
            n_ratios=g.observed_over_expected.count(),
            observed_median=g.pct_observed.median(),
            marginal_median=g.pct_marginal_expected.median(),
            depth_expected_median=g.pct_expected_within_depth_bins.median(),
            median_unit_ratio=g.observed_over_expected.median(),
            pooled_ratio=ratio(g.cells_with_pair.sum(), g.expected_count.sum()),
            cells=g.n_cells.sum(),
            positive=g.cells_with_pair.sum(),
        )
        o.append(row)
save(o, "Depth_summary")
results = pd.DataFrame(signatures).merge(
    u[["unit_key", "unit_type"]], on="unit_key", validate="one_to_one"
)
cols = ["CALCRL", *ramps, *["CALCRL_" + k for k in ramps]]
save(results, "Endothelial_units")
out = []
z = results[
    (results.unit_type == "donor") & ~results.cohort.isin(["GSE171213", "GSE283882", "GSE185222"])
]
for label, g in [
    ("all", results),
    ("periodontal only", results[results.tissue == "gingiva"]),
    ("pulp only", results[results.tissue == "pulp"]),
    (
        "periodontal excluding mixed tissue",
        results[(results.tissue == "gingiva") & (results.cohort != "GSE171213")],
    ),
    ("restricted oral", z),
    ("restricted periodontal", z[z.tissue == "gingiva"]),
    ("restricted pulp", z[z.tissue == "pulp"]),
]:
    r = dict(
        scope=label,
        units=len(g),
        cells=g.n.sum(),
        higher_RAMP2_and_RAMP3=((g.RAMP1 < g.RAMP2) & (g.RAMP1 < g.RAMP3)).sum(),
        higher_pair_RAMP2_and_RAMP3=(
            (g.CALCRL_RAMP1 < g.CALCRL_RAMP2) & (g.CALCRL_RAMP1 < g.CALCRL_RAMP3)
        ).sum(),
    )
    for k in cols:
        r["median_" + k] = g[k].median()
    out.append(r)
save(out, "Atlas_restrictions")

# Assignment, cell mix and count sensitivities.
p = read("class_patterns.csv").merge(u, on="unit_key", validate="many_to_one")
p = p[p.tissue == "gingiva"].copy()
p["pair"] = p.cells * ((p.CALCRL > 0) & (p.RAMP1 > 0))
p["both_two"] = p.cells * ((p.CALCRL >= 2) & (p.RAMP1 >= 2))
mural = p.cell_class.eq("Mural")
epi = p.cell_class.eq("Epithelial")
p["supported"] = p.pair * (mural & p.mural_markers.gt(0) | epi & p.epithelial_markers.gt(0))
no_mixing = (
    p.endothelial_markers.eq(0)
    & p.immune_marker.eq(0)
    & (mural & p.epithelial_markers.eq(0) | epi & p.mural_markers.eq(0))
)
p["supported_no_conflict"] = p.supported * no_mixing
metrics = ["cells", "pair", "both_two", "supported", "supported_no_conflict"]
units = (
    p.groupby(["cohort", "unit_key", "unit_type", "eligible", "cell_class"])[metrics]
    .sum()
    .reset_index()
)
units["positive_pct"] = 100 * units.pair / units.cells
units["share_of_pairs_pct"] = 100 * units.pair / units.groupby("unit_key").pair.transform("sum")
for k in ["supported", "supported_no_conflict"]:
    units.loc[~units.cell_class.isin(["Mural", "Epithelial"]), k] = np.nan
save(units, "Class_by_unit")
vals = []
classes = []
pools = list(p.groupby("cohort")) + [
    ("external four", p[p.cohort != disc]),
    ("external eligible", p[(p.cohort != disc) & p.eligible]),
    ("external excluding GSE299838", p[~p.cohort.isin([disc, "GSE299838"])]),
    ("all", p),
]
for name, g in pools:
    a = g.groupby("cell_class")[metrics].sum().reindex(["Mural", "Epithelial"], fill_value=0)
    summary = dict(
        cohort=name,
        units=g.unit_key.nunique(),
        cells=g.cells.sum(),
        all_pairs=g.pair.sum(),
        both_two=g.both_two.sum(),
    )
    for cls, row in a.iterrows():
        key = cls.lower()
        summary.update({key + "_" + k: row[k] for k in metrics})
        summary[key + "_pct_of_class"] = 100 * ratio(row.pair, row.cells)
        summary[key + "_pct_of_pairs"] = 100 * ratio(row.pair, g.pair.sum())
    vals.append(summary)
    for cls, row in g.groupby("cell_class")[metrics].sum().iterrows():
        classes.append(
            dict(
                cohort=name,
                cell_class=cls,
                cells=row.cells,
                paired=row.pair,
                within_class_pct=100 * ratio(row.pair, row.cells),
                share_of_pairs_pct=100 * ratio(row.pair, g.pair.sum()),
                both_two=row.both_two,
            )
        )
save(classes, "Class_by_cohort")
d = pd.DataFrame(vals)
save(d, "Mural_sensitivity")
leave = []
for k in p.unit_key.unique():
    g = p[p.unit_key == k]
    pool = disc if g.cohort.iloc[0] == disc else "external four"
    q = p[(p.unit_key != k) & ((p.cohort == disc) == (pool == disc))]
    r = dict(pool=pool, omitted=k, all_pairs=q.pair.sum())
    for cls in ["Mural", "Epithelial"]:
        r[cls + "_pct"] = 100 * ratio(q[q.cell_class == cls].pair.sum(), q.pair.sum())
    leave.append(r)
save(leave, "Class_leave_one_unit_out")

# Matched cell-class rates and marker sensitivity checks.
paired = units[units.cell_class.isin(["Mural", "Epithelial"])].pivot(
    index=["cohort", "unit_key"], columns="cell_class", values=["cells", "positive_pct"]
)
paired.columns = ["_".join(x) for x in paired.columns]
paired = paired.reset_index()
paired["both_20"] = (paired.cells_Mural >= 20) & (paired.cells_Epithelial >= 20)
paired["difference_pp"] = paired.positive_pct_Mural - paired.positive_pct_Epithelial
save(paired, "Within_unit_class_rates")
end = p[(p.cell_class == "Endothelial") & p.eligible]
out = []
for name, g in [("all", end), *list(end.groupby("cohort"))]:
    for rule, keep in [
        ("original", g.cells.gt(0)),
        ("exclude_mural_markers", g.mural_markers.eq(0)),
        (
            "support_endothelial_no_competing_markers",
            g.endothelial_markers.gt(0)
            & g.mural_markers.eq(0)
            & g.epithelial_markers.eq(0)
            & g.immune_marker.eq(0),
        ),
    ]:
        z = g[keep]
        r = z.RAMP1.gt(0)
        out.append(
            dict(
                cohort=name,
                rule=rule,
                cells=z.cells.sum(),
                positive_RAMP1=z.loc[r, "cells"].sum(),
                positive_pair=z.pair.sum(),
                within_class_pct=100 * ratio(z.pair.sum(), z.cells.sum()),
            )
        )
save(out, "Endothelial_marker_sensitivity")

# Disease counts and cross-cohort sign checks.
a = read("discovery_design.csv").groupby(["chemistry", "condition"]).size().reset_index(name="n")
assert a.n.sum() == 18
k = a.groupby(["chemistry", "condition"]).n.sum().unstack()
cases = k.periodontitis
controls = k.control
auroc = (cases.v3 * controls.v2 + 0.5 * (cases * controls).sum()) / (cases.sum() * controls.sum())
d = model("disease")
for contrast in ("condition_only", "condition_adjusted", "chemistry"):
    d["q_"+contrast] = false_discovery_control(d["p_"+contrast])
save(d, "Endothelial_discovery")
un = d.q_condition_only.lt(0.05)
ad = d.q_condition_adjusted.lt(0.05)
save(
    [
        dict(
            genes=len(d),
            unadjusted=un.sum(),
            adjusted=ad.sum(),
            both=(un & ad).sum(),
            lost=(un & ~ad).sum(),
            new=(~un & ad).sum(),
            kit_only_AUROC=auroc,
        )
    ],
    "Kit",
)
r = []
for name in ["external", "external_no_smokers"]:
    independent = model(name)
    independent["q_independent"] = false_discovery_control(independent.p_independent)
    save(independent, "Replication_all" if name=="external" else "Replication_no_smokers")
    if name == "external":
        all_external = independent
    q = d.merge(independent, on="gene", validate="one_to_one")
    pre = q.q_condition_only.lt(0.05)
    post = q.q_condition_adjusted.lt(0.05)
    for label, mask, x in [
        ("retained", pre & post, "logFC_condition_only"),
        ("lost", pre & ~post, "logFC_condition_only"),
        ("retained_adjusted_sign", pre & post, "logFC_condition_adjusted"),
        ("new", ~pre & post, "logFC_condition_adjusted"),
        ("all_adjusted", post, "logFC_condition_adjusted"),
    ]:
        z = q[mask]
        s = z[x] * z.logFC_independent > 0
        r.append(
            dict(
                analysis=name,
                group=label,
                n=len(z),
                same_sign=s.sum(),
                pct_same_sign=100 * s.mean(),
                same_sign_nominal=(s & z.p_independent.lt(0.05)).sum(),
                same_sign_FDR=(s & z.q_independent.lt(0.05)).sum(),
            )
        )
save(r, "Disease_direction")
genes = ["CALCRL", "RAMP1", "RAMP2", "RAMP3", "ADM", "CALCA", "CALCB"]
fields = ["gene", "logFC_condition_only","q_condition_only","logFC_condition_adjusted","q_condition_adjusted"]
save(d.loc[d.gene.isin(genes),fields].merge(all_external, on="gene", how="left", validate="one_to_one"),
     "Disease_coefficients")


# GPCR-held-out protein benchmarks.
d = read("interaction_features.csv")
out = []
pred = []
for status in ["lit", "interaction"]:
    g = d.dropna(subset=[status]).reset_index(drop=True)
    x = g[["coexp_pair", "cooccur_pair"]].values
    y = g[status].astype(int).values
    labs = g.gpcr.to_numpy()
    prob = np.zeros(len(g))
    fold = np.zeros(len(g), dtype=int)
    for j, (a, b) in enumerate(GroupKFold(5).split(x, groups=labs), start=1):
        assert not set(labs[a]) & set(labs[b])
        m = make_pipeline(StandardScaler(), LogisticRegression(max_iter=2000))
        prob[b] = m.fit(x[a], y[a]).predict_proba(x[b])[:, 1]
        fold[b] = j
    assert all(fold)
    auc = roc_auc_score(y, prob)
    diff = prob[y == 1, None] - prob[None, y == 0]
    assert abs(auc - ((diff > 0).mean() + 0.5 * (diff == 0).mean())) < 1e-10
    pred.append(
        pd.DataFrame(dict(endpoint=status, gpcr=g.gpcr, ramp=g.ramp, group=fold, label=y, p=prob))
    )
    out.append(
        dict(endpoint=status, pairs=len(y), positives=y.sum(), gpcrs=len(set(labs)), AUROC=auc)
    )
save(out, "Protein_benchmark")
save(pd.concat(pred), "Protein_predictions")

# Parent-linked contrasts and calibration.
a = read("assay_pairs.csv")
values = read("measurements.csv").set_index("record_id").value
a["delta_ecd"] = a.ecd_id.map(values) - a.ecd_parent_id.map(values)
a["delta_functional"] = a.functional_id.map(values) - a.functional_parent_id.map(values)
a["same_direction"] = a.delta_ecd * a.delta_functional > 0
a["always_positive_correct"] = a.delta_functional > 0
save(a, "Assay_signs")
save(
    [
        dict(
            n=len(a),
            ECD_positive=(a.delta_ecd > 0).sum(),
            functional_positive=(a.delta_functional > 0).sum(),
            same_direction=a.same_direction.sum(),
            always_positive_correct=a.always_positive_correct.sum(),
            Pearson_r=pearsonr(a.delta_ecd, a.delta_functional).statistic,
            distinct_parents=a.ecd_parent_id.nunique(),
        )
    ],
    "Assay_control",
)
z = read("calibration.csv")
x = -z.delta_REU.to_numpy()
y = (z.mutant.map(values) - z.parent.map(values)).to_numpy()
rho = spearmanr(x, y).statistic
checks = []
forecasts = []
for key in ["mutation_background", "scaffold_family"]:
    groups = z[key].to_numpy()
    linear = np.zeros(len(x))
    avg = np.zeros(len(x))
    for grp in np.unique(groups):
        tst = groups == grp
        trn = ~tst
        fit = np.column_stack((np.ones(len(x)), x))
        beta = np.linalg.lstsq(fit[trn], y[trn], rcond=None)[0]
        linear[tst] = fit[tst] @ beta
        avg[tst] = y[trn].mean()
    forecasts.append(
        pd.DataFrame(
            dict(
                split=key,
                case=z.case,
                held_out_group=groups,
                measured=y,
                linear=linear,
                training_mean=avg,
            )
        )
    )
    checks.append(
        dict(
            split=key,
            k=len(set(groups)),
            effects=len(y),
            spearman=rho,
            linear_MAE=np.abs(y - linear).mean(),
            mean_MAE=np.abs(y - avg).mean(),
            linear_sign_matches=(y * linear > 0).sum(),
            mean_sign_matches=(y * avg > 0).sum(),
        )
    )
save(checks, "Calibration")
save(pd.concat(forecasts), "Calibration_predictions")
