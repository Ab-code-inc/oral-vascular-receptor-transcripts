"""Exploratory RNA contrasts using coded units and within-study permutations."""
from itertools import combinations
from models import model
import warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import binom, false_discovery_control

def read(name):
    path = Path("inputs") / (name + ".csv")
    return pd.read_csv(path.with_suffix(".csv.gz") if path.with_suffix(".csv.gz").exists() else path)

def save(x, name):
    x.to_csv(Path("results") / (name + ".csv"), index=False, float_format="%.12g")

def adjust(p):
    return false_discovery_control(np.asarray(p), method="bh")

def sign_p(positive, negative):
    return np.minimum(1, 2 * binom.cdf(np.minimum(positive, negative), positive + negative, .5))

def allocations(n, cases):
    indices = np.array(list(combinations(range(n), cases)))
    w = np.zeros((len(indices), n))
    w[np.arange(len(w))[:, None], indices] = 1
    return w / cases - (1 - w) / (n - cases)

def test_strata(frame, columns):
    # Hold cohort, chemistry, endpoints and recruited unit counts together.
    # Tests use marginal two-sided tail probabilities for each endpoint.
    studies, nulls, estimates, sizes = [], [], [], []
    for series, group in frame.groupby("series"):
        weights, pooled = [], []
        null = np.zeros((1, len(columns)))
        counts = np.zeros(4, int)
        for _, strata in group.groupby("chem"):
            if strata.case.nunique() < 2:
                continue
            sets = []
            for case in (0, 1):
                g = strata[strata.case == case].set_index("unit")
                assert g.index.is_unique
                matrix = g[columns].to_numpy()
                assert np.isfinite(matrix).all()
                sets.append(matrix)
                counts[case] += len(matrix)
                counts[2] += g.n.sum()
                if "events" in g:
                    counts[3] += g.events.sum()
            n0, n1 = map(len, sets)
            weight = n0*n1/(n0+n1)
            weights.append(weight)
            pooled.append([x.mean(axis=0) for x in sets])
            delta = allocations(n0+n1, n1) @ np.vstack(sets)
            null = (null[:, None, :] + weight*delta).reshape(-1, len(columns))
        if weights:
            studies.append(series)
            sizes.append(counts)
            nulls.append(null / sum(weights))
            estimates.append(np.average(pooled, axis=0, weights=weights))
    if len(studies) == 3:
        studies.append("Equal_study")
        estimates.append(np.mean(estimates, axis=0))
        sizes.append(np.sum(sizes, axis=0))
        joint = np.zeros((1, len(columns)))
        for null in nulls:
            joint = (joint[:, None, :] + null/3).reshape(-1, len(columns))
        nulls.append(joint)
    for study, obs, size, null in zip(studies, estimates, sizes, nulls):
        delta = obs[1] - obs[0]
        p = np.mean(np.abs(null) >= np.abs(delta) - 1e-10, axis=0)
        for j, metric in enumerate(columns):
            yield [study, metric, *size, *obs[:, j], delta[j], len(null), p[j]]

def permutation_tests():
    for kind, key in [("vessel", "group"), ("mural", "definition"), ("endo", "gate")]:
        rows = []
        for name, frame in read(kind + "_units").groupby(key):
            columns = [x for x in frame if x not in {key, "unit", "series", "chem", "case", "events", "n"}]
            for values in test_strata(frame, columns):
                rows.append([name] + values)
        data = pd.DataFrame(rows, columns=[key] + "series metric healthy_n disease_n cells pairs health disease delta permutations p".split())
        family = data.series == "Equal_study"
        if kind == "mural":
            family &= data.definition == "atlas"
        qfield = "q_atlas" if kind == "mural" else "q"
        data.loc[family, qfield] = adjust(data.loc[family, "p"])
        if kind == "vessel":
            data = data.drop(columns=["pairs"])
            save(data, "Vessel_family")
            d = data.query("group in ['Mural','Mural_gate','Mural_EC0'] and metric in ['art_pct','art_two','art_thin','art_noRERGL_pct','pericyte_pct','R1_pct','R1_two','R1_thin','contractile_two','R1_relative_contractile']")
            save(d, "Arterial_and_mural_markers")
        elif kind == "mural":
            save(data, "Mural_family")
            d = data.query("definition in ['atlas','receptor_blind','EC_zero','clean','contractile','atlas_no_smoker_filter'] and metric in ['RAMP1','CALCRL','pair','pair2counts','expected10','excess10','excess5','excess20','excess10_EC']")
            save(d, "Joint_detection")
        else:
            d = data.rename(columns=dict(metric="outcome", healthy_n="controls", disease_n="cases", cells="n", pairs="events", health="healthy"))
            save(d, "Endothelial_family")
            save(d[d.outcome == "difference"], "Disease_and_ACKR1")

def cell_subsets():
    rows = []
    for (series, group), d in read("coexpression").groupby(["series", "subset"]):
        def count(mask):
            return int(d.loc[mask, "cells"].sum())
        rows.append(dict(series=series, subset=group, n=d.cells.sum(), EC0=count(d.ec == 0),
                         EC2=count(d.ec >= 2), FB2=count(d.fb >= 2), MU2=count(d.mu >= 2),
                         contractile2=count(d.con >= 2), median_depth=np.median(np.repeat(d.n.to_numpy(), d.cells.to_numpy()))))
    save(pd.DataFrame(rows), "Cell_assignment")
    # Shared donors preclude treating pairs as independent observations.
    rows = []
    for keys, d in read("overlap").groupby(["series", "gate", "model"]):
        cols = ["R1", "pair", "overlap"]
        rows.append([*keys, len(d), *np.average(d[cols], weights=d.weight, axis=0)])
    x = pd.DataFrame(rows, columns=["series", "gate", "model", "pairs", *cols])
    y = x.groupby(["gate", "model"], as_index=False)[cols].mean().assign(series="Equal_study")
    save(pd.concat([x, y]), "Matching")

def pseudobulk():
    # Control the two FDR families separately, starting at gene-level model P values.
    x = model("pseudobulk")
    for method in ("voom", "QL"):
        x[method+"_q"] = x.groupby("group")[method+"_p"].transform(adjust)
    cols = "group gene voom_logFC lower upper voom_p voom_q QL_logFC QL_p QL_q".split()
    save(x[cols], "Donor_transcriptome")
    targets = "RERGL CASQ2 KCNAB1 MYH11 ACTA2 TAGLN CNN1 CALCRL RAMP1 RAMP2 RAMP3".split()
    save(x.loc[x.gene.isin(targets), cols], "Donor_expression")

def phenotypes():
    # Each input row is a within-unit median across applicable strata.
    df = read("contrasts")
    factors = ["series","definition","lineage","marker","method","unit"]
    assert not df.duplicated(factors).any()
    x = df.melt(id_vars=factors, var_name="metric")
    full = x.series.str.startswith("GSE") & x.definition.eq("cell") & x.method.eq("standard")
    x = x.loc[full | x.metric.isin(["log_RAMP1","log_RAMP2","log_RAMP3","logratio32"])]
    t = x[x.series.str.startswith("GSE")].assign(series="Primary")
    fields = factors[:-1] + ["metric"]
    rows = []
    for keys, group in pd.concat([x, t]).groupby(fields):
        y = group.value.to_numpy()
        y = y[np.isfinite(y)]
        p = sign_p((y > 1e-10).sum(), (y < -1e-10).sum())
        rows.append([*keys, len(y), (y > 1e-9).sum(), np.median(y), *np.quantile(y, [.25, .75]), p])
    d = pd.DataFrame(rows, columns=fields + "n positive median q25 q75 p".split())
    family = (d.series == "Primary") & (d.definition == "cell") & (d.method == "standard") & (d.n >= 10)
    d.loc[family, "q"] = adjust(d.loc[family, "p"])
    save(d[family], "Phenotype_family")
    choice = d.query("marker in ['arterial','ACKR1','selectins','capillary','adhesion','annotated_venous','annotated_SMC_vs_PC'] and method in ['standard','clean','genes','strong_ACK','selectin_0','selectin_1','within_venous'] and definition in ['cell','gate'] and metric in ['log_RAMP2','log_RAMP3','log_RAMP1','logratio32'] and (series in ['Primary','Barnett_ec','Barnett_mural'] or (marker in ['ACKR1','arterial'] and method=='standard' and definition=='cell'))")
    save(choice, "Within_donor")

def marker_search():
    pairs = pd.read_csv("inputs/marker_pairs.csv.gz", keep_default_na=False)
    roster = read("mural_design").query("group == 'Mural'").set_index("unit")
    assert roster.index.is_unique
    with np.load("inputs/marker_residuals.npz", allow_pickle=False) as data:
        units, r = data["unit"], data["rho"]
    assert r.shape == (len(pairs), len(roster))
    assert set(units) == set(roster.index) and not pairs.duplicated().any()
    cohort = roster.loc[units,"series"].to_numpy()
    # Each observation is a depth-residualised correlation within one donor.
    # A tie contributes to the number measured but neither directional count.
    stats = {}
    for stage, use in [("discovery",cohort=="GSE164241"), ("followup",cohort!="GSE164241"),
                       ("study2",cohort=="GSE283882"), ("study3",cohort=="GSE299838")]:
        z = r[:,use]
        if stage in ("discovery","followup"):
            stats[stage+"_negative"] = (z < -1e-10).sum(axis=1)
        stats[stage+"_n"] = np.isfinite(z).sum(axis=1)
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore", message="All-NaN slice encountered")
            stats[stage+"_median_r"] = np.nanmedian(z, axis=1)
        stats[stage+"_positive"] = (z > 1e-10).sum(axis=1)
    a = pd.concat([pd.DataFrame(stats),pairs],axis=1)
    assert a.discovery_n.ge(12).all()
    for stage in ("discovery", "followup"):
        a[stage + "_p"] = sign_p(a[stage+"_positive"], a.pop(stage+"_negative"))
    a["discovery_q"] = adjust(a.discovery_p)
    take = a.discovery_q.le(.05) & a.discovery_median_r.abs().ge(.05)
    a.loc[take, "followup_q"] = adjust(a.loc[take, "followup_p"])
    a["consistent"] = (take & a.followup_q.le(.05) & a.followup_n.ge(9) &
                       a.study2_n.ge(2) & a.study3_n.ge(4) &
                       (a.study2_median_r*a.discovery_median_r > 0) &
                       (a.study3_median_r*a.discovery_median_r > 0))
    a["weakest_abs_r"] = a[["discovery_median_r","study2_median_r","study3_median_r"]].abs().min(axis=1)
    a = a.sort_values(["consistent", "weakest_abs_r", "gene"], ascending=[False, False, True])
    counts = a.groupby(["lineage","anchor"]).agg(screened=("gene","size"), tested_again=("followup_q","count"), passed=("consistent","sum")).reset_index()
    subset = a.query("(anchor=='RAMP1' and gene in ['RERGL','CASQ2','KCNAB1']) or (anchor in ['RAMP3','RAMP2'] and gene=='ACKR1')")
    save(counts.merge(subset, on=["lineage", "anchor"], how="left"), "Marker_selection")
    save(a[a.consistent], "Consistent_markers")
    save(a, "Marker_screen")

permutation_tests()
cell_subsets()
pseudobulk()
phenotypes()
marker_search()
