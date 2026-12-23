"""Tissue and depth sensitivities in the oral and coronary samples."""
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import beta, wilcoxon

def data(name):
    return pd.read_csv(Path("inputs") / (name + ".csv"))

def save(frame, name):
    frame.to_csv(Path("results") / (name + ".csv"), index=False, float_format="%.12g")

def upper_bounds():
    # One-sided 95% binomial upper limits and hypothetical capture multipliers.
    d = pd.read_csv("results/Endothelial_thresholds.csv")
    d = d[d.threshold.astype(str).isin(["1", "positive"])].copy()
    n = d.cells
    k = d.n_CALCRL_RAMP1
    upper = beta.ppf(.95, k+1, n-k)
    def multiplier(goal):
        return np.maximum(1, np.log1p(-goal)/np.log1p(-upper))
    b = d[["tissue", "cohort", "unit_key"]].copy()
    b["endothelial_cells"] = n
    for i in range(1, 4):
        b[f"cells_CALCRL_RAMP{i}"] = d[f"n_CALCRL_RAMP{i}"]
    b["pct_CALCRL_RAMP1"] = 100*k/n
    b["pct_CALCRL_RAMP1_upper95"] = 100*upper
    b["pct_CALCRL_RAMP2"] = 100*d.n_CALCRL_RAMP2/n
    b["fold_to_reach_5pct"] = multiplier(.05)
    b["fold_to_equal_RAMP2_pair"] = multiplier(d.n_CALCRL_RAMP2/n)
    save(b, "Capture_bounds")

def classes():
    x = data("discovery_classes")
    rows = []
    for gene in ["RAMP1", "RAMP2", "RAMP3"]:
        g = x[(x.CALCRL == 1) & (x[gene] == 1)].groupby("class_group").n.sum()
        for label, n in g.items():
            rows.append([gene, label, n, g.sum(), 100*n/g.sum()])
    save(pd.DataFrame(rows, columns=["pair","cell_group","n","total","percent"]), "Discovery_origins")
    f = data("fibroblast")
    save(pd.DataFrame([dict(units=len(f), median_ADM_CPM=(1e6*f.ADM/f.total_counts).median())]), "Fibroblast_ADM")
    p = data("pulp_classes")
    y = p.assign(ramp1_positive=p.n*p.RAMP1).groupby("cell_class", as_index=False).agg(cells=("n","sum"), ramp1_positive=("ramp1_positive","sum"))
    y["share_positive_pct"] = 100*y.ramp1_positive/y.ramp1_positive.sum()
    save(y, "Pulp_origins")
    rows = []
    for label, d in p[p.reference].groupby("cell_class"):
        for gene in ["CALCRL", "RAMP1", "RAMP2", "RAMP3"]:
            n = (d.n*d[gene]).sum()
            rows.append(["T and NK" if label == "T_NK" else label, gene, d.n.sum(), n, 100*n/d.n.sum()])
    save(pd.DataFrame(rows, columns=["cell_class", "gene", "n_cells", "n_detected", "percent"]), "Pulp_detection")

def marker_groups():
    d = data("mural_groups")
    # Match the single-precision count matrix used to compute the original CPM.
    counts = d.R1_counts.to_numpy(dtype="float32")
    depth = d.total.to_numpy(dtype="float32")
    d["cpm_RAMP1"] = (counts / depth * 1e6).astype(str).astype(float)
    d["det_RAMP1"] = d.detected/d.n_cells
    save(d, "Mural_groups")
    pivot = d.pivot(index="sample",columns="group",values="cpm_RAMP1")
    rows = []
    for other in ("SMC-marker only", "both"):
        pair = pivot[["pericyte-marker only", other]].dropna()
        result = wilcoxon(*pair.to_numpy().T)
        rows.append([other, len(pair), *pair.median(), result.statistic, result.pvalue])
    g = pd.DataFrame(rows, columns="comparison pairs pericyte_CPM comparison_CPM W p".split())
    order = g.p.argsort().to_numpy()
    g.loc[order, "p_Holm"] = np.minimum(1, np.maximum.accumulate(g.p.to_numpy()[order]*[2, 1]))
    save(g, "Mural_Wilcoxon")

def coronary():
    # Repeat the seeded three-transcript sampling sequence. The endpoint is the
    # median of three patient percentages, with equal weights for patients.
    target = data("pulp_depth").median_counts.median()
    x = data("coronary")
    groups = x.groupby("patient")
    n = groups.total_counts.median()
    observed = (x.CALCRL.gt(0) & x.RAMP1.gt(0)).groupby(x.patient).mean()*100
    rows = [["Original " + patient, 1, None, n[patient], value, None, None] for patient,value in observed.items()]
    rows.append(["Original patient median", 3, None, n.median(), observed.median(), None, None])
    rng = np.random.default_rng(20261119)
    prob = np.clip(target/x.total_counts.to_numpy(), 0, 1)
    reps = []
    for _ in range(20):
        c, r1, r2 = [rng.binomial(x[k].to_numpy(), prob)>0 for k in ["CALCRL","RAMP1","RAMP2"]]
        reps.append(100*np.median([(c & r1)[ix].mean() for ix in groups.indices.values()]))
    rows.append(["Mean of depth-matched patient medians", 3, len(reps), target, np.mean(reps), min(reps), max(reps)])
    save(pd.DataFrame(rows,columns="assessment patients repeats median_counts co_detection_percent min_percent max_percent".split()), "Coronary_control")

upper_bounds()
classes()
marker_groups()
coronary()
