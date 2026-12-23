"""Exploratory within-donor feasibility check. Requires Python and NumPy.
The pooled descriptive tables include unassigned libraries. The slope analyses use
identified donors with >=20 mural cells in that particular analysis only.
Positive slopes are descriptive. No cell-level significance testing.
"""

from pathlib import Path
import csv, gzip
import numpy as np

src = Path("inputs/mural_counts")
dst = Path("results")
genes = "MYH11 CNN1 TAGLN ACTA2 CALCRL RAMP1 total_counts RGS5 NOTCH3 PDGFRB KRT14 KRT5 PTPRC PECAM1 CDH5 VWF CLDN5 n_genes".split()
summaries = []
raw = []
detail = []
fitted = []


def write(name, rows):
    with (dst / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)


def fnum(x):
    return round(float(x), 6)


for code in ["GSE164241_GSE152042", "GSE171213", "GSE266897", "GSE283882", "GSE299838"]:
    srcfile = src / (code + "_cells.csv.gz")
    cells = []
    units = []
    with gzip.open(srcfile, "rt") as h:
        dat = csv.reader(h)
        header = next(dat)
        sel = [header.index(x) for x in genes]
        for row in dat:
            units.append((row[header.index("unit_type")], row[header.index("unit")]))
            cells.append([float(row[i]) for i in sel])
    C = np.array(cells)
    assert (
        np.isfinite(C).all()
        and np.all(C[:, :6] >= 0)
        and np.all(C[:, :6] % 1 == 0)
        and np.all(C[:, :6].sum(axis=0) > 0)
    )
    assert np.all(C[:, 6] > 0)
    markers = C[:, :4]
    nmarks = (markers > 0).sum(axis=1)
    cal = C[:, 4] > 0
    ramp = C[:, 5] > 0
    both = cal & ramp
    depth = C[:, 6]
    logcounts = np.log1p(markers * 10000 / depth[:, None])
    score = logcounts.mean(axis=1)
    levels = sorted(set(units))
    unit = np.array([levels.index(u) for u in units])
    donors = [i for i, k in enumerate(levels) if k[0] == "donor"]
    elig = [i for i in donors if (unit == i).sum() >= 20]
    supported = (C[:, 7:10] > 0).any(axis=1)
    clean = ~(C[:, 10:17] > 0).any(axis=1)
    marker_support = supported | (C[:, [0, 2, 3]] > 0).any(axis=1)
    summaries.append(
        dict(
            cohort=code,
            mural_cells=len(C),
            pairs=int(both.sum()),
            pooled_pct=fnum(both.mean() * 100),
            all_sample_labels=len(levels),
            identified_donors=len(donors),
            donors_with_events=len(set(unit[both]) & set(donors)),
            eligible_donors_20=len(elig),
            eligible_with_events=len(set(unit[both]) & set(elig)),
            eligible_events=int(both[np.isin(unit, elig)].sum()),
            pairs_two_counts=int((C[:, 4:6] >= 2).all(axis=1).sum()),
            pairs_broad_marker_no_conflict=int((both & clean & marker_support).sum()),
            pairs_other_support_no_conflict=int((both & clean & supported).sum()),
        )
    )
    for n in range(5):
        ix = nmarks == n
        raw.append(
            dict(
                cohort=code,
                detected_markers=n,
                mural_cells=int(ix.sum()),
                pairs=int(both[ix].sum()),
                pct=fnum(100 * both[ix].mean()),
                median_depth=fnum(np.median(depth[ix])),
            )
        )
    N = np.ones(len(C), bool)

    def fit(run, exposure=score, outcome=both, mask=N, control="quadratic"):
        effects = []
        pcount = 0
        nt = 0
        ntot = 0
        for ii in donors:
            loc = (unit == ii) & mask
            if loc.sum() < 20:
                continue
            x = exposure[loc].astype(float)
            y = outcome[loc].astype(float)
            ntot += 1
            if np.ptp(x) == 0:
                continue
            x = (x - x.mean()) / x.std()
            # Orthogonalise the exposure to the depth terms. The residual
            # slope is identical to a donor-level regression y ~ score + terms.
            d = depth[loc] if control != "other_counts" else depth[loc] - C[loc, :6].sum(axis=1)
            ld = np.log1p(d)
            if control == "depth_bands":
                k = min(10, max(2, len(ld) // 20))
                bins = np.searchsorted(np.unique(np.quantile(ld, np.arange(1, k) / k)), ld)
                Z = np.eye(k)[bins]
            else:
                dvars = [np.ones(len(ld)), ld - ld.mean(), (ld - ld.mean()) ** 2]
                if control == "genes":
                    dvars.append(np.log1p(C[loc, 17]))
                Z = np.vstack(dvars[:1] if control == "none" else dvars).T
            xres = x - Z @ np.linalg.lstsq(Z, x, rcond=None)[0]
            if xres @ xres < 1e-8:
                continue
            nt += len(y)
            pcount += int(y.sum())
            varied = bool(np.ptp(y) > 0)
            # Constant outcomes have an observed slope of zero and no
            # information about the direction of the within-donor association.
            b = float(100 * xres @ y / (xres @ xres)) if varied else 0.0
            if varied:
                effects.append(b)
            detail.append(
                dict(
                    cohort=code,
                    analysis=run,
                    donor_code="D%02d" % (ii + 1),
                    cells=len(y),
                    events=int(y.sum()),
                    outcome_varies=varied,
                    slope_pp_per_sd=fnum(b),
                )
            )
        v = np.array(effects)
        fitted.append(
            dict(
                cohort=code,
                analysis=run,
                eligible_donors=ntot,
                cells_with_varying_exposure=nt,
                events=pcount,
                donors_varying_exposure_and_outcome=len(v),
                positive=int((v > 1e-9).sum()),
                negative=int((v < -1e-9).sum()),
                median_pp_per_sd_among_informative=fnum(np.median(v)) if len(v) else "",
                min_leave_one_out_median=fnum(
                    min(np.median(np.delete(v, j)) for j in range(len(v)))
                )
                if len(v) > 2
                else "",
                max_leave_one_out_median=fnum(
                    max(np.median(np.delete(v, j)) for j in range(len(v)))
                )
                if len(v) > 2
                else "",
            )
        )

    fit("score_no_depth", control="none")
    fit("score_depth")
    fit("score_depth_bins", control="depth_bands")
    fit("score_other_counts", control="other_counts")
    fit("score_depth_genes", control="genes")
    fit("n_markers_depth", nmarks)
    fit("score_independent_support", mask=supported)
    fit("score_broad_marker_no_conflict", mask=clean & marker_support)
    fit("score_no_conflicting_markers", mask=clean & supported)
    fit("score_strict_pair", outcome=(C[:, 4:6] >= 2).all(axis=1))
    fit("score_RAMP1_only_endpoint", outcome=ramp)
    fit("score_CALCRL_only_endpoint", outcome=cal)
    for j, name in enumerate(genes[:4]):
        fit(name + "_depth", logcounts[:, j])
        fit("without_" + name, np.delete(logcounts, j, axis=1).mean(axis=1))
    fit("score_RAMP1_among_CALCRL", outcome=ramp, mask=cal)
    fit("score_CALCRL_among_RAMP1", outcome=cal, mask=ramp)
write("Contractile_cohorts.csv", summaries)
write("Marker_count.csv", raw)
write("Contractile_slopes.csv", fitted)
write("Contractile_effects.csv", detail)
