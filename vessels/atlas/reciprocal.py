#!/usr/bin/env python3
"""Read original integer counts for pulp markers. Never persist cell identifiers.
Use the GEO supplementary <series>_RAW.tar files in --geo and the original
dental_pulp_cells.csv.gz in --atlas. The latter supplies cell classes only.
Its marker-family flags are not counts and must never replace the raw markers.
"""
import argparse, gzip, io, re, tarfile, zipfile
from pathlib import Path
import pandas as pd
import numpy as np

EC = "PECAM1 CDH5 CLDN5".split()
MC = "ACTA2 MYH11 CNN1 TAGLN KCNJ8 ABCC9".split()
PAIR = "CALCRL RAMP1 RAMP2 RAMP3".split()
GENES = EC + MC + PAIR
PULP = ["GSE164157","GSE224676","GSE274562"]
GINGIVA = ["GSE164241","GSE171213","GSE266897","GSE283882","GSE299838"]


def tenx(gsm, filenames, op):
    def read(suffixes):
        key = next(k for k in filenames if k.endswith(suffixes))
        return gzip.open(op(key))
    names = [s.decode().rstrip().split("\t")[1] for s in read(("genes.tsv.gz", "features.tsv.gz"))]
    ids = {names.index(g) + 1: GENES.index(g) for g in GENES}
    cells = [gsm + ":" + s.decode().strip() for s in read("barcodes.tsv.gz")]
    values = np.zeros((len(cells), len(GENES)), dtype=np.int64)
    # Matrix Market, 1-based gene rows, cell columns. Read only the required genes.
    rx = re.compile(rb"\n(?:" + b"|".join(str(i).encode() for i in ids) + rb") [0-9]+ [0-9]+")
    with read("matrix.mtx.gz") as f:
        dims = next(t for t in f if not t.startswith(b"%"))
        assert list(map(int, dims.split()[:2])) == [len(names), len(cells)]
        while True:
            b = f.read(4*1024*1024)
            if not b:
                break
            for g, k, n in (map(int, v.split()) for v in rx.findall(b"\n"+b+f.readline())):
                values[k-1, ids[g]] += n
    return pd.DataFrame(values,index=cells,columns=GENES)


def read_pulp(directory, series, gsm):
    with tarfile.open(directory / (series+"_RAW.tar"), "r") as t:
        members = [k for k in t.getnames() if k.startswith(gsm+"_")]
        if series == "GSE164157":
            return tenx(gsm,members,t.extractfile)
        if series == "GSE274562":
            with zipfile.ZipFile(io.BytesIO(t.extractfile(members[0]).read())) as z:
                return tenx(gsm,z.namelist(),z.open)
        with gzip.open(t.extractfile(next(m for m in members if m.endswith("counts.tsv.gz"))),"rt") as f:
            cells = [gsm+":"+s for s in f.readline().rstrip().split("\t")[1:]]
            d = {}
            for row in f:
                gene, counts = row.split("\t",1)
                if gene in GENES and gene not in d:
                    d[gene] = np.fromstring(counts,sep="\t",dtype=np.int64)
            return pd.DataFrame(d,index=cells)[GENES]


def pulp_cells(atlas,geo):
    d = pd.read_csv(atlas/"dental_pulp_cells.csv.gz",
                    usecols=["cohort","unit_type","condition","cell","cell_class",*PAIR])
    d = d[d.cohort.isin(PULP) & d.cell_class.isin(["Endothelial","Mural"]) &
          d.unit_type.eq("donor") & d.condition.eq("healthy")].set_index("cell")
    assert d.index.is_unique
    for (series,gsm), s in d.groupby(["cohort", d.index.str.split(":").str[0]]):
        raw = read_pulp(geo,series,gsm).loc[s.index]
        assert raw.index.is_unique and not raw.isna().any().any() and (raw.values>=0).all()
        assert (raw[PAIR].values==s[PAIR].values).all(), "Atlas and raw receptor counts differ"
        raw["condition"] = "healthy"
        raw["cell_class"] = s.cell_class
        raw["cohort"] = series
        yield raw

def periodontal_cells(atlas):
    cols = ["unit","condition","cell_class","unit_type",*GENES]
    for study in GINGIVA:
        stem = study if study!="GSE164241" else "GSE164241_GSE152042"
        d = pd.read_csv(atlas/(stem+"_cells.csv.gz"),usecols=cols)
        d = d[(d.unit_type=="donor") & (d.condition!="post_therapy") &
              d.cell_class.isin(["Mural","Endothelial"])]
        for _,s in d.groupby("unit"):
            if s.cell_class.nunique()==2 and s.cell_class.value_counts().min()>=20:
                yield s.assign(cohort=study)


def count(s,labels):
    n = s.cell_class.eq("Endothelial").sum()
    study = s.cohort.iloc[0]
    assert s.condition.nunique()==1
    assert s[GENES].notna().all().all() and (s[GENES]>=0).all().all()
    group = "Healthy pulp" if study in PULP else "Gingival or periodontal"
    code = labels[study,int(n)]
    keep = ((s.cell_class.eq("Mural") & s[EC].eq(0).all(axis=1)) |
            (s.cell_class.eq("Endothelial") & s[MC].eq(0).all(axis=1)))
    for stage,t in (("original",s),("restricted",s.loc[keep])):
        r = dict(sample=code,group=group,cohort=study,condition=s.condition.iloc[0],stage=stage)
        for cell in ["Mural","Endothelial"]:
            z=t[t.cell_class==cell]
            name=cell.lower()
            r[name+"_cells"]=len(z)
            r[name+"_r1"]=int((z.CALCRL.ge(1)&z.RAMP1.ge(1)).sum())
            r[name+"_r23"]=int((z.CALCRL.ge(1)&(z.RAMP2.ge(1)|z.RAMP3.ge(1))).sum())
        m,e=r["mural_cells"],r["endothelial_cells"]
        r["eligible"]=min(m,e)>=20
        if r["eligible"]:
            r["r1_mural_minus_endothelial_pp"]=100*(e*r["mural_r1"]-m*r["endothelial_r1"])/(m*e)
            r["r23_endothelial_minus_mural_pp"]=100*(m*r["endothelial_r23"]-e*r["mural_r23"])/(m*e)
        yield r


def summarise(d):
    rows=[]
    for (g,k),s in d[d.eligible].groupby(["group","stage"]):
        for endpoint in [c for c in d if c.endswith("_pp")]:
            y=s[endpoint]
            rows.append(dict(group=g,stage=k,endpoint=endpoint,n=len(s),
                   positive=sum(y>0),tie=sum(y==0),negative=sum(y<0),
                   p25=y.quantile(.25),median=y.median(),p75=y.quantile(.75),
                   endothelial_cells=s.endothelial_cells.sum(),mural_cells=s.mural_cells.sum()))
    return pd.DataFrame(rows)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--atlas",type=Path,help="Original Work/detection_checks folder")
    p.add_argument("--geo",type=Path,default=Path("sources"))
    p.add_argument("--output",type=Path,default=Path("."))
    p.add_argument("--replay",type=Path,help="Use paired_counts.csv without the source cell records")
    a=p.parse_args()
    if a.replay:
        d=pd.read_csv(a.replay)
        m,e=d.mural_cells,d.endothelial_cells
        assert ((m.ge(20)&e.ge(20))==d.eligible).all()
        d["r1_mural_minus_endothelial_pp"]=100*(e*d.mural_r1-m*d.endothelial_r1)/(m*e)
        d["r23_endothelial_minus_mural_pp"]=100*(m*d.endothelial_r23-e*d.mural_r23)/(m*e)
    else:
        if not a.atlas:
            p.error("Specify --atlas and --geo or use --replay paired_counts.csv")
        labels={}
        ref=pd.read_csv(Path(__file__).with_name("reference_counts.csv"))
        for r in ref.itertuples():
            labels[r.cohort,r.endothelial_cells]=r.sample
        assert len(labels)==49
        rows=[]
        for source in [periodontal_cells(a.atlas),pulp_cells(a.atlas,a.geo)]:
            for s in source:
                rows.extend(count(s,labels))
        d=pd.DataFrame(rows).sort_values(["sample","stage"])
        observed=d[d.stage=="original"].set_index("sample")
        for col in ["endothelial_cells","mural_cells","endothelial_r1","mural_r1"]:
            expected=ref.set_index("sample")[col].dropna()
            assert observed.loc[expected.index,col].eq(expected).all(), col
    assert len(d)==98 and not d.duplicated(["sample","stage"]).any()
    a.output.mkdir(parents=True,exist_ok=True)
    if not a.replay:
        d.to_csv(a.output/"paired_counts.csv",index=False)
    stats=summarise(d)
    stats.to_csv(a.output/"summary.csv",index=False)
    print(stats.to_string(index=False))


if __name__=="__main__":
    main()
