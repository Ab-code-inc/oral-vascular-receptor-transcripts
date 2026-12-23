"""Disjoint depth bins with expression-matched endothelial comparison genes."""
from pathlib import Path
from statistics import quantiles
import csv, math
base = Path("inputs")
def read(name):
    with (base/name).open(newline='') as stream:
        return list(csv.DictReader(stream))
counts=read('depth_counts.csv')
genes=read('matched_genes.csv')
def agg(rows):
    n=sum(int(r['cells']) for r in rows)
    total=sum(int(r['total_counts'])*int(r['cells']) for r in rows)
    return n,sum(int(r['n_positive']) for r in rows)/n,1e6*sum(int(r['ramp1_counts']) for r in rows)/total
def cls(label,rows):
    return [r for r in rows if r['cell_class']==label]
mural=agg(cls('Mural',counts))
assert mural[0]==6209 and agg(cls('Endothelial',counts))[0]==23326
assert len(genes)==222 and all(.8*mural[2]<float(g['endothelial_cpm'])<1.25*mural[2] for g in genes)
lo,mid,hi=quantiles([float(g['endothelial_detection']) for g in genes],n=4,method='inclusive')
values=[int(r['total_counts']) for r in counts for j in range(int(r['cells']))]
edges=[0]+quantiles(values,n=10,method='inclusive')+[math.inf]
new=[]
for i,(a,b) in enumerate(zip(edges,edges[1:]),1):
    rows=[r for r in counts if a<=int(r['total_counts'])<b]
    v=[int(r['total_counts']) for r in rows]
    ne,de,ce=agg(cls('Endothelial',rows))
    nm,dm,cm=agg(cls('Mural',rows))
    new.append([i,min(v),max(v),ne,nm,de,dm,ce,cm,mid,lo,hi])
assert sum(row[3]+row[4] for row in new)==29535
assert all(x[2]<y[1] for x,y in zip(new,new[1:]))

with Path("results/Mural_depth.csv").open("w", newline="") as out:
    w = csv.writer(out)
    w.writerow("depth_bin umi_low umi_high n_endothelial n_mural RAMP1_det_endothelial RAMP1_det_mural RAMP1_cpm_endothelial RAMP1_cpm_mural sensitivity_median sensitivity_iqr_low sensitivity_iqr_high".split())
    w.writerows(new)
