"""Check receptor contrasts using measured peptides and exported fit parameters.
Python 3.10+ standard library. Read-only. D5 is the external data folder.
"""
import csv, sys
from pathlib import Path
from statistics import mean, stdev
from math import isclose, sqrt
if not __debug__: raise RuntimeError("Use Python without -O")
if len(sys.argv)!=2: raise SystemExit("Usage: python3 review.py D5_Additional_source_tables")
root=Path(sys.argv[1])
def load(path):
    with (root/(path+'.csv')).open(encoding='utf-8-sig',newline='') as f:
        return list(csv.DictReader(f))
def same(x,y):
    if not isclose(float(x),float(y),abs_tol=1e-7,rel_tol=1e-7):
        raise ValueError(f'Expected {y}, obtained {x}')
def measures(r):
    a,b,c=r
    return [a,b,c,b-a,c-a,min(b,c)-a]
names=['R1','R2','R3','R2_minus_R1','R3_minus_R1','dual']
parent,modified='AM Q50W','AM D39R/Q50W'
fits=[r for r in load('pharmacology/curve_fits') if r['original_shape']=='True']
assert len(fits)==72 and len({r['plate'] for r in fits})==18
source=load('assay_checks/scaffold_primary')
for endpoint in ['membrane_pKi','apparent_pKB']:
    d=[r for r in fits if r['endpoint']==endpoint]
    runs=sorted(set(r['run'] for r in d))
    assert len(runs)==3
    paired=[]
    for run in runs:
        def one(ligand):
            rows=sorted((r for r in d if r['run']==run and r['ligand']==ligand),key=lambda x:x['ramp'])
            assert [r['ramp'] for r in rows]==['1','2','3']
            return measures([float(r['unit_slope_only_corrected_p']) for r in rows])
        x,y=one(parent),one(modified)
        paired.append([b-a for a,b in zip(x,y)])
    for metric,values in zip(names,zip(*paired)):
        ref,=[r for r in source if r['assay']==endpoint and r['ligand_reference']==parent and
              r['ligand_AM']==modified and r['metric']==metric]
        for i,a in enumerate(values):same(a,ref['run'+str(i+1)])
        m=mean(values)
        radius=4.30265272975*stdev(values)/sqrt(3)
        same(m,ref['mean_log'])
        same(m-radius,ref['lower_log'])
        same(m+radius,ref['upper_log'])
        print(endpoint,metric,'mean log change and nominal 95% limits',*[round(x,4) for x in (m,m-radius,m+radius)])
# Only a positive change in each individual margin establishes a gain in both.
observed={r['profile']:r for r in load('pharmacology/published_2020')}
matched=[x for x in load('pharmacology/paired_profiles') if x['family']=='S48G_Q50W']
for assay,n in [('ECD_pKi',4),('apparent_pKB',3)]:
    pairs=[r for r in matched if r['endpoint']==assay]
    assert len(pairs)==n
    count=0
    for r in pairs:
        def readone(key):
            z=observed[r[key]]
            assert z['endpoint']==assay
            return measures([float(z[t]) for t in names[:3]])
        changes=[y-x for x,y in zip(readone('before'),readone('after'))]
        for k,x in zip(names,changes):same(x,r['gain_'+k])
        count+=min(changes[3:5])>1e-8
    print(assay,'paired comparisons with both margins higher',count,'of',n)
    assert count==(1 if assay=='ECD_pKi' else 0)
w=[r for r in load('pharmacology/functional_windows') if r['ligand']==modified and float(r['threshold'])==0.8]
spec=load('pharmacology/functional_model_comparison')
assert len(w)==len(spec)==12 and sum(x['supported']=='True' for x in w)==4
assert not any(r['normalized_tested_pass'] for r in w)
assert min(spec,key=lambda r:float(r['RMSE_normalized']))['AM_double_window_80']=='False'
print('Four of twelve fitted models support an interpolated interval. No common tested point passes.')
