"""Balanced fractional inhibition at a common concentration across runs.
Within-plate ratios are scaled to a given fitted bottom and top. No tissue prediction."""
import numpy as np, csv,itertools
from scipy.special import expit
from scipy.optimize import minimize_scalar
from pathlib import Path
def read(f):return list(csv.DictReader(open(f)))
def save(f,rows):
 with open('results/'+f+'.csv','w') as h:
  w=csv.DictWriter(h,list(rows[0]));w.writeheader();w.writerows(rows)
src='pharmacology/tables/'
obs=read('../results/raw/reader_values.csv')
C=[r for r in read(src+'curve_fits.csv') if r['endpoint']=='apparent_pKB']
plates={r['plate'] for r in C}
D={}
for row in obs:
 if row['plate'] not in plates or not row['logM_fit'] or float(row['logM_fit'])<-14:continue
 key=(row['plate'],row['ligand'],round(10**(9+float(row['logM_fit'])),5))
 D.setdefault(key,[]).append(float(row['fit_response']))
assert len(D)==360 and {len(z) for z in D.values()}=={2}
grid=sorted(set.intersection(*[set(k for a,b,k in D if a==p) for p in plates]))
assert len(grid)==9
def fitted(rows,c):
 R=np.array([int(r['ramp']) for r in rows])
 slope=np.array([float(r['hill']) for r in rows])
 u=np.log(np.array([float(r['IC50_nM']) for r in rows]))
 return expit((np.log(c)[...,None]-u)*slope*np.where(R==1,-1.,1.)).min(-1)
def measured(rows,ds):
 vals=[]
 for c in ds:
  scores=[]
  for r in rows:
   avg=np.mean(D[r['plate'],r['ligand'],c])
   top=float(r['top']);btm=float(r['bottom'])
   y=(top-avg)/(top-btm)
   scores.append(1-y if r['ramp']=='1' else y)
  vals.append(min(scores))
 return np.array(vals)
def optimal(rows):
 # logit of the worst efficacy is the lower envelope of lines in log concentration.
 # The maximum is at an intersection or an endpoint of the observed domain.
 a=np.array([float(r['hill'])*(-1 if r['ramp']=='1' else 1) for r in rows])
 b=-a*np.log(np.array([float(r['IC50_nM']) for r in rows]))
 candidates=[np.log(grid[0]),np.log(grid[-1])]
 for i in np.flatnonzero(a<0):
  for j in np.flatnonzero(a>0):
   z=(b[j]-b[i])/(a[i]-a[j])
   if candidates[0]<=z<=candidates[1]:candidates.append(z)
 k=np.array(candidates)
 logits=(a*k[:,None]+b).min(-1)
 c=np.exp(k[logits.argmax()])
 y=fitted(rows,c)
 alt=minimize_scalar(lambda x:-fitted(rows,np.exp(x)),bounds=candidates[:2],method='bounded',options={'xatol':1e-11})
 assert abs(alt.fun+y)<1e-6
 return c,y
def valid(rows):return not any(r['boundary']=='True' or r['outside_range']=='True' or float(r['start_difference'])>.01 for r in rows)
models=sorted({(r['shared'],r['hill_model']) for r in C})
common=[spec for spec in models if valid([v for v in C if (v['shared'],v['hill_model'])==spec])]
assert common
out=[];folds=[]
for lig in sorted({z['ligand'] for z in C}):
 allr=[r for r in C if r['ligand']==lig]
 for shared,hill in models+[('all','all'),('valid','valid'),('matched','matched')]:
  r=allr if shared=='all' else [z for z in allr if (z['shared'],z['hill_model'])==(shared,hill)]
  if shared=='matched':r=[v for v in allr if (v['shared'],v['hill_model']) in common]
  if shared=='valid':
   r=[]
   for spec in models:
    z=[v for v in allr if (v['shared'],v['hill_model'])==spec]
    if valid(z):r+=z
   if not r:continue
  best,est=optimal(r)
  ob=measured(r,grid)
  b=ob.argmax()
  key=dict(ligand=lig,shared=shared,hill_model=hill)
  out.append(dict(**key,all_stable=valid(r),models=len(r)//9,best_fit_nM=best,best_fit_min_fraction=est,best_normalized_grid_nM=grid[b],best_normalized_min_fraction=ob[b]))
  if shared in ['all','valid','matched']:continue
  for run in sorted({v['run'] for v in r}):
   train=[v for v in r if v['run']!=run];test=[v for v in r if v['run']==run]
   assert len(train)==6 and len(test)==3
   for mode in ['fitted','normalized']:
    scores=fitted(train,grid) if mode=='fitted' else measured(train,grid)
    idx=np.argmax(scores)
    folds.append(dict(**key,method=mode,held_run=run,stable_train=valid(train),stable_test=valid(test),selected_nM=grid[idx],train=scores[idx],held_normalized_min_fraction=measured(test,grid)[idx]))
for z in read(src+'functional_windows.csv'):
 target=next(v for v in out if all(v[k]==z[k] for k in ('ligand','shared','hill_model')))
 assert (target['best_fit_min_fraction']>=float(z['threshold']))==(z['within_assay_range']=='True')
 assert (target['best_normalized_min_fraction']>=float(z['threshold']))==bool(z['normalized_tested_pass'])
save('balanced_separation',out);save('balanced_holdouts',folds)
print('Models passing all four ligands',common)
for r in out:
 if r['shared']=='matched':print(r)
