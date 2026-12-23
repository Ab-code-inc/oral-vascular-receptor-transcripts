import csv,statistics
def get(f):
 return list(csv.DictReader(open(f)))
d=get('paired.csv')
a=get('../atlas/paired_counts.csv')
omap={(r['cohort'],r['endothelial_cells']):r['sample'] for r in a if r['stage']=='original'}
assert len(omap)==49
link={r['code']:omap[r['cohort'],r['n_ec']] for r in d if r['assignment']=='original' and r['depth']=='raw' and r['tissue']=='Healthy pulp'}
assert len(set(link.values()))==11
cnt=0
for r in d:
 if r['depth']!='raw' or r['tissue']!='Healthy pulp': continue
 target='original' if r['assignment']=='original' else 'restricted'
 x,=[v for v in a if (v['sample'],v['stage'])==(link[r['code']],target)]
 assert x['condition']==r['condition']
 for h,k in [('ec','endothelial'),('mural','mural')]:
  assert x[k+'_cells']==r['n_'+h]
  for g in ('R1','R23'):
   assert abs(float(r[h+'_'+g+'_pct'])*int(r['n_'+h])/100-int(x[k+'_'+g.lower()]))<1e-7
 cnt+=1
print('Raw pulp rows matched',cnt)
for suffix in ['','_deposited']:
 p=get('paired'+suffix+'.csv')
 stats=get('summary'+suffix+'.csv')
 for r in stats:
  a=[float(z[r['endpoint']]) for z in p if z['assignment']==r['assignment'] and z['depth']==r['depth'] and (z['tissue'].replace(' ','_')==r['group'] or r['group']=='Gingival_controls' and z['condition']=='control')]
  assert len(a)==int(r['n']) and sum(x>0 for x in a)==int(r['higher']) and sum(x==0 for x in a)==int(r['tied']) and abs(statistics.median(a)-float(r['median_pp']))<1e-8
 print('Summaries recalculated',len(stats),suffix)
