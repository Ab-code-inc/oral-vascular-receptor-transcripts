import csv, statistics, math
from pathlib import Path
import argparse
parser=argparse.ArgumentParser(description="Compare control directions to matched binding measurements")
parser.add_argument("scores",type=Path)
parser.add_argument("assays",type=Path,help="S5_comparison.csv")
parser.add_argument("refits",type=Path,help="refits.csv")
args=parser.parse_args()
if not __debug__:raise SystemExit('Run with assertions enabled.')
out=args.scores.resolve().parent
if out.is_relative_to(Path(__file__).resolve().parents[1]):
 raise SystemExit("Store the score table and results outside the repository.")
def read(p):return list(csv.DictReader(open(p)))
def mean(a):return statistics.mean(list(a))
def evaluate(k,x,y):
 delta=[a-b for a,b in zip(y,x)]
 diff=[g-delta[0] for g in delta[1:]]
 rank=lambda vals:'>'.join(str(r+1) for r in sorted(range(3),key=lambda i:-vals[i]))
 effect=all(q>0 for q in delta+diff)
 ranks=rank(x)==rank(y)=='2>3>1'
 return dict(label=k,before=rank(x),after=rank(y),d1=delta[0],d2=delta[1],d3=delta[2],d2_d1=diff[0],d3_d1=diff[1],direction=effect,rank=ranks,screen=effect and ranks)
data=read(args.assays)
controls=['Q50W','D39R_Q50W']
si={(a['ligand'][3:].replace('/','_'),int(a['ramp'])):9-math.log10(float(a['SI_nM'])) for a in data if a['ligand'].startswith('AM ') and a['endpoint']=='membrane_pKi'}
assert len(si)==6
obs=[evaluate('Table S5',*[ [si[p,r] for r in [1,2,3]] for p in controls])]
replay=read(args.refits)
for run in ['KB1145','KB1149','KB1153']:
 x={(a['ligand'][3:].replace('/','_'),int(a['ramp'])):float(a['refit_log']) for a in replay if a['endpoint']=='membrane_pKi' and a['plate'].startswith(run) and a['ligand'].startswith('AM ')}
 assert len(x)==6
 obs.append(evaluate(run,*[[x[p,r] for r in [1,2,3]] for p in controls]))
for a in obs: print(a['label'],a['before'],a['after'],*[round(a[k],3)for k in ['d1','d2','d3','d2_d1','d3_d1']])
records=read(args.scores)
assert len(records)==120
ids={(r['start'],r['receptor'],r['peptide']) for r in records}
assert ids=={(str(b),str(i),p) for b in [0,1] for i in [1,2,3] for p in controls}
for key in ids:
 block=[r for r in records if (r['start'],r['receptor'],r['peptide'])==key]
 assert sorted(int(r['time_ps']) for r in block)==list(range(10,101,10))
 assert len({r['job'] for r in block})==1
 assert all(math.isfinite(float(r[c])) for r in block for c in ('HCT','OBC1','GBn','GBn2','OBC2'))
def write(name,a):
 with open(out/name,'x', newline='') as f:
  w=csv.DictWriter(f,fieldnames=a[0].keys());w.writeheader();w.writerows(a)

write('experimental_directions.csv',obs)
results=[]
for k in ('HCT','OBC1','GBn','GBn2','OBC2'):
 for b in (0,1):
  def score(p,r):
   return mean(float(t[k]) for t in records if t['start']==str(b) and t['peptide']==p and t['receptor']==str(r))
  a=evaluate(k+'_'+str(b),*[[score(p,r) for r in [1,2,3]] for p in controls])
  results.append(a)
  print(a['label'],a['before'],a['after'],*[round(a[k],2)for k in ['d1','d2','d3','d2_d1','d3_d1']],a['direction'],a['rank'])
write('screen.csv',results)
