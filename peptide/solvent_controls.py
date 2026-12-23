"""Solvent sensitivity test using only the two published AM(37-52) controls."""
import json,csv,hashlib,time
from pathlib import Path
import numpy as np
import openmm as mm
from openmm import app,unit as u
from openmm.app.internal import customgbforces as gb
import argparse
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument("inputs",type=Path)
parser.add_argument("output",type=Path)
args=parser.parse_args()
if not __debug__:raise SystemExit('Run with assertions enabled.')
root=args.inputs.resolve()
out=args.output.resolve()
if out.is_relative_to(Path(__file__).resolve().parents[1]) or out.is_relative_to(root):
 raise SystemExit("Use an output directory outside the source and input folders.")
out.mkdir(parents=True,exist_ok=False)


from assemble import load
models=dict(HCT=gb.GBSAHCTForce, OBC1=gb.GBSAOBC1Force, GBn=gb.GBSAGBnForce, GBn2=gb.GBSAGBn2Force)
FF=app.ForceField('amber14/protein.ff14SB.xml')
def save(name,rows):
 with (out/name).open('w') as f:
  w=csv.DictWriter(f,fieldnames=rows[0].keys());w.writeheader();w.writerows(rows)
def check(pt,which,r):
 chains=list(pt.chains())
 assert [a.id for a in chains]==['R','M','P']
 c=list(chains[2].residues())
 assert len(c)==17 and c[-1].name in ['NHE','NH2'] and c[-2].name=='TYR' and c[2].name==('ASP' if which=='Q50W' else 'ARG') and c[11].name=='SER' and c[13].name=='TRP'
 if r==2:assert any(a.id=='106' and a.name=='LEU' for a in chains[1].residues())
 cap={a.name:a for a in c[-1].atoms()}
 assert sorted(a.element.symbol for a in cap.values())==['H','H','N']
 linked=[a if b==cap['N'] else b for a,b in pt.bonds() if a==cap['N'] or b==cap['N']]
 assert len(linked)==3 and any(a.name=='C' and a.residue==c[-2] for a in linked)
 return next(chains[2].atoms()).index
def energies(top,xyz):
 base=FF.createSystem(top,removeCMMotion=False,nonbondedMethod=app.NoCutoff)
 nb=next(f for f in base.getForces() if isinstance(f,mm.NonbondedForce))
 assert top.getNumAtoms()==len(xyz[0])
 for i in reversed(range(base.getNumForces())):
  if not isinstance(base.getForce(i),mm.NonbondedForce):base.removeForce(i)
 for k,model in enumerate(models.values(),1):
  force=model(soluteDielectric=1.0,solventDielectric=78.5,SA='ACE')
  for i,par in enumerate(model.getStandardParameters(top)):
   force.addParticle([nb.getParticleParameters(i)[0],*par])
  force.finalize()
  force.setNonbondedMethod(mm.CustomGBForce.NoCutoff)
  force.setForceGroup(k);base.addForce(force)
 integ=mm.VerletIntegrator(0.001)
 ctx=mm.Context(base,integ,mm.Platform.getPlatformByName('CPU'),dict(Threads='1',DeterministicForces='true'))
 a=[]
 for x in xyz:
  ctx.setPositions(x*u.nanometers)
  a.append([ctx.getState(getEnergy=True,groups={i}).getPotentialEnergy().value_in_unit(u.kilojoules_per_mole) for i in range(5)])
 assert np.isfinite(a).all()
 return np.array(a)
jobs=[j for j in csv.DictReader(open(root/'inputs/design.csv')) if j['seq'] in ('Q50W','D39R_Q50W') and int(j['r']) in (1,2,3)]
assert len(jobs)==len({(j['b'],j['r'],j['seq'])for j in jobs})==12
files=[root/'inputs/design.csv']
rows=[]
clock=time.time()
for j in jobs:
 d=root/'work'/j['job']
 assert d.resolve().is_relative_to((root/'work').resolve())
 files.extend(d/f for f in ['md.xtc','solute.pdb','mdscore_aligned.json'])
 p=app.PDBFile(str(d/'solute.pdb'))
 n=check(p.topology,j['seq'],int(j['r']))
 t=load(d,'md')
 assert len(t)==101 and np.allclose(t.time-t.time[0],np.arange(101),atol=0.002)
 xyz=t.xyz[10::10].astype(float)
 base=json.load(open(d/'mdscore_aligned.json'))
 assert [b['ps'] for b in base]==list(range(10,101,10))
 delta=energies(p.topology,xyz)
 for chain,part in [('rec',xyz[:,:n]),('pep',xyz[:,n:])]:
  m=app.Modeller(p.topology,p.positions)
  m.delete([c for c in m.topology.chains() if (c.id=='P')==(chain=='rec')])
  delta-=energies(m.topology,part)
 err=np.max(abs(delta[:,0]-[b['nonbonded'] for b in base]))
 assert err<0.1,err
 for vals,b in zip(delta,base):
  row=dict(job=j['job'],start=int(j['b']),receptor=int(j['r']),peptide=j['seq'],time_ps=b['ps'],OBC2=b['favorability'])
  row.update({k:-v-vals[0] for k,v in zip(models,vals[1:])})
  rows.append(row)
 print(len(rows)//10,j['job'],'rechecked nonbonded max diff',round(err,6),'elapsed',round(time.time()-clock,1),flush=True)

(out/'input_hashes.json').write_text(json.dumps({str(f.relative_to(root)):hashlib.sha256(f.read_bytes()).hexdigest() for f in files},indent=2))
save('control_scores.csv',rows)
