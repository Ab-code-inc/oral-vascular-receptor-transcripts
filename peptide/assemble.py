"""Unwrap covalently connected chains, then assemble nearest images to CLR.
Check direct versus minimum-image distances and all covalent bonds."""
import mdtraj as md, numpy as np
from itertools import product
vec=np.array(list(product(range(-1,2),repeat=3)))
def load(d,stage):
 t=md.load_xtc(str(d/(stage+'.xtc')),top=str(d/'solute.pdb'))
 mols=list(t.top.find_molecules())
 assert len(mols)==t.top.n_chains and all(len({a.residue.chain.index for a in m})==1 for m in mols)
 t.make_molecules_whole(inplace=True)
 chains=[np.array([a.index for a in c.atoms]) for c in t.top.chains]
 for f,(x,box) in enumerate(zip(t.xyz,t.unitcell_vectors)):
  center=x[chains[0]].mean(0)
  for group in chains[1:]:
   v=x[group].mean(0)-center
   trial=-np.round(v@np.linalg.inv(box))
   choices=(vec+trial)@box
   x[group]+=choices[np.argmin(np.linalg.norm(v+choices,axis=1))]
 bonds=np.array([(a.index,b.index) for a,b in t.top.bonds])
 dd=md.compute_distances(t,bonds,periodic=False)
 assert dd.min()>0.06 and dd.max()<0.255,(dd.min(),dd.max())
 assert np.max(abs(dd-md.compute_distances(t,bonds,periodic=True)))<0.0001
 if len(chains)>1:
  a,b,c=chains
  sample=np.array([(i,j) for r,s in [(a,b),(a,c),(b,c)] for i in r[::25] for j in s[::25]])
  ds=md.compute_distances(t,sample,periodic=False)
  dp=md.compute_distances(t,sample,periodic=True)
  assert np.max(abs(ds[dp<1]-dp[dp<1]),initial=0.)<0.0001
 return t
