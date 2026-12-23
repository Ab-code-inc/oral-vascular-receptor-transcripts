"""Retrospective direction check on archived 100 ps trajectories. No new fitting or MD.

Each substitution starts from amidated AM(37-52) Q50W. Matching is on receptor and
initial backbone b, with different seeds across sequences. The two b values reuse
the same measured contrast and the same modelling pipeline. The two controls
share R1 and R3 reference runs. Sign counts are descriptive, without independence
or prospective validation. The soluble ECD models do not reproduce intact membranes.
D39R changes formal charge by +2 e. Its nonbonded and implicit-solvent terms can
therefore move substantially in opposite directions. Their net sign does not yield
a binding free energy. Residue contacts and displacement refer to each run's own
start. No conversion from geometrical or energy changes to pKi is attempted.
"""
from pathlib import Path
from csv import DictReader, DictWriter
from statistics import mean
import hashlib
if not __debug__:raise RuntimeError('Keep assertions enabled.')
src=Path('../../results')
def get(stem):
    with (src/(stem+'.csv')).open() as f:return list(DictReader(f))
def save(name,rows):
    with open(name+'.csv','w',newline='') as f:
        w=DictWriter(f,fieldnames=list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)
def sign(x):
    return 0 if abs(x)<1e-9 else 1 if x>0 else -1
def expand(v):
    return v+[v[1]-v[0],v[2]-v[0]]
def ids(row):
    return row['seq'],int(row['r']),int(row['b'])
names=('R1','R2','R3','R2-R1','R3-R1')
assay={'D39R':('43125081','membrane_pKi','Leu',2,2),'S48G':('32832875','ECD_pKi','Arg',4,0)}
# Babin et al. doi 10.1021/jacs.6c13111, re-fitted original model in three matched runs.
# Booe et al. doi 10.1021/acsptsci.0c00031.s001, Table S1, published mean contrasts only.
d={a['metric'].replace('_minus_','-'):a for a in get('scaffold_primary')
   if a['assay']==a['scale']=='membrane_pKi' and a['ligand_AM']=='AM D39R/Q50W' and
   a['ligand_reference']=='AM Q50W' and a['original_shape']=='True' and a['stable']=='TRUE'}
s={a['metric']:a for a in get('legacy_calibration')
   if a['pmid']=='32832875' and a['scaffold']=='AM(37-52)' and a['endpoint']=='ECD_pKi' and
   a['parent']=='Q50W' and a['variant']=='S48G/Q50W'}
expected={'D39R':[float(d[n]['mean_log']) for n in names],
          'S48G':[float(s[n]['published_change_log']) for n in names]}
targets=[]
for sub,(pmid,endpoint,form,r2,dq) in assay.items():
    val=expected[sub]
    assert all(abs(x-y)<1e-10 for x,y in zip(val,expand(val[:3])))
    for n,x in zip(names,val):
        rr=[float(d[n]['run'+str(i)]) for i in (1,2,3)] if sub=='D39R' else []
        if rr:assert abs(mean(rr)-x)<1e-10 and all(sign(a)==sign(x) for a in rr)
        targets.append(dict(substitution=sub,pmid=pmid,assay=endpoint,model_RAMP2_106=form,
            delta_charge_e=dq,contrast=n,delta_pKi=x,run1=rr[0] if rr else '',run2=rr[1] if rr else '',run3=rr[2] if rr else ''))
save('targets',targets)
jobs={ids(x):x for x in get('pilot_identity')}
blocks={a['job']:a for a in get('comparison_blocks') if a['begin']=='1' and a['end']=='100'}
assert len(jobs)==len(blocks)==36
# Same six descriptors and polarity as the archived comparison. Reverse the
# displacement sign so that smaller displacement counts as favourable.
metrics={'endpoint_kJmol':1,'both_3.0':1,'both_3.5':1,'both_4.0':1,'residue_contact_recall':1,'CLR_fitted_peptide_CA':-1}
control_digests={'Q50W': 'c942112284f6bde0c8fe0cb552784e82526d7c159ff18aa1ced31dcd73ae9404', 'D39R_Q50W': 'cb0fd40a2fc6a3a092b97fd5245ae428c956839025361e39b72f30f37f21c1ad', 'S48G_Q50W': '9e5847a0c91ad1d24d2d008c9e8824c8e50ef6a1f14e496f0d52342ebb192491'}
out=[]; counts=[]
for sub,(pmid,endpoint,form,r2,dq) in assay.items():
    receptors=[1,r2,3]
    for k,polarity in metrics.items():
        fits=[]
        for b in [0,1]:
            def values(v):
                runs=[jobs[v,r,b] for r in receptors]
                assert all(hashlib.sha256(j['aa37_52'].encode()).hexdigest()==control_digests[v] and j['cap']=='NHE' and float(j['md_ps'])==100 for j in runs)
                assert runs[1]['RAMP2_106']==form.upper()
                return expand([float(blocks[j['job']][k]) for j in runs])
            before=values('Q50W')
            after=values(sub+'_Q50W')
            for r in receptors:
                p,m=[jobs[v,r,b] for v in ('Q50W',sub+'_Q50W')]
                assert p['md_seed']!=m['md_seed']
                assert (int(m['CL'])-int(m['NA']))-(int(p['CL'])-int(p['NA']))==dq
            matches=[]
            for i,n in enumerate(names):
                fitted=polarity*(after[i]-before[i])
                ref=expected[sub][i]
                ok=int(sign(fitted)==sign(ref) and sign(ref)!=0)
                matches.append(ok)
                out.append(dict(substitution=sub,assay=endpoint,RAMP2_106=form,b=b,metric=k,contrast=n,
                    original=before[i],modified=after[i],polarity=polarity,oriented_change=fitted,
                    measured_delta_pKi=ref,match=ok,tie=int(sign(fitted)==0)))
            fits.append(matches)
        f0,f1=fits
        counts.append(dict(substitution=sub,RAMP2_106=form,metric=k,
            b0_receptors_of3=sum(f0[:3]),b0_margins_of2=sum(f0[3:]),
            b1_receptors_of3=sum(f1[:3]),b1_margins_of2=sum(f1[3:]),
            receptors_of6=sum(f0[:3]+f1[:3]),margins_of4=sum(f0[3:]+f1[3:]),
            both_starts_match_of5=sum(x*y for x,y in zip(f0,f1)),
            ties_of10=sum(r['tie'] for r in out[-10:])))
save('directions',out)
save('counts',counts)
files=['scaffold_primary','legacy_calibration','pilot_identity','comparison_blocks',
       'pilot_frames','mdscore_components','comparison_checks']
save('source_hashes',[dict(file=k+'.csv',sha256=hashlib.sha256((src/(k+'.csv')).read_bytes()).hexdigest()) for k in files])
