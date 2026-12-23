"""Reconstruct 18 plates, perturb shared asymptotes and Hill slopes, and pair within-run log effects."""
from pathlib import Path
import csv, itertools, math, statistics
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t

RAW=Path('../../results/raw')
OUT=Path('tables')
def read(filename):
    with (RAW/filename).open() as f:
        return list(csv.DictReader(f))
def save(filename,rows):
    with (OUT/(filename+'.csv')).open('w',newline='') as f:
        w=csv.DictWriter(f,list(rows[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(rows)

wells=read('reader_values.csv')
refs={(z['plate'],z['ligand']):z for z in read('refits.csv')}
ligands=['AM Q50W','AM D39R/Q50W','AM2/IMD H45W','AM2/IMD Q34K/H45W']
assert len(wells)==len(set((z['plate'],z['well']) for z in wells))==1728 and len(refs)==72
# Retain the deposited six-decimal ratio convention. Check against previous extraction.
for z in wells:
    n,d = int(z['numerator']),int(z['denominator'])
    z['ratio']=(n*2000000+d)//(2*d)/1e6
    assert abs(z['ratio']-float(z['ratio6']))<1e-12
models=list(itertools.product(['both','bottom','top','neither'],['unit','common','individual']))
endpoints=['membrane_pKi','apparent_pKB']
refplateau=dict(zip(endpoints,['neither','both']))
lod=[28.72,13.85,37.75]
errors=[2.57,0.51,0.75]
tracer=[10.,10.,30.]
cp=np.log10(1+np.array(tracer)/np.array(lod))
fits=[]
plate_summary=[]
cv=[]
for plate in sorted({w['plate'] for w in wells}):
    wp=[z for z in wells if z['plate']==plate]
    ramp=int(wp[0]['ramp'])
    meta=refs[plate,ligands[0]]
    endpoint=meta['endpoint']
    binding=endpoint=='membrane_pKi'
    correction=cp[ramp-1] if binding else np.log10(2)
    bkg={}
    for lig in ligands:
        baseline=[z['ratio'] for z in wp if z['ligand']==lig and z['use']=='baseline']
        assert len(baseline)==(2 if binding else 0)
        bkg[lig]=np.mean(baseline) if binding else 0.
        assert abs(np.log10(float(refs[plate,lig]['IC50_divisor']))-correction)<1e-10
    fit=[z for z in wp if z['use'] in ['competition','vehicle limit']]
    assert len(fit)==88
    x=np.array([float(z['logM_fit']) for z in fit])
    ix=np.array([ligands.index(z['ligand']) for z in fit])
    y=np.array([z['ratio']-bkg[z['ligand']] for z in fit])
    assert np.max(np.abs(y-np.array([float(z['fit_response']) for z in fit])))<1e-12
    y0=y.min()
    dy=np.ptp(y)
    y=(y-y0)/dy
    base=dict(endpoint=endpoint,run=meta['prism'].split('_')[0],ramp=ramp,plate=plate)
    local=[]
    for plateau,hill in models:
        nb=1 if plateau in ('both','bottom') else 4
        nt=1 if plateau in ('both','top') else 4
        nh={'unit':0,'common':1,'individual':4}[hill]
        def unpack(v):
            b=np.broadcast_to(v[4:4+nb],(4,))
            top=np.broadcast_to(v[4+nb:4+nb+nt],(4,))
            h=np.broadcast_to(v[4+nb+nt:],(4,)) if nh else np.ones(4)
            return v[:4],b,top,h
        def resid(v):
            p,b,top,h=unpack(v)
            return b[ix]+(top[ix]-b[ix])/(1+10**((x+p[ix])*h[ix]))-y
        lo=[2.]*4+[-np.inf]*(nb+nt)+[.2]*nh
        hi=[12.]*4+[np.inf]*(nb+nt)+[4.]*nh
        def jac(v):
            p,b,t,h=unpack(v)
            q=1/(1+10**((x+p[ix])*h[ix]))
            df=-np.log(10)*(t[ix]-b[ix])*q*(1-q)
            J=np.zeros((len(x),len(v)))
            st=np.arange(len(x))
            J[st,ix]=df*h[ix]
            J[st,4+ix%nb]=1-q
            J[st,4+nb+ix%nt]=q
            if nh:
                J[st,4+nb+nt+ix%nh]=df*(x+p[ix])
            return J
        def fit_one(init):
            return least_squares(resid,init,jac=jac,bounds=(lo,hi),max_nfev=3000,
                                 gtol=1e-11,ftol=1e-11,xtol=1e-11)
        starts=[[6.5]*4+[0.]*nb+[1.]*nt+[1.]*nh,
                [5.25,7.,5.,6.]+[.05]*nb+[.95]*nt+[.65]*nh]
        ms=[fit_one(init) for init in starts]
        assert all(m.success for m in ms)
        m=min(ms,key=lambda a:a.cost)
        p,b,top,h=unpack(m.x)
        assert np.all(top>b)
        discrep=np.max(np.abs(ms[0].x[:4]-ms[1].x[:4]))
        k=len(m.x)+1
        n=len(y)
        rss=np.dot(m.fun,m.fun)
        aicc=n*np.log(rss/n)+2*k+2*k*(k+1)/(n-k-1)
        is_ref=plateau==refplateau[endpoint] and hill=='unit'
        model=dict(**base,shared=plateau,hill_model=hill,original_shape=is_ref)
        local.append(dict(**model,k_with_residual_variance=k,scaled_RSS=rss,AICc=aicc,
                start_max_pIC50_delta=discrep,condition_J=np.linalg.cond(m.jac),
                hits_bound=np.any(m.active_mask!=0)))
        for j,lig in enumerate(ligands):
            tested=x[(ix==j)&(x>-20.)]
            ref=float(refs[plate,lig]['pIC50_prism'])
            if is_ref:
                assert abs(p[j]-ref)<0.0001
            fits.append(dict(**model,ligand=lig,pIC50=p[j],IC50_nM=10**(9-p[j]),
                pIC50_minus_prism=p[j]-ref,hill=h[j],bottom=b[j]*dy+y0,top=top[j]*dy+y0,
                unit_slope_only_corrected_p=p[j]+correction if hill=='unit' else '',
                outside_range=not(tested.min()<=-p[j]<=tested.max()),
                boundary=(p[j]<=2.0001 or p[j]>=11.9999 or h[j]<=0.2001 or h[j]>=3.9999),
                start_difference=abs(ms[0].x[j]-ms[1].x[j])))
        if not binding:
            # Leave both replicates of a nonzero concentration out for all four peptides.
            # Retain the vehicle as an anchor. Fit only using the training wells.
            doses=sorted(set(x[x > -20.]))
            assert len(doses)==10
            for dose in doses:
                hold=x==dose
                assert hold.sum()==8
                def train(init):
                    return least_squares(lambda v:resid(v)[~hold],init,jac=lambda v:jac(v)[~hold],bounds=(lo,hi),
                                         max_nfev=2500,gtol=1e-9,ftol=1e-9,xtol=1e-9)
                trial=[train(s) for s in starts]
                ok=[v for v in trial if v.success]
                chosen=min(ok,key=lambda v:v.cost) if ok else None
                pred=resid(chosen.x) if ok else np.full(len(x),np.nan)
                # Collapse technical duplicates before calculating held-out loss.
                loss=[pred[hold & (ix==i)].mean() for i in range(4)]
                cv.append(dict(**model,dose_nM=10**(9+dose),
                               RMSE_normalized=np.sqrt(np.mean(np.array(loss)**2)),
                               RMSE_ratio=dy*np.sqrt(np.mean(np.array(loss)**2)),
                               D39R_error_ratio=dy*loss[1],
                               boundary=bool(np.any(chosen.active_mask!=0)) if ok else False,
                               starts_converged=len(ok)))
    for z in local:
        z['delta_AICc']=z['AICc']-min(w['AICc'] for w in local)
        plate_summary.append(z)
save('curve_fits',fits)
save('plate_models',plate_summary)
assert len(fits)==864 and len(plate_summary)==216
print('Worst prescribed-shape pIC50 discrepancy',max(abs(z['pIC50_minus_prism']) for z in fits if z['original_shape']))
print('Largest two-start discrepancy',max(z['start_difference'] for z in fits))
# Aggregate by archived run first. This preserves pairing among receptors and variant controls.
# For non-unit Hill sensitivities the raw endpoint remains pIC50. No extrapolated Ki or KB.
def metrics(p):
    a,b,c=p
    return np.array([a,b,c,b-a,c-a,min(b,c)-a,c-max(a,b)])
metric_names=['R1','R2','R3','R2_minus_R1','R3_minus_R1','dual','R3_margin']
summary=[]
windows=[]
grid=[]
by_plate_ligand={}
for w in wells:
    if w['use']=='competition':
        key=(w['plate'],w['ligand'],round(10**(9+float(w['logM_fit'])),5))
        by_plate_ligand.setdefault(key,[]).append(w['ratio'])
probe=[]
for ep,(sharing,slopes) in itertools.product(endpoints,models):
    rows=[z for z in fits if z['endpoint']==ep and z['shared']==sharing and z['hill_model']==slopes]
    assert len(rows)==36
    sets=sorted({z['run'] for z in rows})
    assert len(sets)==3
    primary=sharing==refplateau[ep] and slopes=='unit'
    lookup={(r['run'],r['ligand'],r['ramp']):r for r in rows}
    for mode in (['pIC50',ep] if slopes=='unit' else ['pIC50']):
        key='pIC50' if mode=='pIC50' else 'unit_slope_only_corrected_p'
        meta=dict(assay=ep,scale=mode,shared=sharing,hill_model=slopes,original_shape=primary)
        for l,ref in [(k,None) for k in ligands]+[(ligands[1],ligands[0]),(ligands[3],ligands[2])]:
            group=[z for z in rows if z['ligand'] in (l,ref)]
            values=[]
            for run in sets:
                def get(lig):
                    return np.array([lookup[run,lig,r][key] for r in (1,2,3)])
                v=metrics(get(l))
                if ref:
                    v-=metrics(get(ref))
                values.append(v)
            values=np.stack(values)
            for k,name in enumerate(metric_names):
                col=values[:,k]
                relevant={'R1':[1],'R2':[2],'R3':[3],'R2_minus_R1':[1,2],'R3_minus_R1':[1,3]}.get(name,[1,2,3])
                subset=[z for z in group if z['ramp'] in relevant]
                mean=col.mean()
                se=col.std(ddof=1)/math.sqrt(3.)
                shift=t.ppf(.975,df=2)*se
                loo=(col.sum()-col)/2
                summary.append(dict(**meta,ligand=l,subtract_parent=ref or '',metric=name,
                   run1=col[0],run2=col[1],run3=col[2],n_runs=3,mean=mean,se=se,
                   t_lower=mean-shift,t_upper=mean+shift,loo_min=loo.min(),loo_max=loo.max(),
                   outside_count=sum(z['outside_range'] for z in subset),
                   boundary_count=sum(z['boundary'] for z in subset),
                   start_sensitivity_count=sum(z['start_difference']>.01 for z in subset)))
    if ep=='membrane_pKi' and primary:
        # Vary each probe Kd independently over the reported plus/minus term. Definition of
        # the R2/R3 uncertainty differs from R1, so these are perturbations, not joint CIs.
        for sign in itertools.product([-1,0,1],repeat=3):
            kd=np.array(lod)+np.array(errors)*sign
            offset=np.log10(1+np.array(tracer)/kd)
            for lig in ligands:
                mat=[metrics([lookup[run,lig,r]['pIC50']+offset[r-1] for r in (1,2,3)]) for run in sets]
                probe.append(dict(ligand=lig,kd1=kd[0],kd2=kd[1],kd3=kd[2],
                                **dict(zip(metric_names,np.mean(mat,axis=0)))))
    if ep=='apparent_pKB':
        for l,u in itertools.product(ligands,[.7,.8,.9]):
            group=[z for z in rows if z['ligand']==l]
            req=max(z['IC50_nM']*(u/(1-u))**(1/z['hill']) for z in group if z['ramp']!=1)
            cap=min(z['IC50_nM']*((1-u)/u)**(1/z['hill']) for z in group if z['ramp']==1)
            valid=not any(z['outside_range'] or z['boundary'] or z['start_difference']>.01 for z in group)
            grid_doses=set.intersection(*[{d for (p,n,d) in by_plate_ligand if p==r['plate'] and n==l} for r in group])
            assert len(grid_doses)==9
            within=max(req,min(grid_doses))<=min(cap,max(grid_doses))
            ok_tested=[]
            in_window=[]
            for dose in sorted(grid_doses):
                def fraction(z):
                    yobs=np.mean(by_plate_ligand[z['plate'],l,dose])
                    return (z['top']-yobs)/(z['top']-z['bottom'])
                small=min(fraction(z) for z in group if z['ramp']!=1)
                large=max(fraction(z) for z in group if z['ramp']==1)
                if u==.7:
                    grid.append(dict(shared=sharing,hill_model=slopes,ligand=l,nM=dose,
                                     min_R2_R3_fraction=small,max_R1_fraction=large,bracketed_and_interior=valid))
                if small>=u and large<=1-u:
                    ok_tested.append(str(dose))
                if req<=dose<=cap:
                    in_window.append(str(dose))
            windows.append(dict(shared=sharing,hill_model=slopes,ligand=l,threshold=u,
                       tested_in_window='|'.join(in_window),normalized_tested_pass='|'.join(ok_tested),
                       min_nM=req,max_nM=cap,within_assay_range=within,
                       bracketed_and_interior=valid,supported=within and valid))
save('run_contrasts',summary)
save('functional_windows',windows)
save('measured_grid',grid)
save('probe_sensitivity',probe)
save('dose_holdouts',cv)
assert len(cv)==1080
cvsummary=[]
for shared,hill in models:
    rows=[z for z in cv if z['shared']==shared and z['hill_model']==hill]
    models_here=[z for z in plate_summary if z['endpoint']=='apparent_pKB' and z['shared']==shared and z['hill_model']==hill]
    def loss(subset,key):
        return np.sqrt(np.mean([r[key]**2 for r in subset]))
    results=dict(shared=shared,hill_model=hill,n_held_plate_doses=len(rows),
                 boundary_folds=sum(z['boundary'] for z in rows),
                 failed_folds=sum(z['starts_converged']==0 for z in rows),
                 mean_delta_AICc=np.mean([z['delta_AICc'] for z in models_here]),
                 plates_best_AICc=sum(z['delta_AICc']<=1.e-7 for z in models_here),
                 RMSE_normalized=loss(rows,'RMSE_normalized'),
                 RMSE_ratio=loss(rows,'RMSE_ratio'),
                 D39R_RMSE_ratio=loss(rows,'D39R_error_ratio'))
    for r in [1,2,3]:
        subset=[z for z in rows if z['ramp']==r]
        results[f'R{r}_RMSE_ratio']=loss(subset,'RMSE_ratio')
    for u in [.7,.8,.9]:
        w=next(z for z in windows if z['ligand']==ligands[1] and z['shared']==shared and z['hill_model']==hill and z['threshold']==u)
        results['AM_double_window_'+str(round(u*100))]=w['supported']
    cvsummary.append(results)
save('functional_model_comparison',sorted(cvsummary,key=lambda z:(z['failed_folds'],z['RMSE_ratio'] if not z['failed_folds'] else 1e99)))

print('Prescribed model day-level estimates')
for z in summary:
    if z['original_shape'] and z['scale']!='pIC50' and z['metric']=='dual':
        print(z['scale'],z['ligand'],z['subtract_parent'],*(round(z[k],4) for k in ['mean','t_lower','t_upper']))
print('AM D39R/Q50W assay windows')
for z in windows:
    if z['ligand']==ligands[1] and z['threshold']==.8:
        print(z['shared'],z['hill_model'],*(round(z[k],3) for k in ['min_nM','max_nM']),z['supported'])
