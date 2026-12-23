"""Check the numerical results offline. No simulations, plate optimisation, network or raw reads."""
from pathlib import Path
import csv,hashlib,math,os,shutil,subprocess,sys
if len(sys.argv)!=4 or not __debug__:raise SystemExit('python3 -B check.py D5_Additional_source_tables new_results design.csv')
H=Path(__file__).resolve().parent
D=Path(sys.argv[1]).resolve()
N=Path(sys.argv[2]).resolve()
design=Path(sys.argv[3]).resolve()
for var in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[var]='1'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def read(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.reader(f))
def compare(file,ref):
    a=read(file)
    b=read(ref)
    if not len(a)==len(b) or a[0]!=b[0]:raise ValueError(file)
    # Locale-specific R collation changes the order of matched specifications.
    keys={'scaffold_primary':8,'scaffold_models':8,'scaffold_sensitivity':2,
          'scaffold_concentrations':2,'balanced_holdouts':5,'balanced_separation':3,
          'comparison_thresholds':3,'comparison_threshold_counts':2,'directions':6,
          'counts':3,'components':3,'targets':6}
    width=keys[file.stem]
    for group in [a,b]:
        group[1:]=sorted(group[1:],key=lambda r:tuple(r[:width]))
        assert len({tuple(r[:width]) for r in group[1:]})==len(group)-1
    for i,(r,s) in enumerate(zip(a,b)):
        assert len(r)==len(s)
        for j,(x,y) in enumerate(zip(r,s)):
            if x==y:continue
            assert math.isclose(float(x),float(y),rel_tol=1e-7,abs_tol=1e-7),(file,i,j,x,y)
def call(folder,name,*args):
    head=['Rscript','--vanilla'] if name.endswith('.R') else [sys.executable,'-B']
    subprocess.run(head+[str(name)]+list(map(str,args)),cwd=folder,check=True)
def stage(f,g):
    g.parent.mkdir(parents=True,exist_ok=True)
    shutil.copyfile(f,g)
with (D/'index.csv').open() as f: entries=list(csv.DictReader(f))
assert len(entries)==244 and len(set(r['table'] for r in entries))==len(entries)
for r in entries:
    p=D/r['table']
    assert p.resolve().is_relative_to(D) and sha(p)==r['sha256'],p
print('Matched all D5 table digests.',flush=True)
N.mkdir(parents=True,exist_ok=False)
for s in ('review.py','review.R'):call(H,s,D)
V=N/'validation'
Y=V/'results'
C=V/'vascular_revision/control'
for s in ['S5_comparison','reader_values','refits']:
    stage(D/'reader'/(s+'.csv'),N/'results/raw'/(s+'.csv'))
for s in ['run_contrasts','curve_fits','functional_windows']:
    stage(D/'pharmacology'/(s+'.csv'),V/'pharmacology/tables'/(s+'.csv'))
for s in ['comparison_blocks','pilot_identity','pilot_frames','mdscore_components','legacy_calibration','comparison_checks','pilot_qc']:
    stage(D/'structure'/(s+'.csv'),Y/(s+'.csv'))
stage(design,V/'inputs/design.csv')
for s in ['balance.py','scaffolds.R','md_audit.R']:
    stage(H/s,V/'scripts'/s)
    call(V,'scripts/'+s)
for name in ['balanced_holdouts','balanced_separation','scaffold_primary','scaffold_concentrations','scaffold_sensitivity','scaffold_models']:
    compare(Y/(name+'.csv'),D/'assay_checks'/(name+'.csv'))
for name in ['comparison_threshold_counts','comparison_thresholds']:
    compare(Y/(name+'.csv'),D/'structure'/(name+'.csv'))
for s in ('pairs.py','check.R'):
    stage(H/s,C/s)
    call(C,s)
for name in ('directions','counts','components','targets'):
    compare(C/(name+'.csv'),D/'control'/(name+'.csv'))
print('Matched 12 regenerated numerical tables using a tolerance of 1e-7. The upstream inputs and procedures have separate access requirements.')
