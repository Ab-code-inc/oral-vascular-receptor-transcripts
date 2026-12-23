"""Crosswalk original healthy donor atlas rows to deposited matrices and audit all 13 fields plus total counts. No barcodes or unit identifiers saved."""
import csv, gzip, io, pathlib, tarfile, zipfile, sys, collections, hashlib
import numpy as np

root=pathlib.Path(sys.argv[1]).resolve()
atlas=pathlib.Path(sys.argv[3]).resolve()
archive=pathlib.Path(sys.argv[2]).resolve()
fields="CALCRL RAMP1 RAMP2 RAMP3 PECAM1 CDH5 CLDN5 ACTA2 MYH11 CNN1 TAGLN KCNJ8 ABCC9".split()
keys="cohort code condition cell_class unit_type total_counts".split()
columns=keys+fields
classes={'Endothelial','Mural'}
series=['GSE164157','GSE224676','GSE274562']
def read(f):
 with gzip.open(f,'rt') as g:
  yield from csv.DictReader(g)
def match(row):
 return row['cohort'] in series and row['unit_type']=='donor' and row['condition']=='healthy' and row['cell_class'] in classes
def counts(r): return np.array([int(float(r[x])) for x in ['total_counts']+fields],dtype=np.int64)
def checksum(p):
 with p.open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def matrix(names, stream):
 def get(suffix):
  hit=[f for f in names if f.endswith(suffix)]
  assert len(hit)==1
  return gzip.open(stream(hit[0]),'rb')
 cells=[v.strip().decode() for v in get('barcodes.tsv.gz')]
 genes=[v.decode().split('\t')[1].strip() for v in get(('genes.tsv.gz','features.tsv.gz'))]
 select=np.zeros(len(genes)+1,dtype=np.int32)
 for j,g in enumerate(fields,1):
  assert genes.count(g)==1,(g,genes.count(g))
  select[genes.index(g)+1]=j
 values=np.zeros((len(cells),1+len(fields)),dtype=np.int64)
 with get('matrix.mtx.gz') as handle:
  nf,nc,nnz=map(int,next(line for line in handle if not line.startswith(b'%')).split())
  assert (nf,nc)==(len(genes),len(cells))
  lines=0
  while True:
   chunk=handle.read(512*1024)
   if not chunk:break
   arr=np.fromstring(chunk+handle.readline(),sep=' ',dtype=np.int64).reshape(-1,3)
   lines+=len(arr)
   gi,ci,num=arr.T
   assert gi.min()>0 and gi.max()<=nf and ci.min()>0 and ci.max()<=nc and num.min()>=0
   ci=ci-1
   np.add.at(values[:,0],ci,num)
   target=select[gi]
   idx=target>0
   np.add.at(values,(ci[idx],target[idx]),num[idx])
  assert lines==nnz
 return cells,values

def dense(f):
 with gzip.open(f,'rb') as g:
  cells=next(g).decode().rstrip().split('\t')[1:]
  seen=set()
  values=np.zeros((len(cells),1+len(fields)),dtype=np.int64)
  for line in g:
   gene,vals=line.split(b'\t',1)
   gene=gene.decode()
   n=np.fromstring(vals,sep='\t',dtype=np.int64)
   assert len(n)==len(cells) and n.min()>=0
   values[:,0]+=n
   if gene in fields:
    assert gene not in seen
    seen.add(gene)
    values[:,fields.index(gene)+1]=n
  assert seen==set(fields)
 return cells,values

def fetch(t,s,gsm):
 names=[v for v in t.getnames() if v.startswith(gsm+'_')]
 if s=='GSE164157':
  cells,n=matrix(names,t.extractfile)
 elif s=='GSE274562':
  assert len(names)==1
  with zipfile.ZipFile(io.BytesIO(t.extractfile(names[0]).read())) as z:
   cells,n=matrix(z.namelist(),z.open)
 else:
  cells,n=dense(t.extractfile(next(v for v in names if v.endswith('counts.tsv.gz'))))
 assert len(set(cells))==len(cells)
 return {gsm+':'+cell:values for cell,values in zip(cells,n)}

audit=[]
sources=[]
sources.append([atlas.name,checksum(atlas)])
def compare(s,before,after):
 for i,g in enumerate(['total_counts']+fields):
  a=before[:,i];b=after[:,i]
  audit.append(dict(series=s,feature=g,cells=len(a),export_positive=int((a>0).sum()),source_positive=int((b>0).sum()),discrepant=int((a!=b).sum()),export_total=int(a.sum()),source_total=int(b.sum())))
  if (a!=b).any():print(s,g,'positive atlas, source, mismatches',int((a>0).sum()),int((b>0).sum()),int((a!=b).sum()),flush=True)
  if g=='total_counts': print('source minus atlas depth range',np.quantile(b-a,[0,.01,.1,.5,.90,.99,1.]),'ratios',np.quantile(b/a,[0,.5,1.]),flush=True)
  if g in fields[:4]: assert np.array_equal(a,b),g
  assert (b>0).any(),g

atlas_rows=collections.defaultdict(list)
units=collections.defaultdict(set)
for r in read(atlas):
 s=r['cohort']
 if s in series: units[s].add(r['unit'])
 if match(r):atlas_rows[s].append(r)
for s in series:
 p=root/'pulp/inputs'/(s+'.csv.gz')
 tar=archive/(s+'_RAW.tar')
 sources.extend([[p.name,checksum(p)],[tar.name,checksum(tar)]])
 codes={k:s+'_U'+str(i+1).zfill(2) for i,k in enumerate(sorted(units[s]))}
 export=[r for r in read(p) if match(r)]
 link=atlas_rows[s]
 assert len(export)==len(link)==len(set(r['cell'] for r in link))
 for r,x in zip(export,link):
  assert all(x[g]==r[g] for g in keys if g not in ['code','total_counts']) and r['code']==codes[x['unit']] and np.array_equal(counts(r),counts(x))
 fresh={}
 with tarfile.open(tar,'r') as tf:
  for gsm in sorted(set(r['cell'].split(':')[0] for r in link)):
   fresh.update(fetch(tf,s,gsm))
 old=np.stack([counts(x) for x in export])
 new=np.stack([fresh[x['cell']] for x in link])
 compare(s,old,new)
 with gzip.GzipFile(s+'.csv.gz','wb',mtime=0) as f,io.TextIOWrapper(f,encoding='utf8',newline='') as h:
  out=csv.DictWriter(h,fieldnames=columns)
  out.writeheader()
  for r,nn in zip(export,new):
   a={k:r[k] for k in keys}
   a.update(zip(['total_counts']+fields,nn))
   out.writerow(a)
 print(s,len(export),'confirmed, raw receptor counts agree',flush=True)
with open('marker_audit.csv','w') as h:
 w=csv.DictWriter(h,fieldnames=list(audit[0]));w.writeheader();w.writerows(audit)
with open('sources.csv','w') as h:
 w=csv.writer(h);w.writerow(['file','sha256']);w.writerows(sources)
