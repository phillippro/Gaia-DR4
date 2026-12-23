from pathlib import Path
import numpy as np,pandas as pd
import requests, time,concurrent.futures as cf,re,hashlib
def fetch(i):
 f=Path(f'orig_{i}.html')
 if f.is_file():return
 for att in range(3):
  try:
   u=f'https://hipparcos-tools.cosmos.esa.int/cgi-bin/HIPcatalogueSearch.pl?hipiId={i}'
   r=requests.get(u,timeout=50);r.raise_for_status();assert b'IH1' in r.content
   f.write_bytes(r.content)
   print(i,len(r.content),flush=True);return
  except Exception:time.sleep(4)
def many(ids):
 with cf.ThreadPoolExecutor(3) as x:list(x.map(fetch,ids))
if __name__=='__main__':
 s=pd.read_csv('java_ref.csv')
 many(s[s.method.isna()].hip.tolist())
def merge(i):
 f=Path(f'orig_{i}.html')
 txt=f.read_text()
 hd=[re.search(r'IH'+str(j)+r'\s*:\s*([^\s]+)',txt)[1] for j in range(1,10)]
 assert int(hd[0])==i and hd[7]!='C',hd
 ra,dec,plx,mu,mv=map(float,hd[2:7])
 lines=[l for l in txt.splitlines() if re.match(r'\s*\d+\|',l)]
 assert len(lines)==int(hd[-1])
 rows=[]
 for lin in lines:
  cells=[s.strip() for s in lin.split('|')]; tag=cells[1];orb=int(cells[0])
  assert tag in ['F','N','f','n'],cells
  if tag.islower():continue
  rows.append([orb,*[float(x) if x else np.nan for x in cells[2:]]])
 data=np.array(rows);out=[]
 for io in np.unique(data[:,0]):
  part=data[data[:,0]==io];n=len(part)
  assert n in (1,2)
  sig=part[:,7]
  cov=np.diag(sig**2)
  if n>1:
   cor=part[0,8]; assert np.isfinite(cor) and abs(cor)<1 and abs(cor-part[1,8])<1.e-7
   cov[0,1]=cov[1,0]=np.prod(sig)*cor
  u=np.linalg.solve(cov,np.ones(n));err=np.sqrt(1/u.sum());u/=u.sum()
  s,c,pf,sx,cy,res=u@part[:,1:7]
  dt=sx/s if abs(s)>abs(c) else cy/c
  y=res+plx*pf+sx*mu+cy*mv
  out.append([i,-1,-1,io,dt,pf,s,c,res,err,err,y])
 x=np.array(out)
 t,pf,s,c,res,err=x[:,4:10].T
 A=np.column_stack([s,c,pf,t*s,t*c])/err[:,None];Y=res/err
 params=np.linalg.lstsq(A,Y,rcond=None)[0]
 var=np.sum((Y-A@params)**2)/(len(t)-5)
 scale=max(np.sqrt(var),1.)
 x[:,10]*=scale
 e=np.sqrt(np.diag(np.linalg.inv(A.T@A)))*scale
 assert len(x)>=6 and np.all(np.isfinite(x))
 meta=dict(hip=i,method='hip1_FN',n_ok=len(t),orig_code=hd[7],ra=ra,dec=dec,plx=plx,pmra=mu,pmdec=mv,e_ra=e[0],e_dec=e[1],e_plx=e[2],e_pmra=e[3],e_pmdec=e[4],infl=scale)
 return x,meta,lines
