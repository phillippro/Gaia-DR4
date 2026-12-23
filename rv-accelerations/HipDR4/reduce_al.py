import os,time,sys,glob,csv,gzip,collections,concurrent.futures as cf,re
from pathlib import Path
import pandas as pd,numpy as np
import gaiamock.dr4 as dr
phot=pd.read_csv('phot/stars.csv',index_col=0)[['phot_g_mean_mag','bp_rp']].T.to_dict('list')
def read(path):
 if path.name.endswith('.gz'):
  with gzip.open(path,'rt') as f:
   raw=csv.reader(f);header=next(raw)
   for row in raw:yield row
 else:
  with path.open() as file:
   for line in file:
    if '<TR>' in line:
     for block in line.split('<TR>')[1:]:
      yield block.split('</TR>')[0][4:-5].split('</TD><TD>')
def toks(x):
 return x.strip(' {}[]()').replace(',',' ').split()
def arr(x):
 return [float(u) if u not in ('None','?','null','NULL') else np.nan for u in toks(x)]
def ints(x):
 return [int(u) if u not in ('None','?','NaN','null','NULL') else None for u in toks(x)]
def tf(u):return bools.get(u.lower())
bools={'true':True,'t':True,'false':False,'f':False,'0':False,'1':True}
def reduce(path):
 start=time.time()
 out=Path('al')/(path.name.split('.')[0]+'.parquet')
 d=collections.defaultdict(list);seen=set();q=collections.Counter()
 for r in read(path):
  i,k=int(r[1]),int(r[2]);g,c=phot[i]
  if (i,k) in seen:continue
  seen.add((i,k));d[i]
  if tf(r[26])!=False or tf(r[27])!=False or not r[21] or not r[7] or not r[10]:continue
  u=[tf(t) for t in toks(r[21])]
  if sum(v==True for v in u[1:])<3:continue
  flag=ints(r[25])
  if g<6:flag,_=dr.gate4_flags(flag,ints(r[32]))
  val,reason,_=dr.reduce_transit(False,False,u,flag,arr(r[16]),arr(r[19]),arr(r[6]),arr(r[8]),float(r[10]),float(r[7]))
  if val:d[i].append((i,k,*val,float(r[3]),float(r[4])))
  q[reason]+=1
 dfs=[]
 for i,v in d.items():
  if not v:continue
  df=pd.DataFrame(v,columns=['source_id','transit_id','t','psi','pf','y','formal','ra0','dec0']).sort_values('t')
  g,c=phot[i];c=c if np.isfinite(c) else 1.
  df['sig']=df.formal*dr.k_for_fit(g,c)[0]
  df['tmpl']=dr.field_template(df.t.values,df.transit_id.values,c)
  dfs.append(df)
 t=pd.concat(dfs,ignore_index=True)
 t.to_parquet(out.with_suffix('.part'),index=False);os.replace(out.with_suffix('.part'),out)
 print(path,len(d),len(seen),len(dfs),len(t),round(time.time()-start,1),q,flush=True)
def safe(path):
 try:reduce(path)
 except Exception:
  import traceback
  traceback.print_exc()
if __name__=='__main__':
 Path('al').mkdir(exist_ok=True)
 seen=set()
 with cf.ProcessPoolExecutor(3) as pool:
  for _ in range(500 if 'watch' in sys.argv else 1):
   for p in list(Path('astro').glob('*.vot'))+list(Path('esa').glob('*.csv.gz')):
    if p not in seen and not Path('al/'+p.name.split('.')[0]+'.parquet').exists():
     seen.add(p);pool.submit(safe,p)
   if 'watch' in sys.argv:time.sleep(6)
