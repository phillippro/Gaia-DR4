"""Process Gaia DataLink packets locally. Keep the original decimal IDs and rows."""
import sys,io,csv,json,hashlib,gzip
from pathlib import Path
import numpy as np,pandas as pd
from epoch_data import Epochs,array
from geometry import read,save,sky
from urllib.parse import urlsplit,parse_qs
from queries import epochs
def tab(g):return read('inputs/'+g+'.tsv')
def sha(x):return hashlib.sha256(x).hexdigest()
def packet(path,ids):
 blob=path.read_bytes() if path.exists() else gzip.decompress(Path(str(path)+'.gz').read_bytes())
 assert blob.endswith(b'\n'),path
 header,*data=blob.splitlines(keepends=True)
 assert header.startswith(b'solution_id,source_id,transit_id,') and b'used_by_agis_al' in header
 rows={s:[] for s in ids}; key=set();sol=set()
 for x in data:
  solution,sid,t,_=x.split(b',',3)
  sid=sid.decode(); assert sid in rows and t.isdigit() and (sid,t) not in key
  rows[sid].append(x);key.add((sid,t));sol.add(solution)
 assert len(sol)==1 and all(rows.values())
 return {s:header+b''.join(v) for s,v in rows.items()},dict(sha256=sha(blob),bytes=len(blob),transits=len(data),sources=len(ids),solution=next(iter(sol)).decode())
def estimate(h,y,ff):
 n=len(h);D=np.column_stack([h,np.ones(n)])
 z=np.linalg.lstsq(D,y,rcond=None)[0]
 X=np.c_[D,ff-1.5]
 u=np.linalg.lstsq(X,y,rcond=None)[0]
 if np.linalg.matrix_rank(X)<7:u[:]=np.nan
 return dict(offset=z[5,0],weighted=z[5,1],common=u[5,0],delta=u[6,0],common_w=u[5,1],delta_w=u[6,1],
   scatter=np.std(y[:,0]-D@z[:,0]))
def star(sid,x,r,job,isorb):
 g=float(r.G if isorb else r.phot_g_mean_mag)
 st=dict(source_id=sid,packet=job,G=g,band=r.band,color=r.bp_rp,lat=r.ecl_lat,lon=getattr(r,'ecl_lon',np.nan),ruwe=getattr(r,'ruwe',np.nan),status='coverage',visits=0,groups=0,nccd=0)
 m=pd.read_csv(io.BytesIO(x),usecols=['used_by_agis_al'])
 accepted=array(m.used_by_agis_al)==1
 st.update(nraw=len(m),ngood=int(accepted.sum()),catalog_count=r.astrometric_n_good_obs_al)
 if (accepted.sum(1)<5).all():return st,None
 p=float(r.parallax);rv=float(getattr(r,'radial_velocity',0.))
 e=Epochs(io.BytesIO(x),sid,plx=p if np.isfinite(p) else 0.,rv=rv if np.isfinite(rv) else 0.)
 n=len(e.h);ng=len(np.unique(e.groups))
 assert n==(accepted.sum(1)>=5).sum()
 st.update(visits=n,groups=ng,nccd=int(e.mask.sum()),saturation=e.sat[e.mask].mean(),gate4=(e.gate[e.mask]==4).mean())
 if n<(7 if isorb else 20) or (ng<10 and not isorb):return st,None
 if np.linalg.matrix_rank(np.c_[e.h,np.ones(n)])<6:return dict(st,status='rank'),None
 _,res,w,yy=e.reduce()
 v=pd.DataFrame(e.h,columns=sky)
 v['source_id']=sid;v['transit_id']=e.ids;v['year_offset']=e.time;v['fov']=e.fov;v['row']=e.row;v['group']=e.groups
 v['ccd']=e.mask.sum(1);v['sat']=(e.mask&e.sat).sum(1);v['g4']=(e.mask&(e.gate==4)).sum(1)
 for k in ['median','weighted']:v[k]=yy[k]*1000
 st.update(status='ok',**estimate(e.h,v[['median','weighted']].values,e.fov))
 if not isorb:
  # Restrict to the saturated Gate 4 regime to connect to the earlier 206 stars.
  mask=e.mask&(e.gate==4)&e.sat
  sel=mask.sum(1)>=5
  if sel.sum()>=20 and len(set(e.groups[sel]))>=10:
   X=np.c_[e.h[sel],np.ones(sel.sum()),e.fov[sel]-1.5]
   y=np.nanmedian(np.where(mask[sel],res[sel],np.nan),axis=1)*1000
   coef,_,rank,_=np.linalg.lstsq(X,y,rcond=None)
   if rank==7:st.update(sat_mean=coef[-2],sat_diff=coef[-1],sat_single=np.linalg.lstsq(X[:,:6],y,rcond=None)[0][-1])
  # Split before the CCD solution, with a fixed epoch at J2017.5.
  for label,sel in [('early',e.time<0),('late',e.time>=0)]:
   X=np.c_[e.h[sel],np.ones(sel.sum())]
   if sel.sum()>=10 and np.linalg.matrix_rank(X)==6:
    y=e.reduce(train=sel)[-1]['median'][sel]*1000
    st[label]=np.linalg.lstsq(X,y,rcond=None)[0][-1]
  if np.isfinite(array(e.d.colour_factor_al)).all():
   col=np.nanmedian(np.where(e.mask,array(e.d.colour_factor_al),np.nan),axis=1)
   X=np.c_[e.h,col,np.ones(n)]
   if np.linalg.matrix_rank(X)==7:st['offset_col']=np.linalg.lstsq(X,v['median'],rcond=None)[0][-1]
 return st,v
def run(name,partial=False,force=False):
 d=tab(name);byid=d.set_index('source_id')
 assert d.source_id.is_unique and not(set(d.source_id)&set(Path('inputs/previous_ids.txt').read_text().split()))
 manifest=json.loads(Path('inputs/'+name+'.json').read_text())
 rows=[];vis=[];ledger={};seen=set()
 stage=Path('tmp/chunks');stage.mkdir(exist_ok=True,parents=True)
 for job,url in manifest.items():
  ids=parse_qs(urlsplit(url).query)['ID'][0].split(',')
  assert epochs(ids)==url and not set(ids)&seen;seen.update(ids)
  f=Path('raw')/job
  if partial and not f.exists() and not Path(str(f)+'.gz').exists():continue
  try:data,info=packet(f,ids)
  except (AssertionError,ValueError,KeyError):
   if partial:continue
   raise
  k=stage/(job[:-4]+'_'+info['sha256'][:14]+'.json')
  b=k.with_suffix('.tsv')
  if not k.exists() or force:
   a=[];u=[]
   for i in ids:
    ss,x=star(i,data[i],byid.loc[i],job,name in ('orbit','focus'))
    a.append(ss)
    if x is not None:u.append(x)
   pd.concat(u).to_csv(b,sep='\t',index=False,float_format='%.17g')
   k.write_text(json.dumps(a,default=lambda x:x.item()))
  rows.extend(json.loads(k.read_text()));vis.append(read(b))
  ledger[job]=dict(url=url,**info)
  print('Verified',job,info['transits'],flush=True)
 assert seen==set(d.source_id)
 if not rows:return
 t=pd.DataFrame(rows);v=pd.concat(vis,ignore_index=True)
 assert t.source_id.is_unique and not v.duplicated(['source_id','transit_id']).any()
 folder='tmp' if partial else 'results'
 t.to_csv(folder+'/'+name+'_fits.tsv',sep='\t',index=False,float_format='%.17g')
 v.to_csv(folder+'/'+name+'_visits.tsv.gz',sep='\t',index=False,float_format='%.17g',compression={'method':'gzip','compresslevel':4,'mtime':0})
 Path(folder+'/'+name+'_packets.json').write_text(json.dumps(ledger,indent=2)+'\n')
 print(name,len(t),len(v),t.status.value_counts().to_dict())
if __name__=='__main__':
 for arg in sys.argv[1:]:
  if not arg.startswith('-'):run(arg,'--partial' in sys.argv,'--fresh' in sys.argv)
