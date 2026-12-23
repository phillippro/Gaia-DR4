from types import SimpleNamespace
"""Independent starts, orbit quality cuts and nuisance-parameter sensitivity. No ephemeris from a prior orbit is used."""
import joint as j
import numpy as np,pandas as pd,glob,os,time,sys,traceback
from pathlib import Path
from phot.twins import analyze
def quality(z):
 z=z.copy()
 z['in_band']=z.P.between(5,50)
 z['coverage']=z.iad_strict.eq(True)&z.rv_ok.eq(True)&(z.nd>=8)&(z.span>=3)&(z.ng>=20)&(z.nh>=20)
 z['ast_shape']=z.in_band&(z.e<.95)&(z.eP<.15*z.P)&(z.ea0<.30*z.a0)&(z.ee<.20)&(z.einc<20)&(z.enode<30)&(z.elong<40)&((z.eomega<45)|(z.e+z.ee<.25))&(z.dast>=100)&(z.chiG<3)&(z.chiH<3)&(z.plx>0)
 z['one_mode']=z.ast_shape&(z.gap>=9)
 z['rv_support']=(z.K>=3*z.eK)&(z.drv>=25)&(z.chiR<4)&(z.K<150)
 z['joint']=z.coverage&z.one_mode&z.rv_support
 return z
def loose(b):
 return b.rv_ok and b.nd>=8 and b.span>=3 and b.ng>=20 and 4.7<=b.P<=53 and b.e<.97 and b.eP<.23*b.P and b.ee<.3 and b.einc<32 and b.chiG<4 and b.chiH<4 and b.chiR<5 and b.drv>16 and b.gap>3 and b.K>1.9*b.eK
def vary(b,d,dark=False):
 i=b.source_id
 pars=j.topars(b)
 if j.stars[i]['parallax']<=0:return {}
 alt=[]
 tests=dict(no_frame=dict(frame=0),all_frame=dict(frame=2),no_persp=dict(persp=False),hip_noise=dict(floor=2.16,jitter=2.16),earlyAL=dict(drop=1),lateAL=dict(drop=2),earlyRV=dict(skiprv=1),lateRV=dict(skiprv=2))
 for name,options in tests.items():
  try:
   v=j.solve(i,d,initial=pars,only=True,dark=dark,**options)
   u={k:v[k] for k in 'P e inc K Mdark a0'.split()};u['variant']=name;alt.append(u)
  except Exception:alt.append({'variant':name,'P':np.nan})
 a=pd.DataFrame(alt)
 q=abs(a.P/b.P-1);qp=abs(a.inc-b.inc);dk=abs(a.K/b.K-1)
 return dict(stable=bool(q.notna().all() and max(q)<.15 and max(qp)<15 and max(dk)<.5 and max(abs(a.e-b.e))<.20),
  worstP=q.max(),worsti=qp.max(),worstK=dk.max(),worste=abs(a.e-b.e).max(),
  frame_dP=q.iloc[0],global_dP=q.iloc[1],persp_dP=q.iloc[2],noise_dP=q.iloc[3],AL_dP=q.iloc[4:6].max(),RV_dP=q.iloc[6:].max(),M_min=a.Mdark.min(),M_max=a.Mdark.max())
def more(pair):
 b,d=pair;i=b.source_id;rown={}
 try:
  if loose(b) or (b.Mdark<100 and b.eP<.3*b.P and 4.8<b.P<52 and b.chiG<4 and b.chiR<5 and b.gap>1.5):
   x=j.solve(i,d,dense=True,limits=True,initial=j.topars(b))
   a=next(quality(pd.DataFrame([x])).itertuples())
   if a.joint or (a.Mdark<100 and a.ast_shape):x.update(vary(a,d))
   rown['ref']=x
  if j.stars[i]['clean_host'] or (b.Mdark<110 and b.chiG<4 and b.chiR<5 and 4.5<b.P<55 and b.eP<.25*b.P and b.gap>2):
   y=j.solve(i,d,dense=True,dark=True,limits=True,initial=j.topars(b))
   m=next(quality(pd.DataFrame([y])).itertuples())
   if (m.Mdark<130 and 4<=m.P<=56 and m.chiG<4 and m.chiR<5) or m.joint:y.update(vary(m,d,dark=True))
   rown['dark']=y
 except Exception:
  print('FAILED',i,flush=True);traceback.print_exc()
 return rown
def run(watch=False,workers=4):
 j.load()
 start=time.time();Path('deep').mkdir(exist_ok=True)
 with j.mp.get_context('fork').Pool(workers) as pool:
  for _ in range(500 if watch else 1):
   for p in sorted(Path('fits').glob('*.parquet')):
    if p.stem=='cat':continue
    out=Path('deep')/(p.stem+'.ok')
    if out.exists():continue
    b=pd.read_parquet(p);d=j.read_al(['al/'+p.name])
    r=list(pool.imap_unordered(more,((SimpleNamespace(**v._asdict()),d[v.source_id]) for v in b.dropna(subset=['P']).itertuples()),chunksize=1))
    ns=[]
    for k in ['ref','dark']:
     x=pd.DataFrame([v[k] for v in r if k in v]);ns.append(len(x))
     if len(x):
      path=Path('deep')/(p.stem+'_'+k+'.parquet')
      x.sort_values('source_id').to_parquet(path.with_suffix('.tmp'),index=False);os.replace(path.with_suffix('.tmp'),path)
    out.write_text(str(ns))
    print(p,ns,round(time.time()-start,1),time.ctime(),flush=True)
   if watch:time.sleep(5)
if __name__=='__main__':run('watch' in sys.argv,int(sys.argv[2]) if len(sys.argv)>2 else 4)
