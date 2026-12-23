"""Fixed-period likelihood scans and independent competing modes for survivors."""
from pathlib import Path
import joint as j, numpy as np,pandas as pd,os,sys,time
from assess import quality
def init():
 import freeprof,darkprof
 j.corbit=freeprof
 sys.modules['cdark']=darkprof
 j.load()
 pri=pd.read_csv('phot/priors.csv')
 pri=pri[~pri.kind.eq('pulsation')&pri.P_yr.between(1.8,100)]
 global anchors
 anchors={i:g.P_yr.to_numpy() for i,g in pri.groupby('source_id')}
def run(pair):
 from types import SimpleNamespace
 vals,d,dark=pair
 b=SimpleNamespace(**vals)
 i=b.source_id
 f,A,y,inv,r,ng,na,ir,rt,W,x=j.setup(i,d,dark=dark)
 p=j.topars(b)
 period=np.unique(np.r_[np.geomspace(1.8,100,80),b.P*np.array([1/1.2,1.,1.2,.95,1.05]),anchors.get(i,[]),[5,10,20,50]])
 lps=np.log(period);seq=[(e,t) for e,n in [(0.01,1),(.4,5),(.73,8),(.90,5)] for t in np.arange(n)*2*np.pi/n]
 z=f.grid(np.array([(lp,e,t) for lp in lps for e,t in seq])).reshape(len(period),len(seq),-1)
 rows=[];scale=max(1.,b.chiR,b.chiH,b.chiG)
 for lp,v in zip(lps,z):
  iseed=[np.argmax(v[:,8]+v[:,10]),np.argmax(v[:,8]+v[:,9]),np.argmax(v[:,8]),np.argmax(v[:,9])]
  g=np.vstack([v[np.unique(iseed),:8],p])
  if dark:
   zz=g.copy();zz[:,5:7]+=np.pi;g=np.vstack((g,zz))
  opt=f.opt(g,lp,lp,32)
  rows.append(opt[np.argmin(opt[:,8])])
 vals=np.array(rows)
 dist=abs(vals[:,0]-p[0]);remote=dist>np.log(1.2)-1.e-9
 alts=[]
 for a,c in [(np.log(1.8),p[0]-np.log(1.2)),(p[0]+np.log(1.2),np.log(100))]:
  outside=vals[(vals[:,0]>=a-1.e-9)&(vals[:,0]<=c+1.e-9)]
  seeds=outside[np.argsort(outside[:,8])[:10],:8]
  alts.extend(f.opt(seeds,a,c,100))
 alt=np.array(alts)[np.argmin(np.array(alts)[:,8])]
 uncon=f.opt(vals[np.argsort(vals[:,8])[:9],:8],np.log(1.8),np.log(100),100)
 best=uncon[np.argmin(uncon[:,8])]
 prof=pd.DataFrame(vals,columns='logP e ph loga i Omega w K chi steps'.split());prof['P']=period
 prof['dchi']=(prof.chi-b.chi)/scale
 prof['source_id']=int(i);prof['hip']=int(b.hip);prof['model']='dark' if dark else 'free'
 prof['outside']=remote
 prof['gap_profile']=(alt[8]-b.chi)/scale;prof['alt_profile']=np.exp(alt[0])
 prof['improve']=(b.chi-best[8])/scale;prof['best_profile']=np.exp(best[0])
 prof['e_profile']=best[1];prof['i_profile']=np.degrees(best[4])
 prof['M_profile']=j.mass((np.exp(best[3])/b.plx)**3/np.exp(2*best[0]),b.M1)
 return prof
def process(watch=False,n=3):
 init()
 dest=Path('profiles');dest.mkdir(exist_ok=True)
 h=pd.read_csv('phot/hosts.csv',index_col=0)
 start=time.time()
 with j.mp.get_context('fork').Pool(n) as pool:
  for _ in range(600 if watch else 1):
   for fid in sorted(Path('deep').glob('*.ok')):
    path=dest/(fid.stem+'.parquet')
    if path.exists():continue
    tasks=[];al=j.read_al(['al/'+fid.stem+'.parquet'])
    for kind in ['ref','dark']:
     file=Path('deep')/(fid.stem+'_'+kind+'.parquet')
     if not file.exists():continue
     d=quality(pd.read_parquet(file)).join(h[['clean_host','no_prior_known']],on='source_id')
     if kind=='ref':sub=d.joint|((d.Mdark<100)&d.ast_shape)
     else:sub=d.clean_host&(d.Mdark<110)&d.in_band&(d.chiG<4)&(d.chiR<5)&(d.eP<.31*d.P)&(d.ea0<.55*d.a0)
     for b in d[sub].itertuples():
      tasks.append((b._asdict(),al[b.source_id],kind=='dark'))
    res=list(pool.imap_unordered(run,tasks))
    q=pd.concat(res,ignore_index=True) if len(res) else pd.DataFrame()
    q.to_parquet(path.with_suffix('.tmp'),index=False);os.replace(path.with_suffix('.tmp'),path)
    print(fid.stem,len(res),round(time.time()-start,1),time.ctime(),flush=True)
   if watch:time.sleep(4)
if __name__=='__main__':process('watch' in sys.argv,int(sys.argv[2]) if len(sys.argv)>2 else 3)
