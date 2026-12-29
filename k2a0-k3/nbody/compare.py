from infer import *
from scipy.special import logsumexp
import glob
from test41 import isolate,best41
rng=np.random.default_rng(777)
from multiprocessing import Pool
def one(args):
 k,i,kep=args
 tag=str(k)+('K' if kep else '')
 a=np.load(('run' if tag in ['31','3K'] else 'better')+'%s_%s.npy'%(tag,i));a=a[len(a)//2:]
 out=[]
 g=np.random.default_rng(100*k+i)
 for j in np.linspace(0,len(a)-1,220,dtype=int):
  q=decode(a[j,:-1]);res=calc(q,k,kep=kep,detail=True)
  if res is None:continue
  b,c1,c2,r,r1,r2,ll=res
  sky,rv=simulate(q,k,kep=kep)
  H=X.copy();H[:,2]+=sky
  es=[np.hypot(s,np.exp(q[17])),np.hypot(sv,np.exp(q[18])),np.hypot(d.err.values,np.exp(q[19]))]
  B=np.linalg.cholesky(np.linalg.inv((H/es[0][:,None]).T@(H/es[0][:,None])))@g.normal(size=9)
  rr=[r-H@B,r1-g.normal()/np.linalg.norm(1/es[1]),r2-g.normal()/np.linalg.norm(1/es[2])]
  point=np.concatenate([-.5*((R/E)**2+np.log(2*np.pi*E**2)) for R,E in zip(rr,es)])
  D=dict(model=tag,chain=i,step=j+len(a),post=a[j,-1],plx=b[2]+B[2],AL_rms=np.std(r)*1000,Gaia_rms=np.std(r1),APO_rms=np.std(r2),lnL=sum(ll),loglikeAL=ll[0],loglikeGaia=ll[1],loglikeAPO=ll[2])
  D.update(zip(names,q))
  if k==22:
   D['shareCD']=(q[4]+q[21])/(1+q[3]+q[4]+q[21])
   D['phot_amp']=b[2]*1000*D['shareCD']*abs(q[20]/(q[2]+q[20])-q[21]/(q[4]+q[21]))*((q[2]+q[20])*(q[22]/365.2569)**2)**(1/3)
   D['FC_over_scaling']=q[4]/(q[2]/q[0])**4
  out.append((D,point))
 return out
if __name__=='__main__':
 jobs=[(k,i,False) for k in [3,22,31] for i in range(1,5) if (k,i)!=(31,2)]+[(3,1,True)]
 with Pool(5) as pool:rows=sum(pool.map(one,jobs),[])
 df=pd.DataFrame([d for d,p in rows]);pt=np.stack([p for d,p in rows])
 df.to_csv('samples.csv',index=False)
 comp=[];stats=[]
 for tag,b in df.groupby('model'):
  l=pt[b.index]
  lm=logsumexp(l,axis=0)-np.log(len(l))
  p_eff=l.var(axis=0,ddof=1);sc=lm-p_eff
  print(tag,'elpd',sc.sum(),'parts',sc[:n].sum(),sc[n:n+N].sum(),sc[n+N:].sum(),'p',p_eff.sum(),'maxvar',p_eff.max(),flush=True)
  comp.append([tag,sc.sum(),p_eff.sum(),sc[:n].sum(),sc[n:n+N].sum(),sc[n+N:].sum(),sum(p_eff>.4)])
  for col in ['mA','mB','mC','mD','fB','fC','fD','Pw','Pb','Px','ex','ix','AL_rms','Gaia_rms','APO_rms','shareCD','phot_amp','FC_over_scaling','lnL','loglikeAL','loglikeGaia','loglikeAPO','plx']:
   if b[col].notna().sum()==0:continue
   z=b[col].values.reshape(-1,220);chain=z.reshape(-1,110)
   W=chain.var(axis=1,ddof=1).mean()
   rh=np.sqrt(109/110+chain.mean(axis=1).var(ddof=1)/W)
   stats.append([tag,col,*np.quantile(z,[.16,.5,.84]),rh])
 pd.DataFrame(stats,columns=['model','parameter','p16','p50','p84','split_R']).to_csv('summary.csv',index=False)
 pd.DataFrame(comp,columns='model elpd_WAIC p_eff AL GaiaRV APO n_var_gt_04'.split()).to_csv('comparison.csv',index=False)
