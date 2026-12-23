"""Run from HipDR4 after bash build.sh. Retain the original linear design exactly."""
from pathlib import Path
import os,sys
import pandas as pd,numpy as np
root=Path(__file__).resolve().parent.parent
os.chdir(root)
sys.path.insert(0,str(root))
import joint as j
from phot.hosts import eem,model,color_interp
w=pd.read_csv('results/priority_rv.csv')
host=pd.read_csv('phot/hosts.csv',index_col='source_id')
seq=eem()
def make():
 j.load()
 obs=j.read_al()
 out=Path('five/input');out.mkdir(exist_ok=True)
 colors=host.loc[w.source_id].C0.values
 q=np.linspace(0,1,1001)
 grid=np.array([color_interp(model(z,seq),colors) for z in q])
 for l,r in enumerate(w.itertuples()):
  i=r.source_id
  h=host.loc[i]
  f,A,y,inv,res,ng,na,ir,rt,W,x=j.setup(i,obs[i])
  D=np.linalg.pinv(inv,rcond=1.e-10)
  assert np.max(np.abs((y-D@(inv@y))-res))<1.e-5
  # Orthogonalize the AL design without the parallax column. The orbital
  # displacement in au is added to that column before integrating parallax.
  ix=np.r_[0:na,len(y)-4:len(y)]
  B=np.delete(D[ix,:10],2,axis=1)
  u,s,v=np.linalg.svd(B,full_matrices=False)
  Q=u[:,s>1.e-8]
  yf=y[ix]; pf=D[ix,2]
  def project(r):return r-Q@(Q.T@r)
  y0=project(yf);pl0=project(pf)
  par=(y0@pl0)/(pl0@pl0)
  Z=D[ir,10:];Z=Z/np.linalg.norm(Z,axis=0)
  rv=y[ir]-Z@(Z.T@y[ir])
  assert abs(np.linalg.norm(res)**2-(np.linalg.norm(y0-par*pl0)**2+rv@rv))<1.e-5
  g,b,m,rg,rr,rb=grid[:,:,l].T
  # Divide out the grid total mass factor before using a sampled dynamical mass.
  modelgrid=np.stack([g,m,rg/np.cbrt((1+q)*m),rr/np.cbrt((1+q)*m)],axis=1)
  assert np.isfinite(modelgrid).all()
  np.savez(out/f'{r.hip}.npz',sid=i,al=A[ix],Q=Q,base=y0-par*pl0,pl0=pl0,par=par,
           vr=A[ir],rv=rv,Z=Z,mg=h.MG,sigma=max(h.sigma_cmd,.25),mstar=h.M1,grid=modelgrid,ng=ng)
  print(r.hip,i,'par',par,'MG',h.MG,'G(single)',g[0],g[-1],'max r',rg.max(), 'N',len(ix),len(ir))
if __name__=='__main__':make()
