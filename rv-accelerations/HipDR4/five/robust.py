"""HIP 62350 orbit in observed scan coordinates. Integrate linear terms at each sample."""
from pathlib import Path
import numpy as np,pandas as pd
from posterior import get,weight,quant,col
from bayes import Like
import os,sys
from scipy.special import logsumexp
here=Path(__file__).resolve().parent

def astrometry(a,A):
 t,s,c=A.T[:3]
 p,e,M,ci,node,om,ax=[a[k].values[:,None] for k in ['P','ecc','M0','cos_i','node','omega','photocentre_au']]
 m=(M+2*np.pi*t/p+np.pi)%(2*np.pi)-np.pi
 E=m+np.sign(m)*.85*e
 for j in range(10):
  delta=(E-m-e*np.sin(E))/(1-e*np.cos(E));E-=delta
  if abs(delta).max()<1.e-12:break
 xx=np.cos(E)-e;yy=np.sin(E)*np.sqrt(1-e**2)
 x=xx*np.cos(om)-yy*np.sin(om);y=ci*(xx*np.sin(om)+yy*np.cos(om))
 return ax*(x*(s*np.sin(node)+c*np.cos(node))+y*(s*np.cos(node)-c*np.sin(node)))

def project(Y,Q):
 return Y-(Y@Q)@Q.T

def evaluate(a,A,Q,p0,y,save=False,ng=0):
 # Orthogonal projector for astrometric nuisance columns excluding parallax.
 y=project(y,Q);p=project(p0,Q)
 u=project(astrometry(a,A),Q);v=u+p
 den=np.sum(v*v,axis=1);pl=v@y/den
 res=y-pl[:,None]*v
 chi=np.sum(res*res,axis=1)
 dof=len(y)-Q.shape[1]-1
 ll=-.5*(25+dof)*np.log1p(chi/25)-.5*np.log(den/(p@p))
 if save:
  np.testing.assert_allclose(a.ln_al,ll,atol=3.e-6,rtol=0)
  np.testing.assert_allclose(a.parallax,pl,atol=1.e-7,rtol=0)
  obs=y-(y@p)/(p@p)*p
  expected=v*pl[:,None]-(y@p)/(p@p)*p
  np.testing.assert_allclose(res,obs-expected,atol=1e-7)
  leverage=(Q*Q).sum(axis=1)+v*v/den[:,None]
  reduced=chi[:,None]-res**2/(1-leverage)
  loo=-.5*(24+dof)*np.log1p(reduced/25)-.5*np.log(den[:,None]*(1-leverage)/(p@p))
  w=weight(a);out=[]
  for j in range(len(obs)-4):
   wj=weight(a,loo[:,j]-ll)
   row=dict(mission='Gaia' if j<ng else 'Hip',index=j,year=A[j,0]+2017.5,
            obs_sigma=obs[j],residual_sigma=w@res[:,j],loo_weight_N=1/(wj@wj))
   col(row,'prediction',expected[:,j],w)
   col(row,'loo_period',a.P.values,wj)
   col(row,'loo_mass',(a.M1*a.q).values*1047.3486,wj)
   out.append(row)
  d=pd.DataFrame(out)
  d.to_csv('tables/hip62350_scans.csv',index=False,float_format='%.10g')
  print(d.groupby('mission')[['loo_weight_N','loo_period50','loo_mass50']].agg(['min','max']).to_string())
 return ll

def main():
 os.chdir(here)
 a=get('calibrated',62350,'single')
 d=Like(62350,'single').d
 evaluate(a,d['al'],d['Q'],d['pl0'],d['base']+d['par']*d['pl0'],True,int(d['ng']))
 sys.path.insert(0,str(here.parent));os.chdir(here.parent)
 import joint as j
 j.load();sid=int(d['sid'])
 samples=j.read_al()[sid]
 cases=[('reference',{}),('global_frame',dict(frame=2)),('loose_frame',dict(floor=2.,drift=.44)),
        ('hip_jitter_2p16',dict(jitter=2.16)),('inflate_gaia',dict(gscale=1.20)),('no_perspective_ast',dict(persp=False))]
 out=[]
 for key,args in cases:
  _,A,y,inv,res,ng,na,*_=j.setup(sid,samples,**args)
  ix=np.r_[0:na,len(y)-4:len(y)]
  D=np.linalg.pinv(inv,rcond=1.e-10)[ix,:10]
  U,S,_=np.linalg.svd(np.delete(D,2,axis=1),full_matrices=False)
  ll=evaluate(a,A[ix],U[:,S>1e-8],D[:,2],y[ix])
  w=weight(a,ll-a.ln_al.values)
  row=dict(case=key,IS_N=1/(w@w))
  col(row,'P',a.P.values,w);col(row,'mass',(a.M1*a.q).values*1047.3486,w)
  out.append(row)
 os.chdir(here)
 dd=pd.DataFrame(out);print(dd.to_string(index=False))
 dd.to_csv('tables/hip62350_robust.csv',index=False,float_format='%.9g')

if __name__=='__main__':main()
