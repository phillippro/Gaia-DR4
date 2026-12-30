from fit import *
from pathlib import Path
import rebound,pandas as pd
def make(m,o,k):
 n=len(m);state=np.zeros((n,6));G=.0002959122082855911
 def add(a,b,j):
  A=sum(m[a]);B=sum(m[b]);P,e,M,I,w,l=o[j]
  q=rebound.Simulation();q.G=G;q.add(m=A);q.add(m=B,P=P,e=e,M=M,inc=I,omega=w,Omega=l-w)
  z=q.particles[1];v=np.r_[z.xyz,z.vxyz]
  state[a]+=v*B/(A+B);state[b]-=v*A/(A+B)
 add([0],[1],1)
 if k==31:add([0,1],[3],2)
 if k==22:add([2],[3],2)
 add([0,1]+([3] if k==31 else []),[2]+([3] if k==22 else []),0)
 q=rebound.Simulation();q.G=G;q.integrator='ias15'
 for a,(x,y,z,u,v,w) in zip(m,state):q.add(m=a,x=x,y=y,z=z,vx=u,vy=v,vz=w)
 return q
def test(i,k,s):
 M=Model(i,k);M.h/=2
 d=np.load(f'b{i}_{k}_{s}.npz');x=d['X'][d['L'].argmax()];v=M.like(x,True);m,o=M.pars(x)
 baseline=M.out[M.back].copy();exact=np.empty_like(M.out)
 for sign in [1,-1]:
  q=make(m,o,k)
  for j in np.where(M.ts*sign>=0)[0][::sign]:
   q.integrate(float(M.ts[j]));exact[j]=[[z.x,z.y,z.vz*1731.4568368] for z in q.particles]
 diff=baseline-exact[M.back];t=len(M.y);fl=v[M.n:2*M.n];par=v[M.n*2]
 return [i,k,s,np.std(par*(np.sum(diff[:t,:,:2]*fl[None,:,None],1)*M.A).sum(1)),np.std(diff[t:,0,2])]
if __name__=='__main__':
 rows=[]
 for s in [11,22,33]:
  for i in [0,2,1]:
   for k in [3,22,31]:
    while not Path(f'b{i}_{k}_{s}.npz').exists():time.sleep(1)
    row=test(i,k,s);print(row,flush=True);rows.append(row)
 pd.DataFrame(rows,columns=['target','model','seed','al_std_mas','rvA_std_kms']).to_csv('ias15.csv',index=False)
