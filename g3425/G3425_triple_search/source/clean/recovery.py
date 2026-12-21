from mc import *
from scipy.stats import binomtest
import sys
def response(obj,prod,v):
 # v n x 6 velocities, interpolation on 4 km/s fine grid
 u=(v-velocity[0])/4;ii=np.floor(u).astype(int);f=(u-ii).astype('f')
 assert ii.min()>=0 and ii.max()<nv-1
 y=np.zeros((len(u),6,obj.F),'f')
 for l in range(3):
  T=prod[l];z=T[ii]+(T[ii+1]-T[ii])*f[:,:,None]
  y+=obj.W[l].astype('f')@z
 return y.reshape(len(u),-1)
def run(cf,variant,n,group,seed):
 rng=np.random.default_rng(seed);obj=Search(cf);null1=np.load(f'null{cf}_1.npy');null3=np.load(f'null{cf}_3.npy')
 thr=max(np.quantile(null1,.95),np.quantile(null3,.95))
 t=time.time()
 records=[];res=[]
 for s in (0,1):
  pro=np.load(f'prod{s}_{variant}.npy',mmap_mode='r')
  for j,rot in enumerate(inj_spin):
   rec=[];A=pro[:,j*nv:(j+1)*nv]
   for _ in range(n//256):
    # Off-grid, independently drawn orientation, phase and period per injection
    pp=2*40**rng.uniform(size=256);inc=np.rad2deg(np.arccos(rng.uniform(size=256)));phase=rng.uniform(size=256)
    vel=track(s,pp,inc,phase)
    if variant!='std':vel=vel+rng.normal(size=vel.shape)*np.array([3.,1.,1.,1.,1.,1.])
    dot=response(obj,A,vel)
    # systematic template stress: weaker metal lines, lower contrast
    if variant=='weak':dot*=.8
    sign=obj.signs(rng,256,group);noise=sign@obj.B
    stat=obj.search(noise+dot)
    rec.append(np.c_[pp,inc,phase,stat])
   rec=np.vstack(rec);records.append(np.c_[np.full(n,s),np.full(n,rot),rec])
   det=np.sum(rec[:,-1]>thr);weak=np.sum(rec[:,-1]<=obj.obs+1e-5)
   res.append([s,rot,n,thr,det/n,bounds(det,n)[0],weak/n,bounds(weak,n)[1],*np.quantile(rec[:,-1],[.05,.5,.95])])
   print(cf,variant,s,rot,round(det/n,4),round(weak/n,4),round(res[-1][7],4),np.round(res[-1][-3:],2),round(time.time()-t,2),flush=True)
 name=f'{cf}_{variant}_{group}'
 pd.DataFrame(np.vstack(records),columns='scenario vsini P i phase score'.split()).to_csv(f'trials_{name}.csv.gz',index=False)
 pd.DataFrame(res,columns='scenario vsini N threshold power lower95 weak upper95 q05 median q95'.split()).to_csv(f'rate_{name}.csv',index=False)
if __name__=='__main__':
 run(0,'std',4096,3,81470)
 run(0,'weak',2048,3,81471)
 run(1,'std',2048,3,81472)
 run(0,'std',2048,1,81473)
