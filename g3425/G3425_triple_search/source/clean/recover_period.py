from recovery import *
def searcharg(self,x):
 n=len(x);assert n%64==0 and x.shape==(n,6*self.F)
 xx=np.ascontiguousarray(x.reshape(n//64,64,-1).transpose(0,2,1),dtype='f');out=np.zeros((2,n),'f')
 libarg.runbank(n,len(self.b),self.F*6,ptr(self.I),ptr(self.Z),ptr(xx),ptr(out))
 return out[0],out[1].astype(int)
if __name__=='__main__':
 libarg=ctypes.CDLL('./argmax.so')
 rng=np.random.default_rng(81470);obj=Search();allrecords=[];t=time.time()
 for s in [0,1]:
  prod=np.load(f'prod{s}_std.npy',mmap_mode='r')
  for j,r in enumerate(inj_spin):
   for _ in range(16):
    p=2*40**rng.uniform(size=256);i=np.rad2deg(np.arccos(rng.uniform(size=256)));phi=rng.uniform(size=256)
    v=track(s,p,i,phi)
    zz=response(obj,prod[:,j*nv:(j+1)*nv],v)
    noise=obj.signs(rng,256,3)@obj.B
    stat,ix=searcharg(obj,zz+noise)
    pf=obj.b[ix,2];rms=np.sqrt(np.mean((obj.b[ix,5:11]-v)**2,axis=1))
    allrecords.append(np.c_[np.full(256,s),np.full(256,r),p,i,phi,stat,pf,rms,obj.b[ix,1],obj.b[ix,0]])
   print(s,r,time.time()-t,flush=True)
 df=pd.DataFrame(np.vstack(allrecords),columns='scenario vsini P i phase score P_fit rms_v vsini_fit scenario_fit'.split());df.to_csv('period_trials.csv.gz',index=False)
 old=pd.read_csv('trials_0_std_3.csv.gz')
 print('max diff',np.max(abs(df.score-old.score)),flush=True)
