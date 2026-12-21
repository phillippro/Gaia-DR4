from mc import *
import itertools
def exact(o):
 sig=np.array(list(itertools.product([-1.,1.],repeat=13)),dtype='f')
 ctrl=np.hstack([o.search(v[:,np.arange(nseg)//3]@o.B) for v in np.split(sig,16)])
 np.save(f'exact{o.cf}.npy',ctrl)
 print('exact',o.cf,round(o.obs,4),np.quantile(ctrl,[.95,.99,1]),sum(ctrl>=o.obs-2.e-5),len(ctrl),flush=True)
def timescramble(o):
 # Determine scores of time-permuted velocity tracks with original instrument weights
 g=[np.load('gram%d.npy'%l,mmap_mode='r') for l in range(3)]
 n=2*len(search_spin);ids=np.arange(n)
 sz=[np.sum(o.x[:,0]//nv==i) for i in ids]
 perm=np.array(list(itertools.permutations(range(6))),dtype='i')
 val=[];peaks=[]
 for k in ids:
  m=np.where(o.x[:,0]//nv==k)[0];r=slice(k*nv,k*nv+nv)
  Gram=np.ascontiguousarray(np.stack([a[r,r] for a in g]),dtype='f')
  wt=np.ascontiguousarray(o.W,dtype='f');amp=np.array([.2*np.median(o.b[m,12])],dtype='f')
  h=np.ascontiguousarray(o.raw.sum(axis=0)[:,r],dtype='f')
  tr=np.ascontiguousarray(o.x[m]%nv,dtype='i');out=np.zeros((len(perm),2),'f')
  dll=ctypes.CDLL('../timecheck.so');dll.periods(1,len(m),nv,len(perm),*[ptr(a) for a in [perm,tr,wt,amp,Gram,h,out]])
  scores=out[:,0]/o.b[m[0],14];val.append(scores);peaks.append(m[out[:,1].astype(int)])
 v=np.stack(val,axis=1);peak=np.stack(peaks,axis=1)[np.arange(len(perm)),v.argmax(axis=1)]
 time=v.max(axis=1)
 print('timecheck',o.cf,'original',time[0],'fraction >= raw',np.mean(time>=time[0]-1.e-5),'number',sum(time>=time[0]-1.e-5),'quantiles',np.quantile(time,[0,.5,.95,1]),flush=True)
 df=pd.DataFrame(np.c_[perm, time, o.b[peak,:5]],columns='a b c d e f score model vsini period i phase'.split());df.to_csv(f'timecheck{o.cf}.csv',index=False)
 # randomize only CFHT and keep HIRES fixed
 fixed=perm[:,0]==0
 print('fixed hi',sum(time[fixed]>=time[0]-1e-5),'of',sum(fixed))
def validation(o):
 k=o.k;print('best',o.b[k,:5])
 # exclude bands and look at order of signal peaks with original norms
 for j in range(3):
  b=(bands!=j)
  g=o.raw[b].sum(axis=0).ravel()[o.I].sum(axis=1)*o.Z
  alt=g.argmax()
  print('no band',j,'preferred',o.b[alt,:5].round(3), 'heldout',round(o.values[alt]-g[alt],3))
 print('no-inner max',o.b[o.b[:,3]==0][:,11].max())
if __name__=='__main__':
 o=Search(0);exact(o);validation(o);timescramble(o)
 o=Search(1);exact(o);validation(o)
