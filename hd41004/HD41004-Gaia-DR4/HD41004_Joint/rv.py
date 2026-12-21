import numpy as np,ctypes as ct,dynesty,sys
from scipy.special import logsumexp
nmode=int(sys.argv[1]);seed=int(sys.argv[2]);name='rv%d_%d'%(nmode,seed)
d=np.loadtxt('Zucker2004.tsv',skiprows=37)
t=np.ascontiguousarray(d[:,1]-2452500);v=np.ascontiguousarray(1000*(d[:,2]-42.5))
if nmode==2:
 nights=np.floor(t);ix=np.unique(nights);v=np.array([v[nights==x].mean() for x in ix]);t=np.array([t[nights==x].mean() for x in ix])
lib=ct.CDLL('./rv.so');ptr=np.ctypeslib.ndpointer(dtype=np.float64,ndim=1,flags="C_CONTIGUOUS")
lib.ll.argtypes=[ptr,ptr,ptr,ct.c_int,ct.c_int,ptr];lib.ll.restype=ct.c_double
o=np.zeros(3)
def ll(p):return lib.ll(p,t,v,len(t),int(nmode>0),o)
lo=np.array([np.log(500),0,0,-.5,np.log(5)])
hi=np.array([np.log(1600),.95,2*np.pi,.5,np.log(500)])
def prior(q):return lo+(hi-lo)*q
rng=np.random.default_rng(seed)
ds=dynesty.NestedSampler(ll,prior,5,nlive=550,bound='multi',sample='rwalk',walks=28,periodic=[2,3],rstate=rng)
ds.run_nested(dlogz=.12,print_progress=False)
r=ds.results
wt=np.exp(r.logwt-logsumexp(r.logwt));A=[]
for p in r.samples:
 ll(p);A.append(np.r_[p,o])
A=np.array(A);A[:,[0,4]]=np.exp(A[:,[0,4]])
np.savez(name+'.npz',a=A,w=wt)
print(name,len(t),len(A),1/(wt@wt),A[-1],np.percentile(A[rng.choice(len(A),20000,p=wt)],[16,50,84],axis=0))
