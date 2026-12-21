from extract import tri,combinations,np,pd
from scipy.linalg import orth
A=np.zeros((84,36));pairs=list(combinations(range(9),2))
for l,(i,j,k) in enumerate(combinations(range(9),3)):A[l,[pairs.index(t) for t in [(i,j),(j,k),(i,k)]]]=[1,1,-1]
Q=orth(A)
t=pd.read_csv('frames.csv');C=np.load('phases.npy')
refs=['14_'+v for v in '0044 0137 0984 3194 3663 3891'.split()]
target='14_0002';rot=np.radians(t[t.key==target].rot.mean())
def setup(idx=0,sh=.65,tar=target,drop=''):
 rr=[j for j in refs if j not in (tar,drop)]
 obs={k:C[t.key==k,idx]@Q for k in rr+[tar]}
 means=np.array([obs[v].mean(0) for v in rr])
 noise=np.mean([np.cov(obs[v].T)/len(obs[v]) for v in rr],0)
 cov=(np.cov(means.T)+noise)*.5
 cov=((1-sh)*cov+sh*np.eye(28)*np.trace(cov)/28)*(1+1/len(rr))
 return obs[tar].mean(0)-means.mean(0),np.linalg.inv(cov)
def phase(x,y):
 dx=(-x*np.cos(rot)+y*np.sin(rot))/9.952;dy=(x*np.sin(rot)+y*np.cos(rot))/9.952
 return np.exp((-2j*np.pi/512)*(dy[:,None,None]*tri[:,:,0]+dx[:,None,None]*tri[:,:,1]))
def model(E,f):
 return np.angle(np.prod(1+E*f[:,None,None],axis=2))@Q
if __name__=='__main__':
 for v in [target]+refs:
  z,W=setup(tar=v);print(v,z@W@z)
