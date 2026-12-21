from test import *
from scipy.stats import norm
def limits(arms,width):
 aa=[]; hh=[]
 for wave,r,P,I,meta,ratio in arms:
  b=((wave-wave[0])/width).astype(int)
  aa.append(np.array([(P[:,:,b==k]*r[:,b==k]).sum(axis=(1,2)) for k in np.unique(b)]).T)
  hh.append(np.array([(P[:,:,b==k]*I[:,:,b==k]).sum(axis=(1,2)) for k in np.unique(b)]).T)
 A=np.hstack(aa);H=np.hstack(hh);rnd=np.random.default_rng(1207).choice([-1.,1.],(40000,A.shape[1]))
 out=[]
 for speed,a,h in zip(spds,A,H):
  score=a-h; obs=score.sum();p=(1+(rnd@score<=obs).sum())/(len(rnd)+1)
  out.append([width,speed,a.sum()/h.sum(),p])
 return out
arms=[make('B'),make('R')];res=[]
for w in [3,5,10]:res+=limits(arms,w)
d=pd.DataFrame(res,columns=['block_A','vsini','observed_over_predicted_amplitude','one_sided_p_full_signal']);d.to_csv('compat.csv',index=False);print(d)
