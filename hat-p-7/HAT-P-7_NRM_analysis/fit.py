from extract import *
from scipy.ndimage import shift
from scipy.linalg import orth
from predict import sky,mag
from itertools import combinations
A=np.zeros((84,36));pairs=list(combinations(range(9),2))
for l,(i,j,k) in enumerate(combinations(range(9),3)):A[l,[pairs.index(t) for t in [(i,j),(j,k),(i,k)]]]=[1,1,-1]
Q=orth(A)
t=pd.read_csv('frames.csv');C=np.load('phases.npy')
R,P=np.meshgrid(np.arange(50,102,2),np.arange(230,271));R=R.flatten();P=P.flatten()
def model(r,pa,rot):
 th=np.radians(pa-rot)[:,None,None]
 a=(tri[:,:,0]*np.cos(th)-tri[:,:,1]*np.sin(th))*r[:,None,None]*2*np.pi/(512*9.952)
 return -np.sin(a).sum(2)@Q
def run(yr,names,idx=0,s=.65,emit=False):
 refs=[yr+'_'+v for v in names.split()];tar=yr+'_0002'
 obs={k:C[t.key==k,idx]@Q for k in refs+[tar]}
 sub=t[t.key==tar];rot=sub.rot.mean()
 T=model(R,P,rot)
 def fit(k):
  rr=[v for v in refs if v!=k];means=np.array([obs[v].mean(0) for v in rr])
  m=means.mean(0);cov=np.cov(means.T)
  noise=np.mean([np.cov(obs[v].T)/len(obs[v]) for v in rr],0)
  cov=.5*(cov+noise)
  W=np.linalg.inv((1-s)*cov+s*np.eye(28)*np.trace(cov)/28)
  H=T@W;den=np.sum(H*T,1);H/=den[:,None]
  return H@(obs[k].mean(0)-m),H,den,m
 f,h,den,m=fit(tar);controls=np.array([fit(v)[0] for v in refs])
 peak=f.argmax();r0=80 if yr=='12' else 74
 pos=np.where((R==r0)&(P==250))[0][0];old=np.where((R==84)&(P==238))[0][0]
 print(yr,idx,s,'peak',R[peak],P[peak],'flux% center,old,peak',np.round(f[[pos,old,peak]]*100,3),'ref rms%',np.round(controls[:,[pos,old,peak]].std(0,ddof=1)*100,3),'higher',sum(controls.max(1)>=max(f)),len(refs),flush=True)
 if not emit:return
 frame=(obs[tar]-m)@h.T
 pd.DataFrame(np.c_[R,P,f,controls.T,frame.T],columns=['rho','pa','target']+refs+list(sub.file)).to_csv('map'+yr+'.csv',index=False)
 print('control max%',np.round(controls.max(1)*100,2),'halves old',frame[:,old].reshape(2,4).mean(1)*100,flush=True)
 rows=[]
 for rd,ang in [(r0,250),(84,238)]:
  ix=np.where((R==rd)&(P==ang))[0][0]
  for row in sub.itertuples():
   a,r,_,_=image(row.file);th=np.radians(ang-row.rot)
   b=shift(a,[rd*np.cos(th)/9.952,-rd*np.sin(th)/9.952],order=3)
   v=measure(a,r)[0]
   for flux in [.008,.012,.02]:
    diff=np.angle(np.exp(1j*(measure(a+flux*b,r)[0]-v)))
    rows.append([row.file,rd,ang,flux,diff@Q@h[ix]])
 z=pd.DataFrame(rows,columns='file rho pa injected recovered_increment'.split());z.to_csv('injection'+yr+'.csv',index=False);print(z.groupby(['rho','injected']).recovered_increment.mean(),flush=True)
for idx,s in [(0,.65),(0,1),(1,.65),(2,.65),(0,.25)]:
 run('14','0044 0137 0984 3194 3663 3891',idx,s,idx==0 and s==.65)
run('12','0085 0260 0273 0274 0275 0283 0366',emit=True)
R,P=np.meshgrid(np.arange(30,132,2),np.arange(180,321));R=R.flatten();P=P.flatten()
run('14','0044 0137 0984 3194 3663 3891')
