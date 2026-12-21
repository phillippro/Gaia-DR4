from pathlib import Path
exec(Path('solve.py').read_text().split('rows=[]')[0])
from scipy.sparse.linalg import splu
from scipy.stats import beta
from scipy.signal import fftconvolve
from scipy.ndimage import gaussian_filter1d
import os,sys
base=Path(sys.argv[1] if len(sys.argv)>1 else '/tmp/g34spec/release').resolve()
d=np.load('input/B0.npz');w,y,wt,t,sn=[d[k] for k in ['wave','y','weights','t','snr']]
n=len(w);lf=.48/1.48;orb=new;v=rv(t,orb)
def lineweights(w,x):
 p=0
 for l in [5168.76,5174.12,5185.05]:
  vel=299792.458*np.log(w/l);g=np.exp(-.5*(vel/x)**2);b=np.exp(-.5*(vel/(2.6*x))**2)
  p=p+b/b.sum()-g/g.sum()
 return p/3
width=[18,40,75];H=np.array([lineweights(w,x) for x in width])
A=sparse.vstack([sparse.hstack([(1-lf)*shifts(a,n),lf*shifts(b,n)]) for a,b in v]).tocsr()
W=A.multiply((wt/wt.max()).ravel()[:,None])
D=sparse.diags([1,-2,1],[0,1,2],shape=(n-2,n));L=sparse.kron(sparse.eye(2),D)
Q=(A.T@W+.016*(L.T@L)+1e-5*sparse.eye(2*n)).tocsc()
J=(W@splu(Q).solve(np.column_stack([np.zeros_like(H),H]).T)).T.reshape(3,6,n)
# FD3 circular linear operator: unit impulse at first pixel per epoch -> translated response.
hs=np.array([[lineweights(w/np.exp(b/299792.458),x) for b in v[:,1]] for x in width])*((sn**2)/(sn**2).sum())[None,:,None]
def corr(h,g):return np.fft.irfft(np.fft.rfft(h)*np.conj(np.fft.rfft(g)),n=n)
F=np.zeros_like(J);S=F.copy()
for j in range(6):
 u=np.zeros_like(y);u[j,0]=1
 model,_=runfd(w,u,sn,t,orb,True,'imp2')
 _,rs=runfd(w,u,sn,t,orb,False,'imp1')
 for k in range(3):
  F[k,j]=corr(H[k],model[1])
  S[k,j]=sum(corr(h,z) for h,z in zip(hs[k],rs))
kern=np.concatenate([J,F,S])
def score(a):return np.tensordot(a,kern,axes=([-2,-1],[1,2]))
obs=score(y-1)
r2=np.load('runs/B0_joint_fd.npz');exact=np.r_[H@np.load('runs/B0_joint_ss.npz')['models'][1],H@r2['models'][1],(hs*r2['res1']).sum(axis=(1,2))]
print('verification',np.max(np.abs(obs-exact)),flush=True);assert np.max(np.abs(obs-exact))<1e-5
s1,res=ss(y,wt,t,orb,np.arange(6),False)
primary=y-res
# retain night-specific offsets in line depth, shift, width and continuum.
for j,p in enumerate(primary):
 g=np.gradient(p);m=wt[j]>0
 X=np.column_stack([np.ones(n),p-1,g,np.gradient(g)])
 corrj=X@np.linalg.lstsq(X[m],res[j,m],rcond=None)[0]
 primary[j]+=corrj
err=y-primary
# SB1 residuals are shrunk by the same-night contribution to the common primary.
err/=np.sqrt(1-sn[:,None]**2/(sn**2).sum())
here=Path.cwd();os.chdir(base);import sys
sys.argv=[sys.argv[0],str(base/'sed')]
src=Path('test.py').read_text().split('def make')[0];ctx={};exec(src,ctx)
C=ctx['C'];grid=C*np.log(w);hr=np.arange(grid[0]-2400,grid[-1]+2400,1.)
raw=np.interp(np.exp(hr/C),ctx['wr'],(ctx['models'][6200]+ctx['models'][6300])/2)
rng0=np.random.default_rng(731)
sel=(ctx['wg']>=5000)&(ctx['wg']<=5200);ratio=ctx['area']*np.mean(ctx['sec'][sel])/np.mean(ctx['pri'][sel]);frac=ratio/(1+ratio)
os.chdir(here)
speeds=list(range(0,201,5))
signal={}
for speed in speeds:
 tmp=ctx['rot'](raw,speed) if speed else raw
 tmp=ctx['continuum'](np.exp(hr/C),gaussian_filter1d(tmp,C/7500/2.355))
 sec=np.array([np.interp(grid-b,hr,tmp) for b in v[:,1]])
 signal[speed]=score(frac*(sec-(primary-1)))
N=3000
def noise(rng,kind):
 # Two independent calibrations: paired moving blocks preserve cross-night covariance;
 # wild block signs retain local wavelength-dependent amplitudes and line artifacts.
 length=36;blocks=(n+2*length-1)//length
 ans=[]
 for _ in range(N//100):
  ij=rng.integers(n,size=(100,1,blocks,1))
  idx=((ij+np.arange(length))%n).reshape(100,1,-1)[:,:,:n]
  if kind=='moving':
   noise=np.take_along_axis(err[None],idx,axis=2)
  else:
   signs=np.repeat(rng.choice([-1,1],size=(100,6,blocks)),length,axis=2)
   shift=rng.integers(0,length)
   noise=err[None]*signs[:,:,shift:shift+n]
  ans.append(score(noise))
 return np.vstack(ans)+score(primary-1)
def bounds(k,n,alpha):return beta.ppf(alpha,k,n-k+1) if k else 0
rows=[];cals=[]
for ik,kind in enumerate(['moving','wild']):
 seeds=np.random.SeedSequence(682+ik).spawn(3+len(speeds))
 draws=lambda j:noise(np.random.default_rng(seeds[j]),kind)
 train=draws(0);center=np.median(train,axis=0);scale=train.std(axis=0)
 def stat(z):
  a=((z-center)/scale).reshape(-1,3,3)
  return np.column_stack([a[:,0].max(axis=1),np.minimum(a[:,1],a[:,2]).max(axis=1)])
 cut=np.quantile(stat(draws(1)),.95,axis=0,method='higher')
 obsstat=stat(obs)[0];false=(stat(draws(2))>cut).sum(axis=0)
 for m in range(2):cals.append([kind,m,cut[m],obsstat[m],false[m],N])
 for i,sp in enumerate(speeds):
  sc=stat(draws(3+i)+signal[sp]);counts=(sc>cut).sum(axis=0);low=(sc<=obsstat).sum(axis=0)
  for m in range(2):
   k=counts[m];a=.05/(len(speeds)*2*2)
   rows.append([kind,m,sp,N,k,k/N,bounds(k,N,a),low[m],(1+low[m])/(1+N),1-bounds(N-low[m],N,a)])
 pd.DataFrame(rows,columns='noise method vsini N detections power simultaneous_lower obs_tail_count obs_tail_p simultaneous_tail_upper'.split()).to_csv('mc/power.csv',index=False)
 pd.DataFrame(cals,columns='noise method threshold observed false_alarms N'.split()).to_csv('mc/null.csv',index=False)
 print(kind,cals[-2:],flush=True)
