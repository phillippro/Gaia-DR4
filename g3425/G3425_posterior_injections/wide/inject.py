import sys,os
from pathlib import Path
pdroot=Path(__file__).resolve().parent
fdroot=Path(os.environ.get('FDROOT','/tmp/g34fd')).resolve()
sd=Path(os.environ.get('SEDROOT','/tmp/g34data')).resolve()
os.chdir(fdroot)
src_MC=Path('mc/run.py').read_text()
exec(src_MC.split('speeds=list')[0])
exec('N=3000\n'+src_MC.split('N=3000\n')[1].split('rows=[];')[0])
speeds=list(range(0,201,5))
from astropy.io import fits
from scipy.interpolate import RegularGridInterpolator
from scipy.stats import beta
chain=np.vstack([np.load(pdroot/f'chain{k}.npy').reshape(-1,17) for k in range(4)])
P,K,e,o,l,inc,Nod,pi,aj,rj,T,R,lg,E,z,f,T2=chain.T
a=K*P*86400/(2*np.pi*149597870.7)*np.sqrt(1-e**2)/np.sin(inc)
h=a**3/((P/365.25)**2*(10**lg/27420*R**2));B=np.full(len(a),.65)
for _ in range(6):B-=(B**3+h*B-h)/(3*B**2+h)
K2=K*(1-B)/B
M=2*np.pi*t/P[:,None]+(l-o)[:,None];EE=M.copy()
for _ in range(5):EE-=(EE-e[:,None]*np.sin(EE)-M)/(1-e[:,None]*np.cos(EE))
ev=e[:,None];om=o[:,None]
shape=((np.cos(EE)-ev)*np.cos(om)-np.sqrt(1-ev**2)*np.sin(EE)*np.sin(om))/(1-ev*np.cos(EE))+ev*np.cos(om)
vel=v[:,0]-(K+K2)[:,None]*shape
# Fraction in the Mg-b arm from the sampled SED, including extinction in the G integral.
def conv(temps,g):
 gp=ctx['gp'];ww=gp[:,0];x=1e4/ww;yy=x-1.82
 aa=np.polyval([.32999,-.77530,.01979,.72085,-.02427,-.50447,.17699,1],yy);bb=np.polyval([-2.09002,5.30260,-.62251,-5.38434,1.07233,2.28305,1.41338,0],yy)
 ix=x<1.1;aa[ix]=.574*x[ix]**1.61;bb[ix]=-.527*x[ix]**1.61
 eg=np.linspace(.05,.9,86);weight=gp[:,1]*ww*10**(-.4*eg[:,None]*(3.1*aa+bb));bars=[];gs=[]
 for tt in temps:
  d=fits.getdata(sd/str(tt));wv=d['WAVELENGTH'];fl=d[g].astype(float)
  bars.append(fl[(wv>=5000)&(wv<=5200)].mean());gs.append(np.trapezoid(weight*np.interp(ww,wv,fl),ww,axis=1))
 def val(tt):return np.interp(tt,temps,bars)/RegularGridInterpolator((temps,eg),np.array(gs))(np.c_[tt,E])
 return val
ratio=f*conv(list(range(5500,7501,250)),'g40')(T2)/conv([4500,4750,5000,5250],'g25')(T)
frac=ratio/(1+ratio)
summary=pd.DataFrame(np.quantile(np.c_[T2,f,K2,ratio,vel],[.025,.16,.5,.84,.975],axis=0),columns=['T2','G_ratio','K2','blue_ratio']+[f'vreg{j}' for j in range(6)])
summary.to_csv(pdroot/'quantiles.csv',index=False);print(summary.to_string(),flush=True)
tempgrid=np.array([5500,5700,5900,6000,6100,6200,6300,6400,6500,6700,6900,7000,7200,7400,7600]); vg=np.arange(np.floor(vel.min())-1,np.ceil(vel.max())+2,.5)
raws=[]
for tt in tempgrid:
 wt0=ctx['wr'] if tt in (6200,6300) else fits.getdata(pdroot/'wave')
 fl=ctx['models'][tt] if tt in (6200,6300) else fits.getdata(pdroot/str(tt))
 raws.append(np.interp(np.exp(hr/C),wt0,fl))
rng=np.random.default_rng(234560);keys=np.arange(len(chain))
def sig(sp,ix):
 result=np.zeros((len(ix),9))
 for j,raw in enumerate(raws):
  tt=tempgrid[j];ww=np.interp(T2[ix],tempgrid,np.eye(len(tempgrid))[j])
  tmp=ctx['rot'](raw,sp) if sp else raw
  tmp=ctx['continuum'](np.exp(hr/C),gaussian_filter1d(tmp,C/7500/2.355))
  spec=np.array([np.interp(grid-b,hr,tmp) for b in vg])
  for night in range(6):
   vv=vel[ix,night];tab=spec@kern[:,night,:].T
   for col in range(9):result[:,col]+=ww*np.interp(vv,vg,tab[:,col])
 return frac[ix,None]*(result-score(primary-1))
rows=[];calrows=[]
for ik,kind in enumerate(['moving','wild']):
 N=3000
 seeds=np.random.SeedSequence(682+ik).spawn(3+len(speeds))
 draws=lambda j:noise(np.random.default_rng(seeds[j]),kind)
 train=draws(0);center=np.median(train,axis=0);scale=train.std(axis=0)
 def stat(z):
  a=((z-center)/scale).reshape(-1,3,3);return np.column_stack([a[:,0].max(axis=1),np.minimum(a[:,1],a[:,2]).max(axis=1)])
 cut=np.quantile(stat(draws(1)),.95,axis=0,method='higher');ob=stat(obs)[0];false=(stat(draws(2))>cut).sum(axis=0);calrows.append([kind,*cut,*ob,*false])
 for i,sp in enumerate(speeds):
  N=6000
  ix=rng.choice(keys,N);sc=stat(draws(3+i)+sig(sp,ix));hits=(sc>cut).sum(axis=0);tail=(sc<=ob).sum(axis=0)
  for j in range(2):
   alpha=.05/(41*4);rows.append([kind,j,sp,N,hits[j]/N,bounds(hits[j],N,alpha),(tail[j]+1)/(N+1),1-bounds(N-tail[j],N,alpha)])
 pd.DataFrame(rows,columns='noise method vsini trials power power_lower observed_tail tail_upper'.split()).to_csv(pdroot/'limits.csv',index=False);print(kind,flush=True)
pd.DataFrame(calrows,columns='noise cut_SS cut_FD obs_SS obs_FD false_SS false_FD'.split()).to_csv(pdroot/'controls.csv',index=False)
