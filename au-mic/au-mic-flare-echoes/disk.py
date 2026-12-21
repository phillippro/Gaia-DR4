from flare import *
from scipy.signal import fftconvolve
rng=np.random.default_rng(287)
# 300 second time grid, stellar illumination proxy
def prep(f):
 s,dt,t,F,S,tr,y,n,L=load(f)
 t0=t[0];j=np.floor((t-t0)*288).astype(int);m=j[-1]+1
 ok=~tr;signal=np.zeros(m);illum=[]
 for k in L:
  sec=(t-t[k])*86400;ok &= (sec<-600)|(sec>3600)
  q=(sec>=-300)&(sec<=1200);pre=(sec<-360)&(sec>-960)
  ref=np.median(y[pre]) if pre.sum()>=3 else 0
  excess=np.maximum(y[q]-ref,0)
  ii=np.bincount(j[q],weights=excess*dt/300,minlength=m)
  signal=np.maximum(signal,ii);illum.append([s,t[k],ii.sum()*300])
 ok&=(abs(y)<max(.0025,4*n))
 counts=np.bincount(j[ok],minlength=m);mask=counts>=max(1,int(120/dt))
 def bin(x):return np.bincount(j[ok],weights=x[ok],minlength=m)/np.maximum(1,counts)
 return s,m,signal,mask,bin(F/np.median(F)-1),bin(S/np.median(S)-1),illum
def project(x,mask,span):
 r=np.zeros_like(x)
 for a in range(0,len(x),span):
  I=np.where(mask[a:a+span])[0]+a
  if len(I)<25:continue
  v=(I-a)/span
  X=np.vander(v,4);r[I]=x[I]-X@np.linalg.lstsq(X,x[I],rcond=None)[0]
 return r
def kernel(g,rout):
 R=np.linspace(22.1,rout,300)[:,None];mu=np.sin(np.radians(88.51))*np.cos(np.arange(2400)*2*np.pi/2400)[None,:]
 lag=499.005*R*(1-mu)/300
 wt=(1-g*g)/(1+g*g-2*g*mu)**1.5/R
 K=np.bincount(np.rint(lag).astype(int).ravel(),weights=wt.ravel());return K/K.sum()
D=[prep(f) for f in sorted(glob.glob('tess*.fits'))]
pd.DataFrame(sum([a[-1] for a in D],[]),columns=['sector','btjd','duration_proxy_s']).to_csv('disk_flares.csv',index=False)
log=[];rows=[];curves=[]
for g,rout,span in [(0,42,288),(.6,42,288),(0,38.3,288),(0,42,432),(.6,42,432)]:
 k=kernel(g,rout);print('kernel',g,rout,span,'first hour',k[:12].sum())
 np.savetxt('kernel_'+str(g)+'_'+str(rout)+'.txt',k)
 shifts=[];nums=[];den=[];sap=[];sig=[]
 for s,m,signal,mask,F,S,ill in D:
  echo=fftconvolve(signal,k)[:m];H=project(echo,mask,span);Y=project(F,mask,span);Ys=project(S,mask,span)
  w=1/mad(Y[mask])**2
  num=H@Y*w;denom=H@H*w;sn=H@Ys*w;den.append(denom);nums.append(num);sap.append(sn)
  # circularly displace echo train against the real, projected data. Exact nuisance projection via self-adjointness
  corr=np.fft.ifft(np.fft.fft(Y)*np.conj(np.fft.fft(echo))).real*w
  assert np.allclose(corr[0],num)
  shifts.append(corr[rng.integers(288,m-288,30000)])
  rows.append([g,rout,span,s,mask.sum(),num/denom,sn/denom,denom,echo.max(),np.max(abs(H)),mad(Y[mask])])
  if span==288 and rout==42:curves.append(pd.DataFrame(dict(sec=s,g=g,j=np.arange(m),mask=mask,y=Y,echo=echo,h=H)))
  sig.append([H@project(F+a*echo,mask,span)*w-num for a in [0,.0001,.001,.01,.03,.1,.3,1,3,10,30,100]])
 den=np.array(den);N=sum(den);est=sum(nums)/N;null=sum(shifts)/N;cut=np.quantile(null[:15000],.99)
 print('disk',est,sum(sap)/N,'p',(sum(null>=est)+1)/30001,'cut',cut,'split',np.array(nums)/den,'w',den/N)
 for a,b in zip([0,.0001,.001,.01,.03,.1,.3,1,3,10,30,100],np.sum(sig,axis=0)/N):
  log.append([g,rout,span,a,b,np.mean(null[15000:]+b>cut),cut,est,(1+sum(null>=est))/30001])
pd.DataFrame(rows,columns='g outer span sector bins est sap info max_raw max_proj scatter'.split()).to_csv('disk_stats.csv',index=False)
pd.DataFrame(log,columns='g outer span injected shift power threshold estimate p'.split()).to_csv('disk_recovery.csv',index=False);pd.concat(curves).to_csv('disk_series.csv',index=False)
