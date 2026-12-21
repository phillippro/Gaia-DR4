from mc import *
import time
# independent direct pixel-space check of the calibrated search
def main():
 obj=Search()
 rng=np.random.default_rng(9837);t0=time.time()
 # primary based on the CFHT spectra used for the nuisance space
 d=np.load('../cfht.npz')['data'];rr=[]
 for k in (0,3,2):
  yy=gaussian_filter1d(np.clip(d[k,0],-.4,1.8),np.sqrt(36-(1.75 if k==3 else 2.05)**2))
  rr.append(yy[idx])
 ref=.52*rr[0]+.28*rr[1]+.20*rr[2];ref/=np.percentile(ref,97,axis=1)[:,None]
 solar=gaussian_filter1d(sample_temp('5800_4.50_-0.0.npz'),6)
 sky=[]
 for v in (-41,33):
  xx=solar[idx-v];sky.extend([xx,np.gradient(xx,axis=1)])
 x=np.broadcast_to(np.linspace(-1,1,idx.shape[-1]),idx.shape)
 sta=np.stack([np.ones_like(x),x,x*x,x*x*x]+sky,axis=-1)
 D=np.concatenate([templates(s,search_spin,'std') for s in (0,1)],axis=1)
 DD=D.transpose(0,2,1).reshape(-1,obj.F)
 order=[];out=[]
 for s in (0,1):
  for rot in ([35,50,75,150] if s==0 else [25,35,50,150]):
   # independent spectrum, nearest T minus 100 K
   spec=sample_temp(['6400_4.00_-0.0.npz','6900_4.00_-0.0.npz'][s])
   vv=np.arange(-rot,rot+1);uu=1-(vv/rot)**2;k=.8*uu**.5+.3*np.pi*uu
   F=gaussian_filter1d(fftconvolve(spec,k/k.sum(),mode='same'),6)
   pp=[];N=512
   for g in range(N//64):
    m=64;p=2*40**rng.uniform(size=m);i=np.rad2deg(np.arccos(rng.uniform(size=m)));phi=rng.uniform(size=m)
    v=track(s,p,i,phi)
    offset=rng.normal(size=v.shape)*[2.,.5,.5,.5,.5,.5]
    sign=obj.signs(rng,m,3)
    y=np.empty((m,nseg,6,len(x[0])),dtype='f')
    for j in range(m):
     arg=idx[:,None,:]-np.rint(v[j]+offset[j]).astype(int)[None,:,None]
     # exposure smearing from projected acceleration using 3 subintegrations
     q=track(s,p[j:j+1],i[j:j+1],phi[j:j+1]+.25)[0]-outer[s]
     smear=np.rint(q*2*np.pi/p[j]*[1800,1601,1280,1280,1100,1280]/(3*86400)).astype(int)[None,:,None]
     fs=1+(F[arg]+F[arg+smear]+F[arg-smear])/3
     f=a['f'][s,idx].mean(axis=1)[:,None,None]
     obs=(ref[:,None,:]+f*fs)/(1+f)+sign[j,:,None,None]*Y
     newref=.52*obs[:,1]+.28*obs[:,4]+.20*obs[:,3]
     fields=np.stack([newref,x*newref,np.gradient(newref,axis=1),np.gradient(np.gradient(newref,axis=1),axis=1)],axis=-1)
     M=np.concatenate([sta,fields],axis=-1)
     c=np.linalg.solve(M.transpose(0,2,1)@M,M.transpose(0,2,1)@obs.transpose(0,2,1))
     obs=obs-(M@c).transpose(0,2,1)
     y[j]=obj.W[bands]@obs
    st=obj.search((y.transpose(0,2,1,3).reshape(m*6,-1)@DD).reshape(m,-1))
    pp.extend(st);out.extend(np.c_[np.full(m,s),np.full(m,rot),p,i,phi,st])
   pw=np.sum(np.array(pp)>5.57505257);kw=np.sum(np.array(pp)<=obj.obs)
   order.append([s,rot,N,pw/N,bounds(pw,N)[0],kw/N,bounds(kw,N)[1],np.median(pp)])
   print(np.round(order[-1],4),round(time.time()-t0,1),flush=True)
 pd.DataFrame(order,columns='scenario vsini N power lower95 weak upper95 median'.split()).to_csv('pixel.csv',index=False)
 pd.DataFrame(out,columns='scenario vsini P i phase score'.split()).to_csv('pixel_trials.csv.gz',index=False)
if __name__=='__main__':main()
