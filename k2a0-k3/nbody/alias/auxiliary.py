from scan import *
from astropy.io import fits
g=fits.getdata('EPOCH_PHOTOMETRY.fits')
periods=[3.8960474,2.3414,7.367119,11.7,41.12,41.29]
idx=np.argmin(abs(t[:,None]-(g['g_obs_time'][None,:]-2739.375)),axis=1)
for b in ['g','bp','rp']:
 y0=g[b+'_flux'][idx].astype(float);kk=np.isfinite(y0);kk&=abs(y0-np.nanmedian(y0))<5*1.4826*np.nanmedian(abs(y0-np.nanmedian(y0)))
 z=(y0[kk]/np.nanmedian(y0)-1)*1e3
 for extent in [0,7]:
  H=np.column_stack([np.ones(n)]+[f(ang*m) for m in range(1,extent+1) for f in [np.sin,np.cos]])[kk]
  Q=la.orth(H)
  for p0 in periods:
   h=2*pi*t[kk]/p0;V=np.c_[np.cos(h),np.sin(h)];V-=Q@(Q.T@V)
   print(b,extent,p0,len(z),round(np.linalg.norm(np.linalg.pinv(V)@z),3),round(np.linalg.norm(la.orth(V).T@z)**2/np.linalg.norm(z-Q@(Q.T@z))**2,4))
for k in [3,22]:
 d=np.load('s%d_0.npz'%k);W=d['W'];r=d['r'];e=d['e']
 for extra in [0,4,46]:
  D=np.column_stack([f(int(i)*ang) for i in str(extra) for f in [np.sin,np.cos]]) if extra else np.empty((n,0))
  H=np.c_[W,np.pad(D,((0,len(times)-n),(0,0)))/e[:,None]]
  Q=la.orth(H,rcond=1e-9)
  for p0 in [3.8960474,2.3414,41.12,7.367119]:
   V=mat([1/p0])[0]/e[:,None];V-=Q@(Q.T@V)
   beta=np.linalg.pinv(V)@r
   print('amp',k,extra,p0,np.round([np.linalg.norm(beta[:4].reshape(2,2),2)*1e3,np.linalg.norm(beta[4:]),power(la.orth(V),r)],3))
