from scan import *
from scipy.stats import spearmanr
from scipy.signal import find_peaks
a=pd.read_csv('rv_meta.csv');assert np.allclose(a.radial_velocity,rv)
P=np.r_[p,5.7707577,7.367119,41.12]
for label,u in [('AL',t),('RV',tr)]:
 f=np.array([abs(1/p[0]-1/p[1]),1/p[0]+1/p[1],1/p[0],1/p[1],1/p[2]])
 print('window',label,f,np.abs(np.exp(2j*pi*f[:,None]*u).mean(1))**2)
for k in (22,3):
 d=np.load('s%d_0.npz'%k);W=d['W'];e=d['e'];r=d['r']
 M=mat(1/P)/e[:,None];Q=la.orth(W,rcond=1e-9)
 for h in ['vbroad','grvs_mag','rad_vel_bary_corr','expected_sig_to_noise']:
  j=np.ones(len(tr),bool)
  if h in ['vbroad','grvs_mag']:j=a[h[:4]+'_validity_flag' if h=='grvs_mag' else 'vbroad_validity_flag'].values
  print(k,h,j.sum(),spearmanr(a[h][j],(r*e)[n:-4][j]))
 for i in [0,1,2,5,6,7]:
  R=fit(np.c_[Q,fit(Q,M[i])],M)
  z=np.sum((R.transpose(0,2,1)@r)**2,1);z[i]=np.nan;print('conditional',k,P[i],np.round(z,2))
 rows=[]
 for j in range(-1,len(r)):
  keep=np.arange(len(r))!=j;B=la.orth(W[keep],rcond=1e-9)
  U=fit(B,M[:,keep]);rows.append(np.sum((U.transpose(0,2,1)@r[keep])**2,1))
 print('leave1',k,np.round(np.percentile(rows,[0,50,100],axis=0),2))
 pd.DataFrame(rows,columns=P).to_csv('delete%d.csv'%k,index=False)
 for label,b in [('NoAPO',np.arange(len(r))<len(r)-4),('AL',np.arange(len(r))<n),('GaiaRV',np.logical_and(np.arange(len(r))>=n,np.arange(len(r))<len(r)-4))]:
  U=fit(la.orth(W[b],rcond=1e-9),M[:,b,:4] if label=='AL' else M[:,b,4:] if label=='GaiaRV' else M[:,b])
  print(label,k,np.round(np.sum((U.transpose(0,2,1)@r[b])**2,1),2))
 # AL robustness with four further scan harmonics and epoch G
 from astropy.io import fits
 g=fits.getdata('EPOCH_PHOTOMETRY.fits');idx=np.argmin(abs(t[:,None]-(g['g_obs_time'][None,:]-2739.375)),axis=1)
 print('max match',abs(t-(g['g_obs_time'][idx]-2739.375)).max())
 dg=g['g_mag'][idx]-np.nanmedian(g['g_mag'])
 for kind,H in [('base',W[:n]),('extra',np.c_[W[:n],np.array([f(j*ang) for f in [np.sin,np.cos] for j in [2,4,6,7]]).T/e[:n,None]]),('G',np.c_[W[:n],np.c_[dg,dg*sa,dg*ca]/e[:n,None]])]:
  B=la.orth(H,rcond=1e-9)
  U=fit(B,M[:,:n,:4])
  print(kind,k,np.round(np.sum((U.transpose(0,2,1)@r[:n])**2,1),2))
  if k==3:
   for h in [t<np.median(t),t>=np.median(t)]:
    z=r[:n]-B@(B.T@r[:n]);F=M[7,:n,:4].copy();F-=B@(B.T@F)
    beta=np.linalg.lstsq(F[h],z[h],rcond=None)[0]
    print('split',kind,h[0],np.round(beta*1000,2),np.round(np.sum(z[~h]**2-(z[~h]-F[~h]@beta)**2),2))
