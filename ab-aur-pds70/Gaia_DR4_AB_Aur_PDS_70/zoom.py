from astropy.io import fits
import numpy as np, matplotlib.pyplot as plt
from scipy.ndimage import gaussian_filter,map_coordinates
f=fits.getdata('AB_Aur.fits')
a=gaussian_filter(f,1);g=a-gaussian_filter(f,2)
fig,axs=plt.subplots(1,3,figsize=(12,4),layout='constrained')
for ax,b,title,lo,hi in zip(axs,[f,g],['Gaia DR4 residual','Local contrast (30 − 60 mas)'],[0,-20],[180,20]):
 im=ax.imshow(b,origin='lower',extent=(-1530,1530,-1530,1530),cmap='inferno' if lo==0 else 'RdBu_r',vmin=lo,vmax=hi,interpolation='nearest')
 ax.set(xlim=(300,-300),ylim=(-900,-300),xlabel='East offset (mas)',ylabel='North offset (mas)',title=title)
 ax.add_patch(plt.Circle((-17,-595),60,fill=False,color='#00cfcf',lw=2))
 ax.plot(-15,-615,'k+',ms=10)
 fig.colorbar(im,ax=ax,orientation='horizontal',shrink=.8,label='Residual (electrons/s)')
for name,u,w in [('AB_Aur',-17,-595),('PDS_70',96,-160),('PDS_70',-214,46)]:
 r=np.hypot(u,w);k=int(2*np.pi*r/150);t=np.arange(k)*2*np.pi/k+np.arctan2(w,u)
 y,x=(np.indices(f.shape)-50.5)*30
 b=fits.getdata(name+'.fits')
 for radius in [60,75]:
  z=np.array([b[np.hypot(x-r*np.cos(i),y-r*np.sin(i))<=radius].mean() for i in t])
  print(name,radius,k,z[0],np.median(z[1:]),max(z[1:]),sum(z>z[0])+1)
 if name=='AB_Aur':
  pa=np.linspace(0,360,721)
  line=map_coordinates(a,[50.5+r*np.cos(np.radians(pa))/30,50.5+r*np.sin(np.radians(pa))/30],order=1)
  ax=axs[2];ax.plot(pa,line,color='#144569');ax.axvline(181.64,color='#c84622',ls='--',label='AB Aur b reference');ax.legend(loc='lower left',fontsize=9)
  ax.set(xlim=(0,360),xticks=np.arange(0,361,90),xlabel='Position angle (deg, east of north)',ylabel='Residual (electrons/s)',title='Ring profile at 595 mas');ax.grid(alpha=.2)
  h=(line.max()+np.median(line))/2;idx=np.where(line>h)[0];print(pa[idx[0]],pa[idx[-1]],pa[line.argmax()],np.diff(pa[idx]).max())
fig.savefig('AB_Aur_b.png',dpi=180);fig.savefig('z.png',dpi=85)
