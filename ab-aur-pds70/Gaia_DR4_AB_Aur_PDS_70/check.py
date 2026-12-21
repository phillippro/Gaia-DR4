import numpy as np
from astropy.io import fits
import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates,gaussian_filter
fig,axs=plt.subplots(2,2,figsize=(9,8),layout='constrained')
y,x=(np.indices((102,102))-50.5)*30
for ax,name,pos,lim in zip(axs,['AB_Aur','PDS_70'],[[(-17,-595)],[(96,-160),(-214,46)]],[930,450]):
 f,e,n,m=[a.data for a in fits.open(name+'.fits')]
 for a,b,title in zip(ax,[f,f/np.where(e>0,e,np.nan)],['Residual (e⁻/s)','Pixel flux / formal error']):
  v=np.nanpercentile(abs(b)[np.hypot(x,y)<lim],97)
  im=a.imshow(b,origin='lower',extent=[-1530,1530,-1530,1530],cmap='RdBu_r',vmin=-v,vmax=v,interpolation='nearest')
  a.set(xlim=(lim,-lim),ylim=(-lim,lim),title=name.replace('_',' ')+'   •   '+title,xlabel='East offset (mas)',ylabel='North offset (mas)')
  a.plot(0,0,'k+')
  for label,(u,w) in zip('bc',pos):
   a.add_patch(plt.Circle((u,w),60,fill=False,color='#ffbb00',lw=2))
   a.text(u-70,w+40,label,color='black',bbox=dict(facecolor='white',alpha=.85,edgecolor='none',pad=1))
  fig.colorbar(im,ax=a,shrink=.73)
 for u,w in pos:
  print(name,u,w)
  for s in [0,30,45,60]:
   r=np.hypot(u,w);t=np.arange(360)*np.pi/180+np.arctan2(w,u)
   z=map_coordinates(gaussian_filter(f,s/30),[50.5+r*np.sin(t)/30,50.5+r*np.cos(t)/30],order=1)
   c=z[2*r*abs(np.sin((t-t[0])/2))>120];med=np.median(c)
   print(s, np.round([z[0],med,(z[0]-med)/(1.4826*np.median(abs(c-med))),np.mean(c<z[0]),z.min(),z.max()],3))
  j,i=np.unravel_index(np.argmin(np.hypot(x-u,y-w)),f.shape)
  print(f[j,i],e[j,i],n[j,i],m[j,i])
fig.savefig('Gaia_DR4_AB_Aur_PDS_70.png',dpi=180);fig.savefig('small.png',dpi=85)
