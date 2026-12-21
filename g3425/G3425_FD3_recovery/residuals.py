exec(open('solve.py').read().split('rows=[]')[0])
import matplotlib.pyplot as plt
fig,axs=plt.subplots(6,3,figsize=(10,9),sharex=True,sharey=True)
for i,sp in enumerate(spds):
 d=np.load(f'input/B{sp}.npz');w=d['wave'];t=d['t'];sn=d['snr'];p=np.load(out/f'B{sp}_optimized_fd.npz');v=rv(t,p['orbit'])[:,1]
 for ax,line in zip(axs[i],[5168.76,5174.12,5185.05]):
  g=np.arange(-180,181,5);r=np.array([np.interp(g+vi,299792.458*np.log(w/line),zz) for vi,zz in zip(v,p['res1'])])
  ax.plot(g,r.T,alpha=.27,lw=.6);ax.plot(g,np.average(r,weights=sn**2,axis=0),color='black');ax.axvline(0,color='red',lw=.6);ax.set_ylim(-.09,.09)
  if i==0:ax.set_title(f'{line:.2f} A')
 axs[i,0].set_ylabel(str(sp or 'control'))
fig.supxlabel('Velocity in secondary frame (km/s)');fig.tight_layout();fig.savefig('sb1.png',dpi=95)
