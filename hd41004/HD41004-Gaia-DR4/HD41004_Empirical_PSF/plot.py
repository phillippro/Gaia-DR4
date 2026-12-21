import matplotlib.pyplot as plt,numpy as np,csv
from pathlib import Path
A=np.loadtxt('periods.csv',delimiter=',',skiprows=1)
B=np.loadtxt('image_q_periods.csv',delimiter=',',skiprows=1)
r=np.load('controls.npz');sn=r['sn'];allstars=np.unique(sn);val=allstars[::5]
cat=list(csv.DictReader(open('stars.csv')))
with open('sample.csv','w') as f:
 w=csv.writer(f);w.writerow(['source_id','G','BP_RP','distance_deg','n_ccd','role'])
 for a in cat:
  k=a['source_id']
  if k not in allstars:continue
  ra,de=np.radians([float(a['ra'])-89.95656,float(a['dec'])]);d0=np.radians(-48.23937)
  dist=np.degrees(np.arccos(np.sin(d0)*np.sin(de)+np.cos(d0)*np.cos(de)*np.cos(ra)))
  w.writerow([k,a['phot_g_mean_mag'],a['bp_rp'],dist,sum(sn==k),'test' if k in val else 'train'])
navy='#173454';teal='#00766b';orange='#be5223'
plt.rcParams.update({'font.size':10,'axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#aabbcc','text.color':navy,'axes.labelcolor':navy,'xtick.color':navy,'ytick.color':navy})
f,(ax,ay)=plt.subplots(1,2,figsize=(10,3.9),width_ratios=(1.7,1),layout='constrained')
ax.plot(A[:,0],A[:,-1],color=navy,label='Catalogue flux ratio 0.054')
q=np.median(np.loadtxt('ratio.csv',delimiter=',',skiprows=1)[:,1])
ax.plot(B[:,0],B[:,1],color=teal,label=f'Image flux ratio {q:.4f}')
ax.axvline(963,color=orange,ls='--',label='RV period 963 d')
ax.set(xlim=(400,1600),xlabel='Trial orbital period (days)',ylabel='Along-scan RMS (mas)')
ax.legend(frameon=False,loc='upper right',fontsize=9)
ax.set_ylim(top=ax.get_ylim()[1]+.017)
ax.set_title('Period scan after empirical correction',weight='bold')
Q=np.loadtxt('ratio.csv',delimiter=',',skiprows=1)[:,1]
ay.hist(Q,bins=np.arange(.03,.121,.01),color=teal,edgecolor='white')
ay.axvline(.054,color=navy,ls='--')
ay.set(xlabel='Fitted B/A flux ratio',ylabel='Transits',title='');ay.set_title('Independent image sample',weight='bold')
f.suptitle('HD 41004   /   Gaia DR4 empirical PSF calibration',fontsize=15,weight='bold')
f.savefig('HD41004_Empirical_PSF.png',dpi=190)
