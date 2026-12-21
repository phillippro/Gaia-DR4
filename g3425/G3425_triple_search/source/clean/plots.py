import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt, pandas as pd,numpy as np
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import ScalarFormatter
from pathlib import Path
path=Path('../paper');path.mkdir(exist_ok=True)
navy='#123749';teal='#007875';orange='#b44e28';gray='#4b6775'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':9,'axes.labelsize':9,'axes.titlesize':10,'axes.titleweight':'bold','text.color':navy,'axes.labelcolor':navy,'axes.edgecolor':'#acc2c9','axes.spines.top':False,'axes.spines.right':False,'xtick.color':gray,'ytick.color':gray,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'legend.fontsize':8,'legend.frameon':False,'axes.axisbelow':True})
def save(name):
 plt.savefig(path/(name+'.png'),dpi=260,facecolor='white');plt.close()
f,axs=plt.subplots(1,3,figsize=(8,2.48),sharey=True)
h=np.load('../solar.npz')
sky=pd.read_csv('../sky.csv')
for k,(ax,j,n) in enumerate(zip(axs,[2,3,5],['05 Apr','06 Apr','08 Dec'])):
 v=h['v'];r=h['m'][j];ref=sky.sky[j];best=sky.peak[j]
 ax.plot(v,r/np.std(r),color=teal,lw=1.3)
 ax.axvline(ref,color=orange,lw=1.2,ls='--')
 ax.scatter(best,r.max()/np.std(r),s=19,color=navy,zorder=5)
 ax.grid(axis='y',color='#e5ecec');ax.set(xlim=(-142,142),xticks=[-100,0,100])
 ax.set_title(n+'   /   '+str(int(best)).replace('-','−')+' km/s',loc='left',pad=7)
 if k==0:ax.set_ylabel('Solar template score / SD')
f.supxlabel('Velocity relative to the red giant  (km/s)',fontsize=9,y=.02)
f.subplots_adjust(left=.068,bottom=.23,right=.986,top=.83,wspace=.15)
save('solar')
f,axs=plt.subplots(1,2,figsize=(8,2.75),gridspec_kw={'width_ratios':[1.26,1]})
bins=np.geomspace(2,80,136)
periods=[]
for j,col,name in [(0,teal,'CFHT + HIRES'),(1,orange,'CFHT only')]:
 a=np.load(f'bank{j}.npz')['rows']
 y=np.array([np.max(g) if len(g) else np.nan for g in [a[(a[:,2]>=l)&(a[:,2]<r),11] for l,r in zip(bins,bins[1:])]])
 periods.extend(np.c_[j*np.ones(len(y)),bins[:-1],bins[1:],y])
 ax=axs[0];ax.plot(np.sqrt(bins[:-1]*bins[1:]),y,color=col,lw=1.12,label=name,alpha=.92)
 ax.scatter(*a[a[:,11].argmax(),[2,11]],s=25,color=col,zorder=7,ec='white',lw=.6)
pd.DataFrame(periods,columns=['cfht_only','p_left','p_right','maximum']).to_csv('period_scan.csv',index=False)
ax.set(xscale='log',xlim=(2,80),ylim=(2.4,8.45),xticks=[2,5,10,15,25,40,80],xlabel='Trial period  (days)',ylabel='Peak score per bin')
ax.xaxis.set_major_formatter(ScalarFormatter());ax.minorticks_off();ax.grid(axis='y',color='#e1e9ea')
ax.legend(loc='lower left',ncol=2,fontsize=7.7,handlelength=1.45,columnspacing=1)
ax.set_title('Competing period peaks',loc='left')
ax=axs[1];a=pd.read_csv('leave_epoch.csv')
ax.axvline(24.986,color=teal,linestyle='--',lw=1.1)
for k,v in enumerate(a.period):
 ax.hlines(5-k,10,v,color='#b3ccd2',lw=1.15)
 ax.scatter(v,5-k,color=navy,s=19);ax.text(v+1.25,5-k,f'{v:.1f}',fontsize=8,va='center')
ax.set(yticks=range(6),yticklabels=['08 Dec','09 Apr','06 Apr','05 Apr','20 Jan','HIRES'],ylim=(-.55,5.65),xlim=(10,45.8),xlabel='Best period  (days)')
ax.tick_params(axis='y',length=0);ax.set_title('Epoch omitted',loc='left')
f.subplots_adjust(left=.066,bottom=.21,right=.98,top=.86,wspace=.36);save('scan')
f,axs=plt.subplots(1,2,figsize=(8,2.72),sharey=True)
g=pd.read_csv('group_all.csv')
for j,ax in enumerate(axs):
 q=g[g.scenario==j]
 ax.axhline(95,color='#859ea8',ls='--',lw=.95)
 ax.plot(q.vsini,100*q.detect,'o-',label='Threshold crossed',color=teal,ms=4,lw=1.65)
 ax.plot(q.vsini,100*q.correct,'s-',label='Period within 5%',color=orange,ms=3.4,lw=1.5)
 ax.set(ylim=(-3,104),xlim=(-4,254),xlabel='Projected rotation  (km/s)',yticks=[0,25,50,75,100])
 ax.set_title(['A    Brighter F star','B    Fainter F star'][j],loc='left',pad=6)
 ax.grid(axis='y',color='#e0ebed')
 if j==0:ax.set_ylabel('Fraction of trials  (%)')
 if j==1:ax.legend(loc='upper right',bbox_to_anchor=(1.02,.94),frameon=True,facecolor='white',edgecolor='none',framealpha=.9)
f.subplots_adjust(left=.073,right=.98,bottom=.21,top=.86,wspace=.14)
save('rates')
f,axs=plt.subplots(1,2,figsize=(8,2.54))
cm=LinearSegmentedColormap.from_list('prob',['#ebf6f3','#98d3c9','#08847d','#16455b'])
for j,ax in enumerate(axs):
 p=pd.read_csv('group_pi.csv');data=p[(p.scenario==1)&(p.vsini==[35,50][j])].weak.values.reshape(5,3).T*100
 ax.imshow(data,aspect='auto',cmap=cm,vmin=0,vmax=30,origin='lower')
 for (k,l),v in np.ndenumerate(data):
  ax.text(l,k,f'{v:.1f}',color='white' if v>=17 else navy,weight='bold' if v>=5 else 'normal',va='center',ha='center',fontsize=9)
 ax.set(xticks=np.arange(5),xticklabels=['2–5','5–10','10–20','20–40','40–80'],yticks=np.arange(3),yticklabels=['0–30°','30–60°','60–90°'],xlabel='Inner period  (days)')
 if j==0:ax.set_ylabel('Inclination')
 ax.tick_params(length=0,pad=5);ax.set_title(f'Projected rotation of {[35,50][j]} km/s',loc='left',pad=7)
 ax.spines[['bottom','left']].set_visible(False)
f.subplots_adjust(left=.106,bottom=.22,top=.84,right=.995,wspace=.25)
save('maps')
