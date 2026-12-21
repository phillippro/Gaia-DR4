from flare import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as m
from matplotlib.ticker import MaxNLocator
navy='#16384e';green='#00847e';red='#d25e38';purple='#6957a6'
m.rcParams.update({'font.size':10,'text.color':navy,'axes.labelcolor':navy,'axes.edgecolor':'#adbfce','xtick.color':navy,'ytick.color':navy,'axes.spines.top':False,'axes.spines.right':False,'axes.grid':True,'grid.color':'#e5ecee','axes.axisbelow':True,'legend.frameon':False})
def save(k):
 m.tight_layout();m.savefig(k+'.png',dpi=205,bbox_inches='tight');m.close()
D=pd.read_csv('flares.csv');w=np.load('windows.npz',allow_pickle=True)
fig,ax=m.subplots(3,1,figsize=(8,4.6))
for a,f in zip(ax,sorted(glob.glob('tess*.fits'))):
 s,dt,t,F,S,tr,y,n,L=load(f);a.plot(t[::3],F[::3]/np.median(F),'.',ms=.65,color=navy,rasterized=True);a.scatter(t[L],F[L]/np.median(F),s=14,color=red);a.set_ylabel('S'+str(s));a.text(.01,.81,str(dt)+' s',transform=a.transAxes);a.xaxis.set_major_locator(MaxNLocator(7));a.ticklabel_format(useOffset=False)
ax[-1].set_xlabel('BTJD (days)');save('series')
fig,ax=m.subplots(2,1,figsize=(8,4),sharex=True,gridspec_kw={'height_ratios':[2,1]})
x,y,_=w['z'][10];v=w['v'][10];z=D[D.planet].iloc[10]
ax[0].scatter(x,100*y,s=9,color=navy);ax[0].plot(x,100*model(x,v),color=green,label='Direct flare fit')
for key,col in zip('bc',[red,purple]):ax[0].axvline(v[1]+z['delay_'+key],lw=1.4,ls='--',color=col,label='Echo '+key+' (timing only)')
ax[0].legend(fontsize=9);ax[0].set_ylabel('Excess (%)');ax[1].plot(x,(y-model(x,v))*1e6,'.-',lw=.65,color=navy);ax[1].axhline(0,color=green);ax[1].set_ylabel('Residual (ppm)');ax[1].set_xlabel('Seconds from observed peak');save('one')
fig,ax=m.subplots(1,2,figsize=(8,3.2))
sc=pd.read_csv('scores.csv')
for a,(k,G) in zip(ax,sc.groupby('planet')):
 for s,col in zip([27,95],[red,green]):
  g=G[G.sector==s];a.scatter(g.delay,g.ppm*1000,s=g['info']/G['info'].sum()*420+16,color=col,alpha=.75,label='S'+str(s))
 a.set_title('AU Mic '+k);a.set_xlabel('Delay (s)');a.legend(fontsize=8);a.set_ylim(bottom=0)
ax[0].set_ylabel('Peak echo (ppb)');save('delays')
fig,ax=m.subplots(1,2,figsize=(8,3.2))
for g,c in [('0',navy),('0.6',red)]:
 k=np.loadtxt('kernel_'+g+'_42.txt');t=np.arange(len(k))/12
 ax[0].semilogy(t,k,color=c,label='g = '+g);ax[1].plot(t,k.cumsum(),color=c)
ax[0].set_ylabel('Fraction per 5 min bin');ax[1].set_ylabel('Cumulative fraction');ax[0].legend()
for a in ax:a.set_xlabel('Light travel delay (h)');a.axvspan(0,1,color=green,alpha=.12)
save('kernel')
fig,ax=m.subplots(figsize=(8,2.7))
d=pd.read_csv('mask_audit.csv');d=d[(d.pre<.2)&(d['mode']=='forward')]
for sp,c in [(288,green),(432,red)]:
 g=d[d.span==sp];ax.plot(g.post,g.est,'o-',color=c,label=str(sp//12)+' h baseline')
ax.set_xticks([1,2,3]);ax.axhline(0,color=navy,lw=1);ax.legend();ax.set_ylabel('Disk coefficient');ax.set_xlabel('Post-flare exclusion (h)');save('mask')
fig,ax=m.subplots(1,2,figsize=(8,3))
for a,(k,g) in zip(ax,sc.groupby('planet')):
 a.bar(np.arange(1,len(g)+1),g['info']/g['info'].sum()*100,color=np.where(g.sector==27,green,red));a.set_title('AU Mic '+k);a.set_xlabel('Event index (time order)')
ax[0].set_ylabel('Share of information (%)');save('bars')
