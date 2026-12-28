"""Reproduce the paired survey sensitivity plot, with exact conditional count distributions."""
from physics import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
D=read(HERE/'matched_hosts.csv'); assert len(D)==13
ink='#152A42';mute='#52677A';grid='#DAE3EB';blue='#16639A';orange='#C05217';green='#097664'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'xtick.color':mute,'ytick.color':mute,
                     'text.color':ink,'axes.labelcolor':ink,'axes.edgecolor':grid,'axes.grid':False,
                     'xtick.major.size':0,'ytick.major.size':0,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.spines.left':False,'axes.spines.bottom':False})
fig=plt.figure(figsize=(12,6.9))
ax=fig.add_axes([.134,.185,.357,.58]);bx=fig.add_axes([.599,.185,.355,.58])
fig.text(.039,.925,'How often would Gaia flag a surviving outer planet?',fontsize=18,weight='bold')
fig.text(.039,.871,'13 transiting hosts with |λ| > 30°     /     One surviving companion per host     /     Periods of 1.41–5.66 years',
         fontsize=11.5,color=mute)
ax.set_title('A   Chance of a motion flag by host',loc='left',fontsize=12,weight='bold',pad=15)
bx.set_title('B   Number of flags across the 13 hosts',loc='left',fontsize=12,weight='bold',pad=15)
y=np.arange(len(D)); gg,ss=[np.array([float(a[k])for a in D])for k in ('log_giant','log_small')]
ax.set_xlim(-.04,1.04);ax.set_ylim(len(D)-.5,-.5)
ax.set_xticks(np.linspace(0,1,5));ax.xaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
ax.set_yticks(y,labels=[r['host'] for r in D]);ax.tick_params(pad=6)
ax.hlines(y,ss,gg,lw=1.7,color='#B5C5D1',zorder=2)
ax.scatter(gg,y,s=54,marker='o',c=blue,zorder=3)
ax.scatter(ss,y,s=47,marker='D',c=orange,zorder=3)
for i,r in enumerate(D):
    if int(r['motion_flag']):
        ax.get_yticklabels()[i].set_color(green);ax.get_yticklabels()[i].set_fontweight('bold')
        ax.text(.49,i,'only observed flag',ha='center',va='center',fontsize=9,color=green,backgroundcolor='white')
ax.set_axisbelow(True);ax.grid(axis='x',color=grid,lw=.85)
ax.set_xlabel('Simulated fraction flagged',labelpad=9)
k=np.arange(14)
def pmf(p):
    a=np.array([1.])
    for u in p:a=np.convolve(a,[1.-u,u])
    assert abs(k@a-np.sum(p))<1e-10
    return a
gp=pmf(gg);sp=pmf(ss)
bx.bar(k,sp,color=orange,width=.68,zorder=2)
bx.bar(k,gp,color=blue,width=.68,zorder=2,alpha=.95)
bx.set_ylim(0,.71);bx.set_xlim(-.72,13.7);bx.set_xticks(k)
bx.set_yticks([0,.15,.3,.45,.6]);bx.yaxis.set_major_formatter(PercentFormatter(xmax=1,decimals=0))
bx.tick_params(pad=5);bx.grid(axis='y',color=grid,lw=.85);bx.set_xlabel('Hosts with a nonannual motion flag',labelpad=10)
bx.set_ylabel('Probability under each model',labelpad=8)
bx.annotate('1 observed',xy=(1,sp[1]+.012),xytext=(2.5,.481),color=green,fontsize=10,
    arrowprops=dict(arrowstyle='->',color=green,lw=1.1),va='center')
bx.text(6,.666,'0.1–0.55 Jupiter masses',color=orange,weight='bold',fontsize=10)
bx.text(6,.620,f'Mean of {ss.sum():.2f} flags',color=orange,fontsize=10)
bx.text(6,.532,'1–10 Jupiter masses',color=blue,weight='bold',fontsize=10)
bx.text(6,.487,f'Mean of {gg.sum():.2f} flags',color=blue,fontsize=10)
fig.text(.039,.061,'Mass and period are log-uniform before the dynamical and angle cuts. Each distribution assumes independent hosts.',color=mute,fontsize=9.5)
fig.text(.039,.033,'The sole flag is HAT-P-11. Its known outer planet has a longer period. A motion flag alone does not identify a planet.',color=mute,fontsize=9.5)
fig.savefig(HERE/'sensitivity.png',dpi=185,facecolor='white')
