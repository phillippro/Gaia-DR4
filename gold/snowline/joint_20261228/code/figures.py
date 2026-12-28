"""Paper figures. Regenerate from measurements, catalogue summaries and saved trials."""
from shared import *
from disks import profile
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,FixedFormatter,PercentFormatter,NullFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.interpolate import PchipInterpolator
import sys
INK='#172F46';SOFT='#4C6070';TEAL='#007B79';WARM='#B95526';BLUE='#375B91'
FAINT='#E6ECEF'; LIGHT='#A7BBC9'; SAND='#F9ECDD';PAPER='#FFFFFF'
mpl.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'font.size':10.4,'axes.titlepad':11,
   'axes.titlesize':11.2,'axes.titleweight':'bold','axes.labelcolor':INK,'xtick.color':SOFT,'ytick.color':SOFT,
   'axes.spines.top':False,'axes.spines.left':False,'axes.spines.right':False,'axes.edgecolor':LIGHT,'axes.labelpad':6,
   'xtick.labelsize':9.3,'ytick.labelsize':9.3,'xtick.major.size':0,'ytick.major.size':0,'xtick.major.pad':6,'ytick.major.pad':5,
   'axes.unicode_minus':False,'axes.grid':True,'axes.grid.axis':'y','axes.axisbelow':True,'grid.color':FAINT,
   'grid.linewidth':.75,'legend.frameon':False,'legend.fontsize':9.4,'svg.fonttype':'none','svg.hashsalt':'snowline',
   'mathtext.fontset':'dejavusans','lines.solid_capstyle':'round','savefig.facecolor':PAPER,'figure.facecolor':PAPER})
def saveplot(fig,name):
    FIG.mkdir(exist_ok=True)
    fig.canvas.draw()
    for ax in fig.axes:
        for label in [*ax.get_xticklabels(),*ax.get_yticklabels(),ax.xaxis.label,ax.yaxis.label,*ax.texts]:
            if not label.get_visible() or not label.get_text():continue
            l,b,w,h=label.get_window_extent().bounds
            assert l>=-1 and b>=-1 and l+w<=fig.bbox.width+1 and b+h<=fig.bbox.height+1,(name,label.get_text(),l,b,w,h)
    fig.savefig(FIG/(name+'.png'),dpi=260,metadata={'Author':'Snow-line project'})
    fig.savefig(FIG/(name+'.svg'),metadata={'Date':None})
    plt.close(fig)
    print('saved',name,flush=True)
def panel(fig,rect,heading):
    ax=fig.add_axes(rect)
    ax.set_title(heading,loc='left',color=INK)
    return ax
def ticks(a,x):
    a.xaxis.set_major_locator(FixedLocator(x))
    a.xaxis.set_major_formatter(FixedFormatter([str(i) for i in x]))
    a.xaxis.set_minor_formatter(NullFormatter())
    a.tick_params(which='minor',length=0)

def overview():
    fig=plt.figure(figsize=(8.7,3.48))
    a=panel(fig,[.077,.19,.414,.667],'Fit to the measured orbits')
    rows=read(R/'profiles.csv')
    model=[('fixed','Static',INK,'-'),('small_grains','Small grains',TEAL,'--'),('grown_grains','Grown grains',WARM,'-.')]
    a.axhline(0,color=LIGHT,lw=.9);a.axvline(1,c=LIGHT,lw=1.05,ls=':')
    for name,label,color,ls in model:
        s=[r for r in rows if r['feature']==name and r['band']=='planet']
        x=arr(s,'A');y=arr(s,'combined')
        xx=np.linspace(0,1.25,150)
        a.plot(xx,PchipInterpolator(x,y)(xx),c=color,lw=2.1,ls=ls,label=label)
        a.scatter([1],y[x==1],s=32,color=color,edgecolor=PAPER,zorder=4)
    a.set(xlim=(0,1.25),xticks=np.arange(6)/4,ylim=(-8.15,.47),yticks=[-8,-6,-4,-2,0],ylabel='Change in penalized log likelihood',xlabel='Excess amplitude A')
    a.set_xticklabels(['0','0.25','0.5','0.75','1','1.25'])
    a.legend(loc='lower left',bbox_to_anchor=(.003,.015),borderaxespad=0,handlelength=2.4,labelspacing=.52)
    b=panel(fig,[.617,.19,.345,.667],'Power to detect a doubling')
    s=[r for r in read(R/'power_window_stress.csv') if r['sample']=='Gaia+RV' and r['band']=='planet']
    ix=by(s,'feature')
    b.grid(False)
    for y,(k,label,col,ls) in zip([2,1,0],model):
        v=float(ix[k]['adjusted_power'])
        b.barh(y,v,height=.20,color=col,zorder=2)
        b.text(0,y+.265,label,fontsize=10.5,ha='left',va='center',color=col,weight='bold')
        b.text(v+.018,y,f'{100*v:.1f}%',va='center',color=col,fontsize=10.4)
    b.spines['bottom'].set_visible(False)
    b.set(xlim=(0,1.10),ylim=(-.38,2.8),yticks=[],xticks=[0,.25,.5,.75,1],xlabel='Fraction detected in simulations')
    b.grid(True,axis='x')
    b.xaxis.set_major_formatter(PercentFormatter(1,0))
    saveplot(fig,'evidence')
def counts():
    rows=read(R/'predictive_bins.csv')
    f=plt.figure(figsize=(8.7,3.35))
    for i,(label,heading,col,top) in enumerate([('Gaia','Gaia  /  443 fitted orbits',BLUE,237),('RV','RV  /  132 reconstructed orbits',TEAL,37)]):
        a=panel(f,[.077+i*.486,.212,.403,.627],heading)
        use=[r for r in rows if r['survey']==label and r['axis']=='x'][1:-1]
        x=np.arange(5);v=arr(use,'observed');e=arr(use,'expected')
        a.axvspan(1.5,2.5,color=SAND,zorder=0)
        a.bar(x,v,color=col,width=.61,zorder=2)
        a.hlines(e,x-.385,x+.385,color=INK,lw=2.2,zorder=3)
        for j,num in enumerate(v):
            a.text(j,max(e[j],num)+.025*top,str(int(num)),ha='center',fontsize=10,color=INK)
        a.set(ylim=(0,top),xlim=(-.54,4.54),xticks=x,xlabel=r'$\log_{10}(a\,/\,a_{\rm line})$  [dex]',yticks=[0,50,100,150,200] if not i else [0,10,20,30])
        a.set_xticklabels(['-0.30','-0.15','0','0.15','0.30'])
        if i==0:a.set_ylabel('Selected orbits')
    saveplot(f,'selected_counts')
def disks():
    f=plt.figure(figsize=(8.7,3.55))
    a=panel(f,[.077,.205,.388,.64],'Disk evolution at one solar mass')
    rows=[r for r in read(R/'tracks.csv') if float(r['msun'])==1. and float(r['time_myr'])<=3.]
    t=arr(rows,'time_myr')
    a.axhline(2.7,c=INK,lw=1.4,ls=':')
    a.text(2.975,2.93,'Static 2.7 au',ha='right',color=INK,fontsize=9)
    for k,label,c,ls in [('small','Small grains',TEAL,'-'),('grown','Grown grains',WARM,'--')]:
        x=np.linspace(.5,3.,90);y=PchipInterpolator(t,arr(rows,k))(x)
        a.plot(x,y,c=c,ls=ls,lw=2.4,label=label)
        a.scatter(t,arr(rows,k),s=19,c=c,zorder=3)
    a.set(xlim=(.45,3.05),xticks=[.5,1,1.5,2,2.5,3],xlabel='Disk age  [million years]',ylabel='Ice-front radius  [au]',ylim=(0,5.8),yticks=range(6))
    a.legend(loc='upper right',borderaxespad=0)
    b=panel(f,[.592,.205,.392,.64],'Population response to a doubling')
    x=np.geomspace(.5,10,500);m=np.ones_like(x)
    for k,label,c,ls in [('fixed','Static',INK,':'),('small_grains','Small grains',TEAL,'-'),('grown_grains','Grown grains',WARM,'--')]:
        y=1+profile(k,m,x,period(x,m))
        b.plot(x,y,c=c,lw=2.2,ls=ls,label=label)
    b.set(xscale='log',xlim=(.5,10.),ylim=(.98,2.08),xlabel='Orbital radius  [au]',ylabel='Density relative to background',yticks=[1,1.25,1.5,1.75,2.])
    ticks(b,[.5,1,2,3,5,10])
    b.text(3.3,1.94,'Static',fontsize=9.4,ha='left',color=INK)
    b.text(4.24,1.37,'Small\ngrains',va='bottom',ha='center',color=TEAL,fontsize=9.5)
    b.text(1.16,1.35,'Grown\ngrains',va='bottom',ha='center',color=WARM,fontsize=9.5)
    saveplot(f,'disk_history')
def recovery():
    f=plt.figure(figsize=(8.7,3.65))
    r=read(R/'low_recovery.csv')+read(R/'intact_lines.csv')
    for j,(tag,name) in enumerate([('lines','Independent noise'),('lines_corr','Correlated noise'),('lines_intact','Measured data')]):
        a=panel(f,[.085+.313*j,.216,.264,.585],name)
        rows=by([s for s in r if s['run']==tag],'window')
        rr=[rows[k] for k in ['inside','central','outside']]
        for c,k,form,dx in [(BLUE,'rv','o',-.046),(TEAL,'joint','s',.046)]:
            y=arr(rr,k+'_accurate')
            a.plot(np.arange(3)+dx,y,marker=form,ms=5.5,color=c,lw=1.65,ls='--' if k=='rv' else '-')
        a.yaxis.set_major_formatter(PercentFormatter(1,0))
        a.set(ylim=(.40,1.),yticks=np.arange(4,11)*.1,xticks=[0,1,2],xlim=(-.40,2.42))
        a.set_xticklabels(['Inside','Central','Outside'])
        if j==0:a.set_ylabel('Period within 5%')
        else:a.tick_params(labelleft=False)
    handles=[Line2D([],[],marker='o',color=BLUE,ls='--',label='RV alone'),Line2D([],[],marker='s',color=TEAL,label='Joint period search')]
    f.legend(handles=handles,loc='lower center',ncol=2,bbox_to_anchor=(.52,-.01))
    saveplot(f,'paired_recovery')
def masses():
    f=plt.figure(figsize=(8.7,3.58))
    a=f.add_axes([.18,.20,.724,.725])
    a.grid(False)
    grid=by(read(R/'mass_examples.csv'),'planet')
    cand=grid
    names=['HD 13931 b','HD 202206 c','HD 221287 b','HD 222582 b','HD 39091 b','HD 224538 b','HD 168443 c','HD 217786 b']
    a.axvspan(5,20,color='#E7F3F0',zorder=0)
    a.text(10,7.68,'5 to 20 Jupiter masses',fontsize=9.3,ha='center',color=TEAL,weight='bold')
    for i,k in enumerate(names):
        j=7-i;d=cand[k]
        v=float(grid[k]['msini50'])
        lo,mid,hi=[float(d[h]) for h in ['q16','q50','q84']]
        a.hlines(j,min(v,lo),hi,color=LIGHT,lw=1.05)
        a.scatter(v,j,marker='|',s=95,linewidths=2,color=WARM,zorder=3)
        a.errorbar([mid],[j],xerr=[[mid-lo],[hi-mid]],marker='o',markersize=5,color=TEAL,lw=2.25,capsize=3,zorder=4)
        a.text(50,j,f'{mid:.2f}',ha='left',va='center',fontsize=9.5,color=INK)
    a.set(xscale='log',xlim=(1.55,63),ylim=(-.55,8.18),yticks=range(8),xlabel='Companion mass  [Jupiter masses]')
    a.set_yticklabels(names[::-1])
    ticks(a,[2,3,5,8,12,20,30,40])
    a.grid(True,axis='x',color=FAINT)
    a.text(50,7.68,'Median',fontsize=9.1,color=SOFT)
    saveplot(f,'mass_checks')
def periods():
    f=plt.figure(figsize=(8.7,3.42))
    a=panel(f,[.098,.21,.471,.645],'Where the three predictions separate')
    m=np.linspace(.6,1.4,170)
    a.axvspan(.6,.8,color='#E7F3F0')
    for p,c,ls,label in [(period(2.7*m,m,1.),TEAL,'-','Static snow line'),(period(2.45,m,1.),WARM,'--','Common radius'),(np.full_like(m,1400.),INK,':','Common period')]:
        a.plot(m,p,c=c,ls=ls,label=label,lw=2.1)
    a.set(xlim=(.6,1.4),xticks=[.6,.8,1,1.2,1.4],ylim=(900,2400),ylabel='Orbital period  [days]',xlabel='Host mass  [solar masses]')
    a.legend(loc='upper left',borderaxespad=.05,fontsize=9.)
    b=panel(f,[.655,.21,.322,.645],'Cold RV sample')
    rr=[r for r in read(R/'host_bins.csv') if r['survey']=='RV' and r['band']=='central']
    n=arr(rr,'n')
    b.bar([0,1,2],n,width=.60,color=[TEAL,BLUE,BLUE])
    for j,s in enumerate(n):b.text(j,s+3,str(int(s)),ha='center',color=INK,weight='bold')
    b.set(ylim=(0,100),yticks=[0,25,50,75,100],xticks=[0,1,2],xlabel='Host mass  [solar masses]',ylabel='Orbits')
    b.set_xticklabels(['0.6-0.8','0.8-1','1-1.4'])
    saveplot(f,'period_predictions')
if __name__=='__main__':
    for task in sys.argv[1:] or ['overview','counts','disks','masses','recovery','periods']:globals()[task]()
