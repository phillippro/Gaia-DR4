"""Original vector figures for the Letter, based on the archived result tables."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import ScalarFormatter,FixedLocator,FuncFormatter
from matplotlib.lines import Line2D
from matplotlib.patches import FancyArrowPatch
from phot import *
from thermal import maxF
INK='#182d40'; BLUE='#0068a2'; RED='#ae412b'; TEAL='#087b6c'; VIOLET='#744c96'; GREY='#667684'; LIGHT='#e1e7ec'
plt.rcParams.update({'font.size':8.2,'font.family':'DejaVu Sans','text.color':INK,
    'mathtext.fontset':'dejavusans','axes.edgecolor':INK,'axes.labelcolor':INK,
    'axes.linewidth':.65,'axes.spines.top':False,'axes.spines.right':False,
    'xtick.color':INK,'ytick.color':INK,'xtick.labelsize':7.6,'ytick.labelsize':7.6,
    'xtick.major.width':.6,'ytick.major.width':.6,'legend.fontsize':7.2,'legend.frameon':False,
    'legend.handlelength':1.85,'legend.borderaxespad':.25,'pdf.fonttype':42,'ps.fonttype':42,
    'axes.titleweight':'bold','axes.titlesize':8.6,'lines.solid_capstyle':'round','axes.axisbelow':True})
F=ROOT/'figures';F.mkdir(exist_ok=True)
def finish(fig,name):
    fig.savefig(F/(name+'.pdf'),metadata={'CreationDate':None,'ModDate':None})
    fig.savefig(ROOT/'tmp'/(name+'.png'),dpi=180,facecolor='white')
    plt.close(fig)
def figpair(height=2.7,ratio=1.15,gap=.27):
    fig,(a,b)=plt.subplots(1,2,figsize=(7.12,height),gridspec_kw=dict(width_ratios=[ratio,1],wspace=gap))
    fig.subplots_adjust(left=.077,right=.979,bottom=.176,top=.873)
    return fig,a,b
def top(a,x):
    a.set_title(x,loc='left',pad=6)
    a.grid(axis='y',color=LIGHT,lw=.5)
def rdata():
    c=rows('contrasts.csv',RES)
    return [next(r for r in c if r['band']==b) for b in 'rg']
def arr(v,k):return np.array([float(r[k]) for r in v])
def main_flux():
    ev=Event();r,g=rdata()
    fig,a,b=figpair(2.80,1.17,.30)
    top(a,'(a)  ZTF photometry of J1249')
    selected={r['id']:float(r['weight']) for r in rows('weights.csv',RES)}
    w=np.array([selected.get(i,0.) for i in ev.ids])
    a.axvspan(-40,15,color=BLUE,alpha=.065,lw=0)
    a.axvspan(40,52,color=RED,alpha=.1,lw=0)
    a.axvline(0,color=INK,lw=.75,ls=(0,(3,3)))
    for j,c,m in [(w==0,GREY,'.'),(w<0,BLUE,'o'),(w>0,RED,'D')]:
        idx=j&(ev.b=='r')&(ev.t>=-48)&(ev.t<93)
        a.errorbar(ev.t[idx],ev.flux[idx]*U,yerr=ev.e[idx]*U,fmt=m,ms=3.7 if c==RED else 2.5,
          color=c,elinewidth=.8 if c==RED else .53,lw=.6,mew=.22,ecolor=c,mec='white',
          alpha=1 if c==RED else .62,zorder=3)
    for t,y0,lab,c in [([-40,15],float(r['baseline_flux']),'Reference',BLUE),([40,52],float(r['peak']),'Peak',RED)]:
        a.plot(t,[y0]*2,color=c,lw=2.2,zorder=4)
        a.text(np.mean(t)-(6.5 if c==BLUE else 0),158,lab,color=c,ha='center',va='center',weight='bold',fontsize=7.5)
    a.set(xlim=(-46,91),ylim=(69,165),xticks=[-40,-20,0,20,40,60,80],yticks=[80,100,120,140,160],ylabel=r'ZTF $r$ flux density ($\mu$Jy)',xlabel='Days from GW190521')
    top(b,'(b)  Maximum thermal lensing signal')
    b.set(xscale='log',yscale='log',xlim=(.42,399),ylim=(.43,250.))
    delta=float(r['delta']);e=float(r['sigma'])
    b.axhspan(delta-e,delta+e,color=RED,lw=0,alpha=.21)
    b.axhline(delta,c=RED,lw=1.1)
    b.text(.57,47.5,r'ZTF  $37.9 \pm 4.4$',fontsize=7.6,c=RED)
    x=np.geomspace(.42,399,180)
    for lum,col,sty in [(1e48,BLUE,'-'),(1e46,TEAL,(0,(4,2)))]:
        b.plot(x,maxF(lum,x),c=col,lw=1.6,ls=sty,label=r'$10^{%d}$ erg s$^{-1}$'%int(np.log10(lum)))
    b.grid(False,axis='y')
    b.set_xlabel(r'Host lens $M D_{\rm ls}$ ($M_\odot$ kpc)')
    b.set_ylabel(r'Upper bound on $\Delta F_r$ ($\mu$Jy)',labelpad=3)
    b.set_xticks([1,2,10,30,100,300])
    b.set_yticks([1,3,10,30,100])
    for axis in [b.xaxis,b.yaxis]:
        axis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:g}'))
    b.tick_params(which='minor',length=1.7,width=.4)
    b.vlines(2,.42,maxF(1.e48),color=INK,lw=.85,ls=(0,(1,2)))
    b.scatter([2],[maxF(1.e48)],c=INK,s=23,zorder=3,edgecolor='white',linewidths=.65)
    b.annotate('Proposed lens\n5.54 '+r'$\mu$Jy',xy=(2,maxF(1.e48)),xytext=(.547,13.0),
          arrowprops=dict(arrowstyle='-',lw=.75,color=INK,shrinkB=3),fontsize=7.4,ha='left',linespacing=1.15)
    b.legend(loc='lower right',labelspacing=.25,handletextpad=.6)
    finish(fig,'flux')
def rise():
    ev=Event()
    r,g=rdata()
    fig,a,b=figpair(2.84,1.10,.31)
    top(a,'(a)  A Gaia visit on the rising flank')
    for rec,col,marker,band in [(r,RED,'o','r'),(g,TEAL,'^','g')]:
        ix=(ev.b==band)&(ev.t>20)&(ev.t<51)
        a.errorbar(ev.t[ix],ev.flux[ix]*U-float(rec['baseline_flux']),ev.e[ix]*U,fmt=marker,
            color=col,label='ZTF $'+band+'$',ms=4.0,lw=.75,alpha=.92,mec='white',mew=.3)
    a.axvline(ev.t[-1],color=INK,lw=.8,ls=(0,(3,3)))
    a.plot([30.110374,33.066867],[43.,43.],marker='|',color=TEAL,lw=.6,ms=5.5)
    pre=ev.ids=='34'
    y=(ev.obs-ev.flux[pre].item())*U
    e=np.hypot(ev.e[pre].item(),ev.e[-1])*U
    a.errorbar([ev.t[-1]],[y],yerr=e,color=INK,fmt='D',ms=5.3,label=r'Gaia $G$',lw=1.25,zorder=6)
    a.set(xlim=(20.,51.2),ylim=(-12,54),xticks=[25,30,35,40,45,50],xlabel='Days from GW190521',ylabel=r'Flux above reference ($\mu$Jy)')
    a.legend(loc='upper left',labelspacing=.35)
    top(b,'(b)  Predictions for the withheld visit')
    b.grid(False)
    v=rows('density_smooth.csv',RES)
    v.extend(dict(r,name='binary') for r in rows('importance_density.csv',RES) if r['name']=='base')
    for n,c,label,ls in [('unrelated',TEAL,'Flare, free onset','-'),('pspl',RED,'Point lens','-'),('binary',VIOLET,'Binary lens',(0,(3,2)))]:
        q=[k for k in v if k['name']==n]
        x=arr(q,'G');p=arr(q,'pdf')
        b.plot(x,p,c=c,lw=1.65,label=label,ls=ls)
        if n=='unrelated':b.fill_between(x,p,color=c,alpha=.09,lw=0)
    b.axvline(ev.obs*U,c=INK,ls=(0,(3,2)),lw=1.1)
    b.text(ev.obs*U-.48,.118,'Gaia 89.19 '+r'$\mu$Jy',rotation=90,va='center',ha='right',fontsize=7.6)
    b.set(xlim=(85,106),ylim=(0,.245),xticks=[85,90,95,100,105],yticks=[0,.05,.1,.15,.2],
          xlabel=r'Gaia $G$ flux density ($\mu$Jy)',ylabel=r'Predictive density ($\mu$Jy$^{-1}$)')
    b.legend(loc='upper right',ncol=1,labelspacing=.27,handletextpad=.45,
        bbox_to_anchor=(1.015,1.015),fontsize=7.,columnspacing=1.05)
    finish(fig,'rise')

def gap():
    # All circles in this panel sample the *same* calculated r-band curve.
    # Actual measured multi-band fluxes are shown separately in Figure 2.
    series=rows('profile_window.csv',RES)
    grid=rows('gap_example.csv',RES)[0]
    t=arr(series,'day')
    f=arr(series,'r_excess')
    obs=arr(series,'ztf')==1
    fig,a,b=figpair(2.84,1.12,.245)
    top(a,'(a)  A peak between exposures')
    a.axvspan(float(grid['left']),float(grid['right']),lw=0,color=VIOLET,alpha=.13)
    a.plot(t,f,c=VIOLET,lw=1.45,zorder=3)
    a.scatter(t[obs],f[obs],color=INK,edgecolor='white',s=15,lw=.55,zorder=5,label='Model at ZTF epochs')
    a.set(xlim=(28.60,53.65),ylim=(0,70),xticks=[30,35,40,45,50],yticks=[0,15,30,45,60],
        ylabel=r'Modeled $r$ excess ($\mu$Jy)',xlabel='Days from GW190521')
    a.annotate(r'$60.6\ \mu$Jy',xy=(float(grid['t_peak']),float(grid['peak_r_excess'])),
         xytext=(37.8,59.6),fontsize=7.7,color=VIOLET,va='center',
         arrowprops=dict(arrowstyle='-',lw=.65,color=VIOLET))
    a.legend(loc='lower right',handlelength=1.,handletextpad=.35)
    top(b,'(b)  Limits on the compact source')
    b.grid(False)
    b.set(xscale='log',xlim=(.000105,102),ylim=(-.44,3.48),yticks=[],
      xlabel=r'Unlensed compact $r$ flux density ($\mu$Jy)')
    b.set_xticks([.001,.01,.1,1.,10.,100.])
    b.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
    b.tick_params(which='minor',length=1.4,width=.4)
    b.spines['left'].set_visible(False)
    tab={v['name']:v for v in rows('reported_disks.csv',RES) if v['stage']=='train'}
    src=float(rows('binary_profiles.csv')[0]['src_r'])*U
    pairs=[('Binary in panel (a)',float(grid['allowed_flux_v300']),src)]
    for name,lab in [('table_binary','Published binary'),('table_finite','Published single lens, finite source')]:
        row=tab[name]
        pairs.append((lab,float(row['maxFlux1e48']),float(row['flux50'])))
    for j,(label,limit,fit) in enumerate(pairs):
        y=2.12-1.04*j
        b.hlines(y,limit,fit,colors='#98a4b0',lw=1.15)
        b.scatter([limit],[y],color=BLUE,s=31,marker='<',zorder=4,linewidths=.4)
        b.scatter([fit],[y],color=RED,s=22,edgecolor='white',zorder=4,linewidths=.5)
        b.text(.000119,y+.239,label,color=INK,size=7.45,ha='left',va='bottom')
    b.legend(handles=[Line2D([],[],linestyle='',marker='<',color=BLUE,markersize=5.1,label='Thermal limit'),
                      Line2D([],[],linestyle='',marker='o',color=RED,markersize=4.5,label='Fitted flux')],
             ncol=2,loc='upper center',columnspacing=1.05,handletextpad=.30,handlelength=1.,fontsize=7.45)
    finish(fig,'gap')


def colour():
    from matplotlib.patches import Ellipse
    q=rows('paired.csv',RES)[0]
    data=[v for v in rows('color_pairs.csv',RES) if v['dataset']=='base']
    host=next(v for v in rows('color_screen.csv',RES) if v['dataset']=='base' and v['host']=='0.4')
    fig,a,b=figpair(2.88,1.13,.29)
    top(a,'(a)  Pairs within an hour')
    t,w,z,e=[arr(data,k) for k in ['r_day','weight','value','se']]
    for pos,color,marker,br in [(False,BLUE,'o',(-40,15)),(True,RED,'D',(40,52))]:
        k=w>0 if pos else w<0
        a.axvspan(*br,lw=0,color=color,alpha=.067)
        a.errorbar(t[k],z[k],yerr=e[k],color=color,alpha=.75,fmt=marker,ms=3.7 if pos else 3.0,
            elinewidth=.62,mew=.3,mec='white')
        y=abs(w[k])@z[k]
        a.plot(br,[y,y],color=color,lw=2.0,zorder=4)
    a.text(-11.5,77.9,'Reference',color=BLUE,weight='bold',ha='center',fontsize=7.4)
    a.text(46.2,80.7,'Peak',color=RED,weight='bold',ha='center',fontsize=7.4)
    a.axvline(0,color=INK,lw=.75,ls=(0,(3,3)))
    a.set(xlim=(-46,59),ylim=(32,85),xticks=[-40,-20,0,20,40],yticks=[40,50,60,70,80],
        xlabel='Days from GW190521',ylabel=r'$F_r - 0.559\,F_g$  ($\mu$Jy)')
    top(b,'(b)  Rise in the two bands')
    c=lambda v:float(q[v])
    cov=np.array([[c('var_g'),c('cov_rg')],[c('cov_rg'),c('var_r')]])
    val,vec=np.linalg.eigh(cov)
    angle=np.degrees(np.arctan2(vec[1,1],vec[0,1]))
    center=[c('g'),c('r')]
    for p,alpha in [(.95,.14),(.68,.28)]:
        width,height=2*np.sqrt(-2*np.log1p(-p)*val[::-1])
        b.add_patch(Ellipse(center,width,height,angle=angle,lw=.85,edgecolor=RED,facecolor=RED,alpha=alpha))
    b.plot(*center,'D',color=RED,mec='white',mew=.35,ms=4.2,zorder=4)
    b.text(33.6,49.6,'Paired ZTF',color=RED,weight='bold',ha='center',fontsize=7.4)
    x=np.linspace(0,54,60)
    b.fill_between(x,x*c('eta')-c('cap_23p9'),x*c('eta')+c('cap_23p9'),color=BLUE,lw=0,alpha=.18)
    b.plot(x,x*c('eta'),color=BLUE,lw=1.3,label='Foreground only')
    b.plot(x,x*float(host['eta']),color=TEAL,lw=1.3,ls=(0,(3,2)),label=r'Host $E(B-V)=0.4$')
    b.grid(False)
    b.set(xlim=(0,53.5),ylim=(0,55),xticks=[0,10,20,30,40,50],yticks=[0,10,20,30,40,50],
        xlabel=r'$\Delta F_g$ ($\mu$Jy)',ylabel=r'$\Delta F_r$ ($\mu$Jy)')
    b.legend(loc='upper left',labelspacing=.29,handletextpad=.42,handlelength=1.55,
             fontsize=7.0,bbox_to_anchor=(-.005,.989))
    finish(fig,'colour')

if __name__=='__main__':
    main_flux();colour();rise();gap()
