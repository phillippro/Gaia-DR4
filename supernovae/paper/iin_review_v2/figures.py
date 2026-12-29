"""Generate all publication figures from reduced measurements, without TeX."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator,NullLocator,FuncFormatter,MaxNLocator
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from delays import *
import os

FIG=ROOT/'figures'; FIG.mkdir(exist_ok=True)
os.environ.setdefault('SOURCE_DATE_EPOCH','1798502400')
ink='#1D2F3E'; grey='#627487'; gridc='#DFE6EB'; slate='#A8B5C4'
teal='#007773'; rust='#B8441B'; blue='#315A9A'; purple='#73529A'
pal={DA:teal,HCC:rust};mark={DA:'o',HCC:'^'}
name={DA:'SN 2015da',HCC:'SN 2017hcc'}
mpl.rcParams.update({'font.family':'DejaVu Sans','mathtext.fontset':'dejavusans',
    'font.size':8.,'xtick.labelsize':7.6,'ytick.labelsize':7.6,'axes.labelsize':8.,
    'axes.linewidth':.65,'axes.edgecolor':grey,'axes.labelcolor':ink,'text.color':ink,
    'xtick.color':ink,'ytick.color':ink,'xtick.major.width':.65,'ytick.major.width':.65,
    'xtick.major.size':2.5,'ytick.major.size':2.5,'axes.spines.right':False,'axes.spines.top':False,
    'axes.axisbelow':True,'legend.frameon':False,'legend.fontsize':7.1,'legend.labelspacing':.25,
    'legend.handlelength':1.65,'legend.handletextpad':.38,'legend.columnspacing':.9,
    'axes.labelpad':2.5,'lines.linewidth':1.3,'pdf.fonttype':42,'savefig.pad_inches':.025})
def style(ax,title,yl,xl='Rest-frame day'):
    ax.grid(True,axis='y',color=gridc,lw=.58)
    ax.set_title(title,fontsize=8.55,weight='bold',loc='left',pad=5,color=ink)
    ax.set(xlabel=xl,ylabel=yl)
    ax.tick_params(which='major',pad=2.3)
def label(x):return format(x,'.3g') if x else '0'
def ticks(ax,vals):
    ax.yaxis.set_major_locator(FixedLocator(vals));ax.yaxis.set_major_formatter(FuncFormatter(lambda z,i:label(z)))
    ax.yaxis.set_minor_locator(NullLocator())
def done(fig,key):
    fig.savefig(FIG/(key+'.pdf'),bbox_inches='tight',metadata={'Title':key,'Creator':'Matplotlib'})
    plt.close(fig)
def plotopt():
    fig,axs=plt.subplots(2,2,figsize=(7.15,4.75))
    fig.subplots_adjust(left=.08,right=.99,top=.946,bottom=.09,wspace=.26,hspace=.49)
    ax=axs[0,0]
    style(ax,'(a)  Broadband decline',r'$G\,/\,G_{245}$')
    for t in (245,430,610):ax.axvline(t,c=slate,lw=.7,ls=':')
    x=np.linspace(245,830,350)
    ax.fill_between(x,(x/245)**(-.6),(x/245)**(-1/3),color=slate,alpha=.45)
    ax.text(792,.89,'Steady wind',size=7,color=grey,ha='right')
    for n in SN:
        g,W,_,_=interp(n,'G',[245.])
        norm=(W@g.f.values).item()
        ax.errorbar(g.t,g.f/norm,yerr=g.e/norm,color=pal[n],marker=mark[n],lw=1.,ms=3.5,
            mew=.45,mec='white',label=name[n],capsize=0)
    ax.set(xlim=(180,825),ylim=(.0105,2.45),yscale='log',xticks=[200,300,400,500,600,700,800])
    ticks(ax,[.02,.05,.1,.2,.5,1,2])
    ax.legend(loc='lower left',bbox_to_anchor=(.01,.004))
    ax=axs[0,1]
    style(ax,'(b)  Reddening test',r'Change in $g-i$ (mag)','')
    ax.axhline(0,color=grey,lw=.75)
    for j,n in enumerate(SN):
        z=result('screen').query('name==@n and a==245 and b==610 and RV==3.1 and law=="wind"').iloc[0]
        v=result('nearest_colours').query('name==@n').iloc[0]
        ax.errorbar(j-.155,z.dgi,yerr=z.e_gi,color=pal[n],marker=mark[n],capsize=2,ms=5.,lw=1.1)
        ax.errorbar(j,v.change,yerr=v.e,color=pal[n],mfc='white',marker=mark[n],capsize=2,ms=5.,lw=1.1)
        ax.plot(j+.155,z.pred_dgi,'D',color=ink,ms=4.)
    ax.set(xticks=[0,1],xticklabels=name.values(),xlim=(-.43,1.43),ylim=(-.85,1.53))
    ax.legend(handles=[Line2D([],[],ls='',color=grey,marker='o',ms=4,label='Days 245 to 610'),
                       Line2D([],[],ls='',color=grey,mfc='white',marker='o',ms=4,label='Nearest pairs'),
                       Line2D([],[],ls='',color=ink,marker='D',ms=3.7,label='Wind + screen')],loc='upper left')
    ax.text(1.38,-.20,'Bluer',color=grey,size=7,ha='right')
    for j,n in enumerate(SN):
        ax=axs[1,j];color=pal[n]
        style(ax,'('+('c' if j==0 else 'd')+')  '+name[n]+r'  $\mathrm{H}\alpha$ blend',
              r'$F_{\rm blend}$ ($10^{-14}$ erg s$^{-1}$ cm$^{-2}$)')
        for a,b in WINDOWS:ax.axvspan(a,b,color=pal[n],alpha=.075,lw=0)
        rp=result('rp_absolute').query('name==@n and 40<t<970')
        win=result('window_fluxes').query('name==@n')
        if j==0:
            g=result('Tartaglia_rest')
            factor=win.F14.iloc[0]/win.L41.iloc[0]
            xx=g.t;yy=g.L41*factor
        else:
            g=result('ground_hcc')
            xx=g.t;yy=g.F14
        ax.errorbar(rp.t,rp.F14,yerr=rp.se14,fmt='.',ms=3.1,c=color,alpha=.56,lw=.72,label='RP transit')
        ax.plot(xx,yy,'D',ms=3.45,mfc='white',mew=.8,mec=ink,label='Tartaglia et al.' if j==0 else 'NTT, scaled')
        if j==1:
            muse=result('MUSE_injection').iloc[0]
            ax.plot(muse.t,muse.F14,marker='*',ms=7.3,mec=ink,mfc='#EDC259',mew=.6,ls='',label='VLT/MUSE',zorder=7)
        ax.hlines(win.F14,win.start,win.end,lw=1.6,color=color)
        ax.plot(win.t,win.F14,marker=mark[n],mfc=color,mec='white',mew=.55,ms=5.3,ls='',label='RP median')
        ax.set(xlim=(158,975) if j==0 else (10,835),ylim=((-3,46) if j==0 else (-2.35,44)))
        if j==0:ax.set_xticks([200,350,500,650,800,950])
        else:
            ax.set_yscale('asinh',linear_width=1.8)
            ax.set_xticks([50,200,350,500,650,800])
            ticks(ax,[-2,0,2,5,10,20,40])
        ax.legend(loc='upper right',fontsize=6.95,borderaxespad=.25)
    done(fig,'optical')

def plotrise():
    fig,axs=plt.subplots(1,3,figsize=(7.15,2.29),gridspec_kw={'width_ratios':[1,1,1.05]})
    fig.subplots_adjust(left=.08,right=.995,top=.9,bottom=.17,wspace=.315)
    ax=axs[-1]
    style(ax,'(c)  Complete shells',r'W1 rise $/\,M(d)$',r'Onset of fading $d$ (day)')
    ax.axhline(1,color=ink,lw=.8,ls='--')
    ax.axvline(150,color=grey,ls=':',lw=.9)
    for i,n in enumerate(SN):
        w=read('clock').query('name==@n and source=="forced" and band=="W1"').iloc[0]
        z=axs[i]
        style(z,'('+('a' if i==0 else 'b')+')  '+name[n],'Normalized flux' if i==0 else '')
        z.axvspan(w.a,w.b,color=slate,lw=0,alpha=.23)
        z.axhline(1,lw=.65,color=slate)
        g,W,_,_=interp(n,'G',[w.a,w.b])
        norm=(W@g.f.values)[0]
        knots=np.sort(np.r_[g.t.values,w.a,w.b])
        knots=knots[(knots>125)&(knots<(906 if i==0 else 802))]
        z.plot(knots,np.interp(knots,g.t,g.f)/norm,c=ink,lw=1.)
        z.errorbar(g.t,g.f/norm,g.e/norm,fmt='.',c=ink,ms=3.8,lw=.95,label=r'$G$')
        z.plot([w.a,w.b],W@g.f.values/norm,'o',ms=4.7,mfc='white',mew=.9,mec=ink,zorder=8)
        for band,col,s in [('W1',blue,'s'),('W2',rust,'^')]:
            series=read('clock_chronology').query('name==@n and band==@band')
            series=series[series.phase>125]
            z.errorbar(series.phase,series.f,np.hypot(series.e,.05*SCALE*series.f),color=col,marker=s,ms=3.4,
                       lw=1.15,capsize=1.5,mew=.72,label=band)
        z.set(xlim=(127,906) if i==0 else (127,821),ylim=(.01,4.4),yscale='log',xticks=[200,400,600,800])
        ticks(z,[.02,.05,.1,.2,.5,1,2,4])
        z.legend(loc='lower left',ncol=1,fontsize=7,handlelength=1.2,frameon=True,facecolor='white',edgecolor='none')
        d=np.arange(0.,232.)
        f=(w.a-d)/(w.b-d)
        ax.fill_between(d,w.minR*f,w.maxR*f,color=pal[n],alpha=.18,lw=0)
        ax.plot(d,w.R*f,color=pal[n],lw=1.3,label=name[n])
        ax.plot(150,w.R/w.M150,marker=mark[n],color=pal[n],ms=4.5,mec='white',mew=.5)
    ax.set(xlim=(0,230),ylim=(.24,1.72),xticks=[0,50,100,150,200])
    ticks(ax,[.4,.7,1,1.3,1.6])
    ax.legend(loc='lower left')
    done(fig,'echo')


def plotdust():
    fig,axs=plt.subplots(2,2,figsize=(7.15,4.69))
    fig.subplots_adjust(left=.083,right=.99,top=.946,bottom=.099,wspace=.28,hspace=.5)
    ax=axs[0,0]
    style(ax,'(a)  Size scales in SN 2015da',r'Radius ($10^{16}$ cm)')
    t=np.linspace(126,1290,280)
    ax.axhspan(rsub(53.2,1800.)/R0,rsub(53.2,1500.)/R0,color=slate,alpha=.27,lw=0)
    ax.text(703,5.41,'Peak sublimation, grey',ha='center',va='center',fontsize=7.15,color=grey)
    ax.plot(t,shock(t)/R0,color=blue,ls='--',label='Shock scale')
    ax.plot(t,radius(t,2300.)/R0,color=rust,ls='-.',label='Inner ejecta')
    for i,d in enumerate([53.2,34.8]):
        tab=result('radii').query('name==@DA and D==@d and extra_W2==0')
        ax.plot(tab.t,tab.R16,color=teal,marker='o',ms=3.9,lw=1.2 if not i else .85,ls='-' if not i else ':',
              mfc='white' if i else teal,label=r'$R_{\rm BB}$, '+str(d)+' Mpc')
    ax.set(xlim=(90,1310),ylim=(0,6.98),xticks=[200,400,600,800,1000,1200])
    ax.text(655,3.63,r'$R_{\rm BB}$, 53.2 Mpc',color=teal,ha='center',fontsize=7)
    ax.text(1110,.36,r'$R_{\rm BB}$, 34.8 Mpc',color=teal,ha='center',fontsize=6.85)
    ax.legend(handles=ax.get_legend_handles_labels()[0][:2],loc='center left',bbox_to_anchor=(-.02,.535),fontsize=6.8)
    ax=axs[0,1]
    style(ax,'(b)  Echo color at day 518',r'W1 ceiling (mJy)',r'Grain radius ($\mu$m)')
    x=result('echo_colour').query('D==53.2 and d==150 and peak_multiple==1 and star==10000')
    ax.axhline(2.53697845,color=ink,lw=1,ls='--')
    ax.text(.012,2.64,'Observed W1',ha='left',color=ink,size=7.1)
    v=x.query('mat=="grey" and cap==1800').max_echo_W1.item()
    ax.axhline(v,color=grey,lw=1.1)
    ax.text(.012,v-.15,'Grey',ha='left',va='top',color=grey,size=7.15)
    for mat,T,col,m,lab in [('Gra',1800.,purple,'s','Graphite'),('Sil',1500.,teal,'^','Silicate')]:
        z=x[(x.mat==mat)&(x.cap==T)]
        ax.plot(z['size'],z.max_echo_W1,marker=m,c=col,ms=4.,label=lab)
    ax.set(xscale='log',xlim=(.007,1.44),ylim=(1.08,5.15))
    ax.set_xticks([.01,.1,1.],['0.01','0.1','1'])
    ax.xaxis.set_minor_locator(NullLocator())
    ax.legend(loc='lower right',ncol=2,fontsize=6.9)
    ax=axs[1,0]
    style(ax,'(c)  Compact emission at day 518','W2 capacity / observed W2',r'Luminosity distance (Mpc)')
    D=np.linspace(28,69,240)
    (a,ya,_),(b,yb,_)=pub(DA)[1:3]
    disk=(radius(b,2300.)/R0*D0/D)**2
    tt,u,_=grid(DA)
    for cap,col in [(1800.,teal),(1500.,rust)]:
        lum=unit(DA,cap)
        top=lum[1]*disk/yb[1]
        greymax=np.interp(np.minimum(lum[0],yb[0]/disk),u[0],u[1])*disk/yb[1]
        ax.plot(D,top,lw=1.0,color=col,ls=':')
        ax.plot(D,greymax,lw=1.45,color=col,label=f'{int(cap)} K')
        for dm in [34.8,53.2]:
            ax.plot(dm,np.interp(dm,D,greymax),'o',color=col,ms=4.4,mew=.6,mec='white',zorder=5)
    ax.axhline(1.,color=ink,lw=.9,ls='--')
    for d in [34.8,53.2]:
        ax.axvline(d,color=grey,lw=.75,ls=':')
        ax.text(d+.45,1.24,str(d),size=7,color=grey)
    ax.set(xlim=(28,69),ylim=(0,1.42),xticks=[30,40,50,60])
    ticks(ax,[0,.25,.5,.75,1,1.25])
    ax.legend(loc='upper right',bbox_to_anchor=(1.03,1.035),frameon=True,facecolor='white',edgecolor='none',framealpha=1.)
    ax=axs[1,1]
    style(ax,'(d)  Echo plus compact grey dust','Compact W1 fraction',r'Temperature ceiling (K)')
    T=np.arange(1200.,2050.,2.)
    r=1800.*np.sqrt(rsub(53.2,1800.)/(c*100*DAY*(a-150.)/2.))
    rat=locus('grey',.1)
    k=rat(r);h=rat(T)
    low=np.maximum(0.,(yb[0]-k*yb[1])/(1.-k/h)-ya[0])/yb[0]
    def upper(v):return np.interp(T,tt,u[0])*(radius(b,v)/R0)**2/yb[0]
    ax.fill_between(T,upper(2100),upper(2500),lw=0,color=slate,alpha=.37)
    ax.fill_between(T,low,upper(2300),where=upper(2300)>low,color=teal,alpha=.22,lw=0)
    ax.plot(T,upper(2300),lw=1.35,color=blue,label='Area limit')
    ax.plot(T,low,color=rust,lw=1.35,label='Color requirement')
    ax.set(xlim=(1200,2020),ylim=(0,.96),xticks=[1200,1400,1600,1800,2000])
    ax.vlines(1800,np.interp(1800,T,low),np.interp(1800,T,upper(2300)),lw=1.4,color=teal)
    for m in [low,upper(2300)]:ax.plot(1800,np.interp(1800,T,m),'o',ms=3.5,mec='white',mew=.5,c=teal)
    ax.text(1822,.451,'Overlap',size=7.1,color=teal,va='center')
    ax.legend(loc='lower right',fontsize=6.95)
    done(fig,'dust')

if __name__=='__main__':
    plotopt();plotrise();plotdust()
