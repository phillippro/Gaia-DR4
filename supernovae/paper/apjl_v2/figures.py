"""Vector figures for the ASASSN-15lh Letter. All times are observer-frame."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FixedLocator, FixedFormatter, NullFormatter, MultipleLocator

ROOT = Path(__file__).resolve().parent
OUT = ROOT/'figures'
OUT.mkdir(exist_ok=True)
ink, blue, red, green, grey = '#1b283a','#126197','#b34928','#007a70','#687481'
mpl.rcParams.update({'font.family':'STIXGeneral','mathtext.fontset':'stix',
    'font.size':9.4,'axes.labelsize':10.0,'xtick.labelsize':8.8,'ytick.labelsize':8.8,
    'axes.edgecolor':ink,'axes.labelcolor':ink,'text.color':ink,
    'ytick.color':ink,'xtick.color':ink,'axes.linewidth':.65,'axes.axisbelow':True,
    'legend.fontsize':8.4,'legend.frameon':False,'legend.handlelength':2.1,
    'legend.labelspacing':.35,'legend.borderaxespad':.5,'axes.labelpad':3,
    'xtick.direction':'in','ytick.direction':'in','xtick.top':True,'ytick.right':True,
    'xtick.major.width':.65,'ytick.major.width':.65,
    'pdf.fonttype':42,'ps.fonttype':42,'lines.linewidth':1.4})
def read(name):
    return pd.read_csv(ROOT/'data'/(name+'.csv'))
def finish(fig,label):
    fig.savefig(OUT/(label+'.pdf'),bbox_inches='tight',pad_inches=.035,
                metadata={'Creator':'Matplotlib','CreationDate':None})
    plt.close(fig)
def tag(ax,txt):
    ax.text(.037,.945,txt,va='top',ha='left',fontweight='bold',transform=ax.transAxes)
def axis(ax,loc,labels):
    ax.xaxis.set_major_locator(FixedLocator(loc))
    ax.xaxis.set_major_formatter(FixedFormatter(labels))
    ax.xaxis.set_minor_formatter(NullFormatter())

def spectrum():
    fig = plt.figure(figsize=(7.05,2.65))
    grid = fig.add_gridspec(2,2,width_ratios=[1,1.13],wspace=.245,hspace=.095,
                            left=.08,bottom=.16,right=.985,top=.99)
    samples = read('xp_pixels').query("epoch=='early'")
    for i,(b,name,col,ylim) in enumerate([('bp','(a)  BP',blue,(-18,38)),('rp','(b)  RP',red,(-44,45))]):
        ax = fig.add_subplot(grid[i,0])
        data = samples[samples.band==b]
        ax.axhline(0,color='#b3bec6',lw=.65)
        ax.errorbar(data['sample'],data.difference,data.err_total,
                    fmt='o',color=col,markersize=2.15,elinewidth=.55,zorder=2)
        ax.plot(data['sample'],data.model,color=ink,zorder=3,lw=1.35)
        ax.set(xlim=(-1.5,60),ylim=ylim)
        if not i:
            ax.tick_params(labelbottom=False)
        else:
            ax.set_xlabel('Detector sample')
        ax.yaxis.set_major_locator(MultipleLocator(20))
        tag(ax,name)
    fig.text(.011,.58,r'Excess rate (e$^-$ s$^{-1}$ per sample)',rotation=90,
             ha='center',va='center',fontsize=10)
    ax = fig.add_subplot(grid[:,1])
    f = read('xp_bins').query("epoch=='early'")
    p = read('xp_continuum').query("epoch=='early'")
    ax.axhline(0,color='#b3bec6',lw=.65)
    ax.errorbar((f.lo_nm+f.hi_nm)/2, f.F_lambda_W_m2_nm*1e18,
                yerr=f.sigma_W_m2_nm*1e18,xerr=(f.hi_nm-f.lo_nm)/2,
                fmt='o',markersize=4.3,mec=blue,mfc='white',color=blue,
                mew=1.1,capsize=1.7,lw=1.1,label='Six intervals',zorder=4)
    ax.plot(p.wavelength_nm,p.model_Flambda_W_m2_nm*1e18,color=ink,label='Planck fit')
    ax.set(xlim=(267,1230),ylim=(-.24,4.85),xlabel='Observer-frame wavelength (nm)',
           ylabel=r'$F_\lambda$ ($10^{-18}$ W m$^{-2}$ nm$^{-1}$)')
    ax.set_xticks([300,500,700,900,1100])
    ax.legend(loc='upper right',bbox_to_anchor=(1,.845))
    ax.text(.949,.946,'(c)  Epoch spectrum',ha='right',va='top',fontweight='bold',transform=ax.transAxes)
    finish(fig,'spectrum')

def temperature():
    fig,ax = plt.subplots(figsize=(3.36,2.28))
    fig.subplots_adjust(left=.13,bottom=.20,right=.995,top=.982)
    p = read('xp_profile')
    ax.axvspan(10**4.20/1e3,10**4.35/1e3,color='#eaded0',lw=0,label='Dong et al., post-peak')
    ax.axvline(10**4.28/1e3,color='#997558',lw=.8)
    for value,t in [(1,'1'),(3.84146,'3.84')]:
        ax.axhline(value,color='#8f9eaa',ls=':',lw=.8)
        ax.text(875,value+.18,t,ha='right',color=grey,fontsize=8)
    for name,lbl,c,ls in [('early','May 2',blue,'-'),('post','Post-peak',red,'--')]:
        x = p[p.epoch==name]
        ax.plot(x['T']/1.e3,x.delta,color=c,ls=ls,label=lbl)
    ax.set(xscale='log',ylim=(-.35,10.7),xlim=(12,1000),
           xlabel=r'Rest-frame color temperature ($10^3$ K)',ylabel=r'$\Delta\chi^2$')
    axis(ax,[15,30,60,150,400,1000],['15','30','60','150','400','1000'])
    ax.legend(loc='upper right',fontsize=8.1)
    finish(fig,'temperature')

def rise():
    obs = read('early_data')
    models = read('early_fits').set_index('case')
    curves = read('onset_profile')
    early = obs.mjd.iloc[1]
    fig,(a,b) = plt.subplots(1,2,figsize=(7.08,2.74),gridspec_kw={'width_ratios':[1.14,1]})
    fig.subplots_adjust(left=.079,bottom=.18,right=.99,top=.994,wspace=.235)
    a.axvspan(46,54,facecolor='#e4e9ea',zorder=0)
    a.axhline(0,color='#bfc7ca',lw=.58)
    t = np.linspace(57100,57210,2500)
    base = models.loc['joint']
    for band,col,marker,name in [('V',ink,'o','ASAS-SN $V$'),('G',red,'D','Gaia $G$')]:
        sel=obs[(obs.band==band)&~obs.limit]
        scale = base[band+'_amp']
        a.errorbar(sel.mjd-57100,sel.flux/scale,yerr=sel.error/scale,fmt=marker,color=col,
                   markersize=4 if band=='G' else 3.1,capsize=1.6,lw=.82,label=name,zorder=5)
    lim = obs[obs.limit]
    a.errorbar(lim.mjd-57100,lim.flux/base.V_amp,yerr=.082,uplims=True,fmt='none',
               color=grey,capsize=2.0,lw=.8)
    for case,c,line,name in [('joint',blue,'-','Power law'),('curved',green,'--','Rounded rise'),
                             ('alpha2','#88507c','-.','Pure quadratic')]:
        p=models.loc[case]
        x=np.clip((t-p.t0)/(p.peak-p.t0),0,1)
        y=x**p.alpha*10**(-.004*p.decline*np.maximum(0,t-p.peak))
        if case=='curved':
            y*=np.exp(p.alpha*(1-x))
        a.plot(t-57100,y,color=c,ls=line,lw=1.4,label=name)
    a.set(xlim=(4,108),ylim=(-.08,1.46),xlabel='MJD − 57100 (days)',ylabel='Flux / fitted peak flux')
    a.legend(loc='upper left',bbox_to_anchor=(0,.884),fontsize=8.0,labelspacing=.23)
    tag(a,'(a)  Light curves')
    comp=read('model_comparison')
    bound=comp.loc[comp.case=='speed_36000','age_min'].iloc[0]
    b.axvspan(.04,bound,color='#f5ece0',zorder=0)
    b.axvline(bound,color='#a06b32',lw=.85,ls=':')
    for case,c,ls in [('joint',blue,'-'),('curved',green,'--'),('alpha2','#88507c','-.')]:
        part=curves[(curves.case==case)&(curves.t0<early)].sort_values('t0')
        p=models.loc[case]
        offset=p.deviance-base.deviance
        b.plot(early-part.t0,part.delta+offset,color=c,ls=ls,lw=1.5)
        b.plot(early-p.t0,offset,'o',mec=c,mfc='white',ms=4.1,mew=1.05,zorder=4)
    b.set(xlim=(.04,51),ylim=(-.95,24.8),xscale='log',ylabel=r'$D-D_{\rm min}$',
          xlabel=r'Observer-frame age on May 2 (days)')
    axis(b,[.05,.1,.2,.5,1,2,5,10,20,40],['0.05','0.1','0.2','0.5','1','2','5','10','20','40'])
    tag(b,'(b)  Onset profiles')
    b.text(.21,18.6,'Compact launch',color='#805020',fontsize=8.4)
    b.text(.21,16.8,'requires ≥ 3.27 d',color='#805020',fontsize=8.4)
    finish(fig,'rise')

if __name__=='__main__':
    spectrum()
    temperature()
    rise()
