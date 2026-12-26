"""Draw figures solely from the serialized analysis results."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from pathlib import Path

OUT=Path(__file__).resolve().parents[1]/'output'
blue,orange,purple,ink,grey='#006BA4','#C34B18','#644897','#192C3C','#677686'
mpl.rcParams.update({'font.size':10,'axes.labelsize':10,'axes.titlesize':11,'text.color':ink,
   'axes.edgecolor':'#98A6B2','axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
   'axes.spines.top':False,'axes.spines.right':False,'legend.frameon':False,'legend.fontsize':8.6,
   'pdf.fonttype':42,'xtick.labelsize':9,'ytick.labelsize':9,'axes.titleweight':'bold',
   'axes.titlepad':10,'mathtext.fontset':'dejavusans'})


def table(name):
    return pd.read_csv(OUT/(name+'.csv'))


def layout():
    fig,axs=plt.subplots(2,2,figsize=(10.4,7.05))
    fig.subplots_adjust(left=.084,right=.977,top=.935,bottom=.094,hspace=.48,wspace=.255)
    for a in axs.ravel():
        a.grid(axis='y',color='#DFE5EA',lw=.6)
        a.set_axisbelow(True)
    return fig,axs.ravel()


def save(fig,name):
    for ext in ['png','pdf']:
        fig.savefig(OUT/(name+'.'+ext),dpi=220,bbox_inches='tight',pad_inches=.12)
    plt.close(fig)


def primary():
    fig,(a,b,c,d)=layout()
    f=table('early_fits').iloc[0]
    obs=table('early_data')
    for band,color,marker,amp,label in [('V',blue,'o',f.V_amp,'ASAS-SN V'),('G',orange,'D',f.G_amp,'Gaia G')]:
        q=obs[(obs.band==band)&~obs.limit]
        a.errorbar(q.mjd-57100,q.flux/amp,q.error/amp,fmt=marker,color=color,
                   capsize=1.8,ms=4,lw=1,zorder=3,label=label)
    q=obs[obs.limit]
    a.errorbar(q.mjd-57100,q.flux/f.V_amp,yerr=.082,uplims=True,fmt='_',color=blue,lw=1,label='V limits')
    t=np.linspace(57105,57206,1300)
    for name,col,ls,caption in [('joint',ink,'-','Power-law rise'),('curved',purple,'--','Turnover')]:
        row=table('early_fits').set_index('case').loc[name]
        x=np.clip((t-row.t0)/(row.peak-row.t0),0,1)
        s=x**row.alpha * (np.exp(row.alpha*(1-x)) if row.curved else 1.)
        a.plot(t-57100,s*10**(-.004*row.decline*np.maximum(0,t-row.peak)),ls,color=col,lw=1.35,label=caption)
    a.set(xlabel='MJD − 57100',ylabel='Flux / fitted peak in each band',ylim=(-.095,1.4),xlim=(5,108))
    a.set_title('a    ASASSN-15lh photometry',loc='left')
    a.legend(loc='upper left',labelspacing=.3)
    a.annotate('Gaia 57144.89',xy=(44.89,.104),xytext=(55,.18),fontsize=8,color=orange,
               arrowprops=dict(arrowstyle='-',color=orange,lw=.85))
    bins=table('xp_bins').query("epoch=='early'")
    q=table('xp_continuum').query("epoch=='early'")
    b.plot(q.wavelength_nm.to_numpy(),q.model_Flambda_W_m2_nm.to_numpy()*1e18,color=ink,lw=1.65,label='Reddened model')
    b.errorbar((bins.lo_nm+bins.hi_nm)/2,bins.F_lambda_W_m2_nm*1e18,xerr=(bins.hi_nm-bins.lo_nm)/2,
               yerr=bins.sigma_W_m2_nm*1e18,color=blue,fmt='o',ms=4,lw=1.2,label='XP bin fits')
    b.set_title('b    Early difference spectrum',loc='left')
    b.set(xlim=(285,1215),ylim=(-.25,max(q.model_Flambda_W_m2_nm*1.e18)*1.05),xlabel='Observed wavelength (nm)',
          ylabel=r'$F_\lambda$  ($10^{-18}$ W m$^{-2}$ nm$^{-1}$)')
    b.legend(loc='upper right')
    b.axhline(0,color=grey,lw=.6)
    for ax,band,desc in [(c,'G','c    Gaia G'),(d,'V','d    Ground-based V')]:
        for col,name,lab,m in [(orange,'SN2017hcc','SN 2017hcc','s'),(blue,'SN2015da','SN 2015da','o')]:
            v=table('tail_data')
            v=v[(v.band==band)&(v.name==name)]
            r=table('decline')
            r=r[(r.band==band)&(r.name==name)&(r.window=='matched')&(r.host==0)].iloc[0]
            ax.errorbar(v.phase,v.mag,v.err,fmt=m,color=col,ms=3.5,lw=.75,
                        label=f'{lab}   {r.slope:.2f} ± {r.se:.2f}',alpha=.88)
            t=np.array([r['first'],r['last']])
            ax.plot(t,r.intercept+r.slope*t/100,color=col,lw=1.3)
        ax.set(xlim=(120,701),ylim=(20.6,15.4),xlabel='Days from reference epoch',ylabel=band+' (Vega mag)')
        ax.set_title(desc+' decline',loc='left')
        ax.legend(loc='lower left',title='Slope (mag per 100 d)',title_fontsize=8.5)
    save(fig,'paper1_results')


def diagnostics():
    fig,(a,b,c,d)=layout()
    v=table('onset_profile')
    for case,col,lab in [('omit_early_G',grey,'Omit early G'),('curved',purple,'Turnover'),('joint',orange,'Power law')]:
        u=v[v.case==case]
        a.plot(u.t0.to_numpy()-57100,u.delta.to_numpy(),label=lab,color=col,lw=1.6)
    a.set(xlim=(-5,52),ylim=(-.2,10),xlabel=r'First-light parameter $t_0$ (MJD − 57100)',ylabel='Change in deviance')
    a.set_title('a    Dependence on the rise model',loc='left')
    a.legend(loc='upper left')
    v=table('xp_profile')
    for case,col,lab in [('early',blue,'MJD 57144.89'),('post',orange,'MJD 57203.63')]:
        u=v[v.epoch==case]
        b.semilogx(u['T'].to_numpy(),u.delta.to_numpy(),label=lab,color=col,lw=1.7)
    b.set(xlim=(1.e4,1.e6),ylim=(-.2,10),xlabel=r'Rest-frame $T_{\rm BB}$ (K)',ylabel=r'$\Delta\chi^2$')
    b.set_title('b    Temperature profiles',loc='left')
    b.legend(loc='upper right')
    for ax in [a,b]:
        for l in [1,3.84146]:
            ax.axhline(l,ls=':',color=grey,lw=.9)
    v=table('host_validation')
    for j,cut in enumerate([.02,.06,.15]):
        u=v[v.cut==cut]
        c.scatter(j+np.linspace(-.11,.11,len(u)-1),u[~u.early].gain,color=blue,s=20,alpha=.72,
                  label='Held-out host' if j==0 else None)
        c.scatter(j,u[u.early].gain.iloc[0],marker='*',color=orange,s=108,label='Early G transit' if j==0 else None)
    c.set(xticks=[0,1,2],xticklabels=['0.02','0.06','0.15'],xlim=(-.5,2.5),
          ylabel=r'$\chi^2_{\rm null}-\chi^2_{\rm fit}$',xlabel='Relative singular-value cutoff')
    c.set_title('c    Host subtraction checks',loc='left')
    c.legend(loc='upper left')
    col=table('colour')
    for start,end,lab,mark in [(0,110,'0–110 d','o'),(450,680,'450–680 d','s')]:
        for i,(color,name) in enumerate([(orange,'SN2017hcc'),(blue,'SN2015da')]):
            q=col[(col.name==name)&(col.start==start)]
            d.errorbar(q.fraction+(.022 if i else -.022),q['median'],
                       yerr=[q['median']-q.q25,q.q75-q['median']],color=color,fmt=mark,ms=4,
                       ls='-' if start else '--',capsize=2,lw=1.2,label=name[2:]+'  '+lab)
    d.set_title('d    Sensitivity of BP − RP',loc='left')
    d.set(ylabel='Median colour and quartiles (mag)',ylim=(0.,2.18),xlim=(-.1,1.13),
          xticks=[0,.5,1],xlabel='Fraction of late median subtracted')
    d.legend(loc='upper center',ncol=2,fontsize=7.7,columnspacing=1.1)
    save(fig,'paper1_checks')


if __name__=='__main__':
    primary()
    diagnostics()
