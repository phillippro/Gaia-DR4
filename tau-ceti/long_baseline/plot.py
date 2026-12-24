"""Draw the sky-motion diagnostic and, separately, the local RV sensitivity check."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.patches import Ellipse
from catalog import WORK,OUT
from field_fit import matrix

INK,NOTE,GRID='#132d40','#466176','#dce5eb'
TEAL,BLUE,RED,GOLD='#08776d','#355eaa','#b34431','#996204'
plt.rcParams.update({'font.size':10.5,'text.color':INK,'axes.labelcolor':NOTE,'xtick.color':NOTE,
                     'ytick.color':NOTE,'axes.spines.right':False,'axes.spines.top':False,
                     'axes.spines.left':False,'axes.edgecolor':GRID,'axes.titleweight':'bold',
                     'axes.titlepad':15,'axes.titlecolor':INK,'legend.frameon':False})

def read(p,name):
    return pd.read_csv(p/(name+'.tsv'),sep='\t',dtype={'source_id':str})

def style(ax,axis='y'):
    ax.tick_params(length=0,pad=6)
    ax.set_axisbelow(True)
    ax.grid(axis=axis,color=GRID,lw=.7)

def ellipse(ax,xy,cov,color):
    v,w=np.linalg.eigh(cov)
    e=2*np.sqrt(5.991*v)
    angle=np.rad2deg(np.arctan2(w[1,1],w[0,1]))
    for fill in [True,False]:
        ax.add_patch(Ellipse(xy,e[1],e[0],angle=angle,facecolor=color if fill else 'none',
                             edgecolor='none' if fill else color,lw=1.45,alpha=.1 if fill else 1))
    ax.plot(*xy,'o',color=color,ms=6)

def base(out=OUT):
    d=read(out,'residual_cov').query('release=="DR4" and scenario=="Hip2"')
    r,c=matrix(d)
    r,c=r[0],c[0]
    field=read(out,'frame_acceleration').query('case=="preferred"')
    a,b=matrix(field)
    a,b=a[0],b[0]
    fig,axes=plt.subplots(2,2,figsize=(14.7,10.2))
    fig.subplots_adjust(left=.113,right=.958,bottom=.123,top=.80,wspace=.38,hspace=.62)
    fig.text(.055,.939,'τ Ceti    /    The 26.25-year Hipparcos–Gaia baseline',fontsize=21,weight='bold')
    fig.text(.055,.893,'The largest discrepancy is in the Hipparcos proper motion. Comparable bright stars often show larger residuals.',fontsize=12.5,color=NOTE)
    for ax in axes.flat: style(ax)
    ax=axes[0,0]
    ax.set_title('A   Do the two motions imply steady acceleration?',loc='left')
    ax.axhline(0,color=NOTE,lw=.8)
    ax.axvline(0,color=NOTE,lw=.8)
    ellipse(ax,-r[:2],c[:2,:2],RED)
    ellipse(ax,r[2:],c[2:,2:],TEAL)
    ax.text(-.436,.445,'Hipparcos-2, sign reversed',color=RED,weight='bold',ha='center',fontsize=10)
    ax.text(.225,.155,'Gaia DR4',color=TEAL,weight='bold',ha='center',fontsize=10)
    ax.text(-.97,-.15,'Steady acceleration predicts equal vectors here.',fontsize=10,color=NOTE)
    ax.set(xlim=(-1.,.36),ylim=(-.21,.76),xlabel='East (mas/yr)',ylabel='North (mas/yr)')
    ax=axes[0,1]
    ax.set_title('B   How unusual is the DR4 residual?',loc='left')
    f=read(out,'frame_residuals').query('subset=="matched"')
    w=np.sort(np.hypot(f.Gaia_east.values,f.Gaia_north.values))
    val=np.linalg.norm(a[2:])
    ax.step(w,np.arange(1,len(w)+1)/len(w)*100,where='post',color=TEAL,lw=2)
    ax.axvline(val,lw=1.5,color=RED,ls='--')
    ax.text(val*.82,88,f'τ Ceti   {val:.3f} mas/yr',ha='right',weight='bold',color=RED,fontsize=10)
    ax.text(.93,.14,f'{sum(w>=val)} of {len(w)} comparison stars\nhave a residual at least this large.',
            ha='right',transform=ax.transAxes,color=NOTE,fontsize=10)
    ax.set_xscale('log')
    ax.set(xlim=(min(.005,.85*w[0]),max(2,1.1*w[-1])),ylim=(0,105),xlabel='Residual amplitude after field correction (mas/yr)',
           ylabel='Cumulative share (%)')
    ticks=[t for t in [.003,.01,.03,.1,.3,1.,3.,10.,30.] if ax.get_xlim()[0]<t<ax.get_xlim()[1]]
    ax.set_xticks(ticks,[('%g'%z) for z in ticks])
    ax.minorticks_off()
    ax=axes[1,0]
    ax.set_title('C   DR4 motion under different assumptions',loc='left')
    ax.grid(False)
    ax.grid(axis='x',color=GRID,lw=.7)
    ax.axvline(0,color=INK,lw=1.)
    cat=read(out,'endpoints').query('release=="DR4" and endpoint=="Gaia"').set_index('scenario')
    for k,col,title,shift in [(0,TEAL,'East',-.13),(1,BLUE,'North',.13)]:
        s=cat.loc[['Hip1','Hip2','legacy_floor']]
        v=np.r_[s[['east','north'][k]].values,a[2+k]]
        err=np.r_[s[['sigma_e','sigma_n'][k]].values,np.sqrt(b[2+k,2+k])]
        ax.errorbar(v,np.arange(4)+shift,xerr=err,fmt='o',ms=6,color=col,capsize=3,lw=1.5,label=title)
    ax.set_yticks(range(4),['Hipparcos-1','Hipparcos-2','Earlier frame','Field fit'])
    ax.set(ylim=(4.05,-.47),xlim=(-.29,.26),xlabel='DR4 minus long-baseline motion (mas/yr)')
    ax.legend(loc='lower center',ncol=2,fontsize=9.5)
    ax=axes[1,1]
    ax.set_title('D   A simulated one-Jupiter-mass companion',loc='left')
    d=read(out,'orbit_response').query('case=="Hip2"')
    ax.fill_between(d.years.values,d.gaia_p10.values,d.gaia_p90.values,color=TEAL,alpha=.14,label='10th–90th percentiles')
    ax.plot(d.years.values,d.gaia_median.values,lw=2,color=TEAL,label='Median')
    ax.axhline(val,color=RED,ls='--',lw=1.5)
    ax.text(5.3,val+.028,'Measured after field correction',color=RED,fontsize=9.5)
    ax.set_xscale('log')
    ax.set_xticks([5,10,20,30,50,80,120],['5','10','20','30','50','80','120'])
    ax.minorticks_off()
    ax.set(xlim=(5,120),ylim=(0,1.19*d.gaia_p90.max()),xlabel='Circular period (years)',ylabel='DR4 residual (mas/yr)')
    ax.legend(loc='upper right',fontsize=9.5)
    fig.text(.055,.052,'A shows formal 95% ellipses after perspective correction. C shows one standard error. D uses the actual scan times and random orientations.',color=NOTE,fontsize=10.5)
    fig.savefig(out/'baseline.png',dpi=175)
    plt.close(fig)

def joint(folder):
    d=read(folder,'joint_spectra')
    j=read(folder,'joint')
    a=d[d['case']=='field']
    v=j[j['case']=='field'].iloc[0]
    f=read(folder,'spectrum').query('variant=="primary" and model=="OU_activity" and with20==True')
    fig,axes=plt.subplots(1,2,figsize=(14.7,6.1))
    fig.subplots_adjust(left=.075,right=.965,bottom=.20,top=.72,wspace=.26)
    fig.text(.053,.9,'τ Ceti    /    Can one circular orbit explain both data sets?',weight='bold',fontsize=20)
    fig.text(.053,.831,'Hipparcos-2 and Gaia DR4 proper motions with 2,642 instrument-night velocities from 1987–2025',fontsize=12,color=NOTE)
    for ax in axes:
        style(ax)
        ax.set(xscale='log',xlim=(5,120),xlabel='Trial period (years)')
        ax.set_xticks([5,10,16,25,40,70,120],['5','10','16','25','40','70','120'])
        ax.minorticks_off()
    ax=axes[0]
    ax.set_title('A   Radial velocity alone',loc='left')
    for key,txt,col in [('none','No trend',BLUE),('separate','Separate trends',GOLD),('common','Common trend',TEAL)]:
        s=f[f.trend==key]
        ax.plot(s.years.values,s.gain.values,label=txt,c=col,lw=1.8 if key=='common' else 1.2)
    limit=np.percentile(np.load(folder/'maxima_common.npy'),99)
    ax.axhline(limit,ls='--',lw=1,color=NOTE)
    ax.text(5.3,limit+.42,'1% threshold with common trend',fontsize=9.5,color=NOTE)
    ax.set(ylabel='Improvement in χ²',ylim=(0,limit+4.5))
    ax.legend(loc='upper center',ncol=3,fontsize=9,handlelength=1.4,columnspacing=1.3)
    ax=axes[1]
    ax.set_title('B   Requiring a common phase and orientation',loc='left')
    ax.plot(a.period.values,a.independent_cap.values,color=NOTE,label='Independent fits, upper bound',ls='--',lw=1.1)
    ax.plot(a.period.values,a.coherent_gain.values,color=TEAL,lw=2,label='Shared orbit')
    ax.scatter(v.best_grid_period,v.grid_gain,color=TEAL,s=30)
    ax.set(ylabel='Improvement in χ²',ylim=(0,13))
    ax.text(.96,.58,f'Peak at {v.best_grid_period:.1f} yr\nSearch-wide p = {100*v.grid_p:.1f}%',transform=ax.transAxes,color=TEAL,ha='right',weight='bold')
    ax.legend(fontsize=9.7,loc='upper left')
    fig.text(.053,.062,'The null simulations fix the fitted noise model. The shared fit uses the bright-star calibration and the common RV trend. No orbit is established.',fontsize=10.5,color=NOTE)
    fig.savefig(folder/'joint.png',dpi=175)
    plt.close(fig)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out',type=Path,default=OUT)
    p.add_argument('--rv',type=Path)
    args=p.parse_args()
    base(args.out)
    if args.rv: joint(args.rv)
