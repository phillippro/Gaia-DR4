"""Render the calibration test, the fixed target check and blind search results."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from bright_archive import OUT

INK, MUTED, GRID = '#142C43', '#46647A', '#DDE6EA'
TEAL, RED, BLUE = '#087F78', '#B44532', '#3563a2'


def draw(out=OUT):
    def read(name):
        return pd.read_csv(out/f'{name}.tsv',sep='\t',dtype={'source_id':str})
    roster = read('roster').query('status=="included"')
    a = roster[roster.split=='train']
    b = roster[roster.split=='test']
    cases = read('test_stars').query('method=="median" & calibration=="affine"')
    summary = read('scores').query('method=="median" & calibration=="affine"').iloc[0]
    target,search = read('target'),read('search')
    plt.rcParams.update({'text.color':INK, 'axes.labelcolor':MUTED, 'axes.edgecolor':GRID,
                         'xtick.color':MUTED,'ytick.color':MUTED, 'font.size':10,
                         'axes.spines.top':False, 'axes.spines.right':False,
                         'axes.spines.left':False,'axes.titleweight':'bold','axes.titlepad':15})
    fig,axes = plt.subplots(2,2,figsize=(14.2,9.5))
    fig.subplots_adjust(left=.09,right=.967,bottom=.12,top=.81,wspace=.36,hspace=.65)
    fig.text(.09,.942,'τ Ceti    /    Independent calibration with bright stars',fontsize=20,weight='bold')
    fig.text(.09,.897,f'{len(a)} training stars and {len(b)} test stars. All ten stars from the pilot were excluded from the calibration.',fontsize=12,color=MUTED)
    for ax in axes.flat:
        ax.set_axisbelow(True)
        ax.grid(axis='y',color=GRID,lw=.7)
        ax.tick_params(length=0,pad=6)
    ax = axes[0,0]
    ax.set_title('A   Along-scan offset versus brightness',loc='left')
    for d, name, color, marker in [(a,'Train',MUTED,'o'),(b,'Test',TEAL,'D')]:
        ax.scatter(d.phot_g_mean_mag,d.median_offset,c=color,s=29,marker=marker,
                   label=name,edgecolor='white',linewidth=.5,alpha=.85)
    model = read('model').query('method=="median"').set_index('term').value
    grid=np.linspace(2.81,3.81,100)
    ax.plot(grid,model['intercept']+(grid-3.31)*model['G'],color=RED,lw=2,label='At BP−RP = 1.045')
    ax.axhline(0,color=INK,lw=.7)
    ax.set(xlabel='Gaia G (mag)',ylabel='Fitted offset (μas)')
    ax.legend(loc='best',frameon=True,framealpha=.94,edgecolor='none',fontsize=9,ncol=3)
    ax = axes[0,1]
    ax.set_title('B   Prediction error on unseen stars',loc='left')
    d=cases.delta.sort_values().to_numpy()
    ax.bar(np.arange(1,len(d)+1),d,color=np.where(d<0,TEAL,RED),width=.8)
    ax.axhline(0,color=INK,lw=.8)
    ax.axhline(summary.median_delta,ls='--',color=BLUE,lw=1.5)
    ax.set(xlim=(0,len(d)+1),xlabel=f'Test stars ranked by change in RMS   ·   {int(summary.better)} of {len(b)} improved',
           ylabel='Change in RMS (μas)')
    ax.set_xticks([1,5,10,15,20,25])
    ax.text(.94,.42,f'Median {summary.median_delta:+.1f} μas',transform=ax.transAxes,ha='right',
            weight='bold',color=BLUE,bbox=dict(facecolor='white',alpha=.92,edgecolor='none',pad=3))
    ax.text(.94,.32,f'95% interval  {summary.low:+.1f} to {summary.high:+.1f} μas',
            transform=ax.transAxes,ha='right',color=MUTED)
    ax = axes[1,0]
    ax.set_title('C   Does the correction help τ Ceti?',loc='left')
    ax.grid(False)
    ax.grid(axis='x',color=GRID)
    ax.axvline(0,color=INK,lw=1)
    labels = ['Calibration','+ 385.2 d orbit','+ 128 d orbit']
    styles = [('median','Median',TEAL,-.14),('weighted','Inverse variance',RED,.14)]
    for key,name,col,shift in styles:
        v=target[target.method==key].set_index('period_d').loc[[0.,385.2,128.]]
        x=v.delta.to_numpy()
        err=np.vstack([x-v.low.to_numpy(),v.high.to_numpy()-x])
        ax.errorbar(x,np.arange(3)+shift,xerr=err,fmt='o',color=col,ms=6,lw=1.7,capsize=3,label=name)
    ax.set(yticks=range(3),yticklabels=labels,ylim=(2.85,-.48),
           xlabel='Change in RMS (μas)   ·   lower is better')
    ax.legend(frameon=False,loc='lower left',fontsize=9,ncol=2)
    ax = axes[1,1]
    ax.set_title('D   Calibrated τ Ceti period search',loc='left')
    spectrum = read('spectrum')
    for key,name,col,_ in styles:
        v=spectrum[spectrum.method==key]
        c=search[search.method==key].iloc[0]
        ax.plot(v.period_d.values,v.power.values/c.threshold99,color=col,lw=1.3)
        ax.scatter(c.peak_d,c.peak_power/c.threshold99,c=col,s=20,zorder=5)
        ax.annotate(f'{c.peak_d:.1f} d',(c.peak_d,c.peak_power/c.threshold99),
                    xytext=(0,7),textcoords='offset points',ha='center',fontsize=9,
                    color=col,weight='bold')
    ax.axhline(1,color=INK,ls='--',lw=1)
    ax.set_xscale('log')
    ax.set(xlim=(100,1000),ylim=(0,max(1.12,1.1*(search.peak_power/search.threshold99).max())),
           xlabel='Trial period (days)',ylabel='Power / 1% threshold')
    ax.set_xticks([100,128,200,300,385.2,642,1000],['100','128','200','300','385.2','642','1,000'])
    ax.minorticks_off()
    fig.text(.09,.048,'A–B use visit medians. C shows paired 95% intervals, comparing calibration with the baseline and each orbit with calibration alone.',
             color=MUTED,fontsize=10)
    fig.savefig(out/'calibration.png',dpi=175)
    plt.close(fig)


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out',type=Path,default=OUT)
    draw(parser.parse_args().out)
