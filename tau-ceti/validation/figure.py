"""Render the observational diagnostics and a separate simulation panel."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
import numpy as np
import pandas as pd

INK, MUTED, GRID = '#142C43', '#46647A', '#DDE6EA'
TEAL, RED, GOLD = '#087F78', '#B44532', '#DB9843'


def draw(out):
    def read(name):
        return pd.read_csv(out/(name+'.tsv'), sep='\t')
    plt.rcParams.update({'text.color':INK, 'axes.labelcolor':MUTED, 'axes.edgecolor':GRID,
                         'xtick.color':MUTED, 'ytick.color':MUTED, 'font.size':10,
                         'axes.spines.top':False, 'axes.spines.right':False,
                         'axes.spines.left':False, 'axes.titlepad':15, 'axes.titleweight':'bold'})
    fig, axs = plt.subplots(2,2,figsize=(13.8,9.2))
    fig.subplots_adjust(left=.075, right=.975, bottom=.13, top=.825, hspace=.60, wspace=.39)
    fig.text(.075,.95,'τ Ceti    /    Gaia DR4 astrometry', fontsize=21, weight='bold')
    fig.text(.075,.91,'The fitted orbit depends on CCD averaging. At 385.2 days, the orbit and parallax terms are strongly correlated.',
             fontsize=12, color=MUTED)
    for ax in axs.flat:
        ax.set_axisbelow(True)
        ax.grid(axis='y', color=GRID, lw=.8)
        ax.tick_params(length=0,pad=6)
    ax = axs[0,0]
    ax.set_title('A   385.2-day fit after omitting one time group', loc='left')
    d = read('omit_group').query('period_d == 385.2')
    full = read('fixed').query('timing=="barycentric" & period_d == 385.2 & offset == False')
    methods = [('median','Median',TEAL), ('weighted','Inverse variance',RED)]
    for method, name, col in methods:
        v = d[d.method==method]
        a = full[full.method==method].amp_uas.iloc[0]
        ax.plot(v.omit_group.values,v.amp_uas.values,'o-',ms=4,lw=1.1,color=col,label=f'{name}   {a:.0f} μas')
        ax.axhline(a,color=col,ls='--',lw=.9)
    ax.set(ylim=(100,715), xlim=(.5,30.5), xticks=[1,5,10,15,20,25,30],
           xlabel='Omitted group   ·   dashed lines give full-sample fits',ylabel='Photocentre semimajor axis (μas)')
    ax.legend(loc='upper left',frameon=False,ncol=2,fontsize=9)
    ax = axs[0,1]
    ax.set_title('B   Change in held-out RMS error',loc='left')
    ax.grid(False)
    ax.grid(axis='x',color=GRID)
    ax.axvline(0,color=MUTED,lw=1)
    cv = read('cv').query('method == "median"').set_index('model')
    labels = ['385.2 d orbit', 'AL offset', 'Core asymmetry', '19 stars, 20 s', 'G magnitude']
    values = cv.loc[['base_385.20d','offset','core_asym','expanded_20s','G'],['delta_uas','low','high']].values
    t = read('controls').iloc[0]
    values = np.vstack([[t.cv_matched-t.cv_base,t.matched_lo,t.matched_hi],values])
    for j,(v,l,h) in enumerate(values):
        col = TEAL if v < 0 else RED
        ax.plot([l,h],[j,j],lw=2,c=col)
        ax.scatter(v,j,s=50,c=col,edgecolor='white',zorder=4)
        ax.text(69,j,f'{v:+.1f}',va='center',ha='right',weight='bold',fontsize=9)
    ax.set(yticks=range(len(values)),yticklabels=['5 bright stars']+labels,ylim=(5.6,-.6),xlim=(-108,72),
           xticks=[-100,-75,-50,-25,0,25,50],xlabel='ΔRMS (μas)   ·   negative values favour the added term')
    ax = axs[1,0]
    ax.set_title('C   Blind search over 100–1,000 days',loc='left')
    spect, peak = read('spectrum'), read('search')
    for method, name, col in methods:
        v = spect[(spect.method==method)&~spect.offset]
        c = peak[(peak.method==method)&~peak.offset].iloc[0]
        ax.plot(v.period_d.values,v.power.values/c.threshold99,color=col,lw=1.2)
        ax.scatter(c.peak_d,c.peak_power/c.threshold99,c=col,s=25,zorder=5)
        ax.text(c.peak_d*1.035,c.peak_power/c.threshold99+.045,f'{c.peak_d:g} d',color=col,weight='bold')
    ax.axhline(1,color=INK,ls='--',lw=1)
    ax.set_xscale('log')
    ax.set(xlim=(100,1000),ylim=(0,1.23),ylabel='Power / 1% threshold',
           xlabel='Trial period (days)   ·   no fitted AL offset')
    ax.set_xticks([100,160,250,385.2,642,1000],['100','160','250','385.2','642','1,000'])
    ax.minorticks_off()
    ax = axs[1,1]
    ax.set_title('D   Simulated recovery of a 385.2-day orbit', loc='left')
    v = read('recovery').query('method == "median" & offset == False & injected_d == 385.2')
    v = v.sort_values('injected_uas')
    pos = np.arange(len(v))
    base = np.zeros(len(v))
    for n, name, col in [(v.recovered,'Within 2%',TEAL),(v.annual_alias,'Near 1 year',GOLD),
                         (v.above-v.recovered-v.annual_alias,'Other period','#8DA8BF')]:
        ax.bar(pos,(n/v.n).values,width=.55,bottom=base,label=name,color=col)
        base += (n/v.n).values
    ax.set(xticks=pos,xticklabels=v.injected_uas.values,ylim=(0,1),yticks=np.arange(0,1.01,.2),
           xlabel='Injected semimajor axis (μas)   ·   512 trials per amplitude',ylabel='Fraction above the 1% threshold')
    ax.yaxis.set_major_formatter(PercentFormatter(1))
    ax.legend(loc='upper left',ncol=3,frameon=False,fontsize=9,columnspacing=1)
    fig.text(.075,.045,'A–C   Observed Gaia transits. B uses the median reduction and paired 95% group bootstrap intervals. D uses visit medians and simulated noise.',
             color=MUTED,fontsize=9.8)
    fig.savefig(out/'diagnostics.png',dpi=175)
    plt.close(fig)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=Path(__file__).resolve().parent/'results')
    draw(parser.parse_args().out)
