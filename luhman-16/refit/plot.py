"""Publication plots from the derived tables. No access to observations needed."""
import argparse
import csv
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, NullFormatter, PercentFormatter

HERE = Path(__file__).resolve().parent
TARGET = 214.48
BENCH = .179275
DARK, GRAY, RULE = '#172F44', '#496176', '#D9E2E9'
COLORS = dict(cluster='#00766F', mixture='#B74719', visit='#647895')
LABEL = dict(cluster='Grouped residuals', mixture='Fitted mixture', visit='Visit signs')
MASS = r'Planet mass  ($M_{\rm Jup}$)'
STUDIES = [('primary', 'Gaia + HST F814W'), ('drift', 'HST frame drift'),
           ('f606', 'HST F606W'), ('clean', 'Gaia quality cut'),
           ('independent', 'Separate Gaia errors'), ('visit', 'Visit signs'),
           ('eccentric', 'Eccentric orbits  (e = 0.5)'), ('observed', 'Observed residuals'),
           ('gaia', 'Gaia only')]


def read(folder, f):
    with (folder/f).open(encoding='utf-8') as file:
        return list(csv.DictReader(file, delimiter='\t'))


def column(rows, name):
    return np.array([float(r[name]) if r[name] else np.nan for r in rows])


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans', 'font.size':10.5, 'axes.labelsize':11,
                         'text.color':DARK, 'axes.labelcolor':DARK, 'axes.edgecolor':'#9BAEBB',
                         'axes.spines.top':False, 'axes.spines.right':False, 'axes.linewidth':.8,
                         'axes.axisbelow':True, 'xtick.color':GRAY, 'ytick.color':GRAY,
                         'xtick.labelsize':10, 'ytick.labelsize':10, 'xtick.major.size':3,
                         'ytick.major.size':3, 'legend.frameon':False, 'legend.fontsize':10,
                         'savefig.facecolor':'white', 'mathtext.fontset':'dejavusans'})


def model_keys():
    return [Line2D([],[],lw=2.5,color=COLORS[m],label=LABEL[m]) for m in ('cluster','mixture')]


def fine_grid(ax):
    ax.grid(axis='y', color=RULE, linewidth=.7)
    ax.spines['left'].set_visible(False)
    ax.tick_params(axis='y', length=0, which='both')


def plot_main(folder):
    limits, rates = read(folder,'limits.tsv'), read(folder,'recovery.tsv')
    fig, axes = plt.subplots(2, 2, figsize=(12.8, 9.3), sharey='row')
    fig.subplots_adjust(left=.096, right=.966, bottom=.128, top=.805, wspace=.115, hspace=.43)
    fig.text(.038, .962, 'Luhman 16 AB', fontsize=19, weight='bold', va='top')
    fig.text(.038, .921, 'Planet mass limits from Gaia DR4 and HST F814W', fontsize=13.5, va='top')
    fig.text(.966, .952, '10–400 days    /    Circular orbits    /    Isotropic inclinations',
             color=GRAY, ha='right', va='top', fontsize=10.5)
    keys = model_keys()+[Line2D([],[],lw=1.8,color=DARK,marker='o',ms=4,label='95% blind recovery'),
                       Line2D([],[],lw=1.8,color=DARK,ls='--',label='Conditional 95% upper limit')]
    fig.legend(handles=keys,loc='upper left',bbox_to_anchor=(.032,.895),ncol=4,
               columnspacing=2.,handlelength=3.)
    for j, host in enumerate('AB'):
        top, bot = axes[:,j]
        top.set_title('Component '+host, loc='left', pad=10, fontsize=13, weight='bold')
        bot.set_title(f'{host}   /   Recovery at 214.48 days',loc='left',pad=10, fontsize=12,weight='bold')
        for ax in (top, bot):
            fine_grid(ax)
        top.set_xscale('log')
        top.set_yscale('log')
        top.set_xlim(9.4,425)
        top.set_ylim(.051,3.6)
        top.set_xticks([10,20,40,80,150,214.48,400])
        top.set_xticklabels(['10','20','40','80','150','214.48','400'])
        top.set_yticks([.06,.1,.2,.4,.7,1.,2.,3.])
        top.yaxis.set_major_formatter(FuncFormatter(lambda x, pos: f'{x:g}'))
        top.xaxis.set_minor_formatter(NullFormatter())
        top.yaxis.set_minor_formatter(NullFormatter())
        top.axvline(TARGET, color='#91A1AD', lw=1., ls=':',zorder=1)
        top.set_xlabel('Period  (days)')
        bot.set_xlim(.032,.437)
        bot.set_ylim(-.02,1.035)
        bot.set_xticks(np.arange(.05,.44,.05))
        bot.set_yticks([0,.25,.5,.75,.95])
        bot.yaxis.set_major_formatter(PercentFormatter(1.,decimals=0))
        bot.axhline(.95, lw=1., ls='--', color=GRAY, zorder=1)
        bot.axvline(BENCH,lw=1.1,ls=':',color=GRAY)
        bot.set_xlabel(MASS)
        if j==0:
            top.set_ylabel(MASS)
            bot.set_ylabel('Correct host and period')
        for law in ('cluster','mixture'):
            color = COLORS[law]
            selected = [r for r in limits if r['law']==law and r['host']==host]
            selected.sort(key=lambda r: float(r['period_d']))
            p = column(selected, 'period_d')
            for metric,ls in [('blind95','-'),('pc95','--')]:
                a, lo, hi = [column(selected,metric+s) for s in ('','_lo','_hi')]
                top.fill_between(p,lo,hi,fc=color,alpha=.15,lw=0)
                top.plot(p,a,color=color,ls=ls,lw=1.9,marker='o' if ls=='-' else None,ms=3.4)
            sel = [r for r in rates if r['host']==host and float(r['period_d'])==TARGET
                   and r['law']==law and float(r['mass_mj'])<.50]
            sel.sort(key=lambda r:float(r['mass_mj']))
            m, c, a, b = [column(sel,k) for k in ('mass_mj','recovery','low95','high95')]
            bot.fill_between(m,a,b,fc=color,alpha=.14,lw=0)
            bot.plot(m,c,color=color,lw=2.,marker='.',ms=4.2)
            idx = np.argmin(abs(m-BENCH))
            bot.scatter([m[idx]],[c[idx]],s=57,color=color,edgecolor='white',lw=1.2,zorder=5)
            above = law=='cluster'
            bot.annotate(f'{c[idx]:.1%}',xy=(BENCH,c[idx]),textcoords='offset points',
                         xytext=(-7,3) if above else (7,-3),
                         ha='right' if above else 'left',va='bottom' if above else 'top',
                         color=color,fontsize=10,weight='bold')
        bot.text(BENCH+.006,.065,'0.1793 '+r'$M_{\rm Jup}$', color=GRAY, fontsize=9.5)
    fig.text(.038,.054, 'Blind recovery requires the right component and a frequency within 1/(2T) '
             'of the injection, above the global 1% false-alarm threshold.', fontsize=10, color=GRAY)
    fig.text(.038,.029, 'Upper limits use the observed maximum with a minimum-power safeguard. '
             'Shading shows 95% Monte Carlo intervals. Lines connect sampled points.', fontsize=10, color=GRAY)
    fig.savefig(folder/'mass_limits.png',dpi=180)
    plt.close(fig)


def plot_controls(folder):
    limits = (read(folder,'limits.tsv')+read(folder,'control_limits.tsv')
              +read(folder/'gaia','limits.tsv'))
    lookup = {(r['variant'],r['host'],r['law']): r for r in limits if float(r['period_d'])==TARGET}
    fig, axes = plt.subplots(2,2,figsize=(12.5,10.55),sharex=True,sharey=True)
    fig.subplots_adjust(left=.226,right=.965,bottom=.118,top=.835,wspace=.085,hspace=.34)
    fig.text(.035,.956,'Luhman 16 AB    /    Sensitivity at 214.48 days',fontsize=18,weight='bold')
    fig.text(.035,.917,'How the mass thresholds change with the data, noise and orbital assumptions',
             fontsize=12.5)
    fig.legend(handles=model_keys()+[Line2D([],[],color=COLORS['visit'],lw=2.5,
               label='Visit signs'),Line2D([],[],ls=':',color=GRAY,lw=1.4,
               label='0.1793 '+r'$M_{\rm Jup}$'+' benchmark')],
               loc='upper left',bbox_to_anchor=(.029,.908),ncol=4,columnspacing=2.3)
    y = np.arange(len(STUDIES))
    x_max = max(float(r['blind95_hi'] or r['blind95']) for r in lookup.values() if r['blind95'])
    x_max = max(.5,np.ceil(10*(x_max+.012))/10)
    for (row, j), ax in np.ndenumerate(axes):
        h = 'AB'[j]
        metric = ('pc95','blind95')[row]
        title = ('Conditional 95% upper limit', '95% blind recovery')[row]
        ax.set_title(f'{h}   /   {title}',loc='left',pad=10,fontsize=12.5,weight='bold')
        ax.set_ylim(len(STUDIES)-.4,-.6)
        ax.set_xlim(.05,x_max)
        ax.set_xticks(np.arange(.1,x_max+.001,.1))
        ax.tick_params(axis='x',labelbottom=True)
        ax.axvline(BENCH,color=GRAY,ls=':',lw=1.2)
        ax.set_yticks(y)
        ax.set_yticklabels([name for _,name in STUDIES],fontsize=10.7)
        ax.tick_params(axis='y', length=0,pad=10)
        ax.spines['left'].set_visible(False)
        ax.grid(axis='x',color=RULE,lw=.7)
        if row==1:
            ax.set_xlabel(MASS)
        for i,(variant,_) in enumerate(STUDIES):
            if i%2==0:
                ax.axhspan(i-.47,i+.47,fc='#F2F6F9',zorder=-1)
            for law,offset in [('cluster',-.14),('mixture',.14),('visit',0.)]:
                r = lookup.get((variant,h,law))
                if r is None or not r[metric]:
                    continue
                x = float(r[metric])
                a = float(r[metric+'_lo'] or x)
                b = float(r[metric+'_hi'] or x)
                c = COLORS[law]
                ax.plot([a,b],[i+offset]*2,color=c,lw=1.7,solid_capstyle='round')
                ax.plot(x,i+offset,'o',color=c,ms=6.2,mec='white',mew=.7)
        if j==0:
            ax.get_yticklabels()[0].set_weight('bold')
    fig.text(.035,.053,'Whiskers show 95% Monte Carlo intervals. The visit-sign check uses one sign per simultaneous visit. '
             'The eccentricity check uses a circular search.',fontsize=9.4,color=GRAY)
    fig.text(.035,.03,'The observed-residual row applies both criteria to injections on the same measurements. '
             'It illustrates sensitivity to phase and orientation only.',fontsize=9.4,color=GRAY)
    fig.savefig(folder/'sensitivity.png',dpi=180)
    plt.close(fig)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=HERE/'results')
    args = parser.parse_args()
    style()
    plot_main(args.results)
    plot_controls(args.results)


if __name__=='__main__':
    main()
