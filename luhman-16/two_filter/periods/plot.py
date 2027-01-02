"""Figures from the public tables. No fitting and no external assets."""
import argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import FixedLocator, FuncFormatter, NullLocator
from summarize import DATA, BENCH, TARGET, LAWS, primary, read

INK = '#122e46'
MUTED = '#486276'
HAIR = '#d7e2e9'
TEAL = '#006e72'
BLUE = '#3c59a3'
ORANGE = '#ba5219'
RED = '#923554'
LIGHT = '#f3f7fa'
XTICKS = (10,15,20,30,50,75,100,150,200,300,400)


def style():
    plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,
                         'axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.left':False,'axes.spines.bottom':False,
                         'xtick.color':MUTED,'ytick.color':MUTED,
                         'xtick.major.size':0,'ytick.major.size':0,
                         'axes.labelcolor':INK,'text.color':INK,'axes.titlecolor':INK,
                         'axes.axisbelow':True,'svg.fonttype':'none','figure.facecolor':'white'})


def axis(ax,limits=None,ticks=None,days=True,reference=True):
    if days:
        ax.set_xscale('log')
        ax.set_xlim(9.82,409.)
        ax.xaxis.set_major_locator(FixedLocator(XTICKS))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
        ax.xaxis.set_minor_locator(NullLocator())
    if limits is not None:
        ax.set_yscale('log')
        ax.set_ylim(*limits)
        ax.yaxis.set_major_locator(FixedLocator(ticks))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x:g}'))
        ax.yaxis.set_minor_locator(NullLocator())
    ax.tick_params(pad=6,labelsize=9.5)
    ax.grid(axis='y',color=HAIR,lw=.8)
    ax.grid(axis='x',color=HAIR,alpha=.54,lw=.65)
    if days and reference:
        ax.axvline(TARGET,color=MUTED,dashes=(2,3),lw=1.1,zorder=1)


def handle(label,color,style='-',width=2.7):
    return Line2D([0],[0],lw=width,color=color,ls=style,label=label)


def heading(fig,main,subtitle):
    fig.text(.065,.953,main,fontsize=21,weight='bold',ha='left',va='top')
    fig.text(.065,.898,subtitle,fontsize=11.8,color=MUTED,ha='left',va='top')


def col(rows,f):
    return np.array([float(x[f]) if x[f] else np.nan for x in rows])


def export(fig,path):
    fig.savefig(path,dpi=170,facecolor='white',metadata={'Software':'Luhman 16 mass limits'})
    plt.close(fig)


def shade(ax,p,lo,hi,color,lw=1.65):
    ax.fill_between(p,lo,hi,color=color,alpha=.20,lw=0)
    ax.plot(p,lo,color=color,lw=.65,alpha=.65)
    ax.plot(p,hi,color=color,lw=lw,solid_joinstyle='round')


def global_limits(root,grid):
    fig,axes = plt.subplots(2,2,figsize=(14.1,8.7),gridspec_kw={'height_ratios':[1.65,1]},
                            sharex=True,sharey='row')
    fig.subplots_adjust(left=.078,right=.97,top=.752,bottom=.143,wspace=.105,hspace=.14)
    heading(fig,'Luhman 16 AB   /   Planet masses from a blind search',
            'Gaia and both HST filters   •   One circular companion at a time   •   Uniform phase and isotropic orientation')
    items = [handle('95% upper limit',TEAL),handle('95% correct recovery',ORANGE),
             handle('0.179275 Jupiter masses',RED,'--',1.6),handle('214.48 days',MUTED,':',1.6)]
    fig.legend(handles=items,ncol=4,loc='upper left',bbox_to_anchor=(.06,.862),
               fontsize=11,handlelength=2.6,columnspacing=2.5,frameon=False)
    for j,h in enumerate('AB'):
        rows = [r for r in grid if r['host']==h]
        p = col(rows,'period_d')
        top,bot = axes[:,j]
        axis(top,(.045,3.1),(.05,.075,.1,.15,.2,.3,.5,.75,1.,1.5,2.,3.))
        top.set_title('Component '+h,fontsize=14.8,fontweight='bold',loc='left',pad=13)
        top.axhline(BENCH,color=RED,lw=1.35,ls=(0,(5,3)))
        for field,color in [('recovery95',ORANGE),('blind95',TEAL)]:
            shade(top,p,col(rows,field+'_min'),col(rows,field+'_max'),color)
        for field,c in [('blind95',TEAL),('recovery95',ORANGE)]:
            q = np.flatnonzero(p==TARGET)
            top.scatter(p[q],col(rows,field+'_max')[q],s=48,c=c,ec='white',lw=1.3,zorder=5)
        axis(bot)
        bot.set_ylim(-.04,1.04)
        bot.set_yticks([0,.25,.5,.75,1.])
        bot.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{x*100:g}%'))
        shade(bot,p,col(rows,'benchmark_recovered_min'),col(rows,'benchmark_recovered_max'),ORANGE)
        bot.set_xlabel('Orbital period (days)',labelpad=9)
        bot.text(.017,.92,'Correct recovery at the benchmark mass',transform=bot.transAxes,
                 color=INK,fontsize=10.5,va='top',bbox=dict(facecolor='white',alpha=.85,ec='none',pad=2))
    axes[0,0].set_ylabel('Planet mass (Jupiter masses)',labelpad=9)
    axes[1,0].set_ylabel('Recovery rate',labelpad=11)
    fig.text(.065,.048,'Shading spans the two noise laws. The heavier line marks the higher value. '
             'Correct recovery requires a significant peak at the right host and frequency.',
             color=MUTED,fontsize=10.1,va='bottom')
    export(fig,root/'mass_limits.png')


def specified(root,grid):
    fig,axes = plt.subplots(3,1,figsize=(14.1,10.1),sharex=True,
                            gridspec_kw={'height_ratios':[.9,1.,1.]})
    fig.subplots_adjust(left=.082,right=.975,top=.799,bottom=.125,hspace=.23)
    heading(fig,'How the measured signal changes the mass constraint',
            'The specified-period test uses the stronger host score at each period. The blind search uses one maximum over the entire range.')
    z = [x for x in read(root/'calibration.tsv') if x['variant']=='joint' and
         x['law']=='grouped' and x['test']=='target']
    p = col(z,'period_d')
    top = axes[0]
    axis(top,reference=False)
    top.set_ylim(-.1,22.)
    top.set_yticks([0,5,10,15,20])
    top.set_ylabel(r'$2\,\Delta\ln L$',fontsize=12)
    for h,c in zip('AB',(BLUE,ORANGE)):
        top.plot(p,col(z,'score_'+h),color=c,lw=1.1,label='Score on '+h)
    top.legend(frameon=False,ncol=2,bbox_to_anchor=(-.008,1.20),loc='upper left',fontsize=10)
    for period,label in [(28.31,'28.31 d'),(45.90605839,'45.91 d'),(TARGET,'214.48 d'),(365.25,'1 year')]:
        i = int(np.argmin(abs(p-period)))
        y = float(z[i]['score'])
        top.annotate(label,xy=(p[i],y),xytext=(p[i],19.2),ha='center',va='bottom',fontsize=9.5,
                     bbox=dict(facecolor='white',edgecolor='none',pad=1.3),
                     arrowprops=dict(arrowstyle='-',lw=.85,color=MUTED))
        top.scatter(p[i],y,color=INK,s=22,zorder=5,ec='white',lw=.6)
    for h,ax in zip('AB',axes[1:]):
        s = [r for r in grid if r['host']==h]
        axis(ax,(.11,1.42),(.12,.16,.20,.25,.30,.4,.5,.7,1.,1.3))
        fac = col(s,'per_mj_mas')
        for k,c in [('target95',BLUE),('blind95',TEAL)]:
            shade(ax,col(s,'period_d'),col(s,k+'_min')*fac,col(s,k+'_max')*fac,c,lw=1.15)
        ax.set_ylabel('Reflex axis (mas)',labelpad=9)
        ax.text(.01,.91,'Component '+h,fontsize=12.3,weight='bold',va='top',transform=ax.transAxes)
    axes[-1].set_xlabel('Orbital period (days)',labelpad=7)
    fig.legend(handles=[handle('Specified-period limit',BLUE),handle('Blind-search limit',TEAL)],
               ncol=2,frameon=False,bbox_to_anchor=(.975,.573),loc='lower right')
    fig.text(.065,.045,'Lower panels show the 95% mass limits converted to angular motion. '
             'Bands span the two noise laws. This removes the main period dependence of the mass conversion.',
             color=MUTED,fontsize=10.1,va='bottom')
    export(fig,root/'specified.png')


def sensitivity(root):
    rows = read(root/'sensitivity.tsv')
    fig,axes = plt.subplots(1,2,figsize=(14.1,6.55),sharey=True)
    fig.subplots_adjust(left=.08,right=.968,top=.70,bottom=.21,wspace=.1)
    heading(fig,'How much do the limits depend on the model?',
            'Full-search 95% upper limits at 20 reference periods. Vertical ranges span the applicable orbit, frame and noise fits.')
    for ax,h in zip(axes,'AB'):
        axis(ax,(.045,2.6),(.05,.075,.1,.15,.2,.3,.5,.75,1.,1.5,2.))
        ax.set_xlim(9.46,423.)
        ax.set_title('Component '+h,loc='left',weight='bold',pad=11,fontsize=14)
        ax.axhline(BENCH,color=RED,lw=1.3,ls=(0,(4,3)))
        for e,c,dx in [(0,TEAL,-.011),(.5,ORANGE,.011)]:
            s = [r for r in rows if r['host']==h and float(r['ecc'])==e]
            p = col(s,'period_d')*np.exp(dx)
            lo,hi = col(s,'blind95_min'),col(s,'blind95_max')
            ax.vlines(p,lo,hi,lw=2,color=c,alpha=.83)
            ax.scatter(p,hi,c=c,s=20,marker='o' if not e else '^',zorder=4)
            ax.scatter(p,lo,ec=c,fc='white',lw=1,s=14,marker='o' if not e else '^',zorder=5)
        ax.set_xlabel('Orbital period (days)',labelpad=10)
    axes[0].set_ylabel('Planet mass (Jupiter masses)',labelpad=9)
    fig.legend(handles=[handle('Circular, six models',TEAL),handle('Eccentricity 0.5, two models',ORANGE),
                        handle('Benchmark mass',RED,'--',1.5),handle('214.48 days',MUTED,':',1.6)],
               ncol=4,frameon=False,bbox_to_anchor=(.059,.849),loc='upper left',fontsize=10.6)
    fig.text(.065,.06,'Filled symbols mark the least constraining result. '
             'The circular and eccentric points are slightly offset for visibility. All searches use circular templates.',
             color=MUTED,fontsize=10.1)
    export(fig,root/'sensitivity.png')


def conservative(root,grid):
    """Show the discrete envelope and retain a linear zoom around the benchmark."""
    fig,axes = plt.subplots(2,2,figsize=(14.1,9.2),sharey='row',
                            gridspec_kw={'height_ratios':[1.16,1.]})
    fig.subplots_adjust(left=.075,right=.972,top=.761,bottom=.139,hspace=.48,wspace=.104)
    heading(fig,'Which masses pass under every tested model?',
            'One dark companion at a time   •   Six circular and two eccentric models   •   Two noise laws per model')
    symbols = [handle('Primary 95% upper limit, higher noise-law estimate',TEAL),
               Line2D([0],[0],ls='none',marker='o',mfc=BLUE,mec=BLUE,ms=5,
                      label='All models, lowest passing mass'),
               handle('0.179275 Jupiter masses',RED,'--',1.5),handle('214.48 days',MUTED,':',1.5)]
    fig.legend(handles=symbols,ncol=4,frameon=False,bbox_to_anchor=(.058,.855),
               loc='upper left',fontsize=10.5,columnspacing=1.75)
    for j,h in enumerate('AB'):
        rows = [r for r in grid if r['host']==h]
        p = col(rows,'period_d')
        nominal = col(rows,'blind95_max')
        mass = col(rows,'robust_blind_mj')
        top,bot = axes[:,j]
        axis(top,(.047,2.86),(.05,.075,.1,.15,.2,.3,.5,.75,1.,1.5,2.,2.5))
        axis(bot,days=False,reference=False)
        bot.set_xlim(93,272)
        bot.set_xticks([100,120,140,160,180,200,220,240,260])
        bot.set_ylim(.056,.396)
        bot.set_yticks([.08,.12,.16,.20,.24,.28,.32,.36])
        bot.axvline(TARGET,color=MUTED,dashes=(2,3),lw=1.1,zorder=1)
        top.set_title('Component '+h,fontsize=14.8,weight='bold',loc='left',pad=11)
        bot.set_title('Component '+h+'    /    Near the benchmark',fontsize=12.5,
                      weight='bold',loc='left',pad=9)
        for ax,size,linewidth in [(top,8,.28),(bot,29,.54)]:
            ax.axhline(BENCH,color=RED,dashes=(5,3),lw=1.45)
            ax.plot(p,nominal,color=TEAL,lw=1.3,solid_joinstyle='round')
            x0,x1 = ax.get_xlim()
            shown = (p>=x0)&(p<=x1)
            ax.scatter(p[shown],mass[shown],c=BLUE,s=size,zorder=4,ec='white',
                       lw=linewidth,clip_on=False)
            ax.set_xlabel('Orbital period (days)',labelpad=7)
    for ax in axes[:,0]:
        ax.set_ylabel('Planet mass (Jupiter masses)',labelpad=10)
    fig.text(.065,.041,'Each dot passes the full-search exclusion test in all 16 combinations. '
             'The dots allow for simulation error on a finite mass grid. Lower panels use linear axes.',
             fontsize=10.3,color=MUTED)
    export(fig,root/'conservative.png')


def comparison(root):
    """Match the older and newer methods at exactly the same periods and statistics."""
    records = read(root/'comparison_f814w.tsv')
    fig,axes = plt.subplots(1,2,figsize=(14.1,6.6),sharey=True)
    fig.subplots_adjust(left=.077,right=.972,top=.704,bottom=.188,wspace=.105)
    heading(fig,'What changed with the second HST filter?',
            'Percentage decrease in estimated mass relative to the F814W study, with the same Gaia selection and 16 matched periods.')
    symbols = []
    for ax,name,title in zip(axes,('blind95','recovery95'),
                             ('95% full-search upper limit','95% correct recovery')):
        axis(ax,reference=False)
        ax.set_xlim(9.46,423.)
        ax.set_ylim(-.013,.415)
        ax.set_yticks(np.arange(0,.41,.05))
        ax.yaxis.set_major_formatter(FuncFormatter(lambda x,pos:f'{100*x:.0f}%'))
        ax.set_title(title,loc='left',fontsize=14,weight='bold',pad=12)
        centre = 1-np.median(col(records,name+'_ratio'))
        ax.axhline(centre,color=MUTED,ls=(0,(4,3)),lw=1.1)
        ax.text(.018,.942,f'Median decrease   {100*centre:.1f}%',transform=ax.transAxes,
                fontsize=10.9,va='top',weight='bold',
                bbox=dict(facecolor='white',edgecolor='none',alpha=.92,pad=1.8))
        for h,c,direction in [('A',TEAL,-1),('B',ORANGE,1)]:
            for law,mark,fill,lab in [('grouped','o',c,'grouped'),('mixture','s','white','mixture')]:
                a = [x for x in records if x['host']==h and x['law']==law]
                p = col(a,'period_d')*np.exp(.012*direction)
                ax.scatter(p,1-col(a,name+'_ratio'),s=27,lw=1.1,marker=mark,fc=fill,ec=c,zorder=3)
                if name=='blind95':
                    symbols.append(Line2D([0],[0],ls='none',marker=mark,ms=6,mfc=fill,mec=c,
                                          label=f'{h} · {lab}'))
        ax.set_xlabel('Orbital period (days)',labelpad=11)
    axes[0].set_ylabel('Decrease in mass',labelpad=9)
    fig.legend(handles=symbols+[handle('Median',MUTED,'--',1.2)],ncol=5,frameon=False,
               bbox_to_anchor=(.059,.843),loc='upper left',fontsize=10.9,columnspacing=2)
    fig.text(.065,.045,'Each comparison uses the same host and noise law. A and B are offset slightly for visibility. '
             'The paired estimates share observations and are correlated.',fontsize=10.1,color=MUTED)
    export(fig,root/'comparison.png')


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--results',type=Path,default=DATA)
    args = ap.parse_args()
    style()
    g = read(args.results/'grid.tsv')
    global_limits(args.results,g)
    specified(args.results,g)
    sensitivity(args.results)
    comparison(args.results)
    conservative(args.results,g)


if __name__=='__main__':
    main()
