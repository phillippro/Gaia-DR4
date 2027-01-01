"""Render the two small diagnostic figures from the published tables."""
import argparse
import csv
import json
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter, ScalarFormatter

DIR = Path(__file__).resolve().parent
INK, SOFT, GRID = '#182f43','#476173','#dbe3e8'
TEAL, BLUE, CORAL, GOLD = '#007c71','#3455a3','#ae4b21','#a16500'
LABELS = {'joint':'Separate offsets','independent':'No shared HST jitter',
          'drift':'Separate frame drifts','rho50':'50% correlated errors',
          'combined':'Drifts + correlation','clean':'Stricter Gaia selection'}
LAWS = {'grouped':'Grouped residuals','mixture':'Fitted mixture'}
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'text.color':INK,
                     'axes.labelcolor':SOFT,'axes.edgecolor':GRID,'axes.axisbelow':True,
                     'axes.spines.top':False,'axes.spines.right':False,'xtick.color':SOFT,
                     'ytick.color':SOFT,'xtick.major.size':0,'ytick.major.size':0,
                     'xtick.major.pad':7,'ytick.major.pad':8,'legend.frameon':False,
                     'figure.facecolor':'white','savefig.facecolor':'white','lines.linewidth':2})


def read(folder,name):
    with (folder/(name+'.tsv')).open(encoding='utf8') as f:
        return list(csv.DictReader(f,delimiter='\t'))


def title(fig,heading,subtitle):
    fig.text(.045,.963,heading,weight='bold',size=18,va='top')
    fig.text(.045,.903,subtitle,color=SOFT,size=11,va='top')


def save(fig,path):
    fig.savefig(path,dpi=168,metadata={'Software':'Luhman 16 AB'})
    plt.close(fig)


def limits(folder,doc):
    data = {(r['variant'],r['host'],r['law'],r['test']):r for r in read(folder,'limits')}
    mass = doc['mass_mj']
    colors = {'target':TEAL,'blind':BLUE}
    styles = {'grouped':'o','mixture':'s'}
    fig,axs = plt.subplots(1,2,figsize=(12.4,6.8),sharey=True)
    fig.subplots_adjust(left=.212,right=.961,top=.716,bottom=.167,wspace=.089)
    title(fig,'Luhman 16 AB   /   Upper limits at 214.48 days',
          'One dark companion on a circular orbit, averaged over random phase and isotropic orientation')
    handles = [Line2D([],[],color=c,lw=3,label=s) for s,c in
               [('Specified period',TEAL),('10–400 day search',BLUE)]]
    handles += [Line2D([],[],marker=styles[k],ls='',ms=6,color=INK,label=v,
                       markerfacecolor='white' if k=='mixture' else INK,markeredgewidth=1.5)
                for k,v in LAWS.items()]
    handles.append(Line2D([],[],color=CORAL,ls='--',lw=1.6,label=f'{mass:g} Jupiter masses'))
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.04,.858),ncol=5,
               columnspacing=1.55,handlelength=1.8,fontsize=10)
    for ax,host in zip(axs,'AB'):
        ax.set_title('Component '+host,weight='bold',size=13,pad=11,loc='left',color=INK)
        ax.spines['left'].set_visible(False)
        ax.set_ylim(len(LABELS)-.5,-.5)
        ax.set_yticks(range(len(LABELS)),list(LABELS.values()))
        if host=='A':
            ax.get_yticklabels()[0].set_weight('bold')
        ax.axhspan(-.5,.5,color='#f0f6f6',zorder=-3)
        for i in range(len(LABELS)-1):
            ax.axhline(i+.5,lw=.7,color=GRID)
        ax.set_xlim(.03,.205)
        ax.set_xticks(np.arange(.04,.201,.02))
        ax.grid(axis='x',lw=.7,color=GRID)
        ax.axvline(mass,ls=(0,(4,3)),color=CORAL,lw=1.8)
        for i,variant in enumerate(LABELS):
            for k,test in enumerate(colors):
                for j,law in enumerate(LAWS):
                    z = data[variant,host,law,test]
                    x,lo,hi = (float(z[key]) for key in ('limit_mj','low_mj','high_mj'))
                    y = i+(.37*k-.185)+.139*(j-.5)
                    ax.plot([lo,hi],[y,y],color=colors[test],lw=1.6,solid_capstyle='round')
                    ax.scatter(x,y,marker=styles[law],s=29,edgecolor=colors[test],
                               facecolor=colors[test] if j==0 else 'white',lw=1.6,zorder=4)
        ax.set_xlabel('95% upper limit  (Jupiter masses)',labelpad=11)
    fig.text(.045,.039,'Whiskers show 95% Monte Carlo intervals. Each row uses both HST filters and refits the binary and noise for every injection.',
             size=10,color=SOFT)
    save(fig,folder/'mass_limits.png')


def power(folder,doc):
    data = read(folder,'recovery')
    mass = doc['mass_mj']
    fig,axs = plt.subplots(2,2,figsize=(11.9,8.25),sharex=True,sharey=True)
    fig.subplots_adjust(left=.113,right=.96,top=.751,bottom=.148,wspace=.10,hspace=.255)
    title(fig,'Excluding a mass and recovering a planet',
          'Luhman 16 AB   /   214.48 days   /   Primary two-filter model')
    colors = [('target_over',TEAL,'Stronger at 214.48 days'),
              ('blind_over',BLUE,'Stronger anywhere in the search'),
              ('recovered',GOLD,'Correct blind recovery')]
    handles = [Line2D([],[],color=c,label=s,lw=2.4) for key,c,s in colors]
    handles.append(Line2D([],[],color=CORAL,ls='--',lw=1.5,label=f'{mass:g} Jupiter masses'))
    fig.legend(handles=handles,loc='upper left',bbox_to_anchor=(.037,.855),ncol=4,
               columnspacing=1.45,handlelength=1.7,fontsize=10)
    for j,(law,desc) in enumerate(LAWS.items()):
        for i,h in enumerate('AB'):
            ax = axs[j,i]
            ax.set_title(f'{h}    {desc}',size=12,weight='bold',loc='left',pad=10)
            ax.set_xlim(.03,.35)
            ax.set_ylim(-.019,1.028)
            ax.set_xticks(np.arange(.05,.351,.05))
            ax.set_yticks([0,.25,.5,.75,.95])
            ax.yaxis.set_major_formatter(PercentFormatter(1.,decimals=0))
            ax.grid(color=GRID,lw=.75)
            ax.axhline(.95,color=SOFT,lw=1.,ls=':')
            ax.axvline(mass,ls=(0,(4,3)),color=CORAL,lw=1.35)
            series = [r for r in data if (r['variant'],r['law'],r['host'])==('joint',law,h)]
            x = [float(r['mass_mj']) for r in series]
            for k,c,_ in colors:
                y = [int(r[k])/int(r['n']) for r in series]
                ax.plot(x,y,color=c,lw=2.,marker='o',ms=2.6,zorder=3)
            if j==1:
                ax.set_xlabel('Injected mass  (Jupiter masses)',labelpad=10)
            if i==0:
                ax.set_ylabel('Fraction of trials',labelpad=7)
    fig.text(.045,.044,'The first two curves compare with the measured scores. Recovery also requires the correct host and frequency above the global 1% cutoff.',
             size=9.7,color=SOFT)
    save(fig,folder/'recovery.png')


def evidence(folder,doc):
    grid = read(folder,'scan')
    x = np.array([float(r['period_d']) for r in grid])
    profile = read(folder,'profile')
    null = [r for r in read(folder,'calibration') if r['variant']=='joint' and r['test']=='blind']
    mass = doc['mass_mj']
    fig = plt.figure(figsize=(12.,9.3))
    layout = fig.add_gridspec(2,2,height_ratios=[1.,1.],left=.09,right=.965,
                              bottom=.144,top=.815,wspace=.215,hspace=.49)
    title(fig,'Period search and fixed-mass fits',
          'Luhman 16 AB   /   Gaia DR4 + HST F814W + F606W   /   One companion at a time')
    ax = fig.add_subplot(layout[0,:])
    ax.set_xscale('log')
    ax.set_xlim(10,400)
    ax.set_ylim(0,35.)
    ax.set_xticks([10,15,20,30,45,65,100,150,210,300,400])
    ax.xaxis.set_major_formatter(ScalarFormatter())
    ax.set_xticks([],minor=True)
    ax.set_xlabel('Trial period  (days)',labelpad=6)
    ax.set_ylabel('Gain over binary alone',labelpad=10)
    ax.grid(axis='y',lw=.7,color=GRID)
    ax.set_yticks([0,5,10,15,20,25,30,35])
    handles = []
    for i,(h,c) in enumerate(zip('AB',[TEAL,BLUE])):
        score = [float(r['profile_'+h]) for r in grid]
        ax.plot(x,score,color=c,lw=1.13,alpha=.90)
        ax.scatter(doc['target_d'],doc['fits']['joint']['fixed'][i],s=26,marker='o',
                   color=c,zorder=4,edgecolor='white',linewidth=.5)
        handles.append(Line2D([],[],color=c,lw=2.2,label='Component '+h))
    for r in null:
        y = float(r['cut99'])
        ax.axhline(y,ls=(0,(3,3)),lw=1.,color=SOFT)
        ax.text(390,y+.65,'1% global cutoff   /   '+LAWS[r['law']],ha='right',
                va='bottom',size=9.3,color=SOFT)
    ax.vlines(doc['target_d'],0,18.2,ls='--',color=CORAL,lw=1.4)
    ax.text(doc['target_d'],18.6,'214.48 days',color=CORAL,ha='center',va='bottom',size=10)
    hot = doc['fits']['joint']
    ax.scatter(hot['peak_days'],hot['peak_gain'],s=28,color=BLUE,zorder=4)
    ax.text(hot['peak_days'],hot['peak_gain']+1.3,'45.91 days',color=BLUE,ha='center',size=10)
    fig.legend(handles=handles,bbox_to_anchor=(.084,.87),ncol=2,loc='upper left')
    for j,(h,c) in enumerate(zip('AB',[TEAL,BLUE])):
        ax = fig.add_subplot(layout[1,j])
        values = [r for r in profile if r['host']==h]
        xs = sorted(set(float(r['mass_mj']) for r in values))
        ys = {(r['variant'],float(r['mass_mj'])):float(r['loss_vs_free']) for r in values}
        curves = np.array([[doc['fits'][v]['fixed'][j]]+[ys[v,t] for t in xs] for v in LABELS])
        ax.set_title(f'{h}    Forced circular orbit at 214.48 days',loc='left',fontsize=11,
                     weight='bold',pad=9)
        xx = [0.]+xs
        ax.fill_between(xx,curves.min(axis=0),curves.max(axis=0),color=c,alpha=.17,lw=0)
        ax.plot(xx,curves[0],color=c,lw=2.2)
        ax.set_xlim(0,.22)
        ax.set_ylim(-.6,36.)
        ax.axvline(mass,ls=(0,(4,3)),lw=1.5,color=CORAL)
        y = ys['joint',mass]
        ax.scatter(mass,y,s=43,facecolor=c,edgecolor='white',zorder=5)
        ax.text(mass-.009,y+1.6,f'{y:.2f}',size=11,ha='right',color=c,weight='bold')
        ax.text(.012,31.,'Solid line   /   Primary fit',color=c,size=9.3)
        ax.text(.012,27.3,'Shading   /   Six models',color=SOFT,size=9.3)
        ax.text(.012,23.6,'Dashed line   /   0.179275 Jupiter masses',color=CORAL,size=9.3)
        ax.set_xlabel('Companion mass  (Jupiter masses)',labelpad=8)
        ax.set_ylabel('Loss relative to free amplitude',labelpad=8)
        ax.grid(lw=.75,color=GRID)
    fig.text(.048,.035,'All panels use differences in twice the log likelihood. The lower curves are fit diagnostics. Simulations calibrate the mass limits.',
             size=9.8,color=SOFT)
    save(fig,folder/'evidence.png')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--results',type=Path,default=DIR/'results')
    args = parser.parse_args()
    doc = json.loads((args.results/'summary.json').read_text())
    limits(args.results,doc)
    power(args.results,doc)
    evidence(args.results,doc)


if __name__=='__main__':
    main()
