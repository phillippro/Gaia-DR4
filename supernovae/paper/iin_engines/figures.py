"""Rebuild the figures from exported tables. No raw samples are needed."""
from collections import defaultdict
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter,FixedLocator,MaxNLocator
from catalog import OUT,HERE,read,CASES,FAMILIES

INK='#142C42'
BLUE='#176BA5'
TEAL='#007C76'
AMBER='#C05B21'
LILAC='#7765A2'
GRAY='#50667A'
PALE='#C7E6DF'
LIGHT='#DAE2E8'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,
    'text.color':INK,'xtick.color':GRAY,'ytick.color':GRAY,'axes.labelcolor':INK,
    'axes.titleweight':'bold','axes.titlesize':11.5,'axes.titlelocation':'left',
    'axes.edgecolor':'#BAC7CF','axes.spines.top':False,'axes.spines.right':False,
    'axes.linewidth':.7,'xtick.major.size':3,'ytick.major.size':3,'axes.axisbelow':True,
    'legend.frameon':False,'legend.fontsize':10.5,'lines.solid_capstyle':'round',
    'figure.facecolor':'white','savefig.facecolor':'white','axes.grid':False})

def save(fig,folder,stem):
    folder.mkdir(parents=True,exist_ok=True)
    fig.savefig(folder/(stem+'.png'),dpi=185,metadata={'Software':'SN 2015da analysis'})
    plt.close(fig)

def legend(fig,items,ncol=None):
    fig.legend(handles=items,loc='upper center',bbox_to_anchor=(.5,1.007),
        ncol=ncol or len(items),handlelength=2.45,columnspacing=1.65,handletextpad=.58)

def line(label,c,ls='-',lw=2.3):
    return Line2D([],[],color=c,lw=lw,ls=ls,label=label)

def dot(label='Observed'):
    return Line2D([],[],color=INK,marker='o',linestyle='none',ms=5.2,label=label)

def points(ax,x,y,err):
    ax.errorbar(x,y,yerr=err,linestyle='none',fmt='o',ms=4.2,color=INK,ecolor=GRAY,
                elinewidth=.85,capsize=1.7,markeredgecolor='white',markeredgewidth=.56,zorder=5)

def frame(ax,title,ticks,limits):
    ax.grid(axis='y',color=LIGHT,lw=.65)
    ax.set_title(title,pad=7)
    ax.set_xlim(*limits)
    ax.set_xticks(ticks)
    ax.yaxis.set_major_locator(MaxNLocator(4))
    ax.tick_params(labelsize=9.6)

def draw(root=OUT):
    folder=root/'figures'
    data=read(HERE/'measurements.csv')
    def obs(ids,key):
        return np.array([float(data[i][key]) for i in ids])
    def indices(b):
        return [i for i,x in enumerate(data) if x['channel']==b]
    pred=defaultdict(dict)
    test=defaultdict(dict)
    for r in read(root/'predictions.csv.gz'):pred[r['run']][int(r['i'])]=r
    for r in read(root/'heldout.csv'):test[r['run']][int(r['i'])]=r
    def median_curve(group,base,ids,key='q50',agg=np.median):
        vals=[[float(group[k][i][key]) for i in ids] for k in sorted(group) if k.startswith(base+'_') and int(k.split('_')[-1])<3]
        return agg(vals,axis=0)

    for order,stem in [(['G','Ha','W1','W2'],'light_curves'),(['g','r','i'],'ground')]:
        ground=stem=='ground'
        fig,axes=plt.subplots(1 if ground else 2,3 if ground else 2,figsize=(10.6,3.85 if ground else 5.6))
        fig.subplots_adjust(left=.067,right=.974,top=.765 if ground else .838,
                            bottom=.165 if ground else .118,wspace=.25 if ground else .21,hspace=.51)
        legend(fig,[dot(),line('Evolving efficiency',TEAL),line('Touching zones',AMBER,'--'),line('Steady wind',LILAC,':')])
        for ax,b in zip(axes.flat,order):
            ids=indices(b)
            x=obs(ids,'day');y=obs(ids,'flux');e=obs(ids,'error')
            label={'G':'Gaia G   (10³ electrons / s)','Ha':'RP Hα blend   (10⁻¹⁴ erg / s / cm²)'}.get(b,b+'   (mJy)')
            scale=1000 if b=='G' else 1.
            ir=b in ('W1','W2')
            xmax=3580 if ir else (1600 if ground else 1850)
            frame(ax,label,np.arange(0,xmax,700 if ir else 400),(-25,xmax))
            points(ax,x,y/scale,e/scale)
            for model,c,ls in [('run_0_3',LILAC,':'),('run_5_4',AMBER,'--'),('run_6_3',TEAL,'-')]:
                p=median_curve(pred,model,ids)/scale
                ax.plot(x,p,color=c,ls=ls,lw=2.15 if c==TEAL else 1.9)
            if b=='Ha':ax.set_ylim(-1,44)
            elif ir:ax.set_ylim(-.19,3.5)
            else:
                ax.set_yscale('log')
                yt={'G':[.1,.3,1,3,8],'g':[.02,.05,.1,.2,.5],
                    'r':[.04,.1,.2,.5,1,2],'i':[.04,.1,.2,.5,1,2]}[b]
                ax.yaxis.set_major_locator(FixedLocator(yt))
                ax.yaxis.set_major_formatter(FuncFormatter(lambda v,pos:f'{v:g}'))
                ax.set_ylim(.78*min(yt),max(yt)*1.34)
                ax.minorticks_off()
        fig.text(.52,.018,'Rest-frame days since explosion',ha='center',fontsize=11)
        save(fig,folder,stem)

    fig,axes=plt.subplots(1,2,figsize=(10.6,3.75))
    fig.subplots_adjust(left=.062,right=.984,top=.753,bottom=.17,wspace=.21)
    legend(fig,[dot(),line('All data',TEAL),line('Prediction with block removed',AMBER,'--'),
                Patch(facecolor='#F5DEC8',edgecolor='none',label='Prediction envelope')])
    for ax,b,label in zip(axes,['G','Ha'],['Gaia G   (10³ electrons / s)','RP Hα blend   (10⁻¹⁴ erg / s / cm²)']):
        ids=[i for i in indices(b) if 200<=float(data[i]['day'])<=750]
        seen=[i for i in ids if 300<=float(data[i]['day'])<=650]
        t=obs(seen,'day');x=obs(ids,'day')
        frame(ax,label,np.arange(200,751,100),(195,750))
        s=1000 if b=='G' else 1.
        ax.axvspan(300,650,color='#F6F3EE',zorder=0)
        ax.plot(x,median_curve(pred,'run_6_3',ids)/s,c=TEAL,lw=2.4)
        ax.fill_between(t,median_curve(test,'hold_6_3',seen,'q16',np.min)/s,
            median_curve(test,'hold_6_3',seen,'q84',np.max)/s,color='#F5DEC8',lw=0)
        ax.plot(t,median_curve(test,'hold_6_3',seen)/s,color=AMBER,lw=2.25,ls='--')
        points(ax,x,obs(ids,'flux')/s,obs(ids,'error')/s)
        ax.set_ylim(0,4.35 if b=='G' else 43)
    fig.text(.52,.026,'Rest-frame days since explosion',ha='center',fontsize=11)
    save(fig,folder,'withheld')

    rows=read(root/'equivalent_wind.csv')
    def col(name):
        return np.array([float(r[name]) for r in rows if float(r['day'])<=1800.])
    t=col('day')
    fig,axes=plt.subplots(2,2,figsize=(10.6,5.35))
    fig.subplots_adjust(left=.064,right=.985,top=.832,bottom=.125,wspace=.19,hspace=.55)
    legend(fig,[line('Steady density law, varying efficiency',TEAL),
                line('Varying mass per radius, fixed efficiency',AMBER,'--')])
    for ax,title,a,b in zip(axes.flat,
            ['Conversion efficiency','Mass per radius / steady value','Input heating   (10⁴³ erg / s)','Bulk velocity   (10³ km / s)'],
            [col('eta_wind'),np.ones(len(t)),col('wind_1e43'),col('v_wind_kms')/1.e3],
            [col('eta_profile'),col('lambda_profile_over_steady'),col('profile_1e43'),col('v_profile_kms')/1.e3]):
        frame(ax,title,np.arange(0,1801,400),(0,1800))
        ax.plot(t,a,c=TEAL,lw=2.8)
        ax.plot(t,b,c=AMBER,ls='--',lw=1.95)
        ax.set_ylim(0 if ax!=axes[1,1] else 3.4,max(max(a),max(b))*1.11)
    fig.text(.52,.018,'Rest-frame days since explosion',ha='center',fontsize=11)
    save(fig,folder,'equivalence')
if __name__=='__main__':
    draw()
