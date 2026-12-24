"""What drives the planetary mass and mutual inclination in the CCD likelihood?"""
from illustrate import (np, plt, save, table, PAPER, OUTPUT, NAVY, TEAL, COPPER,
                        BLUE, PALE, GREY, GOLD, PURPLE, MultipleLocator, Line2D)
from predictions import read, q
from epoch import CCD
from scipy.special import logsumexp
from matplotlib.ticker import FuncFormatter
import csv
import json


def make():
    rows=list(csv.DictReader((OUTPUT/'extended_transits.csv').open()))
    draws=list(csv.DictReader((PAPER/'tables/periodout.csv').open()))
    src=json.loads((OUTPUT/'samples'/'extended'/'summary.json').read_text())
    mb=src['diagnostics']['m_b']['q'][2]
    c=CCD()
    assert len(rows)==77 and len(draws)==40
    for i,r in enumerate(rows):
        assert int(r['transit'])==i and int(r['transit_id'])==c.transits[i]
        g=c.gate[c.good&(c.group==i)]
        assert len(g)==int(r['n'])
        r['n_other']=int((g!=4).sum())
    table(PAPER/'tables'/'transits.csv',rows)
    ix=np.array([int(r['period'])+1 for r in rows])
    y=np.array([float(r['z']) for r in rows])
    rare=np.array([r['n_other']>0 for r in rows])
    assert rare.sum()==5
    pos=ix.astype(float)
    for j in np.unique(ix):
        n=(ix==j).sum()
        pos[ix==j]+=(np.arange(n)-.5*(n-1))*(.60/max(1,n-1))
    p=np.arange(1,41)
    assert [r['test'] for r in draws]==['periodout_'+str(k-1) for k in p]
    z=np.array([float(r['m_b_median']) for r in draws])
    group=np.isin(p,ix[rare])
    ref=read('extended');g4=read('extended_gate4')
    with np.load(OUTPUT/'extended_gate_extra.npz') as f:
        w=np.exp(f['logw']-logsumexp(f['logw']))
        assert w.shape==g4['m_b'].shape
    models=[(ref,None,BLUE,'-',1.5,'Reference'),
            (g4,w,COPPER,'--',1.4,'Extra noise for gates 7–9'),
            (read('extended_fixed60'),None,TEAL,'-.',1.4,r'Transit scale fixed at 60 $\mu$as'),
            (read('extended_gaia0'),None,GREY,':',1.5,'No planetary reflex in Gaia')]
    fig=plt.figure(figsize=(7.25,5.34))
    gs=fig.add_gridspec(3,2,height_ratios=[1,1.02,1.44],hspace=.6,wspace=.32)
    a=fig.add_subplot(gs[0,:]);b=fig.add_subplot(gs[1,:])
    for ax in [a,b]:
        ax.axvspan(22.52,23.48,color='#f9e7dd',lw=0,zorder=-4)
        ax.set_xlim(.1,40.9)
        ax.set_xticks([1,5,10,15,20,25,30,35,40])
        ax.xaxis.set_minor_locator(MultipleLocator(1))
        ax.set_axisbelow(True)
        ax.grid(axis='y',lw=.4,c=PALE)
    a.set_title('(a)  Gaia along-scan residuals by visibility period',loc='left',pad=5)
    a.axhline(0,color=GREY,lw=.65)
    b.set_title('(b)  Inferred planet mass after omitting one visibility period',loc='left',pad=5)
    b.axhline(mb,color=BLUE,ls='--',lw=1.,label='Reference median')
    for flag,color,mark,sz,label in [(False,BLUE,'o',13,'Gate 4 only'),(True,COPPER,'D',27,'Includes gates 7–9')]:
        m=rare==flag
        a.scatter(pos[m],y[m],s=sz,c=color,marker=mark,lw=.4,edgecolor='white',label=label,zorder=5)
        m=group==flag
        b.vlines(p[m],mb,z[m],colors=color,lw=.9)
        b.scatter(p[m],z[m],s=sz+4,c=color,marker=mark,lw=.4,edgecolor='white',zorder=5)
    a.set(ylim=(-3.,3.1),ylabel='Transit mean\nin units of error')
    a.set_yticks([-2,-1,0,1,2])
    a.legend(loc='upper left',ncol=2,borderpad=.12,bbox_to_anchor=(.003,1.025),
             columnspacing=1.,handlelength=1.2,handletextpad=.4,fontsize=7.3)
    b.set(ylabel=r'Median $m_\mathrm{b}$ ($M_\mathrm{Jup}$)',ylim=(1.71,2.54))
    b.set_yticks([1.8,2.,2.2,2.4]);b.legend(loc='upper left',borderpad=.1)
    b.text(24.,2.407,'Period 23',fontsize=7.8,color=COPPER,va='center')
    b.set_xlabel('Visibility period in chronological order')
    lines=[]
    for j,(key,xl,ttl,fmt) in enumerate([('m_b',(1.4,3.65),'(c)  Planet mass',r'$m_\mathrm{b}$ ($M_\mathrm{Jup}$)'),
                                           ('mutual',(0.,180.),'(d)  Mutual inclination',r'$I_{\mathrm{bC}}$ (deg)')]):
        ax=fig.add_subplot(gs[2,j])
        ax.set_title(ttl,loc='left',pad=6)
        if j:ax.axvline(90.,color=NAVY,lw=.8,alpha=.55)
        for data,weights,color,style,lw,label in models:
            values=data[key]
            order=np.argsort(values)
            v=values[order]
            cum=(np.arange(len(v))+.5)/len(v) if weights is None else np.cumsum(weights[order])-.5*weights[order]
            grid=np.linspace(*xl,680)
            y=np.interp(grid,v,cum,left=0,right=1)
            l,=ax.plot(grid,y,color=color,ls=style,lw=lw,label=label)
            if not j:lines.append(l)
        ax.set(xlim=xl,ylim=(0.,1.02),xlabel=fmt)
        if not j:ax.set_ylabel('Cumulative probability')
        ax.set_yticks([0.,.25,.50,.75,1.])
        ax.grid(axis='y',color=PALE,lw=.5)
        ax.set_axisbelow(True)
        if j:ax.xaxis.set_major_locator(MultipleLocator(30))
        else:ax.xaxis.set_major_locator(MultipleLocator(.50))
    fig.legend(handles=lines,ncol=2,loc='upper center',bbox_to_anchor=(.52,.016),
               columnspacing=2.2,handletextpad=.65,fontsize=7.8)
    save(fig,'gaia_sensitivity')


if __name__=='__main__':make()
