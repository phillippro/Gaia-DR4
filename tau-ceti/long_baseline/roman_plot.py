"""Display the Roman conditional upper envelope and modeled time-dependent S/N."""
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.lines import Line2D
from matplotlib.ticker import NullLocator
from pathlib import Path

HERE = Path(__file__).resolve().parent/'work'/'imaging'/'roman'
INK, GREY, LITE = '#153044','#425B6A','#DCE6E8'
TEAL, BLUE, RED = '#00766F','#345CAD','#B24720'
MODES=['NFB1_HLC','WFB1_SPC','WFB4_SPC']
COLORS=[BLUE,TEAL,RED]
LABELS=['575 nm narrow','575 nm wide','825 nm wide']


def main():
    s = pd.read_csv(HERE/'summary.tsv',sep='\t').set_index('mode').loc[MODES]
    curves = pd.read_csv(HERE/'noise.tsv',sep='\t')
    bands = pd.read_csv(HERE/'bands.tsv',sep='\t').set_index('wavelength')
    orbit = pd.read_csv(HERE.parent/'nominal.tsv',sep='\t').iloc[0]
    plt.rcParams.update({'font.family':'DejaVu Sans','text.color':INK,'axes.labelcolor':GREY,
                         'font.size':11,'xtick.color':GREY,'ytick.color':GREY,
                         'axes.spines.right':False,'axes.spines.left':False,'axes.spines.top':False,
                         'axes.spines.bottom':False})
    fig=plt.figure(figsize=(14.,7.45),facecolor='white')
    fig.text(.048,.935,'τ CETI   /   ROMAN CORONAGRAPH',color=TEAL,fontsize=11,weight='bold')
    fig.text(.048,.867,'Even a favorable viewing angle leaves a Neptune too faint',fontsize=22,weight='bold')
    fig.text(.048,.822,'The circular model has a 15.96-year period and a 5.89 AU radius. We used the brightest phase at each separation, allowing any tilt.',fontsize=11.6,color=GREY)
    a=fig.add_axes([.11,.256,.454,.45])
    b=fig.add_axes([.696,.256,.264,.45])
    for ax in (a,b):
        ax.tick_params(length=0,pad=7)
        ax.set_axisbelow(True)
    a.set_title('Model sensitivity and maximum planet brightness',fontsize=13.0,loc='left',weight='bold',pad=20)
    a.set_xlim(.05,1.72)
    a.set_ylim(1.1e-11,7.6e-9)
    a.set_yscale('log')
    a.set_yticks([2.e-11,1.e-10,5.e-10,2.e-9])
    a.set_yticklabels(['2 × 10⁻¹¹','10⁻¹⁰','5 × 10⁻¹⁰','2 × 10⁻⁹'])
    a.yaxis.set_minor_locator(NullLocator())
    a.set_xticks(np.arange(.2,1.7,.2))
    a.set_xlabel('Projected separation (arcsec)',labelpad=9)
    a.set_ylabel('Planet / star flux ratio',labelpad=7)
    a.grid(axis='y',color=LITE)
    a.axvspan(orbit.rho_min,orbit.rho_max,color='#DFE8EA',zorder=0)
    a.text((orbit.rho_min+orbit.rho_max)/2,4.8e-9,'Best-fit\norbit',va='center',ha='center',fontsize=9.7,color=GREY)
    for key,c in zip(MODES,COLORS):
        t=curves[curves['mode']==key].sort_values('rho')
        a.plot(t.rho.values,t.sat_5sigma.values,color=c,lw=2.7)
    alpha=np.linspace(0.,np.pi/2,501)
    phase=(np.sin(alpha)+(np.pi-alpha)*np.cos(alpha))/np.pi
    for wave,c,x,y in [(575,TEAL,.19,1.75e-10),(825,RED,.19,2.72e-11)]:
        a.plot(orbit.rho_max*np.sin(alpha),bands.loc[wave,'full']*phase,lw=2.1,ls=(0,(5,2)),color=c)
        a.text(x,y,f'Neptune at {wave} nm',color=c,weight='bold',fontsize=10.2,
               bbox=dict(fc='white',ec='none',pad=.5))
    a.text(.55,3.2e-9,'Solid curves show the best 5σ limits\nfor long exposures in each mode.',color=GREY,fontsize=10.)
    b.set_title('Best signal in 100 hours',loc='left',fontsize=13.,weight='bold',pad=20)
    b.grid(axis='x',color=LITE)
    b.set_xlim(0.,5.4)
    b.set_ylim(-.65,2.65)
    b.set_xticks(np.arange(6))
    b.set_yticks([2,1,0])
    b.set_yticklabels(['575 nm\nnarrow','575 nm\nwide','825 nm\nwide'])
    b.set_xlabel('Signal-to-noise ratio',labelpad=9)
    b.axvline(5.,color=INK,lw=1.55,ls='--')
    b.text(4.85,2.44,'Detection threshold',ha='right',va='center',fontsize=10.,color=INK)
    for k,(key,c) in enumerate(zip(MODES,COLORS)):
        y=2-k
        x=s.loc[key,'max_snr100']
        b.barh(y,x,color=c,height=.39)
        b.text(x+.13,y,f'{x:.2f}',va='center',fontsize=12,weight='bold',color=c)
    legend=[Line2D([0],[0],lw=3,color=c,label=l) for l,c in zip(LABELS,COLORS)]
    fig.legend(handles=legend,loc='center',bbox_to_anchor=(.49,.144),frameon=False,ncol=3,columnspacing=3.)
    fig.add_artist(Line2D([.048,.96],[.111,.111],transform=fig.transFigure,color=LITE))
    fig.text(.048,.068,'Optimistic Roman CGI model, V = 3.5 and one exozodi. A detection requires a planet curve above the limit for the same wavelength and angle.',fontsize=10.,color=GREY)
    fig.text(.048,.031,'The candidate remains unconfirmed. Wide-field operation is a scenario. Sources include roman-corgi/cgi_noise 1.4.0 and the NASA PDS Neptune spectrum.',fontsize=10.,color=GREY)
    fig.savefig(HERE/'roman.png',dpi=180)
    plt.close(fig)


if __name__=='__main__':
    main()
