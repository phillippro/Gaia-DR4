"""Main figure. Panel A is observational. Panel B is forward simulation."""
from reduce import R,csvread
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.ticker import NullLocator
from matplotlib.lines import Line2D
plt.rcParams.update({'font.size':10,'font.family':'DejaVu Sans','axes.spines.top':False,'axes.spines.right':False})
ink='#132e45';blue='#1a576c';muted='#455d6d';pine='#006a62';gray='#dbe4e8'
def main():
    f=plt.figure(figsize=(13.4,6.45),facecolor='white')
    f.text(.035,.924,'Stellar obliquity and long-period astrometric motion',fontsize=21,weight='bold',color=ink)
    f.text(.036,.864,'Gaia DR4    /    262 hosts    /    5 of 74 with |λ| > 30° and 11 of 188 with |λ| ≤ 30° passed the motion screen.',color=muted,fontsize=12)
    f.add_artist(Line2D([.036,.967],[.826,.826],color=gray,lw=1))
    f.text(.036,.765,'A    Odds of a motion flag',color=ink,weight='bold',fontsize=14)
    f.text(.036,.716,'Larger versus smaller projected obliquity',color=muted,fontsize=10.5)
    f.text(.616,.765,'B    Simulated detection efficiency',color=ink,weight='bold',fontsize=14)
    f.text(.616,.716,'Fraction passing the same motion screen',color=muted,fontsize=10.5)
    a=f.add_axes([.211,.235,.235,.423])
    info={r['model']:r for r in csvread(R/'association.csv')}
    keys=['primary','angle20','angle40','hot_giants','adjust_age_metallicity','no_known_stellar_companion','stronger_noise','curvature_only']
    label=['Main sample','20° threshold','40° threshold','Hot giants','Age + metallicity','No known stellar pair','Stronger noise test','Beyond acceleration']
    a.set_xscale('log');a.set_xlim(.07,11);a.set_ylim(7.6,-.6)
    a.set_xticks([.1,.25,.5,1,2,4,10]);a.set_xticklabels(['0.1','0.25','0.5','1','2','4','10'])
    a.xaxis.set_minor_locator(NullLocator());a.set_yticks([])
    a.axvline(1,color='#b45d28',linewidth=1.5,linestyle='--')
    for j,(key,title) in enumerate(zip(keys,label)):
        r=info[key]
        lo,med,hi=[float(r[k]) for k in ('lo95','OR','hi95')]
        col=pine if j==0 else blue
        a.text(-.74,j,title,va='center',ha='left',transform=a.get_yaxis_transform(),fontsize=10.3,
               color=col,fontweight='bold' if j==0 else 'normal')
        a.plot([lo,hi],[j,j],lw=2.8 if not j else 1.6,solid_capstyle='round',color=col)
        a.plot(med,j,'o',markersize=8 if not j else 6.5,mec='white',mew=.8,c=col)
        a.text(1.04,j,f'{med:.2f}  [{lo:.2f}, {hi:.2f}]',va='center',transform=a.get_yaxis_transform(),fontsize=9.5,
              color=col,fontweight='bold' if j==0 else 'normal')
    a.tick_params(axis='x',colors=muted,length=0,pad=8);a.spines['left'].set_visible(False);a.spines['bottom'].set_color(gray)
    a.set_xlabel('Odds ratio with 95% credible interval',color=ink,fontsize=10.5,labelpad=9)
    b=f.add_axes([.681,.235,.276,.42])
    sb=[r for r in csvread(R/'sensitivity_summary.csv') if r['sample']=='primary']
    vals=np.array([float(r['fraction_flagged']) for r in sb]).reshape(6,4)[::-1]
    cmap=LinearSegmentedColormap.from_list('tone',['#f0f5f7','#b8ded9','#69b3b2','#1e7a7c','#0a4058'])
    b.imshow(vals,vmin=0,vmax=1,cmap=cmap,aspect='auto')
    for (j,k),v in np.ndenumerate(vals):
        b.text(k,j,f'{v:.0%}',va='center',ha='center',color='white' if v>.62 else ink,weight='bold',fontsize=11)
    b.set_xticks(range(4));b.set_xticklabels(['1','2','4','8'])
    b.set_yticks(range(6));b.set_yticklabels(['20','13','10','5','3','1'])
    b.set_xticks(np.arange(.5,3),minor=True);b.set_yticks(np.arange(.5,5),minor=True)
    b.grid(which='minor',lw=2,color='white')
    for p in b.spines.values():p.set_visible(False)
    b.tick_params(which='both',length=0,pad=8,colors=muted)
    b.set_xlabel('Period bin center (years)',color=ink,labelpad=9,fontsize=10.5)
    b.set_ylabel('Companion mass (Jupiter masses)',color=ink,labelpad=10,fontsize=10.5)
    f.add_artist(Line2D([.036,.967],[.117,.117],color=gray,lw=1))
    f.text(.036,.063,'Motion flags include unresolved trends. Every interval shown spans equal odds.',color=muted,fontsize=9.5)
    f.text(.616,.063,'Each bin spans a factor of two in orbital period.',color=muted,fontsize=9.5)
    f.savefig(R/'obliquity.png',dpi=165)
    plt.close(f)
if __name__=='__main__':main()
