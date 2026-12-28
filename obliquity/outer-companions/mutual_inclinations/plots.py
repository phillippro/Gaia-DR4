"""Figures for the observed and modeled obliquity comparisons."""
from common import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator
import sys
ink,sub,navy,teal,orange,grid='#102f45','#475f6e','#235376','#00736c','#ba5727','#dae5eb'
plt.rcParams.update({'font.size':10.5,'font.family':'DejaVu Sans','axes.spines.top':False,
                    'axes.spines.right':False,'savefig.facecolor':'white','axes.labelcolor':ink})
def text(f,x,y,s,z=10.5,c=ink,b=False,**kw):
    return f.text(x,y,s,fontsize=z,color=c,weight='bold' if b else 'normal',**kw)
def line(f,x,x2,y):f.add_artist(Line2D([x,x2],[y,y],transform=f.transFigure,color=grid,lw=1))
def axis(a):
    a.tick_params(axis='both',length=0,pad=7,labelsize=10,colors=sub)
    for d in ['left','bottom']:a.spines[d].set_color(grid)
def chart(pre='astro'):
    a0=build_joint();pl=[r for r in a0 if r['planetary']]
    sims={r['case']:r for r in read(R/'perturbations.csv') if r['method']=='published_minimum'}
    sims.update({r['variant']:r for r in read(R/(pre+'_draw_correlations.csv'))})
    sims['mass']=[r for r in read(R/(pre+'_mass_checks.csv')) if r['subset']=='draw_mass_below13'][0]
    f=plt.figure(figsize=(14,7),facecolor='white')
    text(f,.04,.919,'Do tilted planetary orbits accompany tilted stellar spins?',21,ink,True)
    text(f,.04,.862,'Gaia DR4   /   The available measurements permit a positive trend, but they also permit no correlation.',12,sub)
    line(f,.04,.965,.821)
    text(f,.04,.76,'A    Published orbits for nine planet pairs',13.6,ink,True)
    text(f,.04,.715,'Gaia + radial velocities, outer mass median below 13 Jupiter masses',10.1,sub)
    text(f,.544,.76,'B    Correlation after propagating uncertainty',13.6,ink,True)
    text(f,.544,.715,'Median rank correlation with central 68% and 95% of draws',10.1,sub)
    a=f.add_axes([.085,.235,.392,.418])
    a.set_xlim(-4,161);a.set_ylim(-.4,43)
    a.set_xticks([0,30,60,90,120,150]);a.set_yticks([0,10,20,30,40])
    a.grid(axis='y',color=grid,lw=.75);a.set_axisbelow(True);axis(a)
    a.set_xlabel('Absolute projected stellar obliquity  |λ|  (°)',labelpad=10)
    a.set_ylabel('Minimum mutual inclination  (°)',labelpad=10)
    loc={'HAT-P-2':(5,26),'HD 39091':(37,30.5),'HAT-P-11':(106,35),'WASP-8':(140,15),
      'K2-232':(9,1.02),'HAT-P-17':(39,3.4),'KELT-6':(55,8.8),'HD 118203':(43,13.3),'WASP-22':(34,19)}
    for r in pl:
        h=r['host'];x=r['abs_lambda'];y=r['tilt_min']
        k,l=loc[h]
        color=teal if not r['benchmark'] else orange
        a.errorbar(x,y,yerr=[[r['tilt_lo']],[r['tilt_hi']]],color=color,ecolor=color,alpha=.9,
            capsize=3,elinewidth=1.3,fmt='o',markersize=7.2,mec='white',mew=.85,zorder=3)
        t=a.annotate('π Men' if h=='HD 39091' else h,(x,y),xytext=(k,l),fontsize=9.7,color=ink,
                  ha='center' if h in ['WASP-8','K2-232'] else 'left',va='center',zorder=4,
                  arrowprops=dict(arrowstyle='-',color='#8da4b0',shrinkA=2,shrinkB=5,lw=.8))
        t.set_path_effects([pe.withStroke(linewidth=3.2,foreground='white')])
    xx=f.add_axes([.704,.235,.208,.418])
    axis(xx);xx.spines['left'].set_visible(False);xx.set_xlim(-.82,.92);xx.set_ylim(5.7,-.8)
    xx.set_yticks([]);xx.set_xticks([-.75,-.5,-.25,0,.25,.5,.75]);xx.set_xticklabels(['−.75','−.5','−.25','0','.25','.5','.75'])
    xx.set_xlabel('Spearman rank correlation  ρ',labelpad=10)
    xx.axvline(0,color='#b66946',ls='--',lw=1.4)
    key=['planets','giant_planet_pairs','all_mass','reference','mass','shared25']
    labels=['Nine planet pairs','Without benchmarks','All 12 companions','16 motion signals','Mass < 13 M$_J$ per draw','Shared noise model']
    ys=[0,.88,1.76,3.18,4.06,4.94]
    f.text(.544,.66,'PUBLISHED ORBITS',color=teal,fontsize=9,weight='bold')
    f.text(.544,.448,'GAIA ONLY',color=navy,fontsize=9,weight='bold')
    for j,(name,k,y) in enumerate(zip(labels,key,ys)):
        t=sims[k];v=[float(t[l]) for l in ['q025','q16','q50','q84','q975']]
        c=teal if j<3 else navy
        xx.plot([v[0],v[4]],[y,y],color=c,lw=1.25);xx.plot([v[1],v[3]],[y,y],color=c,lw=5.2,solid_capstyle='round')
        xx.plot(v[2],y,'o',color='white',mec=c,ms=6.5,mew=2)
        xx.text(-.768,y,name,transform=xx.get_yaxis_transform(),color=ink,va='center',ha='left',fontsize=10.3)
        xx.text(1.06,y,f'{v[2]:.2f}'.replace('-','−'),transform=xx.get_yaxis_transform(),va='center',ha='left',color=c,weight='bold')
    line(f,.04,.965,.124)
    text(f,.04,.074,'Orange marks the two benchmark systems. Bars show published tilt errors.',9.4,sub)
    text(f,.04,.036,'Unknown orbital nodes allow the true mutual inclinations to be larger.',9.4,sub)
    text(f,.544,.074,'Draws describe the observed hosts. They exclude population sampling error.',9.4,sub)
    text(f,.544,.036,'Gaia-only signals have uncertain companion masses and orbital periods.',9.4,sub)
    f.savefig(R/'correlation.png',dpi=175);plt.close(f)
def gaia(pre='astro'):
    rows=sorted(read(R/(pre+'_orbits.csv')),key=lambda r:abs(float(r['lambda_deg'])))
    f=plt.figure(figsize=(12.5,8.75))
    text(f,.038,.935,'Where Gaia alone constrains the orbital tilt',20.5,ink,True)
    text(f,.038,.886,'16 hosts with nonannual motion, ordered by the projected spin–orbit angle of the inner planet',12,sub)
    line(f,.04,.963,.855)
    a=f.add_axes([.225,.193,.46,.60])
    axis(a);a.set_xlim(-1,80);a.set_ylim(len(rows)-.45,-.65)
    a.set_xticks(range(0,81,10));a.set_yticks([])
    a.spines['left'].set_visible(False)
    a.grid(axis='x',color=grid,lw=.8);a.set_axisbelow(True)
    a.set_xlabel('Minimum mutual inclination  (°)',labelpad=10)
    for x,l,ha in [(.04,'Host','left'),(.188,'|λ|','right'),(.225,'Orbit fits','left'),(.777,'Tilt (°)','center'),(.92,'P(M < 13 Mⱼ)','center')]:
        text(f,x,.813,l.replace('Mⱼ','M$_J$'),10.7,ink,True,ha=ha)
    for j,r in enumerate(rows):
        y=.193+.60*(len(rows)-.45-j)/(len(rows)+.2)
        lo,med,hi,best,p=[float(r[k]) for k in ['tilt16','tilt50','tilt84','best_fit_min','frac_mass_below13']]
        c=teal if r['beyond_acc']=='1' else navy
        a.plot([lo,hi],[j,j],lw=2.6,color=c,solid_capstyle='round')
        a.scatter([med],[j],s=45,facecolors=c,edgecolors='white',zorder=4)
        a.scatter([best],[j],s=54,marker='x',color=orange,lw=1.6,zorder=5)
        text(f,.04,y,r['host'],10.4,c,True,va='center')
        text(f,.188,y,f"{abs(float(r['lambda_deg'])):g}°",10.4,ink,ha='right',va='center')
        text(f,.777,y,f'{med:.1f}  [{lo:.1f}, {hi:.1f}]',10,ink,ha='center',va='center')
        text(f,.92,y,'<1%' if p<.01 else '>99%' if p>.99 else f'{p:.0%}',10,ink,ha='center',va='center')
    line(f,.04,.963,.109)
    text(f,.04,.067,'Dots show medians with 16th–84th percentiles. Orange crosses show the original best fits. Teal marks signals beyond a smooth acceleration.',9.6,sub)
    text(f,.04,.031,'Mass probabilities assume one dark companion and the stated priors. Long trends may also arise from stars or instrumental effects.',9.6,sub)
    f.savefig(R/'gaia_only.png',dpi=160);plt.close(f)
if __name__=='__main__':
    tag='quick' if '--draft' in sys.argv else 'astro'
    chart(tag);gaia(tag)
