"""Plot published marginal estimates for the overlap with Espinoza-Retamal et al. Table B2."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

base=Path(__file__).resolve().parent/'results'
def load(f):
    with (base/(f+'.csv')).open(newline='') as src:
        return list(csv.DictReader(src))
fits=[r for r in load('published_joint_fits') if r['obliquity_in_screen']=='1']
angles=[r for r in load('angle_measurements') if r['catalogue']=='TEPCat mirror' and r['lambda_deg']]
fits.sort(key=lambda r:-float(r['min_tilt_deg']))
assert len(fits)==12
navy,teal,amber,fg,grid='#162e43','#067b7b','#a74b1b','#486176','#e1e8ec'
fig=plt.figure(figsize=(11.4,7.6),facecolor='white')
def txt(x,y,s,size=11,c=navy,**opts):
    fig.text(x,y,s,fontsize=size,color=c,**opts)
txt(.042,.937,'Stellar obliquity and the tilt between planetary orbits',20,weight='bold')
txt(.042,.891,'12 systems with measured spin–orbit angles and published Gaia DR4 + radial velocity fits',12,fg)
a=fig.add_axes([.183,.202,.353,.575])
b=fig.add_axes([.592,.202,.257,.575])
txt(.042,.812,'Host',11,weight='bold')
txt(.183,.812,'Projected stellar obliquity  λ',11,weight='bold')
txt(.592,.812,'Minimum orbital tilt  ΔI',11,weight='bold')
txt(.959,.812,r'Outer mass ($M_\mathrm{J}$)',10.2,ha='right',weight='bold')
for ax,lim,ticks in [(a,(-161,117),[-150,-100,-50,0,50,100]),(b,(-1,42),[0,10,20,30,40])]:
    ax.set(xlim=lim,ylim=(11.5,-.5),yticks=[],xticks=ticks)
    ax.set_xticklabels([str(v).replace('-','−')+'°' for v in ticks])
    ax.tick_params(axis='x',length=0,labelsize=10.5,colors=fg,pad=8)
    ax.grid(axis='x',color=grid,lw=.8,zorder=-1)
    ax.axvline(0,color='#9bafbc',lw=1.15)
    for side in ax.spines.values():side.set_visible(False)
for j in range(13):
    y=.202+.575*(1-j/12)
    fig.add_artist(Line2D([.042,.959],[y,y],transform=fig.transFigure,c=grid,lw=.7))
for j,f in enumerate(fits):
    h=f['host']
    r,=[r for r in angles if r['host']==h]
    y=.202+.575*(1-(j+.5)/12)
    txt(.042,y,'π Men' if h=='HD 39091' else h,11.1,va='center',weight='medium')
    for ax,col,k,lo,hi,row in [(a,teal,'lambda_deg','minus_lambda','plus_lambda',r),
                                (b,navy,'min_tilt_deg','min_tilt_deg_minus','min_tilt_deg_plus',f)]:
        v=float(row[k])
        ax.errorbar(v,j,xerr=[[float(row[lo])],[float(row[hi])]],fmt='o',color=col,
                    markersize=6.3,elinewidth=1.55,capsize=3,zorder=4)
    mass=float(f['M_Mj'])
    txt(.943,y,f'{mass:.2f}',11,amber if mass>=13 else navy,va='center',ha='right',
        weight='bold' if mass>=13 else 'normal')
txt(.042,.113,'A small minimum tilt allows larger true tilts because the inner orbit’s node is generally unknown.',11.2,weight='medium')
txt(.042,.077,'Bars show reported uncertainties. Orange masses have medians ≥13 Jupiter masses. The sample includes brown dwarf candidates.',9.6,fg)
txt(.042,.041,'Sources  ·  TEPCat preferred values via SOCat  ·  Espinoza-Retamal et al. (2026), Table B2  ·  Literature screen, 28 December 2026',9.3,fg)
fig.savefig(base/'geometry.png',dpi=180)
