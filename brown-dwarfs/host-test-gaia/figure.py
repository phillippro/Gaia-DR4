"""Comparison of fitted host and the stellar-reflex profile at 277.59 days."""
from pathlib import Path
import csv
import numpy as np
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
OUT=Path(__file__).resolve().parent/'output'
def read(name):
    with (OUT/name).open() as f:return list(csv.DictReader(f))
def plot():
    fg='#142e42';gray='#475d70';teal='#006d68';rust='#b1492d';pale='#dce5e8'
    mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':10.5,'axes.spines.top':False,'axes.spines.right':False,
                         'axes.spines.left':False,'axes.spines.bottom':False,'text.color':fg,'xtick.color':gray,'ytick.color':fg})
    fig=plt.figure(figsize=(13.4,6.3),facecolor='white')
    fig.text(.055,.92,'HD 206893    /    FIXED PERIOD OF 277.59 DAYS',color=teal,weight='bold',size=11)
    fig.text(.054,.841,'Gaia limits the star’s wobble but leaves the host uncertain',size=21,weight='bold')
    fig.text(.055,.785,'56 measured scans of star A from October 2014 to December 2019',color=gray,size=12)
    a=fig.add_axes([.08,.21,.365,.438])
    b=fig.add_axes([.655,.21,.31,.438])
    for ax in [a,b]:
        ax.set_axisbelow(True)
        ax.tick_params(axis='both',length=0,pad=7)
    a.grid(axis='y',color=pale,linewidth=.8)
    b.grid(axis='x',color=pale,linewidth=.8)
    fig.text(.055,.696,'How much can star A move?',weight='bold',size=14)
    fig.text(.508,.696,'Which host fits better?',weight='bold',size=14)
    profile=read('profile.csv')
    x=np.array([float(row['axis_mas']) for row in profile])*1000
    y=np.array([float(row['delta']) for row in profile])
    a.plot(x,y,color=teal,lw=2.5)
    fixed=read('fixed.csv')
    def lookup(key,h):
        return next(r for r in fixed if r['case']==key and r['host']==h)
    now=1000*float(lookup('gaia','A')['A_axis_mas'])
    before=1000*float(lookup('original','A')['A_axis_mas'])
    for point,label,color,dx,dy in [(now,'With Gaia',teal,-23,11),(before,'Earlier fit',rust,-47,2)]:
        yd=np.interp(point,x,y)
        a.scatter(point,yd,color=color,s=58,zorder=3,edgecolor='white',lw=1)
        a.annotate(label+'\n%.1f μas'%point,(point,yd),xytext=(point+dx,yd+dy),weight='bold',color=color,fontsize=10,
              arrowprops=dict(arrowstyle='-',color=color,shrinkB=5))
    a.set_xlim(0,140);a.set_ylim(-3,60)
    a.set_xticks([0,25,50,75,100,125])
    a.set_xlabel('Stellar reflex semimajor axis (μas)',labelpad=11)
    a.set_ylabel('Increase in fit score with Gaia',labelpad=12)
    names=['Earlier fit','With Gaia positions','With Gaia RVs too','Omit July 2023','Omit June 2025']
    cases=['original','gaia','gaia_rvs','omit_jul23','omit_jun25']
    b.axvline(0,color=gray,lw=1.1)
    for k,tag in enumerate(cases):
        delta=float(lookup(tag,'A')['score'])-float(lookup(tag,'B')['score'])
        col=teal if delta>0 else rust
        b.plot([0,delta],[k,k],lw=2.4,color=col,alpha=.6)
        b.scatter(delta,k,s=46,color=col,zorder=3)
        b.text(delta+.7*np.sign(delta),k,'%+.2f'%delta,ha='left' if delta>0 else 'right',va='center',color=col,weight='bold',size=10)
    b.set_yticks(range(5),names)
    b.set_ylim(4.5,-1);b.set_xlim(-12,13)
    b.set_xticks([-10,-5,0,5,10])
    b.text(-6,-.72,'Star A',weight='bold',color=rust,ha='center')
    b.text(6,-.72,'Brown dwarf B',weight='bold',color=teal,ha='center')
    b.set_xlabel('Score for A − score for B',labelpad=11)
    fig.text(.055,.055,'All fits include the known orbits, relative imaging and HARPS velocities. Each omission removes one GRAVITY position from the Gaia astrometry fit.',size=10,color=gray)
    fig.savefig(OUT/'comparison.png',dpi=160)
    fig.savefig(OUT/'comparison.pdf')
if __name__=='__main__':plot()
