"""Curvature in astrometry and in the response to a wider image mask."""
from charts import *

def remask():
    measured=load('curvature_main').query('label=="field"')
    linear=load('refit_comparison').query('variant=="base"')
    final=load('boundary_results').query('scope=="all"')
    rows=[
        ('Gaia positions',measured,INK,'D'),
        ('AL mask, one step',linear.query('role=="field" and limit==.2'),TEAL,'o'),
        ('AL, stricter cut',linear.query('role=="field" and limit==.08'),TEAL,'o'),
        ('AL, iterated',final.query('analysis=="nonlinear"'),TEAL,'o'),
        ('Across scan, iterated',final.query('analysis=="AC"'),ORANGE,'s'),
        ('AL, scaled controls',linear.query('role=="control" and limit==.2'),BLUE,'^')]
    fig,axes=plt.subplots(1,2,figsize=(7.42,2.66))
    fig.subplots_adjust(left=.28,right=.978,wspace=.155,top=.842,bottom=.208)
    for j,(ax,qty) in enumerate(zip(axes,('first','second'))):
        ax.set_axisbelow(True)
        ax.grid(axis='x',lw=.5,color=LIGHT)
        ax.axvline(0,c=SOFT,lw=.8,zorder=.8)
        ax.axhline(4.5,color=GRAY,lw=.5,zorder=.6)
        ax.set_xlim(-735,465)
        ax.set_xticks(np.arange(-600,401,200))
        ax.set_ylim(-.55,len(rows)-.45)
        ax.set_yticks([])
        ax.spines['left'].set_visible(False)
        title(ax,'ab'[j],['Preceding field','Following field'][j],1.063)
        for i,(name,stats,c,mark) in enumerate(rows):
            r=stats[stats.quantity==qty]
            assert len(r)==1
            z=r.iloc[0];y=len(rows)-i-1
            assert z.lo<z.coefficient<z.hi and z.lo>-735 and z.hi<465
            ax.plot([z.lo,z.hi],[y,y],lw=1.7,c=c,zorder=2)
            ax.scatter([z.coefficient],[y],s=42,marker=mark,edgecolor='white',linewidth=.75,color=c,zorder=3)
            if j==0:
                ax.text(-.79,y,name,ha='left',va='center',fontsize=8.2,transform=ax.get_yaxis_transform(),color=c)
                ax.text(-.069,y,str(int(z.n)),ha='right',va='center',fontsize=8.1,transform=ax.get_yaxis_transform(),color=SOFT)
        if j==0:
            ax.text(-.79,1.063,'Measurement',transform=ax.transAxes,va='bottom',ha='left',fontsize=8.4,color=INK,fontweight='bold')
            ax.text(-.069,1.063,'Stars',transform=ax.transAxes,va='bottom',ha='right',fontsize=8.15,color=SOFT)
    fig.text(.626,.025,r'Coefficient of $(g-4)^2$  ($\mu$as mag$^{-2}$)',ha='center',fontsize=8.75)
    write(fig,'remask')

if __name__=='__main__':remask()
