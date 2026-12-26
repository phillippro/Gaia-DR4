"""Display the independent ExoFit figures without requiring the private package."""
from plots import *
from tables import tr,texname,write,num,gain
from kepler import sky
def main():
    f=tab('exofit_fits').query("model=='visits'")
    a=tab('exofit_points').query("model=='visits' and label=='Tau Ceti'")
    p=tab('exofit_tracks').query("model=='visits' and label=='Tau Ceti'")
    r=tab('orbits').query("label=='Tau Ceti'").iloc[0]
    vals=[]
    for row in f.itertuples():
        if row.method=='median' and vals:vals.append(r'\midrule')
        vals.append(tr(texname(row.label) if row.method=='median' else '',row.method.capitalize(),row.n,
                 num(row.alpha,3),num(row.inc,1),num(row.K,1),gain(1000*(row.plx9-row.plx5),0),
                 num(row.cv5,1),num(row.cv9,1),gain(row.cv5-row.cv9,1)))
    write('exosky',vals)
    fig=plt.figure(figsize=(7.16,3.09))
    u=fig.add_axes([.085,.168,.298,.680])
    v=fig.add_axes([.52,.168,.458,.680])
    for ax in [u,v]:
        ax.axhline(0,c='#ACC1CE',lw=.73,zorder=0)
        decorate(ax)
    u.axvline(0,c='#ACC1CE',lw=.73,zorder=0)
    angle=np.linspace(0.,2*np.pi,500)
    K=sky(*np.radians([r.inc,r.node,r.omega])).reshape(2,2)
    orbit=r.alpha*np.c_[np.cos(angle),np.sin(angle)]@K
    u.plot(orbit[:,0],orbit[:,1],color=RUST,ls='--',lw=1.29)
    for method,c in [('median',TEAL),('weighted',BLUE)]:
        z=p[p.method==method]
        d=a[a.method==method]
        u.plot(z.east.values,z.north.values,c=c,lw=1.29)
        u.scatter(d.east.values,d.north.values,s=5.6,c=c,ec='white',lw=.15,zorder=3)
    u.set_aspect('equal',adjustable='box')
    u.set_xlim(.66,-.66);u.set_ylim(-.66,.66)
    u.set_xticks([.5,0.,-.5]);u.set_yticks([-.5,0.,.5])
    u.set_xlabel('East (mas)');u.set_ylabel('North (mas)')
    d=a[a.method=='median'].sort_values('year')
    phase=((d.year.values-2017.5)*Y/r.P)%1.
    v.vlines(phase,d.five.values,d.orbit.values,color='#B1C5CD',lw=.7,zorder=1)
    v.scatter(phase,d.five.values,c=BLUE,edgecolors='white',lw=.4,s=16,zorder=3,label='Data')
    v.scatter(phase,d.orbit.values,marker='x',c=TEAL,lw=1.08,s=18,zorder=4,label='ExoFit')
    v.set_xlim(-.03,1.03);v.set_xticks([0,.25,.5,.75,1.]);v.xaxis.set_major_formatter(FuncFormatter(emdash))
    v.set_ylim(min(d.five.min(),d.orbit.min())-.123,max(d.five.max(),d.orbit.max())+.29)
    v.legend(loc='upper center',ncol=2,handletextpad=.26)
    v.set_xlabel('Phase from J2017.5 at 385.2 days')
    v.set_ylabel('Residual along scan (mas)')
    heading(u,'Apparent orbit of τ Ceti','a',1.027)
    heading(v,'Median CCD reduction','b',1.027)
    export(fig,'exosky','ExoFit astrometric solutions at the reported 385.2-day period')
if __name__=='__main__':main()
