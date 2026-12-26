"""Refine any inconclusive cases from deleting a Hipparcos group."""
from envelope import *
from common import loss_mesh
from hipparcos import records,weighted,score
from audit_geometry import direct
from scipy.optimize import minimize

def refine(g,h,c,r):
    H,y,_=weighted(h,'group')
    z=g[r.tag+'_held'].values
    L=operator(g,c.loc[r.tag].nuisance)
    s=-1 if r.i_deg==0 else 1
    def angles(x):
        p,phi,f,k=x
        i=np.arcsin(p*KFACTOR*k/590.)
        return (np.pi-i if s==1 else i),np.pi/2-phi+s*f,f
    def costs(x):
        v=direct(g,x[0],590.,*angles(x))[0]
        u=direct(h,x[0],590.,*angles(x))[0]
        return np.array([(rms(z-L@v)/rms(z))**2-1.,(rms(y-H@u)/rms(y))**2-1.])
    best=r.high_max_fraction
    xbest=[r.day,np.deg2rad(90.-r.node_deg),0.,0.,best]
    check(max(costs(xbest[:4])),best)
    for k in (5.,0.):
        for u in np.arange(6)*np.pi/6:
            x=[r.day,np.deg2rad(90.-r.node_deg),u,k,best]
            sol=minimize(lambda v:v[-1],x,method='SLSQP',bounds=[(373.6,396.8),(-8.,8.),(-7.,7.),(0.,5.),(-.1,.1)],
               constraints=[dict(type='ineq',fun=lambda v:v[-1]-costs(v[:4]))],options=dict(ftol=1e-12,maxiter=200))
            q=costs(sol.x[:4])
            if max(q)<best:
                xbest=sol.x;best=max(q)
    print(r.tag,'new example',best,flush=True)
    lower=r.low_max_fraction
    if best>=0:
        # For cells whose coarse bound allows a common gain refine in both
        # dimensions. Every cell with positive lower bound is kept in the audit.
        low=np.inf
        for dr in (1,-1):
            for p,q in zip((3736,3794,3852,3910),(3794,3852,3910,3968)):
                grid=np.arange(p*2,q*2+1)/20.
                def limits(x,m):
                    one=loss_mesh(Geometry(g,'base',x,custom=L),z,dr,590.,5.,m)[0]
                    two=loss_mesh(Geometry(h,'base',x,custom=H),y,dr,590.,5.,m)[0]
                    return np.maximum(one,two).min(1)
                val=limits(grid,1024)
                if (val>0.).any():low=min(low,val[val>0].min())
                for j in np.flatnonzero(val<=0.):
                    ref=limits(np.linspace(grid[j],grid[j+1],17),8192)
                    low=min(low,ref.min())
        lower=max(lower,low)
    assert lower<=best+1.e-8
    status='cannot' if lower>0 else 'example' if best<0 else 'unresolved'
    a=angles(xbest[:4])
    w=direct(h,xbest[0],590.,*a)[0]
    q=costs(xbest[:4])
    check(q[1],score(h,'group',w)/score(h,'group',0.)-1.)
    return dict(case=r.case,tag=r.tag,result=status,low_max_fraction=lower,high_max_fraction=best,day=xbest[0],
                i_deg=np.rad2deg(a[0]),node_deg=np.rad2deg(a[1])%360,u_deg=np.rad2deg(a[2])%360,K=xbest[3],
                gaia_fraction=q[0],hip_fraction=q[1])
def main():
    g,c=get()
    tab=read('influence')
    h=records()
    out=[]
    for r in tab[tab.result=='unresolved'].itertuples():
        j=int(r.case.split('_')[1])
        out.append(refine(g,h[h.group!=j].reset_index(drop=True),c.set_index('tag'),r))
    save('influence_refined',out)
    print(pd.DataFrame(out).round(7).to_string(index=False))
if __name__=='__main__':main()
