"""Necessary and sufficient checks for simultaneous improvement.

For each coarse cell retain a lower bound on each individual fractional loss
and then take their maximum. Compare this against a common face-on example at
a vertex. A negative upper bound proves feasibility. A positive lower bound
proves infeasibility. Neither conclusion requires forming a joint likelihood.
"""
from envelope import *
from hipparcos import records,weighted,score
from audit_geometry import direct

def loss_mesh(g,e,s,a,k,m):
    P=g.grid
    C,U=g.mats[s]
    theta=np.arange(m)*2*np.pi/m
    c,t=np.cos(theta),np.sin(theta)
    r=e/np.sqrt(g.N)
    r2=r@r
    D,F=g.D[s],g.D[-s]
    b,f=D.swapaxes(1,2)@r,F.swapaxes(1,2)@r
    p=b[:,0,None]*c+b[:,1,None]*t
    u=C[:,0,0,None]*c**2+C[:,1,1,None]*t**2+2*C[:,0,1,None]*(c*t)
    q=a**2*u-2*a*p
    len1=f[:,0,None]-a*(U[:,0,0,None]*c+U[:,0,1,None]*t)
    len2=f[:,1,None]-a*(U[:,1,0,None]*c+U[:,1,1,None]*t)
    H=hcap(np.minimum(P+g.step,P[-1]),a,k)
    relax=q+2*H[:,None]*np.minimum(0.,p-a*u-np.hypot(len1,len2))
    diff=np.hypot(C[:,0,0]-C[:,1,1],2*C[:,0,1])
    cross=np.linalg.norm(U,ord=2,axis=(1,2))
    angle_pad=(a*a*diff+a*(np.linalg.norm(b,axis=1)+H*cross))*(np.pi/m)**2
    lo=relax-angle_pad[:,None]-g.period_allowance(np.sqrt(r2),a)
    # Min of the four vertex bounds in every cell, including phi wraparound.
    bar=np.minimum(lo[1:],lo[:-1])
    return np.minimum(bar,np.roll(bar,-1,axis=1))/r2,q/r2

def run(m=1024,step=2):
    g,c=get()
    h=records()
    idx=c.set_index('tag')
    hs={x:weighted(h,x)[:2] for x in ('global','group')}
    values={tag:g[tag+'_held'].to_numpy() for tag in c.tag}
    values.update({f'H_{x}':b[1] for x,b in hs.items()})
    basis={z:operator(g,z) for z in c.nuisance.unique()}
    trials=[]
    for name in list(c.tag)+['both_external','both_freeAL','both_raw']:
        if name.startswith('both_'):
            model={'both_external':'visits','both_freeAL':'visits_freeAL','both_raw':'raw'}[name]
            gg=['median_'+model,'weighted_'+model]
        else:gg=[name]
        for group in ('global','group'):
            trials.append((name,group,gg+['H_'+group]))
    out=[]
    for a in (590.,350.):
        low={};high={};tracks={}
        for left,right in zip((3736,3794,3852,3910),(3794,3852,3910,3968)):
            grid=np.arange(left*step,right*step+1)/(10.*step)
            geo={z:Geometry(g,z,grid) for z in c.nuisance.unique()}
            geo.update({'H_'+x:Geometry(h,'base',grid,custom=v[0]) for x,v in hs.items()})
            for s in (-1,1):
                mesh={}
                for tag,y in values.items():
                    form=tag if tag.startswith('H_') else idx.loc[tag].nuisance
                    mesh[tag]=loss_mesh(geo[form],y,s,a,5.,m)
                for name,mode,terms in trials:
                    key=(name,mode)
                    lower=np.maximum.reduce([mesh[z][0] for z in terms]).min()
                    upper=np.maximum.reduce([mesh[z][1] for z in terms])
                    i,j=np.unravel_index(upper.argmin(),upper.shape)
                    low[key]=min(low.get(key,np.inf),lower)
                    if upper[i,j]<high.get(key,np.inf):
                        high[key]=upper[i,j]
                        tracks[key]=(grid[i],s,2*np.pi*j/m)
                del mesh
            print('Joint',a,left,right,flush=True)
        for name,mode,terms in trials:
            k=(name,mode)
            l,u=low[k],high[k]
            assert l<=u+1.e-8
            answer='cannot' if l>0 else 'example' if u<0 else 'unresolved'
            day,s,angle=tracks[k]
            i=0. if s<0 else 180.
            node=(90.-np.rad2deg(angle))%360
            vg=direct(g,day,a,*np.deg2rad([i,node,0.]))[0]
            vh=direct(h,day,a,*np.deg2rad([i,node,0.]))[0]
            # Recompute with the direct sky formula and verify the example.
            losses=[]
            for z in terms[:-1]:
                e=values[z]
                losses.append((rms(e-basis[idx.loc[z].nuisance]@vg)/rms(e))**2-1.)
            hh=score(h,mode,vh)/score(h,mode,0.)-1.
            check(max(losses+[hh]),u,1.e-8)
            out.append(dict(tag=name,fit=mode,alpha=a,K_limit=5,period_step=1/(step*10),
                    angles=m,low_max_fraction=l,high_max_fraction=u,result=answer,day=day,i_deg=i,node_deg=node,
                    u_deg=0.,K=0.,gaia_max_fraction=max(losses),hip_fraction=hh))
        print('completed',a,flush=True)
    save('common_tracks',out)
    tab=pd.DataFrame(out)
    print(tab.groupby(['alpha','fit','result']).size())
    print(tab.query("fit=='group' and (alpha==590 or tag in @TAGS)")[['tag','alpha','result','low_max_fraction','high_max_fraction']].round(5).to_string(index=False))
if __name__=='__main__':run()
