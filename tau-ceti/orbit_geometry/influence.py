"""Explore dependence of the simultaneous sign test on individual Hipparcos groups.

Keep Gaia fixed. Delete each accepted Hipparcos satellite orbit in turn, recompute
the leave-group forecasts from scratch and repeat the common-track check.
"""
from envelope import *
from hipparcos import records,weighted,score
from common import loss_mesh
from audit_geometry import direct
def run():
    g,c=get()
    a,k=590.,5.
    # The complement already fails on Gaia alone, independently of Hipparcos.
    b=read('bounds').query('alpha==590 and K_limit==5 and half_width==11.6')
    names=b[b.upper_excess<0].tag.tolist()
    assert set(names)==set(b[b.lower_excess<=0].tag)
    idx=c.set_index('tag')
    h=records()
    cases={'full':h,'restore_27':records(True)}
    cases.update({'drop_'+str(z):h[h.group!=z].reset_index(drop=True) for z in np.unique(h.group)})
    mats={key:weighted(d,'group')[:2] for key,d in cases.items()}
    lower={};upper={};best={}
    for first,last in zip((3736,3794,3852,3910),(3794,3852,3910,3968)):
        grid=np.arange(first*2,last*2+1)/20
        for s in (-1,1):
            stage={z:Geometry(g,z,grid) for z in c.nuisance.unique()}
            gaia={tag:loss_mesh(stage[idx.loc[tag].nuisance],g[tag+'_held'].values,s,a,k,1024) for tag in names}
            for case,d in cases.items():
                A,r=mats[case]
                L=Geometry(d,'base',grid,custom=A)
                lo,hi=loss_mesh(L,r,s,a,k,1024)
                for tag,(l,u) in gaia.items():
                    key=case,tag
                    lower[key]=min(lower.get(key,np.inf),np.maximum(lo,l).min())
                    q=np.maximum(hi,u)
                    j,v=np.unravel_index(q.argmin(),q.shape)
                    if q[j,v]<upper.get(key,np.inf):
                        upper[key]=q[j,v]
                        best[key]=grid[j],s,2*np.pi*v/1024
        print('Hipparcos influence through',last/10,flush=True)
    out=[]
    for key,(day,s,phi) in best.items():
        case,tag=key
        inc,node=(180. if s>0 else 0.),(90.-np.rad2deg(phi))%360.
        sky=lambda A:direct(A,day,a,*np.deg2rad([inc,node,0.]))[0]
        d=cases[case]
        gg=g[tag+'_held'].values
        gq=(rms(gg-operator(g,idx.loc[tag].nuisance)@sky(g))/rms(gg))**2-1.
        hq=score(d,'group',sky(d))/score(d,'group',0.)-1.
        eg=max(gq,hq)
        check(upper[key],eg)
        l,u=lower[key],upper[key]
        status='cannot' if l>0 else 'example' if u<0 else 'unresolved'
        out.append(dict(case=case,tag=tag,n=len(d),groups=d.group.nunique(),result=status,low_max_fraction=l,
                   high_max_fraction=u,day=day,i_deg=inc,node_deg=node,gaia_fraction=gq,hip_fraction=hq))
    t=pd.DataFrame(out)
    save('influence',t)
    ref=read('common_tracks').query("alpha==590 and fit=='group'").set_index('tag')
    for r in t[t['case']=='full'].itertuples():check([r.low_max_fraction,r.high_max_fraction],ref.loc[r.tag,['low_max_fraction','high_max_fraction']].astype(float))
    q=t[t['case'].str.startswith('drop_')]
    print(q.groupby(['tag','result']).size())
    print(t[t['case']=='restore_27'][['tag','result','low_max_fraction','high_max_fraction']].round(5).to_string(index=False))
if __name__=='__main__':run()
