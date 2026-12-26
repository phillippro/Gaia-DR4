"""Use the two fitted Fourier coefficients to check phase as well as amplitude."""
from envelope import *
from rv_band import prepare,EPOCH
def main():
    v=read('velocities')
    bands=read('rv_band')
    # Same fits, with errors measured from the centre of each bootstrap disk.
    records=[]
    for name,f in bands.groupby('case',sort=False):
        t,H,y,w,_,_=prepare(v,name,np.random.default_rng(24))
        for row in f.itertuples():
            phase=2*np.pi*(t-EPOCH)/row.days
            X=np.c_[H,np.cos(phase),np.sin(phase)]
            b=np.linalg.lstsq(w[:,None]*X,y*w,rcond=None)[0][-2:]
            check(np.linalg.norm(b),row.K)
            records.append(dict(case=name,days=row.days,cosine=b[0],sine=b[1],radius=row.radius,
                 K_fit=row.K,K95=row.K95,inradius=row.radius-row.K))
    a=pd.DataFrame(records)
    save('rv_disks',a)
    print(a.groupby('case').agg(min_inradius=('inradius','min'),max_K95=('K95','max')).round(6))
    base=a.query("case=='standard'").set_index('days')
    assert base.inradius.min()>0
    # Both signs of the line-of-sight velocity are possible for the same AL orbit.
    b=base.loc[DAYS]
    k=590.*np.sin(np.deg2rad(48.))/(DAYS*KFACTOR)
    expected=k*np.array([np.cos(np.deg2rad(311.)),-np.sin(np.deg2rad(311.))])
    sep=min(np.linalg.norm(expected-sign*np.array([b.cosine,b.sine])) for sign in (-1,1))
    print('At 385.2 d, central K, distance from centre, radius:',k,sep,b.radius)
    w=read('witnesses')
    f=base.loc[w.period]
    u=np.deg2rad(w.u_deg.values)
    dot=np.abs(f.cosine.values*np.cos(u)-f.sine.values*np.sin(u))
    length=np.sqrt(np.maximum(0.,f.K_fit.values**2+w.K.values**2-2*w.K.values*dot))
    cap=dot+np.sqrt(np.maximum(0.,f.radius.values**2-f.K_fit.values**2+dot**2))
    w['K95']=f.K95.values
    w['distance']=length
    w['radius']=f.radius.values
    w['phase_ceiling']=cap
    w['inside']=(length<=f.radius.values+1e-8)
    assert np.all((w.K<=w.phase_ceiling+1e-8)==w.inside)
    assert w.query('K_limit==0').inside.all()
    save('rv_witnesses',w)
    # Bracket a stronger, discrete problem. Every zero-K template satisfies
    # the observed standard pointwise disks. Every member of the disks is
    # inside the wider 5 m/s set. Use only grid points for the disk problem.
    assert a.K95.max()<5.
    profiles=read('profiles')
    result=[]
    for tag in TAGS:
        for alpha in (590.,350.):
            for half in (0.,5.8,11.6):
                q=profiles[(profiles.tag==tag)&(profiles.alpha==alpha)&((profiles.days-DAYS).abs()<half+1e-7)]
                lo=q[q.K_limit==5].fixed_low.min()
                hi=q[q.K_limit==0].upper.min()
                assert lo<=hi
                result.append(dict(tag=tag,alpha=alpha,half_width=half,grid_points=len(q)//3,
                          lower=lo,upper=hi,width=hi-lo))
    save('rv_grid_bracket',result)
    print(pd.DataFrame(result).round(5).to_string(index=False))
if __name__=='__main__':main()
