"""Test the RV proxy on CLS injections with identical target and orbital elements.

Use only for sensitivity. The archived survey used its own search and vetting.
"""
from search import *
from intact import limits

def domain(z):
    return (z['a']>=1)&(z['a']<10)&(z['m']>=.3)&(z['m']<20)

def replay():
    z=load(D/'california_trials.npz')
    d=load(D/'california_design.npz')
    for k in ('idx','trial'):np.testing.assert_array_equal(d[k],z[k])
    assert ((d['tp']>=0.)&(d['tp']<=z['p'])).all()
    assert np.all(d['K']>0) and np.all(z['e']<1.)
    stars=read(D/'california.csv')
    store=Store()
    start=time.monotonic()
    use=domain(z)
    pgrid=grid()
    out=[]
    for j,r in enumerate(stars):
        idx=int(r['idx'])
        assert idx==j
        sel=np.flatnonzero((z['idx']==j)&use)
        p=z['p'][sel]
        e=z['e'][sel]
        w=d['omega'][sel]
        ph=C*((REF-d['tp'][sel])%p)/p
        i=int(r['star'])
        assert store.rows[i]['source_key']==r['name'] and store.rows[i]['primary']=='CLS'
        v=store.rvdata(i)
        t=v['day']
        off,_=rvdesign(t,v['ch'],v['activity'])
        err=np.hypot(v['err'],float(store.cal[i]['jitter']))
        # Same Keplerian velocity, noise draw, and timestamps across comparisons.
        # The CLS velocity table is in full JD. Use the archived tp modulo P.
        wave=orbital(t[:,None],p,e,w,ph)[2]*d['K'][sel]/err[:,None]
        g=rng('cls-replay',r['name'])
        white=g.normal(size=wave.shape)
        _,k=np.unique(np.floor(t/70.),return_inverse=True)
        red=white*np.sqrt(.65)+np.sqrt(.35)*g.normal(size=(k.max()+1,len(p)))[k]
        y0=(v['y']/err)[:,None]
        all_y=np.column_stack((white+wave,red+wave,y0+wave,y0))
        measure=find(t,err,off,all_y,None,None,pgrid)
        a={'row':sel.astype('i4')}
        for key in ['rv_stat','rv_p','signal']:
            for label,values in zip(('independent','correlated','intact'),np.split(measure[key][:-1],3)):
                a[label+'_'+key]=values
            a['control_'+key]=np.full(len(sel),measure[key][-1])
        out.append(a)
        if j%100==0:print('CLS',j+1,'of',len(stars),'elapsed',round(time.monotonic()-start,1),flush=True)
    ans={k:np.concatenate([r[k] for r in out]) for k in out[0]}
    np.testing.assert_array_equal(ans['row'],np.flatnonzero(use))
    assert all(np.isfinite(x).all() for x in ans.values())
    np.savez_compressed(R/'cls_replay.npz',**ans)
    print(len(ans['row']),'paired injections in',round(time.monotonic()-start,1),'seconds',flush=True)

if __name__=='__main__':replay()
