"""Curvature by field, and hours-apart differences on matched physical CCDs."""
from external import primary, matrix, huber
from scans import *
from scipy.stats import spearmanr
from levels import central
import itertools
def paired(t,v,d):
    # Every comparison has identical hardware in both telescopes.
    m=d[(d.gate==4)&d.sat]
    p=m.pivot(index='idx',columns='af',values='al').reindex(v.index).to_numpy()
    ci=m.pivot(index='idx',columns='af',values='ci').reindex(v.index).to_numpy()
    a=v['year'].values
    f=v.fov.values
    x=v[SKY[:2]].values
    h=np.diff(a)*365.25*24
    x=x/np.linalg.norm(x,axis=1)[:,None]
    unique=~v.duplicated(['sid','year'],keep=False).values
    k=np.where((h>0)&(h<5)&(np.diff(v.sid)==0)&unique[:-1]&unique[1:]&(np.diff(v.row)==0)&
               (np.diff(f)!=0)&((x[:-1]*x[1:]).sum(1)>np.cos(np.deg2rad(1.))))[0]
    i,j=np.where(f[k]==1,k,k+1),np.where(f[k]==1,k+1,k)
    use=(t.role.values[v.sid.values[i]]=='field')&(t.G.values[v.sid.values[i]]<5)
    i=i[use];j=j[use]
    assert (v.sid.values[i]==v.sid.values[j]).all() and (v.row.values[i]==v.row.values[j]).all()
    # r2 - r1 per AF strip, then median over exact matches from that row.
    z=p[j]-p[i]
    trip=v.sid.values[i]
    results=[];detail=[]
    for selection,ok in [('matched',np.ones_like(z,bool)),
            ('conservative',(ci[i]>=100)&(ci[j]>=100)&(ci[i]<1900)&(ci[j]<1900)
             &(np.arange(9)[None,:]>0)&~((v.row.values[i,None]==3)&(np.arange(9)[None,:]==8)))]:
        r=np.where(ok,z,np.nan)
        n=np.isfinite(r).sum(axis=1)
        q=n>=5
        diff=np.nanmedian(r[q],axis=1)
        part=pd.DataFrame(dict(sid=trip[q],first=v.transit_id.values[i[q]],second=v.transit_id.values[j[q]],
                               n=n[q],diff=diff,mean=np.nanmean(r[q],axis=1),hours=24*365.25*(a[j[q]]-a[i[q]]),
                               row=v.row.values[i[q]],r1=v.rate.values[i[q]],r2=v.rate.values[j[q]],selection=selection))
        detail.append(part)
        for subset,w in [('all',part),('first1',part[part.hours>0]),('first2',part[part.hours<0])]:
            summary=w.groupby('sid').agg(pairs=('n','size'),nccd=('n','sum'),delta=('diff','median'),strip_mean=('mean','median'),
                               rate_mean=('r1','mean'),rate_other=('r2','mean'),med_hour=('hours','median'))
            summary=summary[summary.pairs>=5]
            results.append(summary.reset_index().assign(selection=selection,order=subset))
    detail=pd.concat(detail,ignore_index=True)
    assert (detail.n>=5).all()
    save('paired_transits',detail)
    return save('paired_stars',pd.concat(results,ignore_index=True).join(t[['G','nu','g_model','source_id']],on='sid'))

def fit(q,names,kind='base',B=500,seed=19837,scale=150.):
    a=q.reset_index(drop=True)
    g=a.G if kind=='catalog' else a.g_model
    X=matrix(g,a.nu)
    if kind in ('interact','rate'):
        X=np.c_[X[:,:-1],(g-4.)*(a.nu-1.5),X[:,-1]]
    if kind=='rate':
        X=np.c_[X[:,:-1],a.rate_mean,a.rate_other,X[:,-1]]
    # Scaling improves conditioning and leaves the fitted physical coefficients invariant.
    norm=np.mean(X*X,axis=0)**.5
    X0=X.copy()
    X=X/norm
    y=a[names].values.astype(float)
    n=len(y);m=X.shape[1]
    assert np.isfinite(X).all() and np.isfinite(y).all()
    rng=np.random.default_rng(seed)
    W=np.vstack([np.ones(n),rng.multinomial(n,np.ones(n)/n,size=B)])
    result=[];draws={}
    XX=(X[:,:,None]*X[:,None,:]).reshape(n,m*m)
    for key,out in zip(names,y.T):
        XY=X*out[:,None]
        ridge=1e-10*np.eye(m)
        def solve(w):return np.linalg.solve((w@XX).reshape(-1,m,m)+ridge,(w@XY)[:,:,None])[:,:,0]
        beta=solve(W)
        for j in range(75):
            # Refit all members of a star bootstrap jointly for speed.
            raw=abs(out-beta@X.T)
            w=W*np.minimum(1.,scale/np.maximum(raw,1.e-15))
            z=solve(w)
            err=np.max(abs(z-beta),axis=1)
            beta=z
            if np.quantile(err,.999)<2.e-5 and err[0]<1.e-5:break
        # Resolve slow reweighting in a few poorly constrained draws
        # (especially the 19-star reverse-order subset). Repeat whole
        # stars here, since sqrt(weight)*residual changes the Huber cutoff.
        from scipy.optimize import least_squares
        slow=np.flatnonzero(err>.01)
        for z in slow:
            ix=np.repeat(np.arange(n),W[z].astype(int))
            J=X[ix];y0=out[ix]
            sol=least_squares(lambda b:J@b-y0,beta[z],jac=lambda b:J.copy(),
                f_scale=scale,loss='huber',max_nfev=500,ftol=1e-11,xtol=1e-11)
            assert sol.success
            beta[z]=sol.x
        vals=beta/norm
        if scale==150.:
            np.testing.assert_allclose(vals[0],huber(X0,out),atol=.18,rtol=2.e-5)
        draws[key]=vals[:,-1]
        result.append(dict(quantity=key,n=n,coefficient=vals[0,-1],lo=np.quantile(vals[1:,-1],.025),
                            hi=np.quantile(vals[1:,-1],.975),B=B,iterations=j+1,polished=len(slow),large_change_before_polish=int(sum(err>1.)),
                            gmin=g.min(),gmax=g.max()))
    if 'first' in names and 'second' in names:
        b=draws['second']-draws['first']
        z=abs(draws['second'])-abs(draws['first'])
        for key,arg in [('coefficient_difference',b),('difference_in_size',z)]:
            result.append(dict(quantity=key,n=n,coefficient=arg[0],lo=np.quantile(arg[1:],.025),
                               hi=np.quantile(arg[1:],.975),B=B,gmin=g.min(),gmax=g.max()))
    return result

def curves(part='main'):
    if part=='main':
        star,v,d=read()
        pairs=paired(star,v,d)
        t=star.merge(primary(),on='source_id',how='left',validate='1:1')
        df=load('levels').merge(t[['sid','G','g_model','role','nu','primary','harmonic','multiple','blend_n','multipeak_n','ruwe']],on='sid')
        df=df[(df.role=='field')&(df.G<5)]
        q=df.query('selection=="sat"').copy()
        groups=[('field',q,'base',2000,150.),('catalog',q,'catalog',500,150.),('interaction',q,'interact',500,150.),
            ('Huber60',q,'base',400,60.),('Huber400',q,'base',400,400.),('G3up',q[q.G>=3],'base',500,150.),
            ('under4',q[q.G<4],'base',500,150.),('primary',q[q.primary==True],'base',500,150.),
            ('secondary',q[q.primary==False],'base',500,150.),
            ('no_multi',q[(q.multiple==0)&(q.harmonic<.1)&(q.multipeak_n==0)&(q.blend_n==0)],'base',500,150.),
            ('consistent',q[abs(q.G-q.g_model)<.1],'base',500,150.),
            ('moderate_color',q[(q.nu>=1.35)&(q.nu<=1.65)],'base',500,150.),
            ('previous',load('previous_fits').query('status=="ok"'),'base',1200,150.)]
        groups.extend((sel,df[df.selection==sel],'base',400,150.)
            for sel in ['strict','avoid_CI','sat_free_color','sat_curve','low_rate','high_rate','early','late'])
    else:
        groups=[('fresh',load('fresh_fits').query('status=="ok"'),'base',1000,150.)]
    names=['common','delta','first','second','single']
    allrows=[]
    for label,a,kind,B,scale in groups:
        rows=fit(a,names,kind,B,scale=scale)
        print(label,len(a),[round(z['coefficient'],2) for z in rows[:4]],flush=True)
        allrows.extend(dict(label=label,**r) for r in rows)
    if part=='main':
        for (sel,order),g in pairs.groupby(['selection','order']):
            kind='matched' if sel=='matched' else 'restricted'
            for spec in (['base','rate'] if order=='all' else ['base']):
                key=kind+'_'+order+('_rate' if spec=='rate' else '')
                rr=fit(g,['delta','strip_mean'],spec,1200 if key=='matched_all' else 500)
                for r in rr:allrows.append(dict(label=key,pairs=g.pairs.sum(),ccds=g.nccd.sum(),**r))
                print(key,len(g),g.pairs.sum(),[round(r['coefficient']) for r in rr])
    s=save('curvature_'+part,allrows)
    print(s.query('label in ["field","matched_all","previous","fresh"]').round(2).to_string(index=False))
if __name__=='__main__':curves(sys.argv[1] if len(sys.argv)>1 else 'main')
