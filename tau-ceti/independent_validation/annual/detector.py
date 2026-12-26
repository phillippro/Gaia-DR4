"""Paired CCD and faint-field diagnostics. See Detector_plan.md."""
from analyze import (np,pd,load,save,OUT,TRIALS,TAU,METHODS,close,
                     describe,project,rms,ROWS,wave)
from detector_extract import BASIS
S=421107

def robust(x,y):
    """Batch IRLS with Huber clipping at 1.345 estimated standard deviations."""
    def solve(w):
        xt=x.swapaxes(1,2)*w[:,None,:]
        return np.linalg.solve(xt@x,xt@y[:,:,None])[:,:,0]
    b=solve(np.ones(y.shape))
    for _ in range(120):
        r=y-(x@b[:,:,None])[:,:,0]
        scale=np.median(abs(r-np.median(r,axis=1)[:,None]),axis=1)*1.4826
        w=np.minimum(1.,1.345*np.maximum(scale[:,None],1.e-6)/np.maximum(abs(r),1.e-12))
        c=solve(w)
        if np.max(abs(b-c))<1.e-7:
            return c
        b=c
    return b

def design(a):
    return np.c_[np.ones(len(a)),a.phot_g_mean_mag-3.31,a.bp_rp-1.045]

def geometry(al):
    X=al[ROWS].to_numpy()
    q=project(X)
    M=np.eye(len(X))-q@q.T
    d=M@np.ones(len(al))
    u=project(M@wave(al,[385.2])[0])
    k=u@(u.T@d)
    return d/(d@d),k/(k@k),k@k/(d@d)

def rank_corr(x,y):
    return np.corrcoef(pd.Series(x).rank(),pd.Series(y).rank())[0,1]

def paired():
    v=load('simultaneous')
    t=load('training')
    h=load('sample')
    tr=design(t)
    xt=design(h)
    rng=np.random.default_rng(S)
    tridx=rng.integers(len(t),size=(TRIALS,len(t)))
    groups=load('selection').set_index('source_id').split.to_dict()
    groups[TAU]='target'
    take=rng.integers(25,size=(TRIALS,25))
    assert len(h)==26 and h.iloc[-1].source_id==TAU
    rows=[]
    for (name,source),a in v.groupby(['contrast','source_id']):
        yc=a.difference.to_numpy()
        u,k,eta=geometry(a)
        e=a[BASIS].to_numpy()
        bias=a.bias.to_numpy()
        # ||T||_F <= sqrt(2) for a projected circular orbit of unit radius.
        bound=590.*np.sqrt(2.)*np.linalg.norm(e,axis=1)
        # Check the actual residual contrasts with sign changes by time group.
        g=a.groupby('group',sort=True).difference.agg(['count','sum'])
        loo=(yc.sum()-g['sum'])/(len(yc)-g['count'])
        se=np.sqrt((len(g)-1)*np.mean((loo-loo.mean())**2))
        rows.append(dict(contrast=name,source_id=source,split=groups[source],
          visits=len(a),groups=len(g),mean_diff=yc.mean(),se=se,rms=rms(yc),bias_fit=u@yc,
          annual_fit=k@yc,eta=eta,max_orbit=bound.max(),mean_orbit_bound=590.*np.sqrt(2.)*np.linalg.norm(e.mean(axis=0)),
          max_bias=200*np.max(abs(bias)),mean_bias=200.*bias.mean(),annual_bias=200.*k@bias,
          annual_orbit_bound=590.*np.sqrt(2.)*np.linalg.norm(k@e)))
    table=pd.DataFrame(rows)
    assert len(rows)==168 and table.visits.min()>=10
    catalog=pd.concat([t,h],ignore_index=True).set_index('source_id')
    for key in ['phot_g_mean_mag','bp_rp']:
        table[key]=table.source_id.map(catalog[key])
    results=[]
    for name in sorted(v.contrast.unique()):
        idx=table[table.contrast==name].set_index('source_id')
        assert set(idx.index)==set(catalog.index)
        y=idx.loc[t.source_id,'mean_diff'].values
        b=robust(tr[None],y[None])[0]
        boot=np.vstack([robust(tr[j],y[j]) for j in np.array_split(tridx,20)])
        q=np.quantile(boot,[.025,.975],axis=0)
        med0=np.median(y)
        observed=idx.loc[h.source_id,'mean_diff'].values
        pred=xt@b
        d=observed[:-1]
        p=pred[:-1]
        adv=np.abs(d-med0)-np.abs(d-p)
        draw=np.abs(d-np.median(y[tridx],axis=1)[:,None])-np.abs(d-boot@xt[:-1].T)
        combo=np.median(np.take_along_axis(draw,take,axis=1),axis=1)
        info=describe(adv,combo)
        bounds=np.quantile(boot@xt[-1],[.025,.975])
        table.loc[table.contrast==name,'prediction']=design(idx)@b
        results.append(dict(contrast=name,zero=b[0],G=b[1],C=b[2],G_lo=q[0,1],G_hi=q[1,1],
             C_lo=q[0,2],C_hi=q[1,2],raw_mae=np.median(abs(d)),train_median=med0,
             common_mae=np.median(abs(d-med0)),predicted_mae=np.median(abs(d-p)),
             spearman=rank_corr(d,p),tau_observed=observed[-1],tau_jackknife=idx.loc[TAU,'se'],
             tau_pred=pred[-1],tau_lo=bounds[0],tau_hi=bounds[1],**info))
    save('detector_stars',table)
    save('detector_model',results)
    print(pd.DataFrame(results).T.round(3).to_string())
    print('Maximum possible contrast from the injected orbit',table.max_orbit.max(),
          'and the common offset',table.max_bias.max())

def field():
    v=load('field')
    rows=[]
    for sid,a in v.groupby('source_id'):
        u,k,eta=geometry(a)
        for m in METHODS:
            y=a[m].to_numpy()
            rows.append(dict(method=m,source_id=sid,G=a.G.iloc[0],n=len(y),
                 ccd=a.accepted.sum(),gate4=a.m4.sum(),saturated=a.saturated.sum(),
                 eta=eta,offset=u@y,annual_direction=k@y,rms=rms(y)))
    z=pd.DataFrame(rows)
    save('field_results',z)
    a=z[z.method=='median']
    print('Field, G',a.G.min(),a.G.max(),'stars',len(a),'gate4',a.gate4.sum(),'ccds',a.ccd.sum(),
         'saturated',a.saturated.sum(),'eta',a.eta.median())
    print(z.groupby('method')[['offset','annual_direction']].median())
    print('Median absolute offset',np.median(abs(a.offset)),'median absolute projection',np.median(abs(a.annual_direction)))

if __name__=='__main__':
    paired()
    field()
