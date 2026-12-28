"""Sensitivity of a local masked position fit. These are numerical perturbations.

Nothing here is an estimate of a charge-loss fraction or a reproduction of IPD.
Each actual, unsaturated exposure provides its own local template. The solve
allows flux, constant background and two position shifts simultaneously.
"""
from pixels import bg_charge,files,vec,packages,loadpix
from scans import *
from levels import central
from scipy.interpolate import CubicSpline
from scipy.stats import spearmanr
from focal import vectorized_null
GRID=np.round(np.linspace(2.5,4.9,7),2)
RESPONSE=['ALwidth','ACwidth','ALtrail','ALspill','ALtailcore']
CHOICES=dict(main=(250000,False,False),low=(220000,False,False),high=(280000,False,False),
             uniform=(250000,True,False),spline=(250000,False,True))
SCALE=58920. # microarcsec/pixel
def prep(I,alt=False):
    center=I[:,1:-1,1:-1]
    up=I[:,:-2,1:-1]
    dn=I[:,2:,1:-1]
    lf=I[:,1:-1,:-2]
    rt=I[:,1:-1,2:]
    # Derivative with respect to positive translation is minus the spatial derivative.
    if not alt:
        dx=.5*(up-dn)
        dy=.5*(lf-rt)
    else:
        def grad(f,n,ax):
            idx=np.arange(n,dtype=float)
            return -CubicSpline(idx,f,axis=ax,bc_type='natural')(idx[1:-1],1)
        dx=grad(I,18,1)[:,:,1:-1]
        dy=grad(I,12,2)[:,1:-1,:]
    return [a.reshape(len(I),-1) for a in (center,up,dn,lf,rt,dx,dy)]

def solve(planes,thresh,weight_floor,uniform=False,checks=False):
    p,l,r,q,s,dx,dy=planes
    keep=(p<thresh)
    w=keep.astype(float)
    if not uniform:w/=np.maximum(0.,p)+weight_floor
    a=np.maximum(l-thresh,0.);b=np.maximum(r-thresh,0.)
    # On retained samples the centre excess is identically zero.
    R=.01*np.stack([.5*(l+r)-p,.5*(q+s)-p,l-p,.5*(a+b),a],axis=2)
    if checks:
        R=np.concatenate([R,np.stack([p*.0,dx*.004-dy*.001+p*.1+20.],axis=-1)],axis=-1)
    X=np.stack([p,np.ones_like(p),dx,dy],axis=2)
    # Diagonal preconditioner keeps translation, intensity and background comparable.
    column=np.sqrt((w[:,:,None]*X*X).sum(1))
    Z=X/np.maximum(column[:,None,:],1.e-12)
    H=np.swapaxes(Z*w[:,:,None],1,2)
    gram=H@Z
    n=keep.sum(1)
    good=(n>=32)&(np.linalg.det(gram)>1.e-7)
    out=np.full((len(p),R.shape[2]),np.nan)
    beta=np.linalg.solve(gram[good],(H@R)[good])/column[good,:,None]
    out[good]=beta[:,2,:]
    # With the central derivative, AL trail = symmetric spreading + translation.
    return out*SCALE,n,good

def sanity():
    rng=np.random.default_rng(628)
    x=np.arange(18)[None,:,None]-8.5
    y=np.arange(12)[None,None,:]-5.5
    clean=1.e5*(np.exp(-.2*x*x-.35*y*y)+.1*np.exp(-.3*(x-3)**2-.5*(y-2)**2))
    I=clean*rng.uniform(.9,1.1,size=(20,18,12))
    for alt in (False,True):
        P=prep(I,alt)
        thr=np.ones((len(I),1))*18000.
        S,n,good=solve(P,thr,100,checks=True)
        assert good.all()
        np.testing.assert_allclose(S[:,5],0.,atol=1.e-7)
        np.testing.assert_allclose(S[:,6],.004*SCALE,atol=1.e-6)
        if not alt:np.testing.assert_allclose(S[:,2]-S[:,0],SCALE*.01,atol=1.e-6)
        rev,_,_=solve(prep(I[:,::-1],alt),thr,100)
        np.testing.assert_allclose(rev[:,[0,1,3]],-S[:,[0,1,3]],atol=1.e-6)
        sym=.5*(I+I[:,::-1])
        even,_,_=solve(prep(sym,alt),thr,100)
        np.testing.assert_allclose(even[:,[0,1,3]],0.,atol=1.e-6)
        for j in range(3):
            p,l,r,q,s,dx,dy=[v[j] for v in P]
            use=p<thr[j,0]
            w=(np.maximum(p[use],0.)+100.)**-.5
            A=np.column_stack([p,np.ones_like(p),dx,dy])
            sol=np.linalg.lstsq(A[use]*w[:,None],.01*(.5*(l+r)-p)[use]*w,rcond=None)[0]
            np.testing.assert_allclose(sol[2]*SCALE,S[j,0],atol=1.e-7)
    print('Null, known displacement, reflections, symmetry and direct least squares passed.')

def controls(t,v,d):
    p=loadpix(True)
    # This needs only the 12 fainter-control packets, never any partial bright sample.
    assert set(packages()) >= set(t.loc[p.sid,'img'].unique())
    assert set(t.loc[p.sid,'img'].unique())>=set(k for k in packages() if k.startswith('dim'))
    xx=p[(t.role.values[p.sid]=='control')&(p.gateflags==0)&(p.af>1)&(~p.disagree)&(p['clip']==0)
         &np.isfinite(p.bg)&~v.peak.values[p.idx]&~v.blend.values[p.idx]].copy()
    assert (~d.sat.values[xx.ccd_index]).all()
    g=xx[['sid','idx','af','bg','peak_e','ccd_index']].join(v[['row','fov','g_ipd','transit_id']],on='idx')
    g['source_id']=t.source_id.values[g.sid]
    g['cell']=100*g.fov+10*g.row+g.af
    g=g.reset_index(drop=True)
    keys={(sid,tid,int(af)):i for i,(sid,tid,af) in enumerate(zip(g.source_id,g.transit_id,g.af))}
    assert len(keys)==len(g)
    I=np.full((len(g),18,12),np.nan)
    for k,ids in packages().items():
        if not k.startswith('dim'):continue
        for r in files(k,ids):
            sid=r['source_id'];tid=r['transit_id']
            ns=vec(r,'n_samp_ac')*vec(r,'n_samp_al')
            bounds=np.r_[0,np.cumsum(ns[1:]).astype(int)]
            obs=vec(r,'af19_samples')
            for af in range(2,10):
                j=keys.get((sid,tid,af))
                if j is not None:I[j]=obs[bounds[af-1]:bounds[af]].reshape(18,12)
    assert np.isfinite(I).all()
    np.testing.assert_allclose(I.max((1,2)),g.peak_e,atol=.01)
    return g,I

def experiment(g,I,variants):
    Y=I-bg_charge(g.bg.values)[:,None,None]
    results={};valid=[]
    for name in variants:
        cap,uniform,spline=CHOICES[name]
        A=np.empty((len(g),len(GRID),len(RESPONSE)))
        nobs=np.empty((len(g),len(GRID)))
        for start in range(0,len(g),480):
            use=slice(start,start+480)
            P=prep(Y[use],spline)
            for i,G in enumerate(GRID):
                factor=10.**(.4*(g.g_ipd.values[use]-G))
                # Solve in input-flux units using transformed threshold and noise floor.
                threshold=cap/factor[:,None]
                floor=100./factor[:,None]
                A[use,i],nobs[use,i],ok=solve(P,threshold,floor,uniform)
        complete=np.isfinite(A).all((1,2))
        if not spline:np.testing.assert_allclose(A[complete,:,2]-A[complete,:,0],.01*SCALE,atol=1.e-6)
        valid.append(complete)
        print(name,'eligible',len(complete),'covered',complete.sum(),'minimum retained',int(nobs.min()),'of 160')
        results[name]=(A,nobs)
    keep=np.logical_and.reduce(valid)
    return keep,results

def summarize(g,result,variant):
    r,nobs=result
    keys=['sid','source_id','fov']
    y=g[keys].copy()
    cols=[]
    for j,G in enumerate(GRID):
        for a,model in enumerate(RESPONSE):
            cols.append(model+str(j));y[cols[-1]]=r[:,j,a]
    u=y.groupby(keys)[cols].median()
    s=g.groupby(keys).agg(n=('af','size'),passes=('idx','nunique'))
    z=u.join(s)
    z=z[(z.n>=5)&(z.passes>=3)].reset_index()
    count=z.groupby('sid').size()
    z=z[z.sid.isin(count[count==2].index)].sort_values(['sid','fov'])
    curves=[];stat=[];records=[]
    X=np.column_stack([np.ones(len(GRID)),GRID-4.,(GRID-4.)**2])
    for model in RESPONSE:
        d=z[[model+str(j) for j in range(len(GRID))]].values
        y=np.linalg.lstsq(X,d.T,rcond=None)[0]
        p=z[keys+['n','passes']].assign(model=model,variant=variant,b0=y[0],b1=y[1],b2=y[2])
        records.append(p)
        for f,x in [('first',d[::2]),('second',d[1::2]),('delta',d[1::2]-d[::2]),('common',.5*(d[1::2]+d[::2]))]:
            xx=np.linalg.lstsq(X,x.T,rcond=None)[0]
            for i,G in enumerate(GRID):
                curves.append(dict(model=model,variant=variant,field=f,G=G,**central(x[:,i])))
            stat.append(dict(model=model,variant=variant,field=f,**central(xx[2])))
    return pd.DataFrame(curves),pd.DataFrame(stat),pd.concat(records,ignore_index=True)

def detector(g,r):
    records=[]
    for j,G in enumerate(GRID):
        a=g[['cell','sid']].copy()
        a[RESPONSE]=r[:,j]
        p=a.groupby(['cell','sid'])[RESPONSE].median().groupby(level='cell').median().reset_index()
        records.append(p.assign(G=G))
    return pd.concat(records,ignore_index=True)

def run():
    sanity()
    t,v,d=read()
    g,I=controls(t,v,d)
    print('Observed clean reference images',len(g),'stars',g.sid.nunique(),flush=True)
    keep,variants=experiment(g,I,list(CHOICES))
    print('Common input set',keep.sum(),flush=True)
    coverage=g.groupby(['sid','source_id','fov']).size().rename('all').reset_index()
    coverage=coverage.merge(g[keep].groupby(['sid','source_id','fov']).size().rename('complete').reset_index(),
                            on=['sid','source_id','fov'],how='left')
    save('mask_input',coverage)
    parts=[]
    for var,(r,n) in variants.items():
        series,stat,records=summarize(g[keep],(r[keep],n[keep]),var)
        if var=='main':save('mask_cells',detector(g[keep],r[keep]))
        parts.append((series,stat,records))
    for key,col in zip(['mask_response','mask_curvature','mask_stars'],zip(*parts)):
        x=save(key,pd.concat(col,ignore_index=True))
        if key=='mask_curvature':
            print(x[x.variant=='main'].pivot(index='model',columns='field',values='median').round(1))
            print(x[x.field=='second'].pivot(index='model',columns='variant',values='median').round(1))
if __name__=='__main__':run()
