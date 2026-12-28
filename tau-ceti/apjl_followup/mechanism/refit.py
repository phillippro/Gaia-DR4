"""Fit position differences between two masks in the actual Gaia windows.

The empirical PSF and subpixel origin below are deliberately independent of
the official model. They cannot give a DPAC centroid. Only compare two masks
on the very same image. Artificial masking of held-out controls is required
to quantify the estimator's own false displacement.
"""
from scans import *
from pixels import files,packages,vec,bg_charge
from mapping import linked
from external import matrix,huber
from masked import GRID
from levels import central
from curves import fit
from numpy.polynomial.legendre import legvander,legder,legval

def patches():
    t,v,d=read()
    a=linked(t,v,d)
    c=((a.role=='control')&(~a.sat)&(a['clip']==0))
    keep=(a.af>1)&(~a.peak)&(~a.blend)&(~a.disagree)&(a.gateflags==0)&np.isfinite(a.bg)&(c|((a.G<5)&a.sat))
    eligible=a[keep].copy()
    u=np.round(a.xLPC);w=np.round(a.zLPC)
    # Six AL samples on each side for dilation, three samples in AC.
    ok=keep&u.between(6,11)&w.between(3,8)
    m=a[ok][['idx','ccd_index','sid','source_id','role','af','row','fov','cell','G','g_ipd','nu','mu',
             'rate','year','fold','bg','clip','peak_e','flux','xLPC','zLPC']].copy()
    m['refx']=u[ok].astype(int);m['refz']=w[ok].astype(int)
    m['rx']=m.xLPC-m.refx;m['rz']=m.zLPC-m.refz
    m['tid']=v.transit_id.values[m.idx]
    m=m.sort_values(['cell','sid','idx']).reset_index(drop=True)
    out=[]
    for key,g in eligible.groupby('role'):
        h=m[m.role==key]
        out.append(dict(role=key,images=len(g),stars=g.sid.nunique(),central=len(h),n=h.sid.nunique()))
    save('refit_input',out)
    index={(s,tid,int(af)):(i,int(x),int(z)) for i,(s,tid,af,x,z) in enumerate(zip(m.source_id,m.tid,m.af,m.refx,m.refz))}
    assert len(index)==len(m)
    Y=np.full((len(m),13,7),np.nan,dtype='float32')
    peak=np.zeros(len(m))
    for k,ids in packages().items():
        for rec in files(k,ids):
            s=rec['source_id'];tid=rec['transit_id']
            n=(vec(rec,'n_samp_al')*vec(rec,'n_samp_ac'))[1:].astype(int)
            obs=vec(rec,'af19_samples')
            bounds=np.r_[0,n.cumsum()]
            for af in range(2,10):
                item=index.get((s,tid,af))
                if item is None:continue
                i,x,z=item
                im=obs[bounds[af-1]:bounds[af]].reshape(18,12)
                Y[i]=im[x-6:x+7,z-3:z+4]
                peak[i]=im.max()
        if k.endswith(('4','9','3')):print(k,len(m),flush=True)
    assert np.isfinite(Y).all()
    np.testing.assert_allclose(peak,m.peak_e.values,atol=.01)
    # The patch is cached only to accelerate sensitivity tests.
    pack('refit_index',m)
    np.savez_compressed(TMP/'refit_win.npz',Y=Y)
    return m,Y

def design(q,order,offset=0.):
    # Local polynomial response in subpixel position, plus low-order
    # departures with wavenumber, AC coordinate/rate and mission time.
    x=2*(q.rx.values+offset);z=2*q.rz.values
    def basis(u):
        a=legvander(u,order)
        da=np.column_stack([legval(u,2*legder(c)) for c in np.eye(order+1)])
        return a,da
    A,D=basis(x);B,E=basis(z)
    cov=[np.ones(len(q)),np.clip((q.nu.values-1.5)/.2,-2,2),q.rate.values,
       (q.mu.values-995.)/980.,q.year.values/2.75]
    terms=[]
    for k,c in enumerate(cov):
        degree=order if k==0 else (1 if order>=4 else 0)
        for i in range(degree+1):
            for j in range(degree+1-i):
                terms.append(np.array([A[:,i]*B[:,j],D[:,i]*B[:,j],A[:,i]*E[:,j]])*c)
    return np.stack(terms,axis=2)

def profile(q,I,n=4):
    X=design(q,n)
    moved=design(q,n,.01)
    ctrl=(q.role=='control').values
    inner=I[:,1:-1].reshape(len(q),-1)
    norm=inner.sum(1)
    assert (norm[ctrl]>0).all()
    Y=inner/norm[:,None]
    # Controls in each half get their template from the other half.
    # Real targets can use the entire unsaturated control sample.
    pred=np.empty((3,len(q),77));delta=np.empty_like(pred)
    sets=[(ctrl,~ctrl)]
    part=q.fold.values<2
    for take in [part,~part]:sets.append((ctrl&take,ctrl&~take))
    minimum=min([np.count_nonzero(fit) for fit,test in sets])
    assert minimum>25
    for train,test in sets:
        if not test.any():continue
        z=X[0,train]
        R=z.T@z
        # Fixed unit ridge. Leave the overall image unpenalized.
        reg=np.eye(len(R));reg[0,0]=0.
        co=np.linalg.solve(R+reg,z.T@Y[train])
        pred[:,test]=X[:,test]@co
        delta[:,test]=moved[:,test]@co
    np.testing.assert_allclose(pred[0].sum(1),1.,atol=1.e-6)
    np.testing.assert_allclose(pred[1:].sum(2),0.,atol=1.e-6)
    return pred,delta,minimum

def one_mask(I,threshold,P,uniform=False):
    # Nonlinear shifts are not iterated. Only the difference on the same
    # samples, image and initial position with a changed mask is of interest.
    U=I[:,1:-1].reshape(len(I),-1)
    local=U<threshold[:,None]
    large=local&(I[:,:-2].reshape(len(I),-1)<threshold[:,None])&(I[:,2:].reshape(len(I),-1)<threshold[:,None])
    X=np.stack([P[0],P[1],P[2],np.ones_like(U)],axis=2)
    data=[]
    # A model-independent variance approximation, floored to protect the tails.
    w0=np.ones_like(U) if uniform else 1./np.maximum(U+100.,100.)
    for use in [local,large]:
        w=w0*use
        n=use.sum(1)
        scale=np.maximum(np.sqrt((w[:,:,None]*X**2).sum(1)),1.e-10)
        Z=X/scale[:,None,:]
        H=np.swapaxes(Z*w[:,:,None],1,2)
        R=H@Z
        good=(n>=24)&(np.linalg.det(R)>1.e-7)
        b=np.full((len(I),4),np.nan)
        b[good]=np.linalg.solve(R[good],(H[good]@U[good,:,None]))[:,:,0]/scale[good]
        b[b[:,0]<=0]=np.nan
        a=b[:,1:3]/b[:,:1]
        data.append(np.column_stack([a,n]))
    x,z=data
    return x[:,0],z[:,0],np.maximum(abs(x[:,:2]),abs(z[:,:2])).max(1),x[:,2]-z[:,2]

def test():
    # A known small translation and a perfect PSF give no *differential*
    # displacement despite differently sized masks.
    X=np.arange(13)[None,:,None]-6.
    Z=np.arange(7)[None,None,:]-3.
    I=1.e6*np.exp(-.3*X**2-.45*Z**2)
    u=I[:,1:-1]
    P=np.stack([u,.6*X[:,1:-1]*u,.9*Z*u]).reshape(3,1,-1)
    for x in [0.,.005,-.008]:
        y=I+x*I*.6*X-.004*I*.9*Z+12.
        a,b,_,removed=one_mask(y,np.array([215000.]),P)
        assert removed[0]>0
        np.testing.assert_allclose([a[0],b[0]],[x,x],atol=1.e-9)

if __name__=='__main__' and '--extract' in sys.argv:patches()

def measure(m,Y):
    levels=load('threshold_levels').query("part=='all' and unit!='all'").copy()
    levels['unit']=levels.unit.astype(int)
    threshold=levels.set_index('unit').limit
    obs=[]
    for i,(cell,g) in enumerate(m.groupby('cell')):
        J=Y[g.index].astype(float)
        bg=bg_charge(g.bg.values)[:,None,None]
        I=J-bg
        th=threshold.loc[cell%100]
        ctrl=(g.role=='control').values
        for degree in (4,3):
            pref,shift,minstars=profile(g,I,degree)
            if i==0:
                e=.0001
                trial=(design(g,degree,e)[0]-design(g,degree,-e)[0])/(2*e)
                np.testing.assert_allclose(design(g,degree)[1],trial,atol=3.e-6)
            for mode,uniform in ([('base',False),('uniform',True)] if degree==4 else [('simpler',False)]):
                for label,pick in [('real',~ctrl)]+[(str(z),ctrl) for z in GRID]:
                    h=g[pick]
                    if len(h)==0:continue
                    if label=='real':
                        X=J[pick]
                    else:
                        X=I[pick]*10**(.4*(h.g_ipd.values-float(label)))[:,None,None]
                    limit=np.full(len(h),th)
                    b,d,err,remove=one_mask(X,limit,pref[:,pick],uniform)
                    if mode=='base':
                        u,w,_,_=one_mask(X,limit,shift[:,pick],uniform)
                        start_change=(u-w)-(b-d)
                    else:start_change=np.nan
                    tab=h[['sid','idx','fov','cell','role','ccd_index']].copy()
                    tab['Gtrial']=np.nan if label=='real' else float(label)
                    tab['variant']=mode
                    tab['usual']=b*58920.
                    tab['wide']=d*58920.
                    tab['difference']=(b-d)*58920.
                    tab['sensitivity']=start_change*58920.
                    tab['max_step']=err
                    tab['extra']=remove
                    tab['n_train_min']=minstars
                    obs.append(tab)
        if (i+1)%20==0:print('Processed detector fields',i+1,flush=True)
    return pd.concat(obs,ignore_index=True)

def summarize(m,ans):
    info=m.drop_duplicates('sid').set_index('sid')[['source_id','G','g_ipd','nu']].rename(columns={'g_ipd':'g_model'})
    descriptors=[];stars=[];checks=[]
    ans['trial']=ans.Gtrial.fillna(0.)
    for (name,trial,role),x in ans.groupby(['variant','trial','role']):
        if role=='case':x=x[x.sid==0]
        for limit in ([.2,.08] if name=='base' else [.2]):
            keep=x.max_step<limit
            u=x[keep]
            z=u.groupby(['sid','fov']).agg(n=('idx','size'),visits=('idx','nunique'),usual=('usual','median'),wide=('wide','median'),
                  difference=('difference','median'),sensitivity=('sensitivity','median'),removed=('extra','median')).reset_index()
            z=z[(z.n>=5)&(z.visits>=3)]
            s=z[z.groupby('sid').fov.transform('size')==2].set_index('sid')
            p=s[s.fov==1].sort_index()
            r=s[s.fov==2].sort_index()
            assert p.index.equals(r.index)
            design=dict(variant=name,trial=trial,role=role,limit=limit)
            a0=abs(u.sensitivity.dropna())
            checks.append(dict(**design,n=len(x),used=len(u),stars=x.sid.nunique(),qualified=len(p),training_min=x.n_train_min.min(),
                typical_step=u.max_step.median(),extra=u.extra.median(),step85=u.max_step.quantile(.85),
                sensitivity=a0.median(),s90=a0.quantile(.9),s95=a0.quantile(.95)))
            if not len(p):continue
            a=pd.DataFrame({'first':p.difference,'second':r.difference,
               'common':.5*(p.difference+r.difference),'delta':r.difference-p.difference,'n1':p.n,'n2':r.n,
               's1':p.sensitivity,'s2':r.sensitivity,'init_1':p.usual,'init_2':r.usual,'large_1':p.wide,'large_2':r.wide})
            stars.append(a.join(info).reset_index().assign(**design))
    rec=save('refit_stars',pd.concat(stars,ignore_index=True))
    q=save('refit_checks',checks)
    names=['first','second','delta','common']
    for (name,limit,role),a in rec.groupby(['variant','limit','role']):
        desc=dict(variant=name,limit=limit,role=role)
        if role=='case':
            for k in names:descriptors.append(dict(**desc,quantity=k,coefficient=a[k].iloc[0],n=1,unit='uas'))
        if role=='field':
            # Independent covariates and scale. Median position difference
            # can be much larger than an astrometric error, keep the 150 uas
            # transition as a common outlier-resistant comparison.
            for k in fit(a,names,B=500 if name=='base' and limit==.2 else 150,scale=150.):
                if k['quantity'] in names:descriptors.append(dict(**desc,unit='uas/mag2',**k))
        if role=='control':
            a=a[a.groupby('sid').trial.transform('size')==len(GRID)]
            for key in names:
                w=a.pivot(index='sid',columns='trial',values=key)
                X=np.c_[np.ones(len(GRID)),GRID-4.,(GRID-4.)**2]
                assert np.array_equal(w.columns.values,GRID)
                b=np.linalg.lstsq(X,w.values.T,rcond=None)[0][-1]
                c=central(b)
                descriptors.append(dict(**desc,unit='uas/mag2',quantity=key,coefficient=c['median'],n=c['n'],lo=c['lo'],hi=c['hi']))
    h=save('refit_comparison',descriptors)
    print(q.query('trial in [0,3.3] and variant=="base" and limit==.2').round(2).to_string(index=False))
    print(h.pivot(index=['variant','limit','role'],columns='quantity',values='coefficient').round(1))

def main():
    test()
    if '--reuse' in sys.argv:
        m=unpack('refit_index')
        with np.load(TMP/'refit_win.npz') as f:Y=f['Y']
    else:m,Y=patches()
    assert len(m)==len(Y)
    print('Using windows',len(m),flush=True)
    a=measure(m,Y)
    summarize(m,a)
if __name__=='__main__' and '--extract' not in sys.argv:main()
