"""Freeze the predictive distributions for six dated CD-35 spectra.

From the four host fits, integrate over the A planet, 7 matched
covariance models and physical/noise posterior weights. Every visit
has independent instrumental variance to be supplied by the user.
A new series has its own offset. The annual, Earth-speed, red or
quasi-periodic systematic is allowed to continue from the training set.
A common offset is projected out of the old measurements too.
"""
from projection import *
from noise_post import names
from segment_gls import compress
from scipy.linalg import helmert
from scipy.special import logsumexp
def field(v):
    obs=[r for r in read('future_spectra') if r['role']=='future']
    assert len(obs)==6
    t=column(obs,'bjd');b=column(obs,'berv')
    if 'seg' in v:
        d,T,y,C=compress(v.replace('rawseg','seg'))
        earth=column(d,'BERV')
    else:
        d=read('cd_earth')
        earth=column(d,'bary')
        T,y,s=np.loadtxt(D/'published.dat').T
        C=np.diag(s**2)
        np.testing.assert_allclose(T,column(d,'bjd_tdb'),atol=1.e-6,rtol=0.)
    assert np.max(T)<np.min(t)
    return np.r_[T,t],np.r_[earth,b],y,C
def compute(v,law,side,d,n,test=False,split=False):
    t,earth,y,C=d
    b=y.shape[-1]
    assert y.ndim==1 or (y.ndim==2 and len(y)==len(n['east']))
    def x(k):return n[k]
    u=np.column_stack([x(k) for k in ['east','north','ve','vn','plx','z','vz','mtot']])
    p,lp,elem=kepler(t,u)
    assert np.isfinite(p).all()
    np.testing.assert_allclose(elem[:,0],x('aw'),rtol=1.e-7,atol=1.e-8)
    rel=(1.-x('mb')/(MJ*x('mtot')))[:,None]*p[:,:,2]
    small=rel*0.
    if side:
        vect=np.c_[x('Pb'),np.zeros(len(u)),x('eb'),x('phiB')/TAU,x('Jb')]
        g=np.c_[x('g0'),x('g1')]
        small=motion(t-t[0],vect,g,x('ciB'),x('nodeB'),'E',True)
        np.testing.assert_allclose(np.linalg.norm(g,axis=1),x('Kb'),rtol=1.e-7,atol=1.e-7)
    flux=small+rel
    # Shared terrestrial residuals belong to the calibration/noise process.
    # A new independent-template reduction has new group offsets and formal errors.
    M=np.zeros((len(u),len(t),len(t)))
    if law in ['annual','annred']:
        h=nuisance('pub23','annual',(t-2460230.,None,None,earth,None,None))
        M+=h@h.T
    if law not in ['broad','annual']:
        a,w,c=[x(h)[:,None,None] for h in ('gpAmp','gpWidth','gpCycles')]
        z=earth if law=='earth' else t
        unit=abs(z[:,None]-z[None,:])
        if law=='annualGP':unit=(365.25/np.pi)*np.sin(unit*np.pi/365.25)
        h=unit[None]/w
        if law in ['annualGP','earth']:r=np.exp(-.5*h*h)
        elif law=='quasi':r=np.exp(-h/c)*np.cos(TAU*h)
        else:
            assert law in ['red','annred']
            r=(1.+np.sqrt(3.)*h)*np.exp(-np.sqrt(3.)*h)
        M+=r*a*a
    M+=np.eye(len(t))*x('Jb')[:,None,None]**2
    M[:,:b,:b]+=C
    ch=helmert(b)
    P=ch.T@np.linalg.inv(ch@M[:,:b,:b]@ch.T)@ch
    old=(y[None] if y.ndim==1 else y)-small[:,:b];r=old-rel[:,:b]
    gain=-.5*np.einsum('ki,kij,kj->k',r-old,P,r+old)
    diff=abs(gain-x('corr'))
    assert diff.max()<1.e-5,(law,diff.max())
    cross=M[:,b:,:b]
    R=cross@P
    shift=np.einsum('ijk,ik->ij',R,r)
    pred=flux[:,b:]+shift
    cov=M[:,b:,b:]-R@cross.transpose(0,2,1)
    cov=.5*(cov+cov.transpose(0,2,1))
    assert np.linalg.eigvalsh(cov).min()>-1.e-6
    # Check the joint-minus-train likelihood, including separate intercepts.
    err=0.
    for i in range(min(8,len(u)) if test else 1):
        count=len(t)-b
        g=helmert(count)
        trial=np.resize(np.array([71.,-153.,64.,99.,-47.,205.]),count)
        def block(z,K):
            return -.5*(z@np.linalg.solve(K,z)+np.linalg.slogdet(K)[1])
        Cfull=M[i]+np.diag(np.r_[np.zeros(b),np.ones(count)*35.**2])
        H=block_diag(ch,g);y0=np.r_[r[i],trial-flux[i,b:]]
        val=block(H@y0,H@Cfull@H.T)-block(ch@r[i],ch@Cfull[:b,:b]@ch.T)
        alt=block(g@(trial-pred[i]),g@(cov[i]+np.eye(count)*35.**2)@g.T)
        err=max(err,abs(alt-val))
    assert err<1.e-6,err
    if split:
        return dict(orbit=flux[:,b:]-flux[:,b:b+1],mean=pred-pred[:,:1],cov=cov,
                    marginal=M[:,b:,b:],jitter=x('Jb'),P=x('Pb'),K=x('Kb')),max(diff),err
    return dict(orbit=flux[:,b:]-flux[:,b:b+1],mean=pred-pred[:,:1],cov=cov,jitter=x('Jb'),
                P=x('Pb'),K=x('Kb')),max(diff),err
def freeze(v,rep,n,check):
    # Use one independent nested realization per replicate and per hypothesis.
    # Replicates can be combined later with their own normalizations.
    data0=field(v);out=[];saveout={}
    rng=np.random.default_rng(289183+rep*100+sum(map(ord,v)))
    for B in [0,1]:
        rows=[]
        for l,k in enumerate(names):
            for j in [2*B,2*B+1]:
                tag='skyfit_%s_%s_grouped_%d_%d_0'%(v,k,j,rep)
                info,=read(tag)
                rows.append((k,l,j,tag,float(info['logz'])))
        z=np.array([a[-1] for a in rows]);Z=logsumexp(z)
        weights=np.exp(z-Z)
        counts=np.diff(np.r_[0,np.floor(weights.cumsum()*n+rng.random()).astype(int)])
        assert sum(counts)==n
        parts=[]
        for (k,l,j,tag,L),num,w in zip(rows,counts,weights):
            if check:num=48
            if not num:continue
            with np.load(F/(tag+'.npz')) as f:
                a=f['w'];ix=rng.choice(len(a),size=num,p=a)
                r={key:x for key,x in zip(f['fields'],f['y'][ix].T)}
            ans,err,diff=compute(v,k,B,data0,r,check)
            ans.update(law=np.full(num,l),model=np.full(num,j))
            parts.append(ans)
            out.append(dict(data=v,rep=rep,model=j,law=k,weight=w,draws=num,lnZ=L,
                          group_lnz=Z-np.log(len(rows)),corr_err=err,forecast_err=diff))
        saveout['z'+str(B)]=Z-np.log(len(rows))
        for key in parts[0]:
            mat=np.concatenate([a[key] for a in parts])
            if key=='cov':
                # Preserve positive definiteness for very small jitters when
                # serializing. Round a triangular factor, never the covariance.
                T=np.linalg.cholesky(mat)
                ii,jj=np.tril_indices(6)
                packed=T[:,ii,jj].astype('f4')
                assert (T.diagonal(axis1=1,axis2=2)>0.).all()
                saveout['lower'+str(B)]=packed
            else:saveout[key+str(B)]=mat.astype('f4')
    pre='continuation_'+('test' if check else 'future')+'_'+v+'_'+str(rep)
    save(pre+'.csv',out)
    print(pre,max(q['corr_err'] for q in out),max(q['forecast_err'] for q in out),flush=True)
    if not check:
        np.savez_compressed(D/(pre+'.npz'),t=data0[0][-6:],names=np.array(names),**saveout)
if __name__=='__main__':freeze(sys.argv[1],int(sys.argv[2]),int(sys.argv[3]),sys.argv[4]=='test')
