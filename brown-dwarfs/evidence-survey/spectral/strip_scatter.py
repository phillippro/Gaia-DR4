"""Let unrelated nightly changes set the covariance of surface diagnostics.

Use the 22 dates as replicates. Project arbitrary shape coefficients
orthogonal to the published temporal waveform. Fit the allowed response
subspace with a full residual covariance and finite-sample corrections.
Replicate the partial t test by regressing the unprojected nightly
columns. No pixel-level information is added a second time.
"""
from strip_fit import *
from scipy.linalg import null_space,block_diag
from scipy.stats import f as Fdist,t as Tdist
from pathlib import Path
DEST=OUT/'scatter'
def fit_time(x,window):
    t=x['t'];k=len(KEYS)
    meta=[bg.read(D/'epochs.csv')[i]for i in np.load(H/'fit_standard.npz')['T']]
    good=np.ones(len(t),bool)
    if window=='no_low':good=np.min(abs(t[:,None]-cl.Y[[1,2,11,12],0]),axis=1)>.1
    if window=='overlap':good=np.min(abs(t[:,None]-cl.Y[:,0]),axis=1)<.1
    if window.startswith('drop'):good[int(window[4:])]=False
    fold=1+(t>2460500.).astype(int)+(t>2460900.).astype(int)
    if window in ('no1','no2','no3'):good=fold!=int(window[-1])
    G=cl.template(t)
    p=G[:,0].copy()
    # Width, wavelength calibration and water are diagnostic controls.
    # They may also contain signal from the object, so keep alternatives.
    z=[np.ones(len(t))]
    if window in ('seasons','skyall'):
        z.extend([1.*(fold==j)for j in [2,3]])
    if window=='linear':z.append(t-t.mean())
    if window in ('annual','skyall'):z.extend([np.cos(2.*np.pi*t/365.25),np.sin(2.*np.pi*t/365.25)])
    if window in ('earth','skyall'):z.extend([bg.col(meta,a)for a in ['BERV','water']])
    if window in ('profile','calib'):z.extend([bg.col(meta,a)for a in ['width','line_rms','wave_slope']])
    if window=='calib':z.extend([bg.col(meta,a)for a in ['wave_shift','water','airmass']])
    if window=='two':p=G[:,1];z.append(G[:,2])
    if window=='short':p=G[:,2];z.append(G[:,1])
    Z=np.stack(z+[p],axis=1)[good].copy()
    if Z.shape[1]>2:Z[:,1:-1]=(Z[:,1:-1]-Z[:,1:-1].mean(0))/Z[:,1:-1].std(0)
    assert np.isfinite(Z).all()and np.linalg.matrix_rank(Z)==Z.shape[1]
    Q=x['Q']
    Y=(x['y'].reshape(k,len(Q))@Q).T[good]
    coeff=np.linalg.pinv(Z)
    h=coeff[-1];power=1./(h@h)
    R=Y-Z@(coeff@Y)
    w=Z.shape[1];df=len(Y)-w
    assert df>0
    A=R.T@R/df
    J=np.kron(np.eye(k),Q[:,good]@h)
    M=np.kron(np.eye(k),(Q@p)[:,None])
    P=x['cov'];C=symmetric(J@P@J.T)
    response=J@P@x['R']@M
    assert max(abs(J@x['y']-h@Y))<1.e-5
    Z0=Z[:,:-1];L=np.linalg.qr(Z0)[0]
    g=Z[:,-1]-L@(L.T@Z[:,-1]);assert max(abs(h-g/(g@g)))<1.e-6
    s=Z@coeff;HC=h[:,None]*R/(1.-np.diag(s))[:,None]
    ratio=np.linalg.eigvalsh(np.linalg.solve(np.linalg.cholesky(C),np.eye(k))@(A/power)@np.linalg.inv(np.linalg.cholesky(C)).T)
    params=dict(**x['lab'],window=window,size=sum(good),resid_df=df,covariates=w-1,power=power,
        leverage=np.max(np.diag(s)),min_var=ratio.min(),max_var=ratio.max(),median_var=np.median(ratio))
    return Y,Z,h,R,A/power,C,HC.T@HC,response,params,good
def estimate(Y,X):
    # Numerically separate response axes, which have different units.
    scale=np.maximum(np.std(X,axis=0),1.e-10);scale[0]=1.
    mat=X/scale
    Q,R=np.linalg.qr(mat)
    H=np.linalg.solve(R,Q.T)/scale[:,None]
    a=H@Y;d=Y-X@a
    dof=len(Y)-len(a)
    e=np.sqrt((d@d)/dof*np.sum(H**2,axis=1))
    lev=np.sum(Q*Q,axis=1)
    hc=np.linalg.norm(H*(d/np.maximum(1.-lev,1.e-10)),axis=1)
    return a,e,hc,lev.max()
def assoc(Y,Z,j):
    x,se,robust,h=estimate(Y,Z)
    return dict(mu=1000.*x[j],err=1000.*se[j],hc=1000.*robust[j],lever=h,df=len(Y)-Z.shape[1])
def univariate(v,z,x,lab):
    a=assoc(v,z,-1)
    return dict(**lab,kind=x,**a,t=a['mu']/a['err'])
def directions_test(x,window,records,estimator):
    Y,Z,h,R,C,M,J,response,lab,ok=fit_time(x,window)
    k=len(KEYS);y=h@Y
    p=Z.shape[1]-1;nu=lab['resid_df']
    I=np.eye(k)
    # Analytical fits at the published temporal template, for which
    # no spectral pattern was estimated from the data.
    rigid=(x['Q'].T@x['rigid'])[ok]
    if estimator=='sample':
        records['night_test'].append(univariate(rigid,Z,'rigid',lab))
        records['night_test'].append(univariate(Y[:,0],Z,'unrestricted',lab))
        if window=='full':
            for i,t in enumerate(x['t']):
                rec=dict(**lab,time=t,rigid=rigid[i]*1.e3,clock=Z[i,-1],projection=h[i],**dict(zip(KEYS,Y[i])))
                records['night_values'].append(rec)
    C0=C
    if estimator=='floor':
        L=np.linalg.cholesky(M);A=np.linalg.inv(L)
        d,b=np.linalg.eigh(A@C@A.T)
        C0=L@(b*np.maximum(1.,d))@b.T@L.T
    if estimator=='hc3':C0=J
    if estimator=='formal':C0=M
    if nu<=k and estimator in ('sample','hc3'):return
    W=solve_triangular(np.linalg.cholesky(symmetric(C0)),I,lower=True)
    z=W@y;u=W[:,0]
    def check_fit(A):
        L=W@A
        if not L.shape[1]:return z@z,np.zeros(len(y)),0.
        B=np.linalg.pinv(L,rcond=1.e-10)
        beta=B@z
        r=z-L@beta
        return r@r,A@beta,np.linalg.cond(L)
    for shape in ['width','both','fixed']:
        if shape=='fixed' and window!='full':continue
        T={'width':I[:,1:2],'both':I[:,1:3],'fixed':I[:,1:1]}[shape]
        ref=check_fit(np.c_[I[:,0],T])[0]
        for group,kind,G in maps():
            if (group=='mix'and shape=='both')or(group=='mix'and window!='full'):continue
            if window.startswith('drop') and kind not in ('bands','step','none'):continue
            L=np.c_[T,G];A=np.c_[I[:,0],L]
            m0=k-L.shape[1];m1=m0-1
            if m0>nu:continue
            Q=null_space(A.T,rcond=1.e-11)
            assert Q.shape[1]==m1 and np.max(abs(L[0]),initial=0.)<1.e-9
            base,vm,c0=check_fit(L)
            chi,v,c1=check_fit(A)
            D=np.linalg.pinv(W@A,rcond=1.e-10)@W
            assert abs(chi+(v[0]/np.linalg.norm(D[0]@np.linalg.inv(W)))**2-base)<1.e-4
            # Unknown covariance. The profile loss for a subspace of
            # codimension r has a scaled F(r,nu-r+1) distribution under
            # independent Gaussian nights. Conditional on the unrestricted
            # residual axes, the nested velocity test has nu-m1 degrees.
            G0=nu-m1
            se=np.sqrt(D[0]@C0@D[0])
            adjust=np.sqrt((nu+chi)/G0)
            se0=se*adjust
            log=dict(**lab,estimator=estimator,shape=shape,group=group,kind=kind,
                K=1.e3*v[0],sd=1.e3*se,K_se=1.e3*se0,joint=chi,alone=base,rigid=ref,
                speed=base-chi,dim=m0,df=G0,condition=c1,peak_solo=max(abs(vm[3:])),peak=max(abs(v[3:])),
                lead_odd=v[2]*1000.,width=v[1]*1000.,gain=ref-chi,delta=base-ref)
            if estimator=='sample':
                start=Z.shape[1]-1
                cv=np.c_[Z,Y@Q]
                a,e,hc,leverage=estimate(Y[:,0],cv)
                deriv=np.linalg.pinv(cv)[start]
                assert max(abs(deriv@cv-Icol(start,len(a))))<1.e-5
                test=max(abs(a[start]-v[0]),abs(e[start]-se0))
                assert test<1.e-5,(log,test)
                bias=abs((deriv@Y)[0]-v[0])
                log.update(check=test,intercept=bias,HC3=1.e3*hc[start],extra_lev=leverage,
                     p_speed=2.*Tdist.sf(abs(v[0])/se0,G0),p_null=Fdist.sf(base*G0/(m0*nu),m0,G0),
                     p_joint=Fdist.sf(chi*(G0+1.)/(m1*nu),m1,G0+1)if m1 else 1.)
                if window=='full':
                    # The linear map back to an exposure is fixed at
                    # its measured covariance, not relearned in this test.
                    signal=np.zeros(k);signal[3:7]=CANDIDATE/lab['moment']
                    truth=1.e3*D[0]@response
                    log.update(inject_K=CANDIDATE*truth[0],inject_surface=truth@signal)
                    log.update({'weight_'+key:D[0,j]for j,key in enumerate(KEYS)})
            records['fit'].append(log)
            if window not in ('full','no_low')or group not in ('gray','thermal')or kind!='bands' or shape=='fixed':continue
            # Eliminate the even/odd directions before imposing a
            # brightness bound. Include the same allowed subspace on
            # the pure map and the map plus translation sides.
            P=null_space((W@T).T).T
            for bound in [.05,.10,.20,.50,1.]:
                c=finite_box(P@W@G,P@z,bound)
                d=finite_box(P@W@G,P@z,bound,P@u)
                assert min(c.cost*2.-base,d.cost*2.-chi,c.cost*2.-d.cost*2.)>-.00001
                records['limit'].append(dict(**log,limit=bound,limited=1.e3*d.x[0],
                     lower=d.cost*2.,higher=c.cost*2.,penalized=2.*(c.cost-d.cost),
                     **{'b'+str(j):t for j,t in enumerate(c.x)}))
def Icol(j,k):return (np.arange(k)==j)*1.
def run(label,group='basic'):
    from collections import defaultdict
    DEST.mkdir(exist_ok=True,parents=True)
    rows=defaultdict(list)
    dirs=[((),.55)]
    if group=='basic':dirs+=[((0,1,2),.55),((10,13,14,16,17,19,20),.55),((0,1,2,3,4,5,7,8),.55),((),1.)]
    elif group=='omit':dirs=[((h,),.55)for h in allowed(label)]
    for omit,scale in dirs:
        x=star(label,omit,scale)
        windows=['full']
        if not omit and scale==.55:
            windows+=['no_low','overlap','linear','two','short','annual','profile','calib','seasons','earth','skyall']
            if label=='emp':windows+=['no1','no2','no3']+['drop'+str(i)for i in range(22)]
        for window in windows:
            schemes=['sample']
            if window=='full'and group!='omit':schemes+=['floor','formal','hc3']
            for scheme in schemes:directions_test(x,window,rows,scheme)
            print(label,omit,scale,window,len(rows['fit']),flush=True)
    for k,t in rows.items():bg.save(DEST/f'{k}_{label}_{group}.csv',t)
if __name__=='__main__':run(sys.argv[2].split(',')[int(sys.argv[1])],sys.argv[3]if len(sys.argv)>3 else 'basic')
