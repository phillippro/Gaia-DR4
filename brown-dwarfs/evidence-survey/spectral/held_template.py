"""Extract reserved visits against a spectrum learned on OTHER seasons.
No trial orbital phase or published velocity is an input. The training
solution and its wavelength grid are fixed before reading the test fluxes.
"""
from spline_fit import *
from basis_gls import combine,supplied,read
def surface(t,x):
    j,b,d=operator(x,t['step'],len(t['spectrum']))
    c=t['spectrum'][j]
    return j,b,(b*c).sum(1),-(d*c).sum(1)
def predict(t,r,xd=0.,flux=0.,init=0.):
    _,x,y,w,l,b,q=r.T
    x=x+t['shiftgrid']+xd
    y=y+flux
    Z=np.column_stack([np.ones(len(x)),l,l*l-1./3.,b,q])
    s=np.r_[.30,.09,.055,.043,.35,.70];diag=np.r_[0.,1./s**2]
    p=np.zeros(len(diag));p[0]=init
    for it in range(37):
        j,B,f,d=surface(t,x-p[0]);amp=1.+p[1]
        R=y-amp*f-Z@p[2:]
        iv=w/(1.+w*R**2/16.)
        D=np.column_stack([amp*d,f,Z]);T=D.T*iv
        A=symmetric(T@D+np.diag(diag));g=T@R-diag*p
        delta=np.linalg.solve(A,g)
        if np.max(abs(delta))<1.e-6:break
        p+=min(1.,.40/max(.01,abs(delta[0])))*delta
        if abs(p[0])+abs(xd)>5.95:raise ValueError('velocity boundary')
    if not (np.max(abs(delta))<.001 and .1<amp<2.5):raise ValueError('solver or amplitude failure')
    inv=np.linalg.inv(A)
    # B-spline sensitivity of this epoch's measured velocity. At fixed
    # stellar template the conditional velocity variance is inv[0,0].
    lin=np.bincount(j.ravel(),(B*(amp*(inv[0]@T))[:,None]).ravel(),minlength=len(t['spectrum']))
    return p,lin,inv[0,0],np.sqrt(np.mean(R*R*iv)),it,max(abs(delta))
def valid(t,r):
    v=t['step'];x=r[:,1]+t['shiftgrid'];n=len(t['spectrum'])
    use=(x>v*2+6.)&(x<(n-3)*v-6.)
    q=r[use]
    j,B,_,_=surface(t,x[use])
    # Do not constrain a velocity with spectral regions interpolated
    # entirely across gaps in the training data.
    cover=(B*t['hit'][j]).sum(1)
    return q[cover>1.5]
def rows(h,label,ix,v,A,cal):
    # Store in the same sum-zero gauge as the original spectral pipeline.
    H=np.eye(len(ix))-1./len(ix);A=symmetric(H@A@H)
    assert min(np.linalg.eigvalsh(A))>-1.e-9
    v=H@v;out=[]
    for j,i in enumerate(ix):
        z=dict(h=h,label=label,ix=i,shift=v[j],cal_se=cal[j],shift_err=np.sqrt(A[j,j]))
        z.update({'c%02d'%k:A[j,l] for l,k in enumerate(ix)})
        out.append(z)
    return out
def extract(h,fold):
    train=pixels(h,.90,fold)
    ref=[a for a in read(F/('rv_prod_%02d.csv'%h)) if a['label']=='leave'+str(fold)]
    if not ref:return [],[]
    r,t=solve(train,training=True)
    ix=t['ix'];n=len(ix);a=np.array([float(u['shift']) for u in ref])
    np.testing.assert_allclose(a,t['v'],atol=1.e-6)
    np.testing.assert_array_equal(ix,[int(r['ix']) for r in ref])
    tab=rows(h,'SpTest'+str(fold),ix,t['v'],t['cov'],t['se'])
    # The test visit wavelength array is expressed in the training gauge.
    ii,ee,big=pixels(h,.90);ep=ii[big[:,0].astype(int)]
    selection=np.isin(ep,ix)
    big[:,1]+=15.-min(big[selection,1])
    np.testing.assert_allclose(train[2][:,1:],big[selection,1:],atol=2.e-9)
    alt=solve(train,1.45,.013,True)
    shifts=np.random.default_rng(566119).uniform(.10,.39,23)
    tests=[];keep=[];vv=[];sigs=[];K=[];cal=[]
    for j,i in enumerate(ii):
        if i in ix:continue
        r=valid(t,big[ep==i]);u=dict(h=h,fold=fold,ix=i,train=n,n=len(r))
        if len(r)<180:
            tests.append(dict(u,status='few'))
            continue
        try:p,k,v,scatter,it,err=predict(t,r)
        except ValueError as e:
            tests.append(dict(u,status=str(e)))
            continue
        u.update(status='ok',vel=p[0],amp=p[1]+1.,conditional=np.sqrt(v),rms=scatter,iter=it,err=err)
        # Paired changes in the wavelength coordinate, plus a flux-only
        # test using a separately trained, differently regularized template.
        d=shifts[i]
        if abs(p[0])+2.*d>=5.95:
            tests.append(dict(u,injection_failure='boundary'))
            keep.append(i);vv.append(p[0]);sigs.append(v);K.append(k);cal.append(ee[j])
            continue
        try:
            plus=predict(t,r,d)[0][0];minus=predict(t,r,-d)[0][0]
            u['coordinate']=(plus-minus)/(2*d)
        except ValueError as e:u['coordinate_failure']=str(e)
        if alt:
            aux=alt[1];x=r[:,1]+aux['shiftgrid']-p[0];y=surface(aux,x)[2]
            delta=lambda sign:(1.+p[1])*(surface(aux,x-sign*d)[2]-y)
            try:
                a=predict(t,r,flux=delta(1.))[0][0];b=predict(t,r,flux=delta(-1.))[0][0]
                u.update(injection=d,gain=(a-b)/(2*d),bias=.5*(a+b)-p[0])
            except ValueError as e:u['injection_failure']=str(e)
        tests.append(u);keep.append(i);vv.append(p[0]);sigs.append(v);K.append(k);cal.append(ee[j])
    if not keep:
        return tab+rows(h,'SpBlind'+str(fold),ix,t['v'],t['cov'],t['se']),tests
    # Under the training posterior the spectral coefficients differ from
    # their mode by -C du + epsilon with Var(epsilon)=G^-1. Training
    # velocity errors are -du_v, so the cross term has a positive sign.
    K=np.stack(K);KC=K@t['cross']
    X=t['inv'][:n]@KC.T
    temp=KC@t['inv']@KC.T+K@banded(t['normal'],K.T)
    A=np.block([[t['cov'],X],[X.T,np.diag(sigs)+temp]])
    # Certify both the training block and the joint covariance.
    Z=helmert(n)
    assert max(abs((Z@A[:n,:n]@Z.T-Z@t['cov']@Z.T).ravel()))<1.e-10
    tab+=rows(h,'SpBlind'+str(fold),np.r_[ix,keep],np.r_[t['v'],vv],A,np.r_[t['se'],cal])
    for j,u in enumerate(v for v in tests if v['status']=='ok'):
        u.update(template=np.sqrt(temp[j,j]),total=np.sqrt(sigs[j]+temp[j,j]),cross=np.max(abs(X[:,j])))
    return tab,tests

def stitch():
    qq=[];vv=[]
    for f in [1,2,3]:
        for kind in ['SpTest','SpBlind']:
            tag=kind+str(f);z,g=combine(tag,True)
            if kind=='SpTest':
                a,t,y,c=supplied('segSpNo'+str(f));assert len(g)==len(y)
                V=np.array([[float(row['c%02d'%j]) for j in range(len(g))] for row in g])
                e=max(abs(np.array([x['velocity'] for x in g])-y))
                h=np.max(abs(c-V))
                assert e<1.e-6 and h<1.e-4
                z.update(old_err=e,cov_err=h)
            else:
                assert len(g)==22
            qq.append(z);vv+=g
    save(F/'test_nights.csv',vv);save(F/'test_summary.csv',qq)
    a=[u for f in sorted(F.glob('test_*_scores.csv')) for u in read(f)]
    save(F/'test_velocities.csv',a)
    for f in [1,2,3]:
        m=[r for r in a if int(r['fold'])==f and r['status']=='ok']
        v=np.array([float(r['gain']) for r in m if r.get('gain')])
        print(f,len(m),len(v),np.percentile(v,[0,10,50,90,100]),flush=True)
def compute(h):
    data=[];tests=[]
    for f in [1,2,3]:
        rows0,diagnostics=extract(h,f)
        print(h,f,len(rows0),len(diagnostics),flush=True)
        data+=rows0;tests+=diagnostics
    if data:save(F/('test_%02d_rvs.csv'%h),data)
    if tests:save(F/('test_%02d_scores.csv'%h),tests)
if __name__=='__main__':
    if sys.argv[1]=='stitch':stitch()
    else:
        for h in map(int,sys.argv[1:]):compute(h)

