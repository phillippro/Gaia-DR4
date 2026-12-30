"""Exact interacting arcs for one satellite over the observed ε Indi epochs.

N-body corrections are evaluated *after* moving the parallax and
Thiele-Innes proposal. This translation depends on the nonlinear parameters
but not on the five Gaussian draws. Its determinant is one. Include the
new sky prior, Gaussian density ratio, selection, and Newtonian residual.
Do not use these results when between-run comparisons fail or a few
samples dominate.
"""
from retention import *
def convert(j,x,m,flip):
    h=13+7*(j-1)
    p,f,ph,_,c,o,w=x[h:h+7]
    om,omega=elems(m[-4:])
    a=dict(P=Y*np.exp(x[0]),ebin=x[1],mean=x[2],c=m[11],node0=om,peri=omega,
           ma=m[4],mb=m[5],p=p,e=f,phase=ph,frac=m[7+j],ci=c,node=o+np.pi*flip,
           omega=w+np.pi*flip)
    return a
def geom(h,j,x,m,flip,times,eps):
    a=convert(j,x,m,flip)
    s,ai,ab=setup(a,j,eps)
    rec=distortion(s,h.d,times,a,x,m,j,True)
    return rec,(s,ai,ab)
def offset(h,j,x,flip,quad):
    # This calculation must be independent of the realized Gaussian draw.
    p=x.copy();p[8:13]=0.
    w,b=h.many(p[None],j)
    if w[0]<-1.e80:return np.zeros(5),0
    r,_=geom(h,j,p,b[0],flip,quad,1.e-9)
    if not r['arc_ok']:return np.zeros(5),0
    H,y=design(h.d,p,j)
    L=np.linalg.cholesky(errors(h.d,p[4:8]))
    U=solve_triangular(L,H,lower=True)
    Q,R=np.linalg.qr(U)
    q=Q*np.sign(R.diagonal())[None,:]
    raw=-(q[:,6:].T@r['w1'])
    # Avoid a translated proposal centred on a different mode after
    # a failed or violently unstable trial. The correction remains exact.
    if np.linalg.norm(raw)>24.:return np.zeros(5),0
    return raw,1
def derive(h,j,x,m,flip,quad,years,it,testall=False):
    dx,ok=offset(h,j,x,flip,quad)
    z=x.copy();z[8:13]+=dx
    p0,pm=h.many(np.stack([x,z]),j)
    assert np.max(abs(pm[0]-m))<.00001
    v=pm[1]
    result=dict(i=it,flip=flip,P=x[13+7*(j-1)],m0=m[5+j],f0=m[7+j],
        kept0=int(.001<=m[7+j]<1./11.),shift=ok,norm=np.linalg.norm(dx),keep=0,out='range')
    if p0[1]<-1.e80 or not .001<=v[7+j]<1./11.:return result
    result.update(m_new=v[5+j],f_new=v[7+j])
    r,args=geom(h,j,z,v,flip,quad,1.e-9)
    if not r['arc_ok']:
        result['out']='arc'
        return result
    chk=test(*args,years)
    result.update(out=chk['status'],keep=chk['keep'],energy=chk['de'])
    if not chk['keep'] and not testall:return result
    # Correct for the density in the Gaussian proposal coordinates,
    # then replace the Kepler residual on the translated orbit.
    g=.5*(x[8:13]@x[8:13]-z[8:13]@z[8:13])
    logw=p0[1]-p0[0]+g+r['delta_log']
    result.update(prior=p0[1]-p0[0],draw=g,arc=r['delta_log'],logw=logw)
    if testall:
        # Independent expression in observation space, after removing the
        # flat frame, proper motion and colour coefficients by QR.
        H,y=design(h.d,x,j);W=np.linalg.inv(np.linalg.cholesky(errors(h.d,x[4:8])))
        a=W@H[:,:6];A=np.linalg.qr(a)[0]
        def norm2(u):
            p=W@u;p-=A@(A.T@p);return p@p
        old=norm2(y-H@m[18:])
        new=norm2(y-H@v[18:]-r['dz'])
        check=v[2]-m[2]+.5*(old-new)
        p2=z.copy();p2[8:13]=np.arange(5)
        u,_=offset(h,j,p2,flip,quad)
        np.testing.assert_allclose(u,dx,rtol=0.,atol=1.e-11)
        np.testing.assert_allclose(check,logw,rtol=0.,atol=.00005)
        result.update(check=abs(check-logw))
        r2,_=geom(h,j,z,v,flip,grid(h.d,7),3.e-11)
        result['dt']=abs(r['delta_log']-r2['delta_log']) if r2['arc_ok'] else 1.e4
        if chk['keep']:assert result['dt']<.0005
    return result
def run(key,j,rep,block,groups,n,years,check,version):
    start=time.time()
    h=Setup(key);quad=grid(h.d,3)
    f,b=readfit(key,rep,j)
    assert b['observations']==digest(h.d)
    p=cdf=np.cumsum(b['w']);p[-1]=1.
    samp=qmc.Sobol(2,scramble=True,seed=seed(f'interacting_{key}_{rep}_{j}_{version}'))
    if block:samp.fast_forward(block*n)
    ub=samp.random(n)
    a=np.searchsorted(p,ub[:,0]);out=[]
    for k,i in enumerate(a):
        q=dict(case=key,model=j,rep=rep,block=block,groups=groups,N=n,version=version,years=years,
            index=i,pkin=f['physical_mass'])
        try:rec=derive(h,j,b['p'][i],b['meta'][i],int(ub[k,1]>=.5),quad,years,k,check)
        except Exception:
            print('failed',q,k,flush=True)
            raise
        out.append(dict(**q,**rec))
        if k%16==15 or check:print(k,rec['out'],round(time.time()-start,3),flush=True)
    if check:
        assert sum(t['keep'] for t in out)>0
        print(max(t.get('check',0.) for t in out),max(t.get('dt',0.) for t in out),flush=True)
    save(f'interacting/{version}_{key}_{j}_{rep}_{block}',out)
if __name__=='__main__':
    _,it,key,groups,n,years,check,label=sys.argv
    idx,block=divmod(int(it),int(groups));rep,j=divmod(idx,2)
    run(key,j+1,rep,block,int(groups),int(n),int(years),int(check),label)
