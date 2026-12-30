"""Verify the split-band certificates and nonlinear responses."""
from gradient_view import *
F=F0/'together'
@lru_cache(None)
def field(source,sub,method):
    obs=[];W=[];mats=[]
    for k in ('red','blue'):
        t,g,y,_=baseline(k);obs.append(y[:,1:])
        b,C,J,u,A,B,G,H=terms(source,k,sub)
        mats.append(np.c_[u,.5*(A+B),.5*(A-B),.5*(G+H),.5*(G-H)][1:])
        W.append(C[1:,1:])
    h,b,C,J=project(np.column_stack(obs),g,sub)
    diag=np.zeros_like(C)
    diag[:7,:7]=W[0];diag[7:,7:]=W[1]
    np.testing.assert_allclose(diag[:7,:7],C[:7,:7])
    np.testing.assert_allclose(diag[7:,7:],C[7:,7:])
    return b,diag,C,J,np.vstack(mats)
@lru_cache(None)
def cutoff(n0,p,tail):
    return p*(n0-2)/(n0-1-p)*Fd.isf(tail,p,n0-1-p)
def certify(r):
    b,V,C,J,M=field(r['source'],r['subset'],r['spec'])
    g,t,x,z=(coeff(r,k)for k in 'gtuv')
    p=n(r,'pmax');k=n(r,'velocity');a=n(r,'gradient');c=n(r,'cap')
    m=np.r_[g+t,g-t];s=np.r_[x+z,x-z]
    endpoints=np.r_[m-s/a,m+s/a] if a else m
    eq(n(r,'actual'),max(abs(m)+abs(s))*p)
    eq(n(r,'endpoint'),max(abs(endpoints))*p)
    assert max(abs(endpoints))*p<=c+1.e-6
    yhat=M@np.r_[k,m,s];d=b-yhat
    G=M[:,1:9];R=M[:,9:]
    A=.5*np.c_[G-a*R,G+a*R]if a else G
    assert max(abs(yhat-A@endpoints-k*M[:,0]))<1.e-6
    joint=r['spec']=='pair'
    w=n(r,'weight')
    assert 0<=w<=1
    v=np.linalg.solve(V,d)
    pval=d@np.linalg.solve(C,d);red=d[:7]@v[:7];blue=d[7:]@v[7:]
    eq(pval,n(r,'pair'));eq(red,n(r,'red'));eq(blue,n(r,'blue'))
    eq(pval if joint else max(red,blue),n(r,'loss'))
    eq(n(r,'critical'),cutoff(int(r['n']),14 if joint else 7,.05 if joint else .025))
    eq(n(r,'loss')/n(r,'critical'),n(r,'ratio'))
    # The certificate may come from a different trial mixing weight.
    # For every h, e'W e >= 2 e'h - h' inv(W) h. Minimize the
    # linear term over all allowed endpoints, including a free velocity.
    h=np.array([n(r,'dual'+str(j))for j in range(14)])
    lam=n(r,'certificate_weight')
    assert 0.<lam<1.
    correction=h@C@h if joint else h@V@(h/np.repeat([lam,1.-lam],7))
    if r['model']=='free':assert abs(h@M[:,0])<1.e-5
    cert=2.*((b-k*M[:,0])@h-c/p*sum(abs(A.T@h)))-correction
    eq(cert,n(r,'lower'))
    assert n(r,'loss')>=n(r,'lower')-1.e-7
    assert n(r,'loss')-n(r,'lower')<.00005*(1.+n(r,'loss'))
    assert cert<=n(r,'loss')+1.e-5
def confirm(source,rows,out):
    root=F/source;models=rd(root/'selected.csv')
    assert len(models)==4
    inputs=input_checks(root,4)
    x,U=loadwaves(root);assert len(x)==24
    for r in models:
        assert any(all(q[key]==v for key,v in r.items()if key!='name')for q in rows)
        name=r['name']
        b,V,C,J,M=field(source,'full','max')
        u=baseline('red')[1];h=u/(u@u)
        got=np.column_stack([U[m,name][:,1:]for m in ('red','blue')])
        d=b-h@got
        y=np.linalg.solve(V,d)
        red=d[:7]@y[:7];blue=d[7:]@y[7:]
        pval=d@np.linalg.solve(C,d)
        stat=max(red,blue);crit=n(r,'critical')
        rec=dict(source=source,name=name,cap=r['cap'],model=r['model'],velocity=r['velocity'],
            linear=r['loss'],red=red,blue=blue,loss=stat,critical=crit,ratio=stat/crit,
            pair=pval,pair_critical=cutoff(22,14,.05),actual=r['actual'],trend=r['trend'])
        for j,m in enumerate(('red','blue','full')):
            _,_,w,_=baseline(m);fit=h@U[m,name]
            for i,key in enumerate(KEYS):
                rec[m+'_'+key]=fit[i];rec[m+'_'+key+'_obs']=h@w[:,i]
        out.append(rec)
def run(part=False):
    sets=[];replicas=[];dates=[]
    for s in SOURCES:
        rows=rd(F/s/'split.csv')
        assert len(rows)==(424 if s=='emp'else 248)
        unique(rows,'source subset spec gradient cap model')
        for r in rows:certify(r)
        for k,x in grouped(rows,'source subset spec gradient model'):
            seq=sorted(n(r,'cap')for r in x)
            assert len(seq)==len(x)
            w=sorted(x,key=lambda r:n(r,'cap'))
            assert max(np.diff(f(w,'loss')))<.001
        if s=='emp':
            for k,x in grouped([r for r in rows if r['subset'].startswith('drop')],'model cap'):
                assert len(x)==22
                dates.append(dict(**k,inside=sum(n(r,'ratio')<1. for r in x),
                                  smallest=min(f(x,'ratio')),largest=max(f(x,'ratio'))))
        sets+=rows
        if not part or (F/s/'selected.csv').is_file():confirm(s,rows,replicas)
        print(s,'verified',flush=True)
    output('cd_split_tests',sets);output('cd_split_nights',dates)
    if replicas:output('cd_split_replay',replicas)
if __name__=='__main__':run('--part'in sys.argv)
