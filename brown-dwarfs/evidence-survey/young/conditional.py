"""Direct GQ Lup evidence ratios and localization of a common orbit.
The same physical coordinates, noise, relative displacement and orbital
phase can be assigned to either side. A KPIC velocity is measured on B.
A Gaia scan is measured on A. The relative image and B-A velocity difference
are invariant under this reassignment. For the equal-signal comparison a
common prior is obtained by restricting both log mass priors to their
intersection in these physical coordinates. At fixed wide masses, log m_A
and log f_B differ only by an additive constant, so the Jacobian is one.
"""
from nested import *
pieces=ct.CDLL(str(D/'gqparts.so')).pieces
pieces.argtypes=[ptr,it,it,ct.c_char_p,ptr,ptr,ptr];pieces.restype=None
def unpack(idx,j,rep):
    i=plan().index((idx,j));p=Density(cuts()[idx],hosts[j])
    with np.load(path(i,rep)) as f:d=dict(f)
    np.testing.assert_allclose(p.batch(d['u'][::117]),d['z'][::117],atol=1.e-6)
    return p,d
def ratio(u,v,s,t):
    # u=log p1/p0 on p0 draws. v=the same log ratio on p1 draws.
    s=s/s.sum();t=t/t.sum()
    def fun(a):return (s@expit(u-a))-(t@expit(a-v))
    z=brentq(fun,-160.,160.)
    a=s*expit(u-z);b=t*expit(z-v)
    ee=lambda e:e.sum()**2/(e@e)
    assert abs(a.sum()-b.sum())<1.e-7
    return dict(lnBF=z,overlap=2.*a.sum(),eff0=ee(a),eff1=ee(b),w0=a.max()/a.sum(),w1=b.max()/b.sum())
def odds(idx,rep,j,exponent):
    rng=np.random.default_rng(53237+idx*8331+rep*51+j)
    p,d=unpack(idx,j,rep);q,g=unpack(idx,j+2,rep)
    n=2**exponent;w=d['w']
    ix=np.searchsorted(np.cumsum(w)/w.sum(),(np.arange(n)+rng.uniform())/n);rng.shuffle(ix)
    extra=qmc.Sobol(7,scramble=True,seed=rng).random_base2(exponent)
    off=9+7*j
    u=d['u'][ix]
    v=np.c_[u[:,:off],extra,u[:,off:]]
    c=np.ascontiguousarray(np.delete(g['u'],np.arange(off,off+7),axis=1))
    f=q.batch(v)-d['z'][ix];r=g['z']-p.batch(c)
    assert not np.isnan(f).any() and not np.isnan(r).any()
    X=g['x'];A=g['a'];Y=g['m']
    P=Y[:,2+j*3];mass=Y[:,3+j*3];alpha=Y[:,4+j*3]
    F=mass/X[:,7];i0=10+j*7
    e=X[:,i0+2];sn=np.sqrt(1.-X[:,i0+3]**2)
    K=TAU*alpha*AU/(X[:,8]*P*86400.)*sn/np.sqrt(1.-e**2)
    assert np.allclose(X[:,i0],np.log(P))
    t=10.*100.**extra[:,0];b=.001*100.**extra[:,1]
    base=dict(case=p.case,rep=rep,small=j,large=j+2,delta_nested=float(g['logz']-d['logz']),n=n)
    out=[]
    def tab(key,l,h,ll,hh):
        a=(t>=l)&(t<h)&(b>=ll)&(b<hh)
        zz=(P>=l)&(P<h)&(F>=ll)&(F<hh)
        total=g['w'][zz].sum()
        info=dict(**base,bin=key,lo=l,hi=h,lowF=ll,highF=hh,prior=np.log(h/l)*np.log(hh/ll)/np.log(100.)**2,
                  posterior=total,n0=sum(a),n1=sum(zz))
        if total<=0. or not a.any():
            info['usable']=0;out.append(info);return
        wa=g['w'][zz]/total
        info.update(ratio(f[a],r[zz],np.ones(sum(a)),wa))
        info['usable']=int(min(info['eff0'],info['eff1'])>40. and info['overlap']>.02 and 1./(wa@wa)>60.)
        info.update(under_100=wa@(P[zz]<100.),over1=wa@(mass[zz]>1.))
        for name,value in [('m',mass),('m_sini',mass*sn),('alpha',alpha*1000.),('K',K),('f',F),('P',P),('jitter',A[:,3])]:
            for suf,v in zip(('16','50','84','95'),wquant(value[zz],wa,[.16,.5,.84,.95])):info[name+suf]=v
        out.append(info)
    tab('full',10.,1000.,.001,.1)
    for a,b1 in zip([10.,30.,100.,300.],[30.,100.,300.,1000.]):
        tab('period',a,b1,.001,.1)
        for l,h in zip([.001,.003,.01,.03],[.003,.01,.03,.1]):tab('grid',a,b1,l,h)
    print(idx,p.case,rep,j,'direct',out[0]['lnBF'],'nested',base['delta_nested'],flush=True)
    return out
def decompose(p,x,h,a):
    n,d=x.shape
    z=np.empty((n,6))
    xx=np.ascontiguousarray(x);aa=np.ascontiguousarray(a)
    pieces(p.ptr,n,d,h.encode(),ad(xx),ad(aa),ad(z))
    assert np.isfinite(z).all()
    return z
def transfer(idx,rep,j):
    # A vs B, optionally keeping a different stellar planet in both models.
    rows=[];vals=[]
    for k in [1+j*3,2+j]:
        p,d=unpack(idx,k,rep)
        x=d['x'];h=p.h
        f=(x[:,6]*M/x[:,7])**(2./3.)
        a0=10+7*j
        Y=x.copy()
        if h[-1]=='A':
            xA=x
            mA=np.exp(x[:,a0+1]);mB=mA/f
            Y[:,a0+1]=np.log(mB/x[:,7]);xB=Y
        else:
            xB=x;mB=x[:,7]*np.exp(x[:,a0+1]);mA=mB*f
            Y[:,a0+1]=np.log(mA);xA=Y
        U=decompose(p,xA,'A'*(j+1),d['a']);V=decompose(p,xB,'A'*j+'B',d['a'])
        z=U-V
        err=np.max(abs(z[:,[0,3,4,5]]));assert err<1.e-5,err
        # Cross-check both copies with the alternative dense implementation.
        m=p.m
        for mat,hg,E in [(xA,'A'*(j+1),U),(xB,'A'*j+'B',V)]:
            y=m.evaluate(mat[:7],hg)[0]
            for t in range(7):
                S,ld=proj(m.covariance(d['a'][t]),m.H);r=S@(y[t]-m.y)
                np.testing.assert_allclose([r@r,ld],[sum(E[t,:4]),E[t,4]],atol=1.e-5,rtol=1.e-8)
        q=mB/x[:,7];ok=(q>.001-1.e-10)&(q<.1+1.e-10)&(mA>=.03-1.e-9)&(mA<=13.+1.e-9)
        period=np.exp(x[:,a0])
        vals.append((z,ok,q,period,d['w'],mA,mB,d['logz']))
    for key,lo,hi,a,b in [('all',10.,1000.,.001,.1),('large',10.,1000.,.01,.1),
            ('small',10.,1000.,.001,.01),('short',10.,100.,.01,.1),('long',100.,1000.,.01,.1)]:
        groups=[]
        r=dict(case=p.case,rep=rep,stellar=j,region=key,lo=lo,hi=hi,lowF=a,highF=b)
        for side,(y,use,q,P,w,mA,mB,Z) in zip(['A','B'],vals):
            good=use&(q>=a)&(q<b)&(P>=lo)&(P<hi)
            if not good.any():break
            total=w[good].sum()
            wt=w[good]/total
            z=.5*y[good,1:3].sum(1)
            groups.append((z,wt,Z+np.log(total)))
            r[side+'_maxerr']=np.max(abs(y[good][:,[0,3,4,5]]));r[side+'_post']=total
            for name,v in [('A',mA[good]),('B',mB[good]),('Gaia',y[good,1]),('KPIC',y[good,2]),('total',2.*z)]:
                for suf,value in zip(('16','50','84'),wquant(v,wt)):r[side+'_'+name+suf]=value
        if len(groups)==2:
            (x,u,l),(y,v,h0)=groups
            r.update(ratio(x,y,u,v))
            r['nested']=h0-l+np.log(np.log(100.)/np.log(13./.03))
            rows.append(r)
    return rows
def full(idx,rep=0,exponent=15):
    out=[];contrast=[]
    for j in ([0,1] if idx<=6 else [0]):out+=odds(idx,rep,j,exponent)
    if idx<=6:
        for j in ([0,1] if idx==0 else [0]):contrast+=transfer(idx,rep,j)
    write('conditional_%02d_%d'%(idx,rep),out)
    if contrast:write('assignment_%02d_%d'%(idx,rep),contrast)
if __name__=='__main__':full(*map(int,sys.argv[1:]))
