"""Alternative integral for assigning a common sky wobble to the star.

Reweight the broad stellar orbit calculation over the intersection of
allowed amplitudes and periods. The apparent amplitude corresponds to
mA = qB (MA^2 MB)^(1/3), all masses in M_J. At fixed wide state the mass
Jacobian is one in log coordinates. The resulting expression is tested
with both variants of the orbit evaluator on the same draws.
"""
from matched_forward import *
from velocity_integral import LOGM
import stellar_bands as sb
def adjust(M,Z,known):
    L=np.cbrt((M[:,4]*MJ)**2*M[:,5])
    u=np.maximum(.001,.03/L);v=np.minimum(.1,13./L)
    q=np.exp(Z[:,1])/L
    a=logwidth(M,Z[:,2],True,known)
    b=logwidth(M,Z[:,2],False,known)
    w=np.minimum(a,b)
    keep=(w>0.)&(Z[:,0]<=np.log(10.)+w)&(u<=q)&(q<=v)
    out=np.full(len(Z),-np.inf)
    out[keep]=np.log(LOGM/np.log(v[keep]/u[keep]))+np.log(a[keep]/w[keep])
    return out,q
def verify(m,X,M,Z,L):
    sel=np.unique(np.r_[np.flatnonzero(np.isfinite(L))[:32],np.flatnonzero(~np.isfinite(L))[:32]])
    Y=insert(X[sel],Z[sel],0,m.nw)
    native=m.batch(Y,'A')[0]
    p,q=adjust(M[sel],Z[sel],m.known)
    np.testing.assert_allclose(p,L[sel],atol=1.e-10)
    Y[:,m.nw+1]=np.log(q)
    lib.set_hill(m.ptr,0.);lib.set_intersection(m.ptr,2);motion(m,15)
    host=m.batch(Y,'B')[0]
    lib.set_intersection(m.ptr,0);motion(m,0);lib.set_hill(m.ptr,.4)
    valid=np.isfinite(p)
    assert valid.sum() and (native[valid]>-1.e90).all()
    assert np.array_equal(host>-1.e90,valid)
    return np.max(abs(host[valid]-native[valid]+np.log(LOGM/np.log(100.))-p[valid]))
def distribution(lw,ids):
    ok=np.isfinite(lw)
    if not ok.any():return dict(value=0.,peak=0.,ess=0.,valid=0)
    w=probability(lw)
    b=np.bincount(ids,weights=w)
    return dict(value=np.exp(logsumexp(lw)),peak=b.max(),ess=ess(b),valid=int(ok.sum()))
def evaluate_case(token,r):
    key,case=token.split('.');m,g=loadmodel(key,case,r)
    X,M,W,src=reference(m,g,r,0);n=m.nw
    base=dict(key=key,case=case,hd=m.k,rep=r,src=src['seed'])
    menu={s:v[2:] for s,v in sb.bands.items() if v[:2]==(key,case)}
    data=[]
    for file in sorted((O/'rvq').glob(key+'_'+case+'_*.npz')):
        if 'test' in file.name:continue
        z,=[a for a in read('rvq_rate_'+file.stem) if a['link']=='A0' and a['label']=='nominal']
        if int(z['src'])!=r:continue
        with np.load(file) as F:
            T=F['sample'];idx=F['sets'][0];labels=F['labels']
            assert labels[0]=='nominal'
        N=len(idx);assert int(z['n'])==N
        a=T[:,9]-np.log(N)
        assert abs(np.exp(logsumexp(a))-float(z['bf']))<1.e-9
        w,q=adjust(M[idx],T[:,:7],m.known)
        u=np.isfinite(a)
        s=np.flatnonzero(u)
        # Build an equal mixture of tiny and appreciable contributions
        # for direct evaluator comparisons.
        test=np.r_[s[:1200],s[np.argsort(-a[s])[:1000]],np.flatnonzero(u&np.isfinite(w))[:128]]
        err=verify(m,X[idx[test]],M[idx[test]],T[test,:7],w[test])
        assert err<1.e-5,err
        mask=np.zeros(N,bool)
        pieces={'complete':np.ones(N,bool)}
        for name,(lo,hi) in menu.items():
            b=(T[:,0]>=np.log(lo))&(T[:,0]<np.log(hi))
            assert not (mask&b).any()
            mask|=b;pieces[name]=b
        pieces['rest']=~mask
        for name,b in pieces.items():
            stat=distribution(np.where(b,w+a,-np.inf),idx)
            data.append(dict(base,kind='grid',source=z['seed'],name=name,size=N,
                  validation=err,ordinary=np.exp(logsumexp(a[b])),**stat))
    if not data:raise ValueError(token)
    for name in menu:
        p,t=sb.inputA(name,r,1)
        with np.load(p) as F:
            H=F['x'];B=F['meta'];W=probability(F['lw'])
        raw=read('abbar_first_'+name+'_'+str(r))
        u,=[x for x in raw if x['link']=='A0' and x['label']=='nominal']
        c=float(u['contribution']);assert abs(c/np.exp(float(u['ell']))-sb.position(name))<1.e-8
        z=H[:,n:n+7];ids=np.arange(len(W))
        d,L=adjust(B,z,m.known)
        # The restricted fit is sampled from the original noise law.
        # No further velocity quadrature correction applies here.
        keep=W>0
        with np.errstate(divide='ignore'):v=np.log(c)+np.log(W)+d
        stat=distribution(v,ids)
        data.append(dict(base,kind='local',source=t['seed'],name=name,size=len(W),
            validation='',ordinary=c,**stat,overlap=u['overlap'],split=u['split']))
    write('mtreuse_'+key+'_'+case+'_'+str(r),data)
    print(token,r,len(data),max(x['validation'] or 0 for x in data),flush=True)
if __name__=='__main__':
    tokens=sys.argv[1].split(',')
    r,i=divmod(int(os.environ['SLURM_ARRAY_TASK_ID']),len(tokens))
    evaluate_case(tokens[i],r)
