"""Conditional circular screens and frequency aliases for HD 13724.

This is a diagnostic at samples of the full wide-orbit and nuisance
posterior. Peaks of conditional curves are not marginal Bayes factors.
The eccentric searches are in season137.py. Keep physical RV coherence:
sin/cos coefficients are shared by every instrument, including Gaia.
"""
from season137 import *
from influence137 import projected
from scipy.linalg import block_diag
from scipy.signal import find_peaks
from scipy.special import logsumexp
p0=np.array([142.22895,346.,365.25636,173.,920.])
def trig(t,ps):
    angle=2*np.pi*(t[:,None]-55000.)/np.atleast_1d(ps)
    return np.stack((np.sin(angle),np.cos(angle)),axis=2)
def projection(t,f1,f2,V):
    x=trig(t,[f1])[:,0]
    y=trig(t,[f2])[:,0]
    G=x.T@V@x;H=y.T@V@y
    c=np.linalg.solve(np.linalg.cholesky(G),x.T@V@y)
    s=np.linalg.svd(np.linalg.solve(np.linalg.cholesky(H),c.T),compute_uv=False)
    assert 1+1.e-8>=max(s)
    return min(s),max(s)
def scan(t,f,V,y,tau=5.):
    x=trig(t,f)
    n=len(t)
    # Same Gaussian circular prior (m/s per quadrature) for every period.
    VX=(V@x.reshape(n,-1)).reshape(x.shape)
    M=np.einsum('tpi,tpj->pij',x,VX)
    a=1./tau**2
    G=M+np.eye(2)*a
    b=np.einsum('tpi,t->pi',VX,y-y.mean())
    e=np.linalg.solve(G,b[...,None])[:,:,0]
    amp=np.linalg.norm(e,axis=1)
    loglike=.5*((b*e).sum(1)-np.linalg.slogdet(G/a)[1])
    # Independent dense formula in the projected column space.
    iv=len(f)//3;U=x[:,iv]
    C=np.eye(n)+tau**2*U@(U.T@V)
    yy=y-y.mean()
    check=.5*(yy@V@(yy-np.linalg.solve(C,yy))-np.linalg.slogdet(C)[1])
    err=abs(check-loglike[iv]);assert err<.0001
    return loglike,amp,err
def run(s,name,rep=0,n=48):
    assert 'bad' not in s
    d=make(s,rep%3);m=build(d)
    h=HOSTS[model(name)]
    q=m.nw+7*len(h)
    p,c=source(s,name,rep)
    rng=np.random.default_rng(c['seed']+197927)
    with np.load(p) as a:
        w=probability(a['lw'])
        X=a['x'][resamp(w,n,rng)]
    y=np.array([d['yr']-m.predict(x[:q],h)[0][m.rcol] for x in X])
    V=[]
    for j,inst in enumerate(d['ins']):
        i=d['ii']==j
        t=d['tr'][i];L=np.exp(-abs(t[:,None]-t)/10.)
        A=d['act'][i,4:]
        r=X[:,q+3,None,None];sig=X[:,q+6+j,None,None]
        C=A@A.T+np.diag(d['er'][i]**2)+sig**2*((1.-r)*np.eye(len(t))+r*L)
        iv=projected(C,y[:,i])[0]
        V.append(iv)
    assert np.all(np.diff(d['ii'])>=0)
    t=d['tr'];span=t.max()-t.min()
    P=np.unique(np.r_[p0,1./np.linspace(.001,.1,int(np.ceil(span*.099*10))+1)])
    logx=[];mag=[];checks=[];alias=[]
    for i in range(n):
        W=block_diag(*(v[i] for v in V))
        vals,a,err=scan(t,P,W,y[i]);logx.append(vals);mag.append(a);checks.append(err)
        alias.append([projection(t,f,g,W) for f,g in zip(p0[[0,0,1,0,1]],p0[[1,2,2,3,4]])])
    L=np.array(logx);mag=np.array(mag);A=np.array(alias)
    level=np.median(L,axis=0)
    common=dict(setting=s,name=name,rep=rep,n=n,measurements=len(t),span=span,frequencies=len(P),maxerr=max(checks))
    out=[]
    def rec(k,label):
        val=L[:,k];a=mag[:,k]
        return dict(**common,subset=label,period=P[k],score=level[k],q16=np.quantile(val,.16),q84=np.quantile(val,.84),
                    fraction_top=np.mean(L.argmax(1)==k),amp=np.median(a),amp16=np.quantile(a,.16),amp84=np.quantile(a,.84))
    for j,f in enumerate(p0):
        ix,=np.flatnonzero(P==f);out.append(rec(ix,'ref'+str(j)))
    for a,b,label in [(141.,144.,'142'),(338.,354.,'346'),(354.,380.,'year'),(860.,1000.,'long')]:
        iv=np.flatnonzero((P>=a)&(P<=b));out.append(rec(iv[level[iv].argmax()],'band'+label))
    for r,i in enumerate(sorted(find_peaks(level)[0],key=lambda k:-level[k])[:12]):out.append(rec(i,'peak%02d'%(r+1)))
    for j,(f,g) in enumerate(zip(p0[[0,0,1,0,1]],p0[[1,2,2,3,4]])):
        mat=A[:,j]
        out.append(dict(**common,subset='alias',period=f,period2=g,minimum=np.median(mat[:,0]),
                   maximum=np.median(mat[:,1]),max95=np.quantile(mat[:,1],.95),window=abs(np.exp(2j*np.pi*t*(1/f-1/g)).mean())))
    # Which observing series agrees in phase and amplitude?
    for i,f in enumerate(p0):
        for j,ins in enumerate(d['ins']):
            mask=d['ii']==j
            x=trig(t[mask],[f])[:,0];W=V[j]
            N=x.T@W@x
            b=(x.T@W@(y[:,mask]-y[:,mask].mean(1,keepdims=True))[...,None])
            H=N+np.eye(2)/25.
            S=np.linalg.inv(H);e=S@b
            values=.5*((b*e)[:, :,0].sum(1)-np.linalg.slogdet(25.*H)[1])
            mu=e[:,:,0].mean(0);u=S.mean(0)+np.cov(e[:,:,0].T)
            out.append(dict(**common,subset='specific',instrument=ins,count=mask.sum(),period=f,score=np.median(values),
                        sin=mu[0],cos=mu[1],sdsin=np.sqrt(u[0,0]),sdcos=np.sqrt(u[1,1]),cov=u[0,1]))
    write('ssscan_'+sid(s)+'_'+name+'_'+str(rep),out)
    print(s,name,len(out),level.max(),P[level.argmax()],max(checks))
if __name__=='__main__':
    _,idx,settings,names,*samples=sys.argv
    ss=settings.split(',');nn=names.split(',')
    q,k=divmod(int(idx),len(nn));rep,j=divmod(q,len(ss))
    run(ss[j],nn[k],rep,*map(int,samples))

