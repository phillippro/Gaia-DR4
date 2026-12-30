"""Test the full joint orbit against SOPHIE for G 239-25. Keep only
samples fitted *without* SOPHIE. Score all dates with new flat offsets and
a log-uniform additive noise for the new instrument. One marginalized
unknown bad epoch is an option. The other reductions are alternatives.
"""
import anchors as an
from anchors import (np,sys,os,ll,ex,sr,HERE,check,T,KV,Y,read,write,logsumexp)
from numpy.polynomial.legendre import leggauss
from scipy.special import expit
from scipy.linalg import null_space
from functools import lru_cache
dest=HERE/'heldout'
bases=['g239-hip-ground-faint'+k+'-smallA' for k in ('','-cls')]
cases=[(c,j,r) for c in bases for j in range(4) for r in range(3)]
cases.extend((c+'+'+g,j,r)for c in bases for g in ('G30','G121','G40','G241')
             for j in (1,3) for r in range(3 if g in ('G30','G121') else 2))
def read_sophie():
    labels=[];v=np.array(an.ground('g239',{'soph','noKeck'},labels))
    t,y,e,k=v.T
    assert labels==['S4','S5a','S5b'] and len(t)==37
    ids=[r['obs']for r in read(an.I/'optical.csv')if r['origin']=='SOPHIE']
    y*=1.e3;e*=1.e3
    return t,y,e,np.eye(3)[k.astype(int)],ids
ts,ys,es,O,ids=read_sophie()
def velocity(t,P,e,f):
    m=T*((t[None,:]/P[:,None]+f[:,None]+.5)%1.-.5)
    e=e[:,None];z=m.copy()
    for _ in range(11):
        z-=(z-e*np.sin(z)-m)/(1.-e*np.cos(z))
    assert abs(z-e*np.sin(z)-m).max()<1.e-10
    return np.stack((-np.sin(z),np.sqrt(1-e**2)*np.cos(z)),axis=2)*(T/P[:,None]/(1.-e*np.cos(z)))[:,:,None]
def orbit(t,p,m,j):
    q=p[:,3];scale=KV/m[:,36]
    a,d,b=np.linalg.svd(m[:,37:41].reshape(-1,2,2))
    z=b[:,1,:]*np.sqrt(np.maximum(0.,d[:,0]**2-d[:,1]**2))[:,None]
    z[z[:,0]<0]*=-1.
    v=velocity(t,p[:,0]*Y,p[:,1],p[:,2])
    out=(v*z[:,None,:]).sum(-1)*(q/(1.+q)*scale)[:,None]
    inn=0.
    if j&1:
        v=velocity(t,p[:,14],p[:,15],p[:,16])
        a=p[:,17]*np.sqrt(1.-p[:,18]**2)*scale
        inn=a[:,None]*(v[:,:,0]*np.sin(p[:,20,None])+v[:,:,1]*np.cos(p[:,20,None]))
    return np.stack([inn-out,inn+out],axis=1)
def compare(h,p,m):
    t,y,e,k=h.rv.T
    V=orbit(t,p,m,h.model)
    R=y[None,None,:]-V
    W=1./(e**2+p[:,49+k.astype(int)]**2)
    ll0=.5*np.log(W).sum(1)-.5*(len(y)-len(h.src))*np.log(T)
    chisq=0.
    for a in range(len(h.src)):
        i=k==a;w=W[:,i];Y=R[:,:,i]
        sw=w.sum(1)
        mu=(Y*w[:,None,:]).sum(2)/sw[:,None]
        chisq=chisq+((Y-mu[:,:,None])**2*w[:,None,:]).sum(2)
        ll0-=.5*np.log(sw)
    values=ll0+logsumexp(-.5*chisq,axis=1)-np.log(2.)
    branch=expit(.5*(chisq[:,1]-chisq[:,0]))
    a=abs(values-m[:,9]).max();b=abs(branch-m[:,61]).max()
    assert a<2.e-5 and b<1.e-6,(a,b)
    return a,b
@lru_cache(None)
def grid(n):
    x,w=leggauss(n)
    return .4*2500.**(.5*(x+1.)),.5*w
def precision(C,s2):
    W=1./s2;B=C.T*W
    P=np.diag(W)-B.T@np.linalg.solve(B@C,B)
    Z=-.5*(np.log(s2).sum()+np.linalg.slogdet(B@C)[1]+(len(s2)-C.shape[1])*np.log(T))
    return P,Z
def exact(C,e,R):
    # Comparison by orthogonal contrast covariance, with the offset
    # normalization restored for each selected subset.
    H=null_space(C.T)
    L=np.linalg.cholesky(H.T@(e[:,None]*H))
    d=np.linalg.solve(L,H.T@R.T)
    return -.5*((d*d).sum(0)+H.shape[1]*np.log(T)+np.linalg.slogdet(C.T@C)[1])-np.log(np.diag(L)).sum()
def calc(R,C,e,n,mix=(),test=False):
    terms=[];winner=None
    if mix:winner=ids.index('1345530')
    scores={k:np.full(len(R),-np.inf) for k in ['simple']+[str(x) for x in mix]+(['named','single'] if mix else [])}
    for J,w in zip(*grid(n)):
        var=e**2+J**2;K,b=precision(C,var)
        X=R@K
        z=np.log(w)+b-.5*(R*X).sum(1)
        scores['simple']=np.logaddexp(scores['simple'],z)
        if test:terms.append(np.max(abs(exact(C,var,R)+np.log(w)-z)))
        for width in mix:
            # Bayes factor for broadening any one observation, including
            # the change of determinant after integrating every offset.
            D=np.diag(K)
            V=.5*(X*X/(D+width**-2)-np.log1p(width**2*D))
            if test:
                for i in (0,winner,len(e)-1):
                    new=var.copy();new[i]+=width**2
                    terms.append(np.max(abs(exact(C,new,R)+np.log(w)-z-V[:,i])))
            one=z+logsumexp(V,axis=1)-np.log(len(e))
            scores[str(width)]=np.logaddexp(scores[str(width)],np.logaddexp(z,one)-np.log(2.))
            if width==200:
                scores['named']=np.logaddexp(scores['named'],z+V[:,winner]-np.log(2*len(e)))
                scores['single']=np.logaddexp(scores['single'],one)
    return scores,max(terms,default=0.)
def score(P,n,lag=0.,test=False):
    r=ys-P
    ix=np.array(ids)!='1345530';recent=(O[:,-1]==1)&ix
    cases=[('all',np.ones(len(r[0]),bool),O,[200] if lag else [50,200,1000]),
           ('trim',ix,O[ix],[])]
    if not lag:
        cases.extend([('latest',recent,O[recent,-1:],[]),('slope',ix,np.c_[O[ix],ts[ix]/Y],[])])
    result={};err=0.
    for st,sel,C,q in cases:
        g,v=calc(r[:,sel],C,es[sel],n,q,test)
        err=max(v,err)
        for k,x in g.items():
            label=st if k=='simple' else ('bad'+k if k.isdigit() else k)
            result[label]=x
    assert err<3.e-5,err
    return result,err
def run(i,chk=False):
    c,j,r=cases[i]
    parent=c.split('+')[0]
    h=an.Anchored(parent,j)
    assert h.src[-2:]==['K1','K2'] and not any(k.startswith('S') for k in h.src)
    path=sr.ROOT.parent/('primary_intervals' if '+' in c else 'anchored')/(sr.stamp(c,j,r)+'.npz')
    with np.load(path) as z:
        p=z['p'];m=z['meta'];w=z['w'];logz=float(z['logz'])
        assert abs(w.sum()-1.)<1.e-7
    if chk:
        rng=np.random.default_rng(901);ix=rng.choice(len(w),48,p=w);p=p[ix];m=m[ix];w=np.full(len(ix),1./len(ix))
    n=len(w)
    a,b=compare(h,p,m)
    weighted=np.column_stack((m[:,61],1.-m[:,61]))
    lnbranch=np.log(weighted,where=weighted>0.,out=np.full_like(weighted,-np.inf))
    out=[]
    for lag in [0.,-.5,.5]:
        V=orbit(ts+lag,p,m,j).reshape(n*2,-1)*1.e3
        d=0.;res=[]
        for k in range(0,len(V),4096):
            x,u=score(V[k:k+4096],112,lag)
            res.append(x)
        Y={name:np.concatenate([u[name] for u in res]) for name in res[0]}
        # Compare numerical rules on high-weight states and on the
        # states most important under each updated prediction.
        ix=np.unique(np.concatenate([np.argsort(-w)[:8]]+[np.argsort(-logsumexp(v.reshape(n,2)+lnbranch,axis=1)-np.log(w))[:3] for v in Y.values()]))
        ix=(2*ix[:,None]+np.arange(2)).ravel()
        t,ee=score(V[ix],164,lag,test=chk)
        for name,v in Y.items():
            if name=='named':continue
            p0=logsumexp(v.reshape(n,2)+lnbranch,axis=1)
            value=logsumexp(np.log(w)+p0)
            wt=np.exp(np.log(w)+p0-value)
            sel=ix//2;branch=ix%2
            d=np.max(abs(t[name]-v[ix])[weighted[sel,branch]>1.e-7])
            rec=dict(case=c,model=j,rep=r,law=name,lag=lag,base=logz,ln_pred=value,
                  n=n,eff0=1./(w@w),eff=1./(wt@wt),largest=wt.max(),err_rv=a,err_branch=b,err_dense=ee,err_quad=d,
                  mass0=w@m[:,5],mass1=wt@m[:,5],substellar=wt@(m[:,5]<80.))
            if name=='bad200':
                v0=logsumexp(Y['named'].reshape(n,2)+lnbranch,axis=1)
                rec['prob_id1345530']=np.exp(logsumexp(np.log(w)+v0)-value)
                v1=logsumexp(Y['single'].reshape(n,2)+lnbranch,axis=1)
                rec['prob_any']=.5*np.exp(logsumexp(np.log(w)+v1)-value)
            if j&1:
                for s,x in [('period',p[:,14]),('ecc',p[:,15]),('mA',m[:,6])]:
                    rec[s+'_old']=sr.quantile(x,w)[2];rec[s+'_new']=sr.quantile(x,wt)[2]
            out.append(rec)
    dest.mkdir(exist_ok=True)
    write(dest/(('test_' if chk else 'score_')+str(i)+'.csv'),out)
    print(i,c,j,r,n,len(out),a,b,max(x['err_quad'] for x in out),flush=True)
def test():
    rng=np.random.default_rng(901220)
    tests=[]
    for j in range(4):
        h=an.Anchored(bases[0],j)
        v=[]
        for x in rng.uniform(.1,.9,(10000,h.dim)):
            near,p,m=h.get(x)
            if near>-1.e50:v.append((p,m))
            if len(v)>=12:break
        p,m=map(np.stack,zip(*v))
        a,b=compare(h,p,m)
        q=orbit(ts,p,m,j).reshape(-1,len(ts))
        z,c=score(rng.normal(size=q.shape)*4.,20,test=True)
        print(j,len(q),a,b,c)
        tests.append(dict(j=j,n=len(q),rv=a,branch=b,mix=c))
    write(HERE/sys.argv[2],tests)
if __name__=='__main__':
    if sys.argv[1]=='test':test()
    else:
        i=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
        if sys.argv[1]=='check':
            for k in (0,4,15,23):run(k,True)
        else:run(i)
