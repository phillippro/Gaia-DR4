"""A bounded-cost two-stage importance calculation of Newtonian evidence.

Make K draws against the binary posterior and the physical satellite prior.
Possible draws are screened with the inexpensive noninteracting ellipse.
Choose one member with strictly positive probability, calculate the full
three-body trajectory there and restore its exact weight. The expected
contribution conditional on the pool is the average across all K.
"""
from mass_arc import *
from scipy.special import logsumexp
def pick(a,u):
    # a includes the known proposal correction. Every candidate can be
    # evaluated, even if its approximate model was outside support.
    k=len(a)
    s=.80*np.maximum(a,-120.)
    pr=.12/k+.88*np.exp(s-logsumexp(s))
    assert abs(pr.sum()-1.)<1.e-12 and np.min(pr)>=.12/k
    c=pr.cumsum();c[-1]=1.
    i=np.searchsorted(c,u,side='right')
    correction=-np.log(pr*k)
    np.testing.assert_allclose(np.exp(correction)*pr,np.full(k,1./k),rtol=1.e-11)
    return i,correction[i],pr[i],1./(pr@pr)

def execute(i,key,ng,n,years,tag,k,method,verify):
    tic=time.time();case,low,high,law,l,u=spec[key]
    assert case in ('full','gaia','base','weighted','plates') and law=='mass'
    h=Setup(case);quad=grid(h.d,3)
    a,block=divmod(i,ng);rep,j=divmod(a,2);j+=1
    f,b=readfit(case,rep,0)
    assert b['observations']==digest(h.d)
    cdf=np.cumsum(b['w']);cdf[-1]=1.
    proposal=Proposal(key,j,method)
    ss=seed(f'pool_{tag}_{key}_{rep}_{j}')
    rng=qmc.Sobol(10,scramble=True,seed=ss)
    if block:rng.fast_forward(block*k*n)
    draw=rng.random(k*n).reshape(n,k,10)
    # Independent selection random numbers. These do not enter proposals.
    U=np.random.default_rng(seed(f'select_{ss}_{block}')).uniform(size=n)
    off=13+7*(j-1);output=[]
    for r,cand in enumerate(draw):
        group=[]
        for t in cand:
            idx=np.searchsorted(cdf,t[0])
            x=b['p'][idx].copy();m=b['meta'][idx]
            draws,adj=proposal.sample(t[1:])
            xi,mass=unwrap(key,j,draws);x[off:off+7]=xi
            anchor=mass/[67.,53.][j-1]
            a=one(h,j,x,m,anchor,quad,False,years,False,'free',mass=mass)
            lw=a.get('logw',-np.inf)+adj
            group.append((lw,adj,idx,xi,mass,anchor,x,m,a))
        logw=np.array([t[0] for t in group])
        j0,tilt,pr,eff=pick(logw,U[r])
        loga,adj,idx,xi,mass,anchor,x,m,analytic=group[j0]
        rb=np.exp(logsumexp(logw)-np.log(k))
        fields=dict(tag=tag,cell=key,case=case,model=j,years=years,rep=rep,block=block,ng=ng,n=n,
             i=r,index=idx,P=xi[0],trial=mass,e=xi[1],ci=xi[4],phase=xi[2],node=xi[5],peri=xi[6],
             proposal='pool'+str(k)+method,correction=adj+tilt,seed=ss,group=k,chosen=j0,prob=pr,
             poolESS=eff,ellipse_pool=rb,pool_norm=np.mean([np.exp(q[1]) for q in group]),
             proposal_log=adj,choice_log=tilt)
        for physical in [False,True]:
            if physical or verify:
                a=one(h,j,x,m,anchor,quad,physical,years,verify,'free',mass=mass)
            else:a=analytic.copy()
            if 'logw' in a:
                assert abs(a['mass']-mass)<1.e-10
                a['bare']=a['logw'];a['logw']+=adj+tilt
                assert adj+tilt<=-np.log(.30*.12)+1.e-12
                a['frac']=a.pop('actual_frac')
                if not physical:assert abs(a['logw']-loga-tilt)<1.e-9
            output.append(dict(fields,law='dynamical' if physical else 'ellipse',**a))
        if verify or (r+1)%32==0:print(ss,r,a['out'],a.get('logw'),a.get('err'),time.time()-tic,flush=True)
    assert len(output)==n*2
    save(f'arc/{tag}_{key}_{j}_{rep}_{block}',output)
if __name__=='__main__':
    _,ix,kind,key,ng,n,y,tag,k,method=sys.argv
    assert kind in ('test','run') and method in ('box','prior') and int(k)>=2
    execute(int(ix),key,int(ng),int(n),int(y),tag,int(k),method,kind=='test')

