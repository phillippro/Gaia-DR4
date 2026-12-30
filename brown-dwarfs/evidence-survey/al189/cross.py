"""Held-out prediction of B across whole time intervals.
No period, orientation, jitter, colour term, position or motion is learned
from the omitted observations in a training run. These are cross-validation
tests on archival data already used in the discovery analysis.
"""
from fit import *
from check import orbit
from scipy.special import expit
from scipy.optimize import brentq
from scipy.linalg import cho_solve
from clock_noise import Clock,leggauss
def unconditional(tag,order=128):
    c=Clock(tag,'zero',order)
    a,w=leggauss(order)
    return logsumexp(np.log(.5*w)+[c(c.transform(np.array([v]))) for v in .5*(a+1.)])
def outside(tag,model=4):
    t=Model(tag,model);o=Model(parent(tag),model)
    b=o.dat[1];use=keep_cv(b['t'],int(tag[-1]))|(b['ir']>0)
    for key in ('x','t','y','pf','g','d','u','v'):
        z=b[key];np.testing.assert_allclose(t.dat[1][key],z[np.ix_(use,use)] if key in ('g','d') else z[use],atol=1.e-9)
    return t,o,use
def independent(t,o,use,x):
    """Condition B's omitted positions on Training B, including
    shared scan/epoch errors and uncertainty in the linear parameters."""
    b=o.dat[1]
    C=b['d']+b['g']*x[1]**2
    tt,aa=t.result(x);_,cc=o.result(x)
    # M0, the q<0.1 and m<13 priors and the dark secondary prior.
    motion=np.zeros(len(C))
    if 1 in t.slots:
        sky,amp,*_=orbit(b['t'],x[3:11])
        motion=amp*(b['u']*sky[0]+b['v']*sky[1])
    X=b['x'][use];R=C[np.ix_(~use,use)]
    l=cholesky(C[np.ix_(use,use)],lower=True)
    W=cho_solve((l,True),np.column_stack([X,R.T])).T
    G=W[:X.shape[1]];Q=W[len(G):];H=b['x'][~use]-Q@X
    Z=H@np.linalg.inv(G@X)
    U=Q+Z@G
    pp=b['pf']+motion
    r=pp[~use]-U@pp[use];a=aa[0]-PI
    y=b['y']-PI*motion
    pred=U@y[use]+PI*motion[~use]+a*r
    V=C[np.ix_(~use,~use)]-Q@R.T+Z@H.T+aa[1]**2*np.outer(r,r)
    L=cholesky(V,lower=True)
    z=solve_triangular(L,b['y'][~use]-pred,lower=True)
    score=-.5*(z@z+len(z)*np.log(TAU))-np.log(np.diag(L)).sum()
    exact=o(x)-tt
    assert abs(score-exact)<2.e-6,(score,exact)
    return pred,V,score,score-exact
def tests():
    rng=np.random.default_rng(684173)
    out=[]
    for tag in CV+['gaia','base']:
        z=unconditional(tag);err=abs(z-unconditional(tag,208))
        assert err<2.e-6,(tag,err)
        if tag not in CV:
            out.append(dict(tag=tag,logz=z,error=err,n=0,conditional=0.))
            continue
        dv=[]
        for j in (0,2,4,7):
            t,o,use=outside(tag,j)
            for i in range(9):
                u=t.transform(rng.random(t.dim));dv.append(abs(independent(t,o,use,u)[3]))
        out.append(dict(tag=tag,logz=z,error=err,n=len(dv),conditional=max(dv),train=sum(use[:50]),hold=sum(~use)))
    save(P/'cv_validation.csv',out)
    print('CV checks',len(out),max(x['error'] for x in out),max(x['conditional'] for x in out))
def repeat(tag,rep,n=2048):
    start=time.time()
    observations=[r for r in read(D/'al.csv') if r['body']=='B' and r['mode']=='standard']
    rows=[];detail=[];f=int(tag[2:])
    for j in (0,2,4,7):
        t,o,use=outside(tag,j)
        rng=np.random.default_rng(152154+1000*TAGS.index(tag)+rep*10+j)
        def load(z):
            with np.load(file(z,j,rep)) as a:
                return a['x'],a['w'],a['ll'],float(a['logz'])
        a,v,m,M=load(tag)
        b,w,y,Y=load(parent(tag))
        h=np.array([o(x) for x in a])-m
        q=y-np.array([t(x) for x in b])
        val=brentq(lambda r:v@expit(h-r)-w@expit(r-q),-2.e4,2.e4,xtol=1.e-10)
        overlap=2.*(v@expit(h-val))
        direct=logsumexp(np.log(v)+h)
        u=np.exp(np.log(v)+h-direct)
        ix=np.searchsorted(v.cumsum(),(np.arange(n)+rng.random())/n)
        pred=[];unc=[];er=[]
        for k in ix:
            p,V,s,dv=independent(t,o,use,a[k])
            pred.append(p);unc.append(V);er.append(abs(dv))
        pred=np.stack(pred);unc=np.stack(unc)
        obs=o.dat[1]['y'][~use]
        mean=pred.mean(0);U=unc.mean(0)+np.cov(pred,rowvar=False,ddof=0)
        res=obs-mean;mahal=res@np.linalg.solve(U,res)
        row=dict(train=tag,parent=parent(tag),fold=f,model=j,rep=rep,nhold=len(obs),
            fullZ=Y,trainZ=M,bridge=val,overlap=overlap,nested=Y-M,forward=direct,ess=1./(u@u),top=max(u),
            effective1=1./(v@v),effective2=1./(w@w),check=max(er),
            draw=n,rms=np.sqrt(np.mean(res**2)),mahal=mahal,width=np.mean(np.sqrt(np.diag(U))))
        if j:
            pp=a[:,3];row.update(P16=qtile(pp,v)[1],P50=qtile(pp,v)[2],P84=qtile(pp,v)[3],
                        p650=v@((pp>650)&(pp<800)))
        rows.append(row)
        for i,k in enumerate(np.flatnonzero(~use)):
            assert k<len(observations) and abs(float(observations[k]['day'])-EPOCH-o.dat[1]['t'][k])<1.e-8
            detail.append(dict(train=tag,fold=f,model=j,rep=rep,k=k,transit=observations[k]['transit_id'],
                mjd=55197.+float(observations[k]['day']),obs=obs[i],pred=mean[i],sd=np.sqrt(U[i,i]),diff=res[i]))
        print(tag,j,rep,val,overlap,direct,time.time()-start,flush=True)
    for mode,u in [('scores',rows),('resid',detail)]:
        save(P/('cv_'+mode+'_'+tag+'_'+str(rep)+'.csv'),u)
if __name__=='__main__':
    if sys.argv[1]=='check':tests()
    else:
        i=int(os.environ['SLURM_ARRAY_TASK_ID']);repeat(sys.argv[1]+str(i%7+1),i//7)

