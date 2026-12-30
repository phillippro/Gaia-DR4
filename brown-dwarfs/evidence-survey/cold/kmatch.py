"""Force an identical three-dimensional short reflex onto A or B.

B relative to A is unchanged to rounding before any refit. Absolute scans,
stellar and companion velocities are not unchanged. This comparison uses
one common distribution of displacements, not equal mass distributions.
Absolute and Keck-only decompositions diagnose which data carry the test.
"""
from kconditional import *
from krvs import pfit
from scipy.linalg import solve_triangular
DEST=HERE/'kmatch'
def single(star,floor,common=.35):
    # Complete orthonormal contrasts remove the velocity zero. The contrast
    # normalization is constant across transfer hypotheses.
    m=star.m-.5
    C=star.cov+np.outer(m,m)*(floor**2+common**2)
    n=len(m)
    H=np.linalg.qr(np.ones((n,1)),mode='complete')[0][:,1:]
    D=solve_triangular(np.linalg.cholesky(H.T@C@H),H.T,lower=True)
    def log(y):
        x=(star.y[None,:]-y)@D.T
        return -.5*np.sum(x*x,axis=1)
    return log
def raw_rvs(p,ref='gl752_main_clean',step=1.):
    with np.load(HERE/'rvs'/(ref+'.npz'))as z:
        v,b,a,t=[z[k].astype(float)for k in ('v','b','a','time')]
    zero=pfit(v,b,a,np.zeros((1,len(t))),step)[0]
    d=[]
    for i in range(0,len(p),2048):
        x=orbit_rv(t-(ll.JD-2455197.5),np.full(len(t),14./86400.),p[i:i+2048])
        d.append(pfit(v,b,a,x,step)-zero)
    return np.concatenate(d)
def test_relative(a,b,t):
    maxdiff=0.
    for x,y in zip(a[:16],b[:16]):
        # Recompute independent time-dependent displacements and derivatives.
        r,v=check.orbit(t,*x[:3]);s,w=check.orbit(t,*y[:3])
        for m,n in [(r,s),(v,w)]:
            maxdiff=max(maxdiff,np.max(abs(m@check.matrix(x).T+n@check.matrix(y).T)))
    assert maxdiff<1.e-10,maxdiff
    return maxdiff
def check_likelihood(c,r,log):
    with np.load(RAW/(f'kjMain_wise_{c}_{r}_70_main_std.npz'))as a:
        errs=[np.max(abs(log[k]-a[k]))for k in ('ln','lbase','mbb','apo_ratio','lshift')]
        assert max(errs)<1.e-6,(c,r,errs)
        return max(errs)
def run(c,r,power,kind,op='main'):
    t0=time.time();n=1<<power;scale=70.
    ref=cname(c);tag='kjMain' if c=='wise' and op=='main' else 'paired'
    # Match the already executed B quadrature and its conditional astrometric
    # draws point by point. Avoid compensating for a small or large RV fit
    # by reselecting the period interval on the alternative host.
    seed=nam('LP31249'+str(r)+c+tag+kind+str(scale)+op+'std')
    idx=r%(3 if c in ('gaia','ps')else 2)
    h=Test(ref,2)
    z=qmc.Sobol(15,scramble=True,seed=seed).random_base2(power)
    with np.load(base(ref,2,idx))as f:
        w=f['w'].cumsum();w/=w[-1]
        q=np.searchsorted(w,z[:,0]);U=f['U'][q];L=f['ll'][q]
    p,checks=summary(c,h,U,L,z[:,1:],kind,scale)
    f=Spectra(op)
    a=single(f.A,.4);b=single(f.B,1.5)
    mirror=p['B'].copy();mirror[:,6]+=np.pi
    mA=minimum(h.meta[2],mirror[:,3],np.ones(n),mirror[:,0])
    pA=dict(A=mirror,massA=mA,relA=mirror[:,3]*(h.meta[2]*J+mA)/mA,B=p['A'].copy())
    checks['parity']=test_relative(mirror,p['B'],np.r_[h.data[:,0],f.time])
    # Independently verify that either displacement enters the correct row
    # of the absolute design at the correct epoch.
    h.model=1
    qa=[]
    for i in range(5):
        h.u[14:21]=mirror[i];h.u[21:28]=pA['B'][i]
        qa.append(h.inspect(U[i]))
    checks['qrA']=max(qa)
    g=raw_rvs(mirror)
    checks['pixel_diff']=np.max(abs(g[:32]-raw_rvs(mirror[:32],step=.5)))
    assert checks['pixel_diff']<.001
    rows=[];stem=f'{c}_{kind}_{r}_{power}_{op}'
    reserve={}
    for host,m,params,short in [('B',2,p,kind),('A',1,pA,'star')]:
        h.model=m
        d=redraw(h,U,L,params,seed+1)
        v,o,ok,guard,s=prepare(d,params,f,short,scale)
        # Both assignments receive the *same* shape restriction, including
        # a conservative hierarchy test calculated for placement in B.
        if host=='A':
            guard=d['alpha']/d['pi']/s['FL']*(1.-d['e'])/(p['relB']*(1.+p['B'][:,1]))
        assert np.isfinite(g).all()
        core=integrate(f,v,o,1.5)
        drift=integrate(f,v,o,1.5,drift=5.)
        specA=a(v[:,:f.na])
        specB=np.logaddexp(b((v+o)[:,f.na:]),b((v-o)[:,f.na:]))-np.log(2.)
        rvs=g if host=='A'else np.zeros(n)
        if host=='B' and tag=='kjMain' and power==16:
            checks['replay']=check_likelihood(kind,r,dict(ln=d['ln'],lbase=core,mbb=s['mbb'],apo_ratio=guard,lshift=drift))
        compare=dict(sky=0.,gaiaRV=rvs,keckA=specA,keckB=specB,onlyA=specA+rvs,keck=core,
            joint=core+rvs,wide=integrate(f,v,o,2.5)+rvs,flex=drift+rvs,
            moderate=integrate(f,v,o,1.5,drift=2.)+rvs)
        for name,llk in compare.items():
            reserve[host+name]=d['ln']+llk
        reserve[host+'pass']=ok&(guard>=5.)
        reserve[host+'longmass']=s['mbb']
        for cut,eligible in [('all',ok),('screen',ok&(guard>=5.)),('planet',ok&(guard>=5.)&(mA<=13.))]:
            assert eligible.any()
            for lab,llk in compare.items():
                ell=np.where(eligible,d['ln']+llk,-np.inf)
                ln=logsumexp(ell);w=np.exp(ell-ln)
                row=dict(stem=stem,c=c,r=r,regime=kind,series=op,n=n,source=idx,host=host,cut=cut,test=lab,
                    logint=ln-np.log(n),ess=1./(w@w),peak=max(w),rate=np.mean(eligible),half=abs(logsumexp(ell[:n//2])-logsumexp(ell[n//2:])),**checks)
                if lab in ('sky','joint','flex'):
                    for k,x in [('P',mirror[:,0]),('axis',d['pi']*mirror[:,3]),('mA',mA),('mB',p['massB'])]:
                        qstats(row,k,w,x)
                rows.append(row)
    np.savez(RAW/('transfer_'+stem+'.npz'),mA=mA,mB=p['massB'],axis=p['B'][:,3],period=p['B'][:,0],**reserve)
    DEST.mkdir(exist_ok=True)
    write(DEST/('transfer_'+stem+'.csv'),rows)
    def diff(label,cut):
        return sum((1 if v['host']=='B'else -1)*v['logint']for v in rows if v['cut']==cut and v['test']==label)
    print(stem,checks,'ln B/A',np.round([diff(q,'screen')for q in compare],3),'seconds',time.time()-t0,flush=True)
def main():
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    p,c,k,a=sys.argv[1:5]
    cases=list(product(c.split(','),k.split(','),a.split(',')))
    r,j=divmod(i,len(cases));ck,kg,op=cases[j]
    run(ck,r,int(p),kg,op)
if __name__=='__main__':main()
