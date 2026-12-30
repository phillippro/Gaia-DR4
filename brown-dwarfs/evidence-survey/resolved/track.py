"""A conditional host experiment at the strongest mass-capped SCR peak.

Moving the projected orbit from B to A preserves B-A exactly. Evaluate
both line-of-sight signs of the added orbit and both of the wide orbit.
The track was selected on these data, so there is no global significance
in these fit ratios. This is intentionally independent of the normal
mass cuts and reports the mass on each host that would be required.
"""
import os
os.environ['SCR_FIXED']='1'
from likelihood import *
import time,sys
from scipy.special import expit
from search import identity,quantile
from check import reference
CASES=['main','omit','paired','quoted','noRV','rvs','noImages','sibling']
def waveform():
    r=max((a for a in read(D/'scr_ecc_shapes.csv') if a['statistic']=='score'),key=lambda a:float(a['score']))
    a=np.array([float(r['cap_'+c]) for c in 'AFBG']).reshape(2,2)
    l,s,u=np.linalg.svd(a)
    i=np.arctan2(l[1,0],l[0,0]);w=np.arctan2(-u[0,1],u[0,0])
    c=np.linalg.det(a)/s[0]**2
    y=np.array([*[float(r[k]) for k in ('day','ecc','phase')],s[0],c,i,w])
    np.testing.assert_allclose(rotate(y)[:2],a,atol=1.e-10)
    assert abs(s[0]-float(r['fit_cap_mas']))<1.e-7
    return y
class Fixed:
    def __init__(self,c,j):
        self.host=j;self.h=Likelihood(c,0)
        self.dim=self.h.dim
        self.h.model=j
        self.h.planets=[] if not j else [j-1]
        self.plan=waveform()
        a=self.plan.copy()
        a[-2]+=math.pi
        # Adding pi to the node changes both projected coordinates in
        # sign. The two remaining signs are a second node+periapse shift.
        self.h.u[14:21]=a
        self.h.u[21:28]=self.plan
        self.h.u[29]=-1.
    def __call__(self,z,detail=False):
        h=self.h
        k=h.vector(z)
        a=engine.scr_eval(h.ptr,h.up,self.host,h.op)
        if a<-1.e80:return -np.inf
        if self.host==1 and len(h.rv):
            k[19:21]+=math.pi
            b=engine.scr_eval(h.ptr,h.up,1,h.op)
            # Restore the exact constants. Repeated arithmetic would drift.
            k[19]=self.plan[5]+math.pi;k[20]=self.plan[6]
            assert b>-1.e80
            y=float(np.logaddexp(a,b))-math.log(2.)
        else:y=a
        if not detail:return y
        d=h.o
        period,e,ph,alpha,ci,*_=self.plan
        speed=alpha*T*KV/d[27]/period*math.sqrt((1.-ci*ci)/(1.-e*e))
        return y,np.array([k[0],k[1],k[3],d[27],d[4],d[5],d[6],d[7],speed,k[4],k[5],d[0]])
def check(file):
    rng=np.random.default_rng(730281)
    rows=[]
    for case in CASES+['relax']:
        a,b=Fixed(case,1),Fixed(case,2)
        eq=[];er=[]
        for k in range(2300):
            z=rng.random(a.dim)
            y=a(z);l=b(z)
            if not np.isfinite([y,l]).all() or min(y,l)<-5.e4:continue
            u,v=a.h.u.copy(),b.h.u.copy()
            assert u[29]==v[29]==-1.
            x=reference(a.h,u)[0]
            u[19:21]+=math.pi
            q=reference(a.h,u)[0]
            t=reference(b.h,v)[0]
            d=max(abs(l-t),abs(y-np.logaddexp(x,q)+math.log(2.)))
            assert d<1.e-4,(case,d)
            # Independent comparison of all relative image rows.
            days=b.h.data[b.h.ng:,0]
            if len(days):
                M=rotate(v[21:28])[:2]+rotate(u[14:21])[:2]
                eq.append(float(np.max(abs(M@orbit(days,*v[21:24])[0]))))
            er.append(d)
            if len(er)==20:break
        assert len(er)==20 and max(eq+[0.])<1.e-9
        rows.append(dict(case=case,checks=len(er),error=max(er),image=max(eq+[0.])))
    print('verified',max(x['error'] for x in rows),flush=True)
    write(P/file,rows)
def fit(index,live):
    import dynesty
    rep,q=divmod(index,3*len(CASES));c,j=divmod(q,3)
    if index<72:case=CASES[c]
    else:
        rep,j=divmod(index-72,3)
        assert rep<3
        case='relax'
    a=Fixed(case,j)
    seed=761609+index;start=time.time()
    args={'sample':'rslice','slices':7} if rep==1 else {'sample':'rwalk','walks':72}
    def step(r,n,nc,**kw):
        if n%2500==0:print(index,n,nc,r.logz,r.delta_logz,time.time()-start,flush=True)
    fit=dynesty.NestedSampler(a,identity,a.dim,nlive=live,bound='multi',rstate=np.random.default_rng(seed),**args)
    fit.run_nested(dlogz=.06,print_func=step,print_progress=True)
    r=fit.results
    i=r.logwt>r.logz[-1]-60.
    w=np.exp(r.logwt[i]-r.logz[-1]);w/=w.sum()
    pairs=[a(t,True) for t in r.samples[i]]
    y=np.array([u[1] for u in pairs])
    np.testing.assert_allclose([u[0] for u in pairs],r.logl[i],atol=1.e-7,rtol=0.)
    t=a.plan
    u=dict(case=case,model=j,rep=rep,algorithm=args['sample'],seed=seed,live=live,ncall=sum(r.ncall),logz=r.logz[-1],
           error=r.logzerr[-1],max_ll=r.logl.max(),ess=1./(w@w),seconds=time.time()-start,
           period=t[0],ecc=t[1],phase=t[2],alpha=t[3],ci=t[4],node=t[5],peri=t[6],
           p_above13=w@((y[:,6]+y[:,7])>13.),p_above10pct=w@(y[:,7]>.1*y[:,5]))
    for key,x in zip('Pw ew ratio pi MA MB ma mb K sA sB chi'.split(),y.T):
        for tag,d in zip(('05','16','50','84','95'),quantile(x,w)):u[key+tag]=d
    write(P/('locked_%02d.csv'%index),[u])
    print(case,j,u['logz'],u['error'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='test':check(sys.argv[2])
    else:fit(int(sys.argv[1]),int(sys.argv[2]))

