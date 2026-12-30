"""Does a free, high-mass B companion reproduce the 72 d fit?
The fixed track implies a body above our satellite-mass prior. Widening
that prior is tested separately and carries a different interpretation.
"""
from search import *
from scipy.stats import qmc
TARGETS=['main','omit','paired','allpeaks','noImages','noERIS']
LIMITS={'broad':(10.,300.),'focused':(65.,80.)}
class More(Likelihood):
    def __init__(self,case,band,bounds=(.10,.35)):
        super().__init__(case,2)
        self.period=LIMITS[band];self.lb=math.log(self.period[1]/self.period[0])
        self.minimum,hi=bounds
        a,b,_=minimum_and_maximum(1,hi)
        a*=self.minimum/.001
        self.bound=[(21,a,math.log(b/a))]
        self.u[28]=math.log(math.log(b/a)/math.log(hi/self.minimum))
        self.u[29]=hi
    def __call__(self,z):
        v=super().__call__(z)
        if v<-1.e80 or self.o[7]<self.minimum*self.o[5]:return -np.inf
        return v
def test():
    # Test the normalization, period transformation and mass fractions
    # against the independently generated high-fraction posterior.
    rng=np.random.default_rng(752142);r=[]
    for rep in range(3):
        with np.load(root('high',2,rep)) as f:
            z=f['U'];w=f['w'];ll=f['ll'];p=f['p'];m=f['meta']
        ix=np.r_[rng.choice(len(w),200,p=w),np.argmax(m[:,7]/m[:,5])]
        m0=More('main','broad',(.001,.25))
        m1=More('main','broad')
        for i in ix:
            q,h,d=m0.get(z[i])
            assert abs(q-ll[i])<1e-7
            ratio=d[7]/d[5]
            a=z[i].copy()
            a[14]=math.log(h[24]/m1.bound[0][1]/(h[21]/Y)**(2./3))/m1.bound[0][2]
            if (a[14]<0 or a[14]>1):
                assert ratio<.1
                continue
            L,v,g=m1.get(a)
            if ratio<.10:assert not np.isfinite(L)
            else:
                assert abs((L-q)-(v[28]-h[28]))<1e-7
                assert abs(g[7]-d[7])<1e-7
            r.append(dict(rep=rep,i=i,frac=ratio,first=abs(q-ll[i]),in_new=int(ratio>=.10)))
    assert sum(o['in_new'] for o in r)>0
    write(P/'subcheck.csv',r)
    print(len(r),sum(o['in_new'] for o in r),flush=True)
def score(case,band,rep,live,n=32768):
    import dynesty
    m=More(case,band);m0=Likelihood(case,0)
    seed=542350+TARGETS.index(case)*1000+100*list(LIMITS).index(band)+rep
    rng=np.random.default_rng(seed);start=time.time()
    key='sub_%s_%s_%d'%(case,band,rep)
    def show(z,k,count,**kw):
        if k%1500==0:print(key,k,count,z.logz,z.delta_logz,time.time()-start,flush=True)
    extra={'sample':'rslice','slices':7} if rep==1 else {'sample':'rwalk','walks':69+8*rep}
    ns=dynesty.NestedSampler(m,identity,m.dim,nlive=live,bound='multi',rstate=rng,**extra)
    ns.run_nested(dlogz=.05,print_func=show,print_progress=True)
    q=ns.results
    lp=q.logwt-logsumexp(q.logwt);good=lp>-60.;w=np.exp(lp[good])
    u=q.samples[good];ll=q.logl[good];Z=q.logz[-1]
    p=[];d=[]
    for a,y in zip(u,ll):
        v,z,o=m.get(a);assert abs(y-v)<1e-7
        p.append(z);d.append(o)
    p=np.stack(p);d=np.stack(d)
    assert min(d[:,7]/d[:,5])>=.1 and max(d[:,7]/d[:,5])<=.35
    np.savez_compressed(ROOT/(key+'.npz'),u=u,w=w,ll=ll,p=p,d=d,ln=Z)
    with np.load(root(case,0,rep)) as f:
        x=f['U'];v=f['ll'];s=f['w'];Z0=float(f['logz'])
    ix=rng.choice(len(x),n,p=s);iy=rng.choice(len(w),n,p=w)
    a=qmc.Sobol(7,scramble=True,seed=seed+151457).random_base2(int(np.log2(n)))
    fwd=logvalues(m,add_block(x[ix],a,11))-v[ix]
    rev=ll[iy]-logvalues(m0,u[iy,:11])
    br,ov=bar(fwd,rev)
    h=bar(fwd[n//2:],rev[n//2:])[0]-bar(fwd[:n//2],rev[:n//2])[0]
    r=dict(case=case,range=band,rep=rep,n=live,calls=sum(q.ncall),seed=seed,algorithm=extra['sample'],
           npost=len(w),ess=1./(w@w),ln0=Z0,ln=Z,err=q.logzerr[-1],nested=Z-Z0,bar=br,overlap=ov,split=abs(h),
           focus=w@((p[:,21]>65.)&(p[:,21]<80.)),near=w@(abs(p[:,21]-72.139935)<1.),
           sub13=w@(d[:,7]<13.),lnmax=ll.max(),seconds=time.time()-start)
    for name,values in dict(PB=p[:,21],eB=p[:,22],alpha=p[:,24],ci=p[:,25],pi=d[:,27],
                          MB=d[:,5],mB=d[:,7],frac=d[:,7]/d[:,5],JB=p[:,5],
                          K=T*KV*p[:,24]/d[:,27]/p[:,21]*np.sqrt((1.-p[:,25]**2)/(1.-p[:,22]**2))).items():
        r.update({name+k:a for k,a in zip(('05','16','50','84','95'),quantile(values,w))})
    write(P/(key+'.csv'),[r])
    print(key,br,ov,h,r['nested'],r['near'],flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':test()
    else:
        a,b=sys.argv[1:3];x=a.split(',');y=b.split(',')
        i,n=map(int,sys.argv[3:])
        r,j=divmod(i,len(x)*len(y))
        score(x[j//len(y)],y[j%len(y)],r,n+40*r)
