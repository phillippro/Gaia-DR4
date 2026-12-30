"""Independent conditional-inclination integral for matched stellar aliases.

Condition the orbital inclination on a proposed RV amplitude. Keep the
uniform-cosine measure with the analytic acceptance interval, including
both signs. Return zero weights outside the original period or mass
support. The common astrometric amplitude and the Hill cuts are unchanged.
Only proposals, never data or prior probabilities, use the pilot runs.
"""
from guided_assignment import *
import guided_assignment as ga
from collections import defaultdict
def cos_limits(m0,a,b):
    """cos(i) limits for one pole. Use stable gaps near cos(i)=1."""
    high=np.exp(a+b);low=np.exp(a)
    u,v=np.minimum(1.,m0/low)**2,np.minimum(1.,m0/high)**2
    ml=np.sqrt(1.-u);mh=np.sqrt(1.-v)
    gap=(u-v)/np.maximum(ml+mh,1.e-200)
    return ml,mh,gap
def mixture_density(g,y):
    Y=(y-g.mean)/g.scale
    v=[]
    for p,m,L,R,ld in g.parts:
        d2=np.sum(((Y-m)@R)**2,axis=1)
        v.append(np.log(p)+g.logc-ld-.5*(g.df+5.)*np.log1p(d2/g.df))
    return logsumexp(v,axis=0)-g.jac0
def draw_mix(g,n,rng):
    C=rng.choice(len(g.parts),n,p=[p[0]for p in g.parts]);y=np.zeros((n,5))
    for i,(p,m,L,R,ld)in enumerate(g.parts):
        ii=C==i
        if not ii.any():continue
        z=rng.normal(size=(ii.sum(),5))*np.sqrt(g.df/rng.chisquare(g.df,size=(ii.sum(),1)))
        y[ii]=g.mean+g.scale*(z@L.T+m)
    f,e,v,a,b=y.T
    good=(f>g.span*np.exp(-g.left-g.width))&(f<=g.span*np.exp(-g.left))
    good&=(e>=0.)&(e<.8)&(v>=0.)&(v<1.)
    return y,good
def trained(m,leave,rng):
    # Physical log masses in the pilot files are recovered from the original
    # wide-state scale. Entire held-out null fit is absent from training.
    x=[]
    for r in range(6 if special else 9):
        if r%(2 if special else 3)==leave:continue
        p=D/'outputs'/'transport'/f'gafit_{TAG}_{r}.npz'
        with np.load(p)as z:
            a=z['X'][:,m.nw:m.nw+7].copy();a[:,1]+=np.log(z['L'])
            x.append(a)
    return np.vstack(x)
class Conditional(Bridge):
    def __init__(self,m,low,src,R,rng):
        Pair.__init__(self,m,low,'common',15)
        self.guides=[];self.err=0.;self.ps=[]
        mode=R//(2 if special else 3)%3
        z=trained(m,src,rng);t=m.d['tr']-m.ref
        lnK=np.log(speed(1.,np.exp(z[:,0]),z[:,3]))+z[:,1]
        self.mu=np.median(lnK);self.sig=[1.12,1.40,.94][mode]
        self.other=[.081,.16,.060][mode]
        self.bulk=[.37,.31,.42][mode]
        for name,p in pilots():
            p0,p1=(198.,209.)if name=='g' else sb.bands[name][2:]
            hit=(z[:,0]>=np.log(p0))&(z[:,0]<np.log(p1))
            yy=z[hit]
            if len(yy)<180:yy=train(m,name,src,rng)
            x=yy[rng.choice(len(yy),min(len(yy),4400),replace=False)]
            g=BandGuide(x,t,p0,p1,speed,rng,km=(4,9),prior=0.,scale=[1.12,1.4,.94][mode])
            self.err=max(self.err,g.verify(x[:256]))
            self.guides.append((name,g))
            self.ps.append(.012+hit.mean())
        self.ps=(np.asarray(self.ps)/sum(self.ps)*(1.-self.other-self.bulk)).tolist()
        assert abs(sum(self.ps)+self.other+self.bulk-1.)<1.e-12
    def independent(self,M,rng):
        n=len(M);u=rng.random((n,7));ok=np.ones(n,dtype=bool)
        mix=rng.choice(2+len(self.guides),n,p=[self.other,self.bulk]+self.ps)
        for j in range(1,2+len(self.guides)):
            i=np.flatnonzero(mix==j)
            if not len(i):continue
            v=u[i].copy()
            if j>1:
                g=self.guides[j-2][1];y,good=draw_mix(g,len(i),rng)
                ok[i[~good]]=False
                i=i[good];y=y[good];v=v[good]
                if not len(i):continue
                P=g.span/y[:,0]
                v[:,2]=y[:,1]/.8
                a,dm,dp,L=self.widths(M[i],y[:,1])
                v[:,0]=np.log(P/10.)/dp
                v[:,5]=(np.arctan2(y[:,3],y[:,4])/(2.*np.pi))%1.
                v[:,6]=(y[:,2]-g.shift-g.epoch/P)%1.
                K0=np.hypot(y[:,3],y[:,4])
            else:
                a,dm,dp,L=self.widths(M[i],.8*v[:,2])
                P=10.*np.exp(v[:,0]*dp)
                K0=np.exp(rng.normal(self.mu,self.sig,len(i)))
            # K0 here means a reference velocity at one solar mass. The
            # full likelihood always uses the actual stellar mass.
            m0=K0/speed(1.,P,0.)
            cl,ch,gap=cos_limits(m0,a,dm)
            lo=cl+rng.random(len(v))*gap
            good=(gap>0.)&(lo<1.)
            ci=np.where(v[:,3]<.5,-lo,lo)
            v[:,3]=(1.+ci)*.5
            v[:,1]=(np.log(m0)-.5*np.log(np.maximum(1.-ci*ci,1.e-300))-a)/dm
            good&=(v>0.).all(1)&(v<1.).all(1)
            ok[i[~good]]=False
            if good.any():
                u[i[good]]=v[good]
                if j>1:
                    T=self.transform(v[good],M[i[good]]);T[:,1]+=np.log(L[good])
                    np.testing.assert_allclose(g.forward(T),y[good],rtol=1.e-5,atol=1.e-6)
        return u,ok,mix
    def density(self,z,M):
        a,dm,dp,L=self.widths(M,z[:,2])
        x=z.copy();x[:,1]+=np.log(L)
        m0=np.exp(x[:,1])*np.sqrt(1.-x[:,3]**2)
        cl,ch,gap=cos_limits(m0,a,dm)
        assert np.all(gap>0.)
        lnK=np.log(m0*speed(1.,np.exp(x[:,0]),0.))
        logb=-.5*((lnK-self.mu)/self.sig)**2+np.log(dm*self.bulk/(np.sqrt(2.*np.pi)*self.sig*gap))
        rate=np.logaddexp(np.log(self.other),logb)
        c=np.zeros(len(rate),int)
        for j,((name,g),w) in enumerate(zip(self.guides,self.ps),1):
            b=(x[:,0]>=g.left)&(x[:,0]<g.left+g.width)
            if not b.any():continue
            y=g.forward(x[b])
            logjac=np.log(dp[b]*dm[b]*.8*2.*np.pi*y[:,0]*np.sum(y[:,3:5]**2,axis=1)/gap[b])
            v=np.log(w)+mixture_density(g,y)+logjac
            rate[b]=np.logaddexp(rate[b],v)
            assert not np.any(c[b]);c[b]=j
        return rate,c
def prepare(R,rng):
    src=R%(2 if special else 3)
    p,s,m=access(which,src)
    with np.load(p)as z:
        V=z['u'];X=z['x'];pri=probability(z['lw']);chart=z['chart']
    low=sample.Posterior(m,'',s['scale'],chart=chart)
    h=Conditional(m,low,src,R,rng)
    z,M=m.batch(X,'')
    return h,src,V,X,M,z,pri
def compute(R,N,probe=False):
    start=time.time()
    seed=int.from_bytes(hashlib.sha256(f'alias0_{TAG}_{R}_{N}'.encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    h,src,V,X,M,y,w=prepare(R,rng)
    check=h.density_check(M[rng.choice(len(M),101,p=w)],rng,65536 if probe else 262144)
    ids=resamp(w,N,rng)
    mix=[];val=[];classes=[];zs=[];valid=[];err=0.
    print(TAG,R,seed,check,h.err,h.ps,h.mu,h.sig,flush=True)
    for t in range(0,N,8192):
        i=ids[t:t+8192]
        u,ok,comp=h.independent(M[i],rng)
        if not t:
            tests=h.check(insert(V[i[ok]][:128],u[ok][:128],0,h.n))
        z=h.transform(u,M[i])
        rate,cl=h.density(z,M[i])
        q=insert(X[i],z,0,h.n)
        score=h.m.batch(q,'B')[0]-y[i]-rate
        score[~ok]=-np.inf
        if t==0:
            full=insert(V[i[ok]][:128],u[ok][:128],0,h.n)
            sc=h.terms(full)[1]
            err=np.max(abs(sc-score[ok][:128]))
            assert err<1.e-5
        val.append(score);mix.append(comp);classes.append(cl);zs.append(z);valid.append(ok)
    score=np.concatenate(val);u=np.concatenate(mix);c=np.concatenate(classes)
    Z=np.vstack(zs);ok=np.concatenate(valid)
    a=logsumexp(score)-np.log(N);pr=np.exp(score-logsumexp(score))
    groups=np.bincount(ids,weights=pr);n=1./(groups@groups)
    ix=resamp(pr,16384,rng)
    signal=insert(X[ids[ix]],Z[ix],0,h.n)
    scales=np.cbrt((M[ids[ix],4]*MJ)**2*M[ids[ix],5])
    signal[:,h.n+1]+=np.log(scales)
    res=dict(hd=K,key=key,case=which,rep=R,src=src,seed=seed,n=N,**check,**tests,jac=h.err,err=err,
        mu=h.mu,sig=h.sig,valid=ok.mean(),prior=h.other,bulk=h.bulk,ln=a,A0=np.exp(a),ess=1./(pr@pr),groups=n,
        peak=pr.max(),group_max=groups.max(),min_blocks=np.min(logsumexp(score.reshape(8,-1),axis=1)-np.log(N/8.)),
        max_blocks=np.max(logsumexp(score.reshape(8,-1),axis=1)-np.log(N/8.)))
    if K in ('72946','4747'):
        s0,e=external(h.m,X[resamp(w,len(ix),rng)],0)
        s1,g=external(h.m,signal,1)
        res.update(vel0=s0,vel1=s1,vel_eff=min(e,g),spec=selected(K))
        ln=a+s1-s0
    else:ln=a
    res.update(ln_HK=ln,aug_A=np.exp(ln),seconds=time.time()-start)
    splits=[]
    for b,label in enumerate(['rest']+[q[0]for q in h.guides]):
        j=c==b;v=pr[j];z=v.sum()
        if z==0.:continue
        splits.append(dict(hd=K,case=which,rep=R,src=src,n=N,seed=seed,band=label,frac=z,value=np.exp(a)*z,ess=z*z/(v@v),
                           peak=v.max()/z,count=int(j.sum()),valid=int(ok[j].sum())))
    print(res,flush=True)
    print([(s['band'],s['value'],s['ess'])for s in splits],flush=True)
    file=('condtrial'if probe else'condraw')+'_'+TAG+'_'+str(R)
    write(file,[res]);write(file+'_bands',splits)
    if not probe:
        root=D/'outputs'/'transport'
        sample.save(root/(file+'.npz'),X=signal,seed=seed,pr=pr[ix],parents=ids[ix],lnBF=a,vel=ln)
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    runid=i+int(sys.argv[5])
    if task in ('anneal','annealtrial'):
        ga.run(runid,int(sys.argv[3]),int(sys.argv[4]),task=='annealtrial',Conditional,'cva','cvaV1')
    else:
        compute(runid,int(sys.argv[3]),task=='pilot')
