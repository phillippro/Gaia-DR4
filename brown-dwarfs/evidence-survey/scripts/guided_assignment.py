"""Resolve narrow stellar aliases for the *same* physical displacement.
The proposal covers the conditional common prior as well as small intervals
of high velocity likelihood. Its full density is removed through annealing.
"""
from assign_temper import *
from bridge import eff,stratified
from stellar_proposal import BandGuide
from velocity_integral import speed
import stellar_bands as sb
def pilots():
    if K=='72946':return [('s16',.10),('s32',.16),('s80',.29),('s94',.12)]
    if K=='4747':return [('k32',.25),('k97',.26)]
    assert K=='13724' and special
    p={'bothdrop1':'dr','bothfix20':'fx'}[which]
    return [(p+'32',.09),(p+'347',.09),(p+'142',.05),('g',.38)]
def pilotfile(name,r,j):
    if K=='13724' and not name.endswith('32'):
        letter={'347':'d','142':'c','g':'g'}[name[2:] if name!='g' else name]
        from season137 import source as get
        return get(which+'+all',letter+('b' if j==3 else ''),r)
    return sb.inputA(name,r,j)
def train(m,name,rep,rng):
    data=[]
    for r in range(2 if special else 3):
        if r==rep:continue
        for j in (1,3):
            path,g=pilotfile(name,r,j)
            with np.load(path) as d:
                x=d['x'][resamp(probability(d['lw']),1200,rng),m.nw:m.nw+7]
            data.append(x)
    return np.vstack(data)
class Guide(BandGuide):
    """Optional concentration of |cos i| toward one within an RV proposal.
    This changes the input inclination in both prior and Student branches.
    """
    def drawprior(self,n,rng):
        v=super().drawprior(n,rng)
        if self.eps:
            a=np.log1p(1./self.eps)
            c=v[:,3];v[:,3]=np.sign(c)*(1.-self.eps*np.expm1(a*(1.-abs(c))))
        return v
    def logratio(self,v):
        a=super().logratio(v)
        if self.eps:a-=np.log(np.log1p(1./self.eps)*(self.eps+1.-abs(v[:,3])))
        return a
class Bridge(Pair):
    def __init__(self,m,low,src,rep,rng):
        super().__init__(m,low,'common',15)
        self.guides=[];self.ps=[];self.err=0.
        mode=rep//(2 if special else 3)%3
        for name,prob in pilots():
            p0,p1=(198.,209.)if name=='g' else sb.bands[name][2:]
            sample=train(m,name,src,rng)
            assert ((np.exp(sample[:,0])>p0)&(np.exp(sample[:,0])<p1)).all()
            guide=Guide(sample,m.d['tr']-m.ref,p0,p1,speed,rng,
                        km=(3,7),prior=.09,scale=[1.18,1.55,.96][mode])
            guide.eps=[.031,.22,.003][mode]
            self.err=max(self.err,guide.verify(sample[:180]))
            self.guides.append((name,guide))
            self.ps.append(prob*[1.,.84,1.15][mode])
        self.other=1.-sum(self.ps)
        assert self.other>.18
    def widths(self,M,e):
        L=np.cbrt((M[:,4]*MJ)**2*M[:,5])
        left=np.log(np.maximum(.001*L,.03))
        dm=np.log(np.minimum(.1*L,13.))-left
        dp=np.minimum(*[logwidth(M,e,i,self.m.known) for i in [0,1]])
        return left,dm,dp,L
    def independent(self,M,rng):
        # Rejections are explicit. No repeated draws within a component.
        n=len(M)
        mix=rng.choice(len(self.ps)+1,size=n,p=[self.other]+self.ps)
        u=rng.random((n,7));good=np.ones(n,dtype=bool)
        for k,(name,q) in enumerate(self.guides,1):
            i=np.flatnonzero(mix==k)
            if not len(i):continue
            z,v=q.draw(len(i),rng);left,dm,dp,L=self.widths(M[i],z[:,2])
            assert np.min(dp)>0.
            w=(z-self.zero)/self.width
            w[:,0]=(z[:,0]-np.log(10.))/dp
            w[:,1]=(z[:,1]-left)/dm
            ok=v&(w>0.).all(1)&(w<1.).all(1)
            good[i]=ok;u[i[ok]]=w[ok]
            if ok.any():
                a=self.transform(w[ok],M[i[ok]]);a[:,1]+=np.log(L[ok])
                assert abs(a-z[ok]).max()<1.e-8
        return u,good,mix
    def density(self,z,M):
        # Density in common chart = physical density times dp dm and
        # the normalizing constants for e, orientation and phase.
        start,dm,dp,L=self.widths(M,z[:,2])
        x=z.copy();x[:,1]+=np.log(L)
        rate=np.full(len(z),np.log(self.other))
        c=np.zeros(len(z),int)
        for i,((name,q),w) in enumerate(zip(self.guides,self.ps),1):
            b=(x[:,0]>=q.left)&(x[:,0]<q.left+q.width)
            if not b.any():continue
            v=np.log(w)+q.logratio(x[b])+np.log(dp[b]*dm[b]/(q.width*q.masslog))
            rate[b]=np.logaddexp(rate[b],v)
            assert not np.any(c[b]);c[b]=i
        return rate,c
    def density_check(self,M,rng,count):
        # On the probability space including failures, E[I(valid)/Q]=1.
        z=M[np.arange(count)%len(M)];a,ok,_=self.independent(z,rng)
        y=self.transform(a,z)
        q,k=self.density(y,z);v=ok*np.exp(-q)
        tot=v.mean();se=v.std()/np.sqrt(count)
        mask=(a[:,3]<.2)|(a[:,3]>.8)
        e=abs(np.mean(v*mask)-.40)
        assert abs(tot-1.)<max(.012,se*7.) and e<max(.012,se*7.),(tot,se,e)
        return dict(normalization=tot,norm_se=se,norm_n=count,norm_incl=e,support=ok.mean())
    def terms(self,U,meta=None):
        # At t=0 the target is null posterior times proposal. At t=1
        # it is exactly the posterior for A under the matched prior.
        n=self.n;t=U[:,n:n+7]
        if meta is None:
            L,x=self.p.batch(drop(U,0,n),True)
            i=np.flatnonzero(np.isfinite(L))
            a=np.zeros(len(U));M=np.zeros((len(U),32))
            if len(i):
                b,h=self.m.batch(x[i],'')
                M=M[:,:h.shape[1]] if h.shape[1]<=32 else np.zeros((len(U),h.shape[1]))
                a[i]=b;M[i]=h
        else:
            L,x,a,M=meta;i=np.arange(len(L))
        D0=np.zeros(len(U));Q=np.zeros(len(U))
        if len(i):
            z=self.transform(t[i],M[i])
            B=insert(x[i],z,0,n);b,H=self.m.batch(B,'B')
            assert min(b)>-1.e90 and np.isfinite(b).all()
            Q[i]=self.density(z,M[i])[0]
            D0[i]=b-a[i]-Q[i]
        return L,D0,Q,(L,x,a,M)
    def check(self,V):
        out=super().check(V)
        L,d,q,H=self.terms(V)
        a,b=self.evaluate(V,0,1)
        assert max(abs(L-a).max(),abs(d+q-b).max())<2.e-6
        return out

def pedigree(ids):
    b=np.bincount(ids)/len(ids)
    return (b>0).sum(),1./(b@b),b.max()
def advance(h,rng,start,ix,moves,seed):
    N,d=start.shape;n=h.n
    L,D0,Q,H=h.terms(start)
    assert np.isfinite(L+D0+Q).all()
    U=start
    a,b=np.arange(n,n+7),np.r_[0:n,n+7:d]
    codes={'wide':np.arange(n),'all':np.arange(d),'orbit':a,'noise':np.arange(n+7,d),'base':b}
    pattern=['joint','base','orbit','wide','noise','all','phase','base','joint','pz','wide','orbit','noise','base','all','sign','phase','orbit','wide','noise']
    start_time=time.time()
    path=[];s=0.;ln=0.
    while s<1.:
        if eff((1.-s)*D0)>=.79:t=1.
        else:
            x,y=s,1.
            for _ in range(50):
                c=(x+y)/2.
                if eff((c-s)*D0)>=.79:x=c
                else:y=c
            t=x
        assert t>s and len(path)<150
        w=(t-s)*D0
        ln+=logsumexp(w)-np.log(N)
        sel=stratified(w,rng)
        U,L,D0,Q,ix=[v[sel] for v in [U,L,D0,Q,ix]]
        H=tuple(x[sel] for x in H)
        rate={k:[0,0]for k in set(pattern)}
        off=rng.integers(len(pattern))
        for mstep in range(moves):
            tag=pattern[(mstep+off)%len(pattern)]
            fixed=tag in ('joint','phase','orbit','sign','pz')
            if tag in codes:
                lane=np.array_split(rng.permutation(N),2)
            else:lane=[np.arange(N)]
            for j,I in enumerate(lane):
                V=U[I].copy();l=len(I);rate[tag][1]+=l
                if tag=='joint':
                    V[:,a],valid,mix=h.independent(H[-1][I],rng)
                    V=V[valid];I=I[valid]
                elif tag=='pz':
                    st=rng.choice([.0006,.003,.014,.05,.18],size=(l,1))
                    V[:,a]=ndtr(ndtri(V[:,a])*np.sqrt(1.-st**2)+rng.normal(size=(l,7))*st)
                elif tag=='phase':
                    st=np.exp(rng.uniform(np.log(.0004),np.log(.19),size=(l,1)))
                    V[:,a]+=rng.normal(size=(l,7))*st*[.003,.2,.5,.24,1.,.5,.12]
                elif tag=='sign':
                    V[:,n+3]=1.-V[:,n+3]
                    V[:,n+4]+=rng.random(l)
                else:
                    other=lane[1-j];p=rng.integers(len(other),size=l)
                    ii=(p+rng.integers(1,len(other),size=l))%len(other)
                    ids=codes[tag]
                    step=2.38/np.sqrt(2.*len(ids))*rng.choice([.035,.14,.50,1.,1.25],(l,1))
                    V[:,ids]+=step*(U[np.ix_(other[p],ids)]-U[np.ix_(other[ii],ids)])+rng.normal(size=(l,len(ids)))*2.e-7
                if tag not in ('joint','pz'):V[:,n+4:n+7]%=1.
                keep=((V>0.)&(V<1.)).all(1);V=V[keep];I=I[keep]
                if not len(I):continue
                meta=tuple(x[I]for x in H)if fixed else None
                la,da,qa,hp=h.terms(V,meta)
                odds=(la-L[I])+t*(da-D0[I])
                if tag!='joint':odds+=qa-Q[I]
                use=np.log(rng.random(len(I)))<odds
                z=I[use]
                U[z]=V[use];L[z]=la[use];D0[z]=da[use];Q[z]=qa[use]
                if not fixed and len(z):
                    for cur,fresh in zip(H,hp):cur[z]=fresh[use]
                rate[tag][0]+=len(z)
        par,eff0,pk=pedigree(ix)
        s=t
        path.append(dict(seed=seed,step=len(path)+1,beta=t,ln=ln,parents=par,groups=eff0,peak=pk,
              elapsed=time.time()-start_time,**{'acc_'+k:x/y for k,(x,y) in sorted(rate.items()) if y}))
        print('beta',len(path),round(t,5),round(ln,4),round(eff0),round(pk,4),round(time.time()-start_time,2),flush=True)
    a,v,q,chk=h.terms(U)
    error=max(abs(v-D0).max(),abs(a-L).max(),abs(q-Q).max(),max(abs(x-y).max()for x,y in zip(chk,H)))
    assert error<5.e-6,(error,H[0][:4])
    return U,ix,ln,error,path
def run(R,N,moves,trial,bridge=Bridge,series='ga',experiment='guided4'):
    t=time.time()
    src=R%(2 if special else 3)
    seed=int.from_bytes(hashlib.sha256(f'{experiment}_{TAG}_{R}_{int(trial)}'.encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    path,z,m=access(which,src)
    v,x,f,chart=draw(path,N,rng)
    low=sample.Posterior(m,'',z['scale'],chart=chart)
    np.testing.assert_allclose(low.batch(v),f,rtol=1.e-9,atol=2.e-5)
    h=bridge(m,low,src,R,rng)
    # The genealogy tracks duplicate samples at the starting endpoint.
    ids=np.unique(v,axis=0,return_inverse=True)[1].ravel()
    a,M=m.batch(x,'')
    chk=h.density_check(M,rng,32768 if trial else 131072)
    u,ok,mix=h.independent(M,rng)
    assert ok.mean()>.12
    U=insert(v,u,0,h.n)
    tests=h.check(U[ok][:150])
    initial=stratified(np.where(ok,0.,-np.inf),rng)
    print('start',K,which,R,chk,'retained',ok.mean(),time.time()-t,flush=True)
    U,ix,ln,err,steps=advance(h,rng,U[initial],ids[initial],moves,seed)
    tests2=h.check(U[:150])
    tests={k:max(tests[k],tests2[k]) for k in tests}
    stat,C,E,fac=h.diagnostics(U)
    H=E.copy();H[:,h.n+1]+=np.log(fac)
    p=np.exp(H[:,h.n]);parts={}
    d,X,B,L,T=h.evaluate(U,0,1,True)
    b,k=h.density(B[:,h.n:h.n+7],L)
    for i,name in enumerate(['rest']+[a[0]for a in h.guides]):
        hit=k==i
        parts['rate_'+name]=hit.mean()
        if hit.any():
            count,ne,peak=pedigree(ix[hit])
            parts.update({'P_'+name:np.median(p[hit]),'ess_'+name:ne,'max_'+name:peak})
    assert abs(sum(y for key,y in parts.items() if key.startswith('rate_'))-1.)<1.e-8
    l=ln+np.log(ok.mean());data={}
    if K in ('72946','4747'):
        x0,e=external(m,x,0);x1,g=external(m,H,1)
        data.update(vel0=x0,vel1=x1,vel_eff=min(e,g),spec=selected(K))
        lhk=l+x1-x0
    else:lhk=l
    r=dict(hd=K,key=key,case=which,trial=int(trial),rep=R,src=src,seed=seed,n=N,moves=moves,
           steps=len(steps),valid=ok.mean(),ln=l,ln_HK=lhk,err=err,jac=h.err,eps=getattr(h.guides[0][1],'eps',None),sig=getattr(h,'sig',None),
           prior=h.other,elapsed=time.time()-t,**chk,**tests,**stat,**data,**parts)
    for col in ['parents','groups','peak']:r[col]=steps[-1][col]
    tag=series+('trial' if trial else 'fit')+'_'+TAG+'_'+str(R)
    write(tag,[r]);write(tag+'_steps',steps)
    if not trial:
        root=D/'outputs'/'transport';root.mkdir(parents=True,exist_ok=True)
        sample.save(root/(tag+'.npz'),X=E,L=fac,seed=seed,mask=15,parents=ix,lnBF=l,vel=lhk)
    print(r,flush=True)
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID','0'))
    run(i+int(sys.argv[5]),int(sys.argv[3]),int(sys.argv[4]),task=='ftrial')

