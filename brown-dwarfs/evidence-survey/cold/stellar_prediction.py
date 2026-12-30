"""Does a blind additional eccentric orbit predict unseen RV nights?

The photometry fixes the ephemeris distribution for the transit term.
Rebuild the long planet and all jitter terms in each training set.
A three-coordinate grid adapts a proposal using only training data.
Each continuous integral divides out its exact proposal density, then
integrates both Doppler coefficients and the positive transit amplitude
analytically. The reference predictions do not use validation velocities
as frequencies, orbital shapes, centres or parameter priors.
"""
from known14 import *
from scipy.ndimage import gaussian_filter
from scipy.special import roots_legendre
REF=tdb(2457936.875)
def form(case,part):
    d=dataset('w14',case)
    return d if part=='all'else select(d,part[:-1],int(part[-1]))
def xy(d,p,e,f,smooth):
    p,e,f=p[:,None],e[:,None],f[:,None]
    x=0.;y=0.
    for h,w in ([(-.3872983346207417,5./18.),(0.,4./9.),(.3872983346207417,5./18.)]if smooth else [(0.,1.)]):
        M=T*(((d.t-REF+h*d.exposure)/p+f+.5)%1.-.5)
        E=M+.85*np.copysign(e,M)
        for _ in range(8):
            v=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
            E-=v
            if np.max(abs(v))<2.e-11:break
        assert np.max(abs(E-e*np.sin(E)-M))<1.e-10
        a=w/(1.-e*np.cos(E))
        x+=a*(1.-e**2)*np.cos(E);y-=a*np.sqrt(1.-e**2)*np.sin(E)
    return x,y
def metric(d,o,z):
    # These fixed nuisance estimates affect the proposal only.
    j=[];v=d.v-rv(d.t,o.decode(z[None,:]))[0]
    for b in d.groups:
        a=(v[b.sl]@b.proj)**2
        j.append(b.j[np.searchsorted(norm(b.l0-.5*(a@b.a)).cumsum(),.5)])
    grad=np.eye(5)*.0001
    X=(rv(d.t,o.decode(z+grad))-rv(d.t,o.decode(z-grad))).T/.0002
    C=block_diag(*[b.C+b.R*w*w for b,w in zip(d.groups,j)])
    A=np.column_stack([np.array([r['site']==k for r in d.rows])for k in d.sites])
    M=np.c_[A,X];G=solve_triangular(np.linalg.cholesky(C),np.eye(d.n),lower=True)
    W=np.linalg.qr(G@M,mode='complete')[0][:,M.shape[1]:].T@G
    assert abs(W@M).max()<1.e-6
    return W,v
def signatures(d):
    a=rd(P/'trio/clock.csv')[0]
    p=float(a['P']);t=float(a['btjd'])+2457000.
    return -np.sin(T*(d.t-t)/p)*np.sinc(d.exposure/p)
def frequencies(d):
    nf=int(np.ceil(7.*np.ptp(d.t)*(.1-1./300.)))
    return np.linspace(1./300.,.1,nf+1)
def quick(d,m,o,z):
    W,v=metric(d,o,z)
    s=signatures(d);target=W@np.c_[v,v-.9*s]
    bins=frequencies(d);nu=.5*(bins[:-1]+bins[1:])
    ne,nf=7,24
    n=len(nu)*ne*nf;store=np.empty(n)
    for sl in chunks(store,2048):
        j=np.arange(sl.start,sl.stop)
        p=1./nu[j//(ne*nf)];e=(j//nf%ne+.5)*(.7/ne);f=(j%nf+.5)/nf-.5
        X,Y=xy(d,p,e,f,False)
        a=X@W.T;b=Y@W.T
        r=a@target;s=b@target
        H=np.sum(a*a,1)[:,None]+.24;K=np.sum(b*b,1)[:,None]+.24
        C=np.sum(a*b,1)[:,None];det=H*K-C*C
        gain=.5*(r*r*K-2.*r*s*C+s*s*H)/det
        store[sl]=np.logaddexp(gain[:,0],gain[:,1])-.5*np.log(det[:,0])
    shape=(len(nu),ne,nf)
    V=store.reshape(shape)
    prior=np.broadcast_to(np.diff(np.log(bins))[:,None,None]/np.log(30.)/ne/nf,shape)
    def adapt(power,sigma):
        density=norm(np.log(prior)+V*power)
        q=gaussian_filter(density,sigma=sigma,mode=('reflect','reflect','wrap'))
        return q/q.sum()
    q=.14*prior+.45*adapt(.82,(1.25,.82,1.25))+.41*adapt(1.28,(.69,.55,.74))
    assert min(q.ravel())>0. and abs(q.sum()-1.)<1.e-8
    # A separate selected-band diagnostic has explicit boundaries. This
    # component of the proposal has zero influence on the target prior.
    return q,nu[np.argmax(V.max((1,2)))],V.max()

def pilot(tag,case,part):
    t0=time.time()
    d=form(case,part);g=Orb(d);z,Q=g.mode()
    name=f'{case}_{part}'
    q,fr,score=quick(d,0,g,z)
    path=STORE/tag;path.mkdir(exist_ok=True)
    np.savez_compressed(path/(name+'.npz'),q=q,mode=z,Q=Q,t=d.t,best=1./fr,score=score)
    print(name,d.n,q.shape,q.max(),1./fr,score,time.time()-t0,flush=True)

def sample(q,d,u):
    bins=frequencies(d)
    cum=q.ravel().cumsum();cum[-1]=1.
    lo=1./42.5;hi=1./40.5
    alpha=.055
    shape=q.shape;ne,nf=shape[1:]
    idx=np.searchsorted(cum,u[:,1])
    a,b,c=np.unravel_index(idx,shape)
    special=(u[:,0]<alpha)
    freq=np.where(special,lo+(hi-lo)*u[:,2],bins[a]+(bins[a+1]-bins[a])*u[:,2])
    e=.7*np.where(special,u[:,3],(b+u[:,3])/ne)
    f=np.where(special,u[:,4],(c+u[:,4])/nf)-.5
    x=np.searchsorted(bins,freq,'right')-1
    y=np.asarray(e*(ne/.7),int);z=np.asarray((f+.5)*nf,int)
    assert not np.any((~special)&((x!=a)|(y!=b)|(z!=c)))
    w=(1.-alpha)*q[x,y,z]*ne*nf/np.diff(bins)[x]
    w+=alpha/(hi-lo)*((freq>=lo)&(freq<hi))
    return 1./freq,e,f,-np.log(w*freq*np.log(30.))

def norm_terms(d,res,u,X,Y,S,dense):
    # Draw the noise covariance from the exact conditional null weights
    # on a Gauss-Legendre rule, plus a tail component shifted toward
    # smaller jitter. The mixture weight correction is applied per group.
    v=np.zeros((len(res),4,4));L=np.zeros(len(res));corr=np.zeros(len(res));error=0.
    G=np.arange(len(res))
    selected=[]
    for k,b in enumerate(d.groups):
        A=np.stack([a[:,b.sl]@b.proj for a in (X,Y,S,res)],axis=1)
        j,l,zz=b.rule(dense)
        lh=l[None,:]-.5*(A[:,3,:]**2)@zz;Z=logsumexp(lh,axis=1)
        hot=l[None,:]-.32*(A[:,3,:]**2)@zz;heated=logsumexp(hot,axis=1)
        lt=lh-Z[:,None]
        logq=np.logaddexp(np.log(.76)+lt,np.log(.24)+hot-heated[:,None])
        ix=np.sum(np.exp(logq).cumsum(1)<u[:,k,None],axis=1).clip(0,len(j)-1)
        corr+=lt[G,ix]-logq[G,ix]
        L+=Z
        v+=(A*zz[:,ix].T[:,None,:])@A.transpose(0,2,1)
        selected.append(j[ix])
    return v,L,corr,selected
def linear(V,n,checks=False):
    # Sum a log-uniform common dispersion of the two additional velocity
    # coefficients. Then integrate K>=0 using the conditional CDF.
    a,b=roots_legendre(n);w=np.log(b*.5)
    z=.20*np.exp(.5*(a+1.)*np.log(100.))
    def c(i,j):return V[:,i,j,None]
    u=c(0,0)+z**-2;r=c(1,1)+z**-2;d=c(0,1)
    det=u*r-d*d
    assert np.all(det>0.)
    def proj(i,j):return (c(0,i)*c(0,j)*r+c(1,i)*c(1,j)*u-d*(c(0,i)*c(1,j)+c(1,i)*c(0,j)))/det
    A=.5*proj(3,3)-.5*np.log(det)-2.*np.log(z)
    g=c(2,3)-proj(2,3);h=c(2,2)-proj(2,2)
    T0=normalized(c(2,3),c(2,2),1.)[0][:,0]
    AT=A+normalized(g,h,1.)[0]
    err=0.
    if checks:
        for j in [0,1,2,3]:
            for i in [0,n//2,n-1]:
                a0=V[j,:3,:3]+np.diag([z[i]**-2,z[i]**-2,1.])
                r0=V[j,:3,3]
                cv=np.linalg.inv(a0);m=cv@r0
                x=.5*m@r0-2.*np.log(z[i])-.5*np.linalg.slogdet(a0)[1]+np.log(2.)+log_ndtr(m[2]/np.sqrt(cv[2,2]))
                err=max(err,abs(AT[j,i]-x))
    return T0,logsumexp(A+w,axis=1),logsumexp(AT+w,axis=1),err
def audit(d,C,sel,H):
    blocks=[b.C+b.R*j[0]**2 for b,j in zip(d.groups,sel)]
    V=block_diag(*blocks)
    A=np.column_stack([np.array([r['site']==k for r in d.rows])for k in d.sites])
    w=solve_triangular(np.linalg.cholesky(V),np.c_[A,C],lower=True)
    s=d.nj;v=w[:,s:];Q=np.linalg.qr(w[:,:s])[0]
    v=v-Q@(Q.T@v)
    return max(abs(v.T@v-H[0]).ravel())

def infer(tag,path,case,part,rep,power,dense):
    t0=time.time()
    d=form(case,part);g=Orb(d);N=1<<power
    seed=nums(f'stellarpred_v1_{tag}_{case}_{part}_{rep}')
    rg=np.random.default_rng(seed)
    with np.load(STORE/path/f'{case}_{part}.npz')as f:
        assert np.array_equal(f['t'],d.t)
        mass=f['q'];best=float(f['best'])
        z0=f['mode'];chol=f['Q']
    u=qmc.Sobol(12+d.nj,seed=seed).random_base2(power);u[u==0.]=2.**-31
    g.mode=lambda:(z0,chol)
    z,lq,_,_=proposal(g,u[:,:7]);prior=g.logp(z)-lq
    p,e,ph,w=sample(mass,d,u[:,7:12])
    clock=timing('main',rep,N,rg)
    ll=np.full((5,N),-np.inf);valid=np.flatnonzero(np.isfinite(prior))
    qr=angular=vrule=avgerr=zero=0.
    for ss in chunks(valid,1536):
        i=valid[ss];n=len(i)
        r=d.v-rv(d.t,g.decode(z[i]))
        x,y=xy(d,p[i],e[i],ph[i],True)
        s=addition(d.t,d.exposure,clock[i],np.zeros(n),np.zeros(n))
        H,L,R,J=norm_terms(d,r,u[i,12:],x,y,s,dense)
        t,a,at,err=linear(H,36,not ss.start)
        angular=max(angular,err)
        if not ss.start:
            qr=audit(d,np.c_[x[0],y[0],s[0],r[0]],J,H)
            check=np.c_[p[i],e[i],REF-ph[i]*p[i],np.full(n,.8),np.ones(n)]
            b=sum(rv(d.t+v*d.exposure,check[:12])*np.exp(c)for v,c in zip(nodes(14)[0]-.5,nodes(14)[1]))
            avgerr=max(abs(x[:12]*np.cos(.8)+y[:12]*np.sin(.8)-b).ravel())
            zero=max(abs(L[:20]-d.loglike(r[:20])))
        if ss.start==0 or ss.start%15360==0:
            t0b,ab,atb,_=linear(H,56)
            vrule=max(vrule,max(abs(ab-a)),max(abs(atb-at)))
        lp=L+prior[i]
        ll[:,i]=np.vstack([lp,lp+R,lp+R+t,lp+R+a+w[i],lp+R+at+w[i]])
    assert max(qr,angular,vrule,avgerr,zero)<2.e-5,(qr,angular,vrule,avgerr,zero)
    head=dict(case=case,fold=part,rep=rep,N=N,n=d.n,seed=seed,pilot=best,rule=vrule,qr=qr,analytic=angular,smear=avgerr,zero=zero,dense=dense)
    path=OUT/tag;path.mkdir(exist_ok=True)
    out=[];peaks=[]
    for label,y in zip(('null','aux','T','A','AT'),ll):
        trials=[('all',y)]
        if label in ('A','AT'):
            lnlow=np.log(.7*e/.2**2)-.5*(e/.2)**2-np.log(-np.expm1(-.5*(.7/.2)**2))
            sel=(p>=40.5)&(p<=42.5)
            singles=np.where(sel,np.log(np.log(30.)/np.log(42.5/40.5)),-np.inf)
            trials.extend([('rayleigh',y+lnlow),('chosen',y+singles)])
        for law,v in trials:
            wt=norm(v)
            r=dict(**head,term=label,law=law,Z=logmean(v),logz=logmean(v)-logmean(ll[0]),ess=1./(wt@wt),
                   peak=wt.max(),halves=abs(logmean(v[:N//2])-logmean(v[N//2:])))
            if label in ('A','AT'):
                qstats(r,'per',p,wt);qstats(r,'ecc',e,wt)
                for l,h,tag0 in [(40.5,42.5,'window'),(41.4,41.8,'feature'),(88.,94.,'p91'),(25.5,27.5,'p26')]:
                    r[tag0]=wt[(p>=l)&(p<h)].sum()
                freq=1./p;B=np.ptp(d.t);lo=1./300.
                ii=np.asarray((freq-lo)*B,int)
                h=np.bincount(ii,weights=wt)
                j=np.argmax(h+h.take(np.arange(len(h))+1,mode='wrap')*np.r_[np.ones(len(h)-1),0.])
                use=(ii==j)|(ii==j+1)
                r['mode_P']=1./np.average(freq[use],weights=wt[use]);r['mode_fraction']=wt[use].sum()
            r['time']=time.time()-t0
            out.append(r)
    save(path/f'fit_{case}_{part}_{rep}.csv',out,list(dict.fromkeys(k for r in out for k in r)))
    print(case,part,rep,[(v['term'],v['law'],round(v['logz'],4),int(v['ess']),round(v['peak'],4))for v in out],qr,angular,vrule,avgerr,zero,time.time()-t0,flush=True)
if __name__=='__main__':
    how,tag,cases,part=sys.argv[1:5]
    k=cases.split(',');parts=part.split(',')
    rep,i=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(k)*len(parts))
    a,b=divmod(i,len(parts))
    if how=='build':pilot(tag,k[a],parts[b])
    else:infer(tag,how,k[a],parts[b],rep,*map(int,sys.argv[5:7]))

