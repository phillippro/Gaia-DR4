"""Evidence for the location of the same displacement, including a
direct path from the null. All particles use the no-extra-body chart.
Insert an orbit without changing any physical outer coordinate, noise
level, or annual shift. Temper the actual likelihood ratio. The forward
path never reads a fit containing a putative new signal.
"""
import os
os.environ['BD_LINKS']='surface'
from field_location import *
from links import transit
from scipy.special import ndtr,ndtri
import field_companion as fc
from moon_cells import reduced
from map_transport import logwidth
from field_companion_view import selected
class Pair:
    def __init__(self,model,low,window,mask):
        self.m=model;self.p=low;self.n=model.nw
        test=sample.Posterior(model,'B',scale=low.s,chart=low.chart)
        self.c=adjust(test,window)
        self.window=window;self.mask=mask
        self.zero,self.width=test.zero,test.span
        self.history=[]
        pin(self.m,mask,0)
    def transform(self,t,M):
        z=self.zero+t*self.width
        if self.c:
            L=np.cbrt((M[:,4]*MJ)**2*M[:,5])
            a=np.maximum(.001,.03/L);b=np.minimum(.1,13./L)
            assert np.all(a<b)
            z[:,1]=np.log(a)+t[:,1]*np.log(b/a)
            if self.c==2:
                w=np.minimum(*[logwidth(M,z[:,2],i,self.m.known) for i in [True,False]])
                assert min(w)>0.
                z[:,0]=np.log(10.)+t[:,0]*w
        return z
    def evaluate(self,U,i,j,extra=False):
        n=self.n
        # Even at a unit-cube coordinate outside the physical domain,
        # return a finite dummy difference for a rejected proposal.
        V=drop(U,0,n)
        L,X=self.p.batch(V,True)
        pick=np.flatnonzero(np.isfinite(L));delta=np.zeros(len(U))
        if len(pick):
            x=X[pick];a,M=self.m.batch(x,'')
            assert min(a)>-1.e90
            z=self.transform(U[pick,n:n+7],M)
            B=insert(x,z,0,n)
            b,T=self.m.batch(B,'B')
            assert min(b)>-1.e90 and np.isfinite(b).all()
            delta[pick]=b-a
        if extra:
            assert len(pick)==len(U)
            return delta,x,B,M,T
        return (L,delta) if i==0 else (L+delta,-delta)
    def check(self,V):
        d,X,H,M,N=self.evaluate(V,0,1,True)
        n=self.n;P=np.exp(H[:,n]);q=np.exp(H[:,n+1]);ecc=H[:,n+2]
        # Recover the unit-cube variables via the original fixed-sky
        # prior, with its independent intersection and Jacobian factors.
        f,pa,pb,L=support(H,N,n,self.window)
        assert np.all(f>0.) and np.max(abs(M[:,20]-N[:,20]))<1.e-7
        e1=abs(d+.5*np.sum(N[:,14:20]-M[:,14:20],axis=1))
        pin(self.m,15,0)
        star,j=self.m.batch(H,'B')
        A=H.copy();A[:,n+1]+=np.log(L)
        direct,k=self.m.batch(A,'A')
        e2=abs(star-direct)
        pin(self.m,self.mask,self.c)
        before=self.m.batch(X,'')[0]
        like=self.m.batch(H,'B')[0]-before
        e3=abs(like-np.log(f)-d)
        pin(self.m,self.mask,0)
        if self.c==0:
            assert np.max(abs(np.log(q)-self.zero[1]-self.width[1]*V[:,n+1]))<1.e-10
        else:
            left=np.maximum(.001,.03/L);right=np.minimum(.1,13./L)
            assert np.max(abs(np.log(q/left)/np.log(right/left)-V[:,n+1]))<1.e-8
        if self.c==2:
            top=np.minimum(1000.,np.minimum(pa,pb))
            assert np.max(abs(np.log(P/10.)/np.log(top/10.)-V[:,n]))<1.e-8
        err=max(e1.max(),e2.max(),e3.max())
        assert err<1.e-5,(e1.max(),e2.max(),e3.max())
        return dict(delta_check=e1.max(),stellar_check=e2.max(),prior_check=e3.max())
    def inverse(self,X,U,rng):
        # Invert the physical outer-orbit chart at fixed nuisance and
        # shift variables, independent of the nested arm's inner chart.
        n=self.n
        v=drop(U,0,n)
        v[:,:n]=.5
        def phys():return self.p.batch(v,True)[1][:,:n]
        x0=phys();basis=[]
        for l in range(n):
            v[:,l]=.5+.5/np.sqrt(2.)
            basis.append(phys()-x0);v[:,l]=.5
        coeff=np.linalg.solve(np.stack(basis,axis=-1),(X[:,:n]-x0)[:,:,None])[:,:,0]
        v[:,:n]=.5*(1.+coeff/np.hypot(1.,coeff))
        lo,X0=self.p.batch(v,True)
        assert np.isfinite(lo).all()
        z=X[:,n:n+7]
        x=(z-self.zero)/np.where(self.width>0,self.width,1.)
        if self.width[0]==0.:x[:,0]=rng.uniform(size=len(x))
        if self.c:
            M=self.m.batch(X0,'')[1];L=np.cbrt((M[:,4]*MJ)**2*M[:,5])
            left=np.maximum(.001,.03/L);right=np.minimum(.1,13./L)
            x[:,1]=(z[:,1]-np.log(left))/np.log(right/left)
            if self.c==2:
                w=np.minimum(*[logwidth(M,z[:,2],i,self.m.known) for i in [True,False]])
                x[:,0]=(z[:,0]-np.log(10.))/w
        V=insert(v,x,0,n)
        assert V.min()>0 and V.max()<1
        d,M,H,*_=self.evaluate(V,0,1,True)
        np.testing.assert_allclose(X,H,rtol=1.e-9,atol=2.e-6)
        return V,abs(X-H).max()
    def reverse(self,src,count,rng):
        ref=f'{TAG}_{self.window}_{src}_{self.mask}'
        info=read('locfit_'+ref)[0]
        with np.load(D/'outputs'/'where'/(ref+'.npz')) as h:
            assert int(h['seed'])==int(info['seed'])
            w=probability(h['lw']);ii=resamp(w,count,rng)
            U=h['u'][ii];x=h['x'][ii]
            target=Target(sample.Posterior(self.m,'B',self.p.s,chart=self.p.chart),self.mask,self.window,float(info['eps']))
            score,xf=target.batch(U,True)
            np.testing.assert_allclose(score,h['lnL'][ii],rtol=1.e-10,atol=1.e-5)
            pin(self.m,self.mask,0)
            assert np.max(abs(xf-x))<1.e-6
            V,dx=self.inverse(x,U,rng)
        return V,len(np.unique(ii)),dx
    def diagnostics(self,V):
        d,X,H,M,N=self.evaluate(V,0,1,True)
        n=self.n;P=np.exp(H[:,n]);q=np.exp(H[:,n+1]);ci=H[:,n+3];e=H[:,n+2]
        f,pa,pb,L=support(H,N,n,self.window)
        assert np.all(f>0.)
        o=dict(mB=np.median(q*N[:,5]),mA=np.median(q*L),MB=np.median(N[:,5]),
               P=np.median(P),q=np.median(q),highA=np.mean(q*L>13.),geom=np.mean((P<=pa)&(P<=pb)),
               near3=np.mean(abs(ci)>np.cos(np.deg2rad(3.))),high_e=np.mean(e>.6),
               alpha=np.median(N[:,10]),dL=np.mean(d),dL_sd=np.std(d))
        for label,t in zip(['image','AL','RV'],range(3)):
            o[label]=-.5*np.mean((N-M)[:,14+t]+(N-M)[:,17+t])
        assert abs(o['image']+o['AL']+o['RV']-o['dL'])<2.e-6
        return o,X,H,L
def external(m,X,j):
    t,extra=fc.info(K)
    a=fc.sky(m,X,j,t)
    terms,err=reduced(K,len(X),t,extra,a,False)
    w=terms[selected(K)]
    return logsumexp(w)-np.log(len(w)),ess(probability(w))
def run(win,mask,direction,N,R,ms,check=False):
    st=time.time()
    fleet=task in ('fleet','ftrial')
    src=R%(2 if direction or special else 3)
    path,z,m=access(which,src)
    seed=int.from_bytes(hashlib.sha256(f'anchor6_{TAG}_{win}_{mask}_{R}_{direction}'.encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    v,x,f,chart=draw(path,N,rng)
    low=sample.Posterior(m,'',z['scale'],chart=chart)
    np.testing.assert_allclose(low.batch(v),f,rtol=1.e-9,atol=2.e-5)
    fit=Pair(m,low,win,mask)
    U=insert(v,rng.uniform(size=(N,7)),0,m.nw);dx=0.
    n0=len(np.unique(v,axis=0))
    if direction:U,n0,dx=fit.reverse(src,N,rng)
    tests=fit.check(U[:192])
    begin,A,B,L=fit.diagnostics(U)
    Z=ndtri(U)
    Z,val,steps,parents=transit(fit,Z,direction,1-direction,ms,rng)
    end,C,E,M=fit.diagnostics(ndtr(Z))
    tests2=fit.check(ndtr(Z[:192]))
    tests={k:max(tests[k],tests2[k]) for k in tests}
    label='A' if mask==15 else ('B' if mask==0 else str(mask))
    out=dict(key=key,case=which,window=win,mask=mask,source=src,which=label,rep=R,seed=seed,
               reverse=direction,n=N,moves=ms,steps=steps,parents=parents,original=n0,
               lnBF=-val if direction else val,inversion=dx,**tests)
    rates=np.array(fit.history)
    for l in range(4):out['acc_'+str(l)]=np.mean(rates[:,3+l])
    out.update(**(begin if direction else end))
    if mask in (0,15) and (K=='206893' or (fleet and K in ('72946','4747','984'))):
        H,d=(B,L) if direction else (E,M)
        if mask==15:
            H=H.copy();H[:,m.nw+1]+=np.log(d)
        x,f=external(m,A if not direction else C,0)
        y,g=external(m,H,(1 if mask==15 else 2))
        out.update(ln_HK=out['lnBF']+y-x,vel_base=x,vel_signal=y,vel_eff=min(f,g))
    out['seconds']=time.time()-st
    name=f'{TAG}_{win}_{mask}_{direction}_{R}'
    if fleet:
        root=D/'outputs'/'transport'
        if not check:
            root.mkdir(parents=True,exist_ok=True)
            sample.save(root/(name+'.npz'),X=(B if direction else E),L=(L if direction else M),seed=seed,
                    mask=mask,parents=fit.parents,lnBF=out['lnBF'],vel=out.get('ln_HK',out['lnBF']))
        out.update(hd=K,spec=selected(K))
    data=[dict(key=key,case=which,window=win,mask=mask,reverse=direction,rep=R,step=i+1,beta=r[0],ln_ratio=r[1],
             parents=r[2],orbit=r[3],all=r[4],wide=r[5],extra=r[6]) for i,r in enumerate(rates)]
    if fleet:
        prefix='ftrial' if check else 'fleet'
        write(prefix+'_runs_'+name,[out]);write(prefix+'_steps_'+name,data)
    else:
        write(('tpilot_' if check else 'tcompare_')+name,[out])
        write(('tpilotsteps_' if check else 'tlevels_')+name,data)
    print(out,flush=True)
if __name__=='__main__':
    ix=int(os.environ.get('SLURM_ARRAY_TASK_ID','0'))
    cs=sys.argv[3].split(',');ms=list(map(int,sys.argv[4].split(',')))
    routes=list(map(int,sys.argv[5].split(',')))
    a,j=divmod(ix,len(ms));b,l=divmod(a,len(cs));k,d=divmod(b,len(routes))
    run(cs[l],ms[j],routes[d],int(sys.argv[6]),k+int(sys.argv[8]),int(sys.argv[7]),task in ('test','ftrial'))
