"""Independent integration of a possible satellite in the full field likelihood.

The proposal mixes identity with volume-preserving translations of the
outer osculating state and the annual sky offsets. All translations are
functions only of fixed proposal information, the new orbit and invariant
noise parameters. In particular, they never depend on which sky mode was
selected by the current draw. Apply the full mixture density in physical
coordinates, including the Gaussian prior on the translated offsets.

Report a forward integral and a two-sided Bennett identity, both for the
full B prior and conditional on each B-subsystem mass fraction interval.
"""
from velocity_alias import *
from ratio import insert,drop,ratio,expit
from scipy.stats import qmc
import time,hashlib
from map_transport import logwidth
edges=np.array([.001,.003,.006,.012,.026,.05,.10])
class Shift:
    def __init__(self,m,base,chart,scale,law):
        self.m=m;self.a=base;self.b=base+'B'
        self.L=Posterior(m,self.a,scale,chart=chart)
        self.H=Posterior(m,self.b,scale,chart=chart)
        self.pos=len(base);self.q=m.nw+7*self.pos
        self.o=self.q+6+m.nj
        self.z=self.H.zero[-7:];self.w=self.H.span[-7:]
        n=m.nw;self.n=n;self.anchor=chart[:n]
        R=chart[n:n+n*n].reshape(n,n)
        j=2*n+2*n*n
        self.der=chart[j:j+2*m.ni*n].reshape(-1,n)@np.linalg.inv(R)
        assert self.der.shape==(2*m.ni,n)
        self.mb=self.anchor[13 if m.known else 7]/MJ;self.plx=self.anchor[-1]
        self.bodies=np.array(m.d['bb']).astype(bool)
        self.dt=m.d['ti']-m.ref
        # Only the proposal uses a diagonal approximation to per-field errors.
        self.obs=[]
        for c,i in sorted(m.slots.items(),key=lambda t:t[1]):
            sel=np.flatnonzero(m.cam==c)
            proxy=[]
            for k in sel:
                if k in m.d['surfaces']:
                    p=m.d['surfaces'][k][1];proxy.append(max(.04,p[-2])**2)
                else:proxy.append(max(.04,np.sqrt(m.d['ci'][2*k,2*k]))**2)
            self.obs.append((sel,np.asarray(proxy)))
        assert len(self.obs)*2==m.nshift
        if law=='blend':
            self.mix=np.array([.33,.24,.28,.15])
            self.translate=np.array([[0.,0.],[1.,0.],[1.,1.],[0.,1.]])
        elif law=='half':
            self.mix=np.array([.30,.25,.25,.20])
            self.translate=np.array([[0.,0.],[.5,.5],[1.,1.],[0.,1.]])
        elif law=='fixed':
            self.mix=np.ones(1);self.translate=np.zeros((1,2))
        else:raise ValueError(law)
    def plan(self,U,validate=False):
        # Recenter all wide and explicit offset coordinates. Their
        # values cannot affect the proposal shifts, even at roundoff.
        n=self.n;q=self.q;m=self.m
        low=drop(U,self.pos,n);u=U.copy()
        low[:,:n]=.5;u[:,:n]=.5
        if m.nshift:low[:,-m.nshift:]=.5;u[:,-m.nshift:]=.5
        # Only the physical coordinates are needed. Chart calculations
        # precede the physical prior check even for zero target states.
        _,a=self.L.batch(low,True);_,b=self.H.batch(u,True)
        D=b[:,:n]-a[:,:n]
        np.testing.assert_allclose(b[:,q:q+7],self.z+self.w*U[:,q:q+7],rtol=0.,atol=2.e-12)
        if validate:
            ix=slice(None,8)
            _,L=self.L.batch(drop(U[ix],self.pos,n),True)
            _,H=self.H.batch(U[ix],True)
            np.testing.assert_allclose(H[:,:n]-L[:,:n],D[ix],atol=1.e-7,rtol=2.e-9)
        W=additional(self.dt,b[:,q:q+7],np.full(len(U),self.mb),np.full(len(U),self.plx),False)[:,:,:2]
        W[:,~self.bodies]=0.
        Z=(D@self.der.T).reshape(len(U),m.ni,2)
        sig=a[:,q];tau=a[:,q+4]
        # Offset z has a standard normal prior; the image sees tau*z.
        def fit(E):
            z=[]
            for I,v in self.obs:
                r=1./(sig[:,None]**2+v[None])
                y=np.sum(r[:,:,None]*E[:,I,:],axis=1)
                z.append(-tau[:,None]*y/(1.+tau**2*r.sum(1))[:,None])
            return np.column_stack(z)
        dw=fit(W);w0=fit(W+Z)
        shifts=[]
        for x,y in self.translate:
            k=np.zeros_like(a)
            k[:,:n]=x*D
            k[:,self.o:]=y*((1.-x)*dw+x*w0)
            shifts.append(k)
        return np.array(shifts)
    def raw(self,X):
        L,M=self.m.batch(X,self.a)
        z=np.sum(X[:,self.o:]**2,axis=1)
        return np.where(L>-1.e90,L-.5*z,-np.inf)
    def evaluate(self,U,X,forward,choice=None,verify=False):
        q=self.q;n=self.n;m=self.m
        shifts=self.plan(U,verify)
        if forward:
            D=shifts[choice,np.arange(len(X))]
            Y=X+D
            high=insert(Y,self.z+self.w*U[:,q:q+7],self.pos,n)
        else:
            high=X;Y=drop(X,self.pos,n)
        L,M=m.batch(high,self.b)
        ok=L>-1.e90
        target=np.where(ok,L-.5*np.sum(Y[:,self.o:]**2,axis=1),-np.inf)
        base=np.stack([self.raw(Y-d) for d in shifts])
        den=logsumexp(base+np.log(self.mix[:,None]),axis=0)
        if forward:
            assert np.isfinite(den).all()
            if verify:
                np.testing.assert_allclose(base[choice,np.arange(len(X))],self.raw(X),atol=2.e-6,rtol=1.e-9)
        else:assert np.isfinite(target).all()
        if verify:
            a=drop(high,self.pos,n)
            L0,M0=m.batch(a,self.a)
            sel=ok&(L0>-1.e90)
            assert sel.any()
            # An added B orbit has no direct RV or absolute-star term.
            np.testing.assert_allclose(M[sel][:,[15,16,18,19]],M0[sel][:,[15,16,18,19]],
                                      rtol=1.e-11,atol=1.e-7)
            w=logwidth(M[sel],high[sel,q+2],False,m.known)
            np.testing.assert_allclose((M[sel,20]-M0[sel,20]),np.log(np.log(100.)/w),atol=2.e-9,rtol=0.)
            np.testing.assert_allclose(high[:,q:q+7],self.z+self.w*U[:,q:q+7],atol=2.e-11,rtol=0.)
            for i in np.flatnonzero(sel)[:4]:
                pred=m.predict(high[i,:q+7],self.b)[0]-m.predict(Y[i,:q],self.a)[0]
                extra=additional(self.dt,high[i,q:q+7],M[i,5]/MJ,M[i,7],False)[:,:2]
                extra[~self.bodies]=0.
                np.testing.assert_allclose(pred[m.icol],extra.ravel(),rtol=1.e-7,atol=2.e-7)
                assert np.max(abs(pred[m.acol.start:]))<2.e-6
        valid=np.flatnonzero(ok)
        v=np.zeros((len(X),8))
        v[:,0]=target-den
        if forward:v[:,1]=base[0]-den
        v[:,2:5]=np.c_[np.exp(high[:,q]),np.exp(high[:,q+1]),high[:,q+2]]
        if len(valid):
            z=orbit_values(high[valid],M[valid],self.b,n,self.pos)
            v[valid,5:]=np.c_[z['m'],z['alpha'],z['K']]
        assert not np.isnan(v).any()
        return v

def chan(d,x,w,ids):
    a=np.bincount(ids,weights=w/w.sum())
    d[x+'ess']=ess(a);d[x+'peak']=a.max()
def summarize(info,A,B,ii,jj):
    q=A[:,3];q1=B[:,3];N=len(q);R=len(q1)
    assert len(ii)==N and len(jj)==R
    rows=[];parts=[]
    cells=[('all',edges[0],edges[-1])]+[('q'+str(k+1),x,y) for k,(x,y) in enumerate(zip(edges,edges[1:]))]
    for name,l,u in cells:
        ok=(q>=l)&(q<u);yes=(q1>=l)&(q1<u)
        f=A[ok,0];r=B[yes,0]
        if not np.isfinite(f).any() or not np.isfinite(r).any():
            print('low support',info,name,len(f),len(r),flush=True)
            continue
        ln,overlap=ratio(f,r)
        e=expit(f-ln);g=expit(ln-r)
        block=[ratio(x,y)[0] for x,y in zip(np.array_split(f,8),np.array_split(r,8)) if len(x) and len(y) and np.isfinite(x).any() and np.isfinite(y).any()]
        prior=np.log(u/l)/np.log(100.)
        F=logsumexp(f)-np.log(len(f))
        fw=probability(f)
        row=dict(info,band=name,low=l,high=u,prob=prior,nf=len(f),nr=len(r),
                 ell=ln,BF=np.exp(ln),overlap=overlap,point_f=ess(e),point_r=ess(g),IS=np.exp(F),
                 is_peak=fw.max(),is_eff=ess(fw),split=np.std(block,ddof=1)/np.sqrt(len(block)) if len(block)>1 else np.nan,
                 norm=np.exp(logsumexp(A[ok,1])-np.log(len(f))),reverse_mass=len(r)/len(B),
                 high_reject=(~np.isfinite(f)).mean(),low_reject=(~np.isfinite(r)).mean())
        chan(row,'f_',e,ii[ok]);chan(row,'r_',g,jj[yes]);rows.append(row)
        if name=='all':
            # Exact bridge identity for posterior expectations. Sum both
            # expectations with equal weight, regardless of sample counts.
            # At normalized target t and proposal p the combined identity
            # for t is t/(t+p) under p and the same under t.
            ef=expit(f-ln);er=expit(r-ln)
            mix=np.r_[ef/N,er/R]
            np.testing.assert_allclose(mix.sum(),1.,rtol=0.,atol=1.e-8)
            uv=np.r_[A[:,2:],B[:,2:]]
            for method,weight in [('forward',np.r_[fw,np.zeros(R)]),('bridge',mix),
                                  ('posterior',np.r_[np.zeros(N),np.full(R,1./R)])]:
                base=dict(info,method=method,ess=ess(weight),peak=weight.max())
                positive=weight>0.
                for prior in ('uniform_log','uniform_mass','beta13'):
                    if prior=='uniform_log':c=np.ones(len(weight))
                    if prior=='uniform_mass':c=uv[:,1]*np.log(100.)/.099
                    if prior=='beta13':c=.8*3.*(1.-uv[:,2])**2/(1.-.2**3)
                    p=weight*c;scale=p.sum();p/=scale
                    d=dict(base,prior=prior,ratio=scale,new_ess=ess(p),new_peak=p.max())
                    for i,k in enumerate('P frac e mass alpha K'.split()):
                        for nm,y in zip(('05','16','50','84','95','99'),quant(uv[positive,i],p[positive],[.05,.16,.5,.84,.95,.99])):
                            d[k+nm]=y
                    d['focus']=p@((uv[:,0]>=470)&(uv[:,0]<=540))
                    d['near277']=p@(abs(uv[:,0]/277.59-1.)<.05)
                    parts.append(d)
    return rows,parts

def run(token,j,r,tag,k,l,law):
    t0=time.time()
    key,case=token.split('.')
    m,g=loadmodel(key,case,r)
    seed=int.from_bytes(hashlib.sha256(repr(('bint',token,r,j,tag,k,l,law)).encode()).digest()[:4],'big')
    rng=np.random.default_rng(seed)
    N=2**k;R=2**l;n=m.nw;h=HOSTS[j]
    assert j in (0,1)
    print('start',token,j,r,N,R,law,seed,flush=True)
    refs=[];samples=[];parents=[]
    for hi,count in [(False,N),(True,R)]:
        z=j+int(hi)*2
        path,a=list(list_results(m.k,z,[g]))[r]
        assert int(a['task'])==5*r+z
        refs.append(a)
        with np.load(path) as f:
            W=probability(f['lw']);idx=resamp(W,count,rng)
            parents.append(idx)
            X=f['x'];U=f['u']
            if not hi:
                plan=Shift(m,h,f['chart'],a['scale'],law)
                draws=qmc.Sobol(8,scramble=True,seed=rng).random_base2(k)
                choice=np.searchsorted(np.cumsum(plan.mix),draws[:,7])
        items=[]
        for i in range(0,count,1024):
            sel=slice(i,min(i+1024,count));ii=idx[sel]
            xx=X[ii];uu=U[ii]
            if hi:
                ans=plan.evaluate(uu,xx,False,None,i==0)
            else:
                u=insert(uu,draws[sel,:7],len(h),n)
                ans=plan.evaluate(u,xx,True,choice[sel],i==0)
            items.append(ans)
        samples.append(np.vstack(items))
        print('eval',hi,len(items),time.time()-t0,flush=True)
    A,B=samples
    info=dict(key=key,case=case,hd=m.k,tag=tag,rep=r,seed=seed,law=law,base=j,link='AB_A' if j else 'B0',
       nested=refs[1]['logz']-refs[0]['logz'],src=refs[0]['seed'],src2=refs[1]['seed'],n=N,m=R,
       seconds=time.time()-t0)
    a,b=summarize(info,A,B,*parents)
    name='_'.join([key,case,tag,str(r),str(j)])
    dest=O/'moons';dest.mkdir(exist_ok=True,parents=True)
    np.savez_compressed(dest/(name+'.npz'),forward=A,reverse=B,i0=parents[0],i1=parents[1],choice=choice)
    write('msum_'+name,a);write('mpar_'+name,b)
    for z in a:
        print(z['band'],*(round(z[c],5) for c in ('BF','IS','overlap','split','norm','f_ess','r_ess','is_peak')),flush=True)
    print('done',time.time()-t0,flush=True)
if __name__=='__main__':
    _,tokens,tag,k,l,law=sys.argv
    names=tokens.split(',')
    d,i=divmod(int(os.environ['SLURM_ARRAY_TASK_ID']),len(names))
    r,j=divmod(d,2)
    run(names[i],j,r,tag,int(k),int(l),law)
