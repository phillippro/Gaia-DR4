"""Frozen predictive test on withheld Gl 229 closure phases.

The training posterior includes host absolute scans, host RVs, historical
photocentres, Ba and Bb RVs, and the earlier CPs. The new CPs see the same
joint posterior draws in both epochs, propagated with IAS15 for the triple.
Integrate out a new independent log-uniform jitter in [0.05,50] deg on
each night before scoring predictions. No fitting the new epochs to choose
an ephemeris or a zero point. Each predictive ordinate omits the common
3*N/2 log(2*pi) in whitened, nonredundant phase coordinates. Both epochs
together and each alone are reported, and the two should not be added.
"""
from common_error import *
import phase_orbit
import phase_checks
import itertools
def coupling(x,lam):
    r=4.;w=2.56;v=.5*(r/w)**2
    a=np.exp(-v)
    y=-(np.pi*r*x*MAS/lam)**2
    i=(1.-a)/v;t=1.;u=i;i0=i
    for k in range(1,7):
        i=(k*i-a)/v;t=t*y/(k*k);u=u+t*i
    return (u/i0)**2
def simpson(x,skip=1):
    y=x[:,::skip]
    n=y.shape[1]-1
    assert n%2==0
    a=np.ones(n+1);a[1:n:2]=4;a[2:n:2]=2
    return logsumexp(y+np.log(a/(3*n)),axis=1)
class Future:
    def __init__(self,q,i,N=512):
        self.ix=np.flatnonzero(q.e==i)
        self.time=q.t[self.ix]
        self.rows=[]
        self.jit=np.exp(np.linspace(np.log(.05),np.log(50.),N+1))
        self.vol=0.
        for z in self.ix:
            d=q.rec[z];uv=q.uv[z]
            n=len(d)
            A=d[:,20:29].reshape(-1,3,3)
            P=A.swapaxes(1,2)@d[:,5:17].reshape(-1,3,4)
            spec=d[:,17:20].ravel()[:,None]+self.jit[None,:]**2
            inv=1./spec
            mat=(A.transpose(1,0,2).reshape(3,3*n)[:,:,None]*np.sqrt(inv)).transpose(1,0,2).reshape(3*n,-1)
            self.vol=self.vol+np.log(spec).sum(0)
            self.rows.append((d,uv,P,inv,mat))
    def call(self,z,ratio,rho,common=None):
        r=rho[:,None];c=0. if common is None else common[:,None]
        a=1.-r;b=r-c
        chi=0.;det=0.;g=0.;norm=0.
        for i,(d,uv,P,inv,mat) in enumerate(self.rows):
            n=len(d);w=d[:,0]
            u=z[:,i,:]
            f=ratio[:,None]
            if common is not None:
                f=f*coupling(np.linalg.norm(u,axis=1)[:,None]*f/(1.+f),w[None])
            h=-TAU*MAS*(u@uv.T)[:,None,:]/w[None,:,None]
            v=np.arctan2(f[:,:,None]*np.sin(h),1.+f[:,:,None]*np.cos(h))/RAD
            res=wrap(d[None,:,1:5]-v@TRI.T)
            proj=((P@res[...,None])[...,0]).reshape(len(u),3*n)
            q=(proj*proj)@inv
            sm=(proj@mat).reshape(len(u),3,-1)
            r1=a+n*b
            chi=chi+(q-(b/r1)*(sm*sm).sum(1))/a
            det=det+3.*((n-1)*np.log(a)+np.log(r1))
            if common is not None:
                g=g+sm/r1[:,None];norm=norm+n/r1
        if common is not None:
            chi=chi-(c/(1.+c*norm))*(g*g).sum(1)
            det=det+3.*np.log1p(c*norm)
        return -.5*(chi+det+self.vol[None,:])
    def evaluate(self,xy,x,kind):
        data=[]
        for l in range(0,len(x),96):
            ix=slice(l,l+96);b=x[ix]
            z=xy[ix] if kind!='scale' else xy[ix]/b[:,-1,None,None]
            raw=self.call(z,b[:,8],b[:,9],b[:,-1]*b[:,9] if kind=='night' else None)
            step=simpson(raw);coarse=simpson(raw,2)
            data.append(np.stack([step,coarse,self.jit[raw.argmax(1)],raw.max(1)],1))
        return np.vstack(data)
def check():
    rng=np.random.default_rng(193166)
    rows=[]
    for kind in ['base','night','scale']:
        p=model(kind)
        for i in set(p.e):
            f=Future(p,i)
            xt=np.array([p.transform(rng.random(p.dim)) for _ in range(6)]+[p.init])
            ta=np.array([orbit(t,p.allt) for t in xt])
            x=ta[:,:p.nt,:2]
            sub=x[:,f.ix]
            score=f.evaluate(sub,xt,kind)
            raw=f.call(sub if kind!='scale' else sub/xt[:,-1,None,None],xt[:,8],xt[:,9],
                      xt[:,-1]*xt[:,9] if kind=='night' else None)
            err=0.
            for j,t in enumerate(xt):
                for jj in [0,41,198,427,512]:
                    u=t.copy();u[11+i]=f.jit[jj]
                    cp=p.components(u,x[j],ta[j,p.nt:,2])[0]
                    h=-.5*cp[f.ix].sum()
                    np.testing.assert_allclose(raw[j,jj],h,rtol=2.e-11,atol=1.e-7)
                    err=max(err,abs(raw[j,jj]-h))
            rows.append(dict(sample=SET,kind=kind,epoch=i,files=len(f.ix),err=err,
                             check_jitter=abs(score[-1,1]-score[-1,0])))
    write('blind_checks',rows);print(max(r['err'] for r in rows),flush=True)
def sample(kind,mode,rep,sat,it):
    a,Z=group(None,kind,mode,rep,sat,it)
    x=a['x'];g=a['cm'];v=a['v']
    mask=np.ones(7,bool) if kind!='omit' else tr>=60370.
    s0=velocity(x,v,g,0.,mask);s300=velocity(x,v,g,300.,mask)
    d=np.where(a['origin']==0,s0,s300)
    h=integrals(x,v,g,d,mask,n=26)[300][0]
    a['masslog']=a['log']+h
    qw=logsumexp(a['masslog'])
    val=read(R/('cm_%s_%d_%d_%d_%d.csv'%(kind,mode,rep,sat,it)))
    r=next(u for u in val if u['variant']=='half300')
    np.testing.assert_allclose(qw,float(r['ln']),atol=1.e-6,rtol=1.e-10)
    return a,Z,qw
def future(target,kind,mode,rep,sat,it,n=8192,trial=0):
    t0=time.time()
    exact()
    assert target!=SET and SET and CLOCK=='bary'
    old=model(kind)
    phase_orbit.SET=target
    new=model(kind)
    phase_orbit.SET=SET
    assert new.nt>old.nt and old.nt<=len(new.t) and np.array_equal(old.t,new.t[:old.nt])
    e=np.unique(new.e[old.nt:])
    ext=new.t[old.nt:]
    assert e.min()>old.e.max() and ext.min()>old.t.max()
    a,Z,z=sample(kind,mode,rep,sat,it)
    rng=np.random.default_rng(219478+kinds.index(kind)*100000+mode*10000+rep*1000+sat*100+trial)
    w=np.exp(a['masslog']-z)
    # Randomize first to avoid systematic-resampling artefacts.
    order=rng.permutation(len(w));samples=order[dy.resamp(w[order],n,rng)]
    inds,freq=np.unique(samples,return_counts=True)
    x=a['x'][inds];pl=a['plx'][inds];o=a['sat'][inds];tot=a['total'][inds]
    wt=np.log(freq/n)
    if sat:
        ref_t=dy.Model(K).ref
        xy=np.zeros((len(x),len(ext),2));ok=np.ones(len(x),bool)
        for i,t in enumerate(x):
            try:
                state=snapshot(o[i],tot[i],ref_t)
                s=triple(t,tot[i],state)
                xy[i]=propagate(s,t[7],pl[i],ext)[:,:2]
            except (rebound.Encounter,rebound.Escape):ok[i]=False
        wt[~ok]=-np.inf
    else:xy=np.stack([orbit(b,ext,g)[:,:2] for b,g in zip(x,pl)])
    state=dict(sample=SET,target=target,kind=kind,mode=mode,rep=rep,sat=sat,it=it,draws=n,
               unique=len(x),ess=1./(w@w),maxw=w.max(),baseZ=Z,ln=z,trial=trial)
    rows=[];labs=[];parts=[];maps=[]
    for k in e:
        q=Future(new,k)
        cur=xy[:,q.ix-old.nt];data=q.evaluate(cur,x,kind)
        attrs={}
        for label,v in [('east',cur[:,:,0].mean(1)),('north',cur[:,:,1].mean(1)),('sep',np.linalg.norm(cur.mean(1),axis=1))]:
            for suffix,h in zip(['05','16','50','84','95'],quant(v,np.exp(wt),[.05,.16,.5,.84,.95])):
                attrs[label+suffix]=h
        labs.append(str(k));parts.append(data);maps.append(dict(**attrs,tm=q.time.mean(),files=len(q.time)))
    if len(e)>1:
        labs.append('joint');parts.append(np.sum(parts,0));maps.append(dict(files=len(ext)))
    for i,(epoch,mat,attr) in enumerate(zip(labs,parts,maps)):
        val=mat[:,0]+wt;s=logsumexp(val);post=np.exp(val-s)
        raw=post/freq
        sd=abs(logsumexp(mat[:,1]+wt)-s)
        info=dict(held_out=epoch,ln_predictive=s,jitter_error=sd,ess_update=1./(post@post),
                  max_update=post.max(),bf_ess=n/(post@raw*n),best_draw=mat[:,0].max(),
                  maxlogL=mat[:,3].max())
        if epoch!='joint':info['jitter_mode_avg']=post@mat[:,2]
        rows.append(dict(**state,**info,**attr))
    tag='blind_%s_%s_%d_%d_%d_%d_%d'%(target,kind,mode,rep,sat,it,trial)
    write(tag,rows)
    np.savez_compressed(saved/(tag+'.npz'),xy=xy,logwt=wt,sel=inds,times=ext,epoch=new.e[old.nt:],
                        contribution=np.array(parts)[:len(e),:,0],state_i=a['sel'][inds])
    print(tag,[(y['held_out'],round(y['ln_predictive'],4),round(y['ess_update'],2),y['jitter_error']) for y in rows],time.time()-t0,flush=True)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:future(sys.argv[1],sys.argv[2],*map(int,sys.argv[3:]))

