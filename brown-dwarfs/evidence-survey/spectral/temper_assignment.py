"""Independent tempering test of the high-contrast CD host comparisons.

Run in both directions. Particle coordinates are shared normal/uniform
input variables. At the null, the seven unused orbital coordinates are
uniform. The true period law over 10-800 d, when used, includes its
proposal Jacobian at the target. Initial and final support probabilities
correct for hard walls at the two ends of the common interior path.
"""
from assigned_summary import *
from scipy.special import ndtri
import time
def seed(key):return int(hashlib.sha256(key.encode()).hexdigest()[:8],16)
@lru_cache(None)
def batch():
    q=ct.CDLL(str(D.parent/'lib'/'assign_batch.so'))
    it=ct.c_int;f=ct.c_double
    q.family_batch.argtypes=[ptr,it,it,ptr,it,it,it,f,ptr,ptr,f,f,ptr]
    q.family_batch.restype=None
    return q.family_batch
def evaluate(m,x):
    x=np.ascontiguousarray(x);h=m.h
    assert x.shape[1]==m.dim and x.dtype==np.float64 and (h.ncoef==0 or h.ncoef==2)
    assert h.coef[0]==h.coef[1]
    ans=np.empty((len(x),2))
    batch()(h.ptr,len(x),m.dim,x.ctypes.data,h.flag,h.ngp,h.ncoef,h.coef[0],
         h.packed_shape.ctypes.data,m.shift.ctypes.data,m.left,m.span,ans.ctypes.data)
    assert np.isfinite(ans).all()
    return ans
def check():
    rng=np.random.default_rng(5901117);rows=[]
    for c in keys:
        archive={law:load(c,'00',law,0) for law in laws}
        for q,k in enumerate(samples[:-1]):
            for law in laws:
                m=hmodel(c,k,law);h=hmodel(c,'00',law)
                v=np.array([m.transform(z) for z in rng.uniform(.01,.99,(24,m.dim))])
                null=archive[law]
                z=null['x'][rng.choice(len(null['x']),size=36,p=null['w'])]
                v=np.vstack([v,np.c_[z[:,:11],rng.random((len(z),7)),z[:,11:]]])
                x=np.ascontiguousarray(np.delete(v,np.s_[11:18],axis=1))
                assert np.array_equal(np.where(np.delete(m.norm,np.s_[11:18]))[0],h.norm)
                a=evaluate(m,v)
                b=np.c_[reevaluate(h,x),reevaluate(m,v)]
                good=a>-1.e80
                assert np.array_equal(good,b>-1.e80)
                assert np.sum(good.all(axis=1))>=16
                err=np.max(abs(a[good]-b[good]))
                assert err<1.e-6
                rows.append(dict(case=c,assignment=k,law=law,states=len(x),finite=good.sum(),err=err))
    print('validation',len(rows),sum(v['states'] for v in rows),max(r['err'] for r in rows))
    write('check_assign_batch',rows)
def resample(w,n,rng):
    z=rng.permutation(len(w))
    c=np.cumsum(w[z]);c[-1]=1.
    q=z[np.searchsorted(c,(np.arange(n)+rng.random())/n)]
    rng.shuffle(q)
    return q
def step(d,limit,threshold):
    def score(t):
        a=d*t;g=logsumexp(a);w=np.exp(a-g)
        return 1./(len(d)*(w@w)),w,g-np.log(len(d))
    r=limit
    if score(r)[0]<threshold:r=brentq(lambda t:score(t)[0]-threshold,0.,limit,xtol=1.e-11)
    return (r,)+score(r)
def mutate(m,x,y,rng,t,turns):
    # Opposite-half donor proposal, symmetric conditionally on the
    # held half. Period, inclination and angle moves use uniform wrapping.
    cols=np.arange(m.dim)
    small=cols[11:18];large=np.delete(cols,np.s_[11:18])
    n=len(x);h=n//2;assert n==h*2
    scores=np.zeros(4);norms=np.zeros(4);where=m.norm
    prior=-.5*np.sum(x[:,where]**2,axis=1)
    for u in range(turns):
        for code in [0,1,2,3]:
            z=rng.permutation(n).reshape(2,h)
            idx=[large,small,cols,small][code]
            for a,b in [z,z[::-1]]:
                p=x[a].copy()
                if code!=3:
                    i=rng.integers(h,size=h);j=(i+rng.integers(1,h,size=h))%h
                    big=p[:,idx]
                    shift=x[b[i]][:,idx]-x[b[j]][:,idx]
                    s=rng.choice([.18,.40,.76,1.,1.5],size=h)*(2.38/np.sqrt(len(idx)*2.))
                    p[:,idx]=big+s[:,None]*shift+rng.normal(0.,1.e-7,big.shape)
                else:
                    typ=rng.random(h)
                    r=typ<.16
                    p[r,11:18]=rng.random((sum(r),7))
                    i=np.where((typ>=.16)&(typ<.45))[0]
                    p[i,rng.integers(11,18,size=len(i))]=rng.random(len(i))
                    i=np.where((typ>=.45)&(typ<.51))[0]
                    p[i,15]+=.5;p[i,17]+=.5
                    i=np.where(typ>=.51)[0]
                    scale=10.**rng.uniform(-.7,.35,(len(i),1))
                    p[i,11:18]+=rng.normal(size=(len(i),7))*scale*[.035,.080,.042,.09,.055,.065,.085]
                p[:,~where]%=1.
                l=evaluate(m,p)
                pr=-.5*np.sum(p[:,where]**2,axis=1)
                good=np.all(l>-1.e80,axis=1)
                loga=(1.-t)*(l[:,0]-y[a,0])+t*(l[:,1]-y[a,1])+pr-prior[a]
                ok=good&(loga>np.log(rng.random(h)))
                x[a[ok]]=p[ok];y[a[ok]]=l[ok];prior[a[ok]]=pr[ok]
                scores[code]+=sum(ok);norms[code]+=h
    return scores/norms
def frequency(z,w):
    h=np.bincount(z);h=h[h>0]/len(z)
    return len(h),1./(h@h),max(h)
def run(c,k,law,r,n,turns,tag,threshold=.74):
    if tag.startswith('refine'):threshold=.845
    tik=time.time()
    first=load(c,'00',law,r)
    last=load(c,k,law,r)
    m=last['model']
    build=[nullvector(first,last,41+r),last['x']]
    weights=[];ratios=[];y0=[]
    for i,z in enumerate(build):
        s=[first,last][i]
        y=evaluate(m,z);y0.append(y)
        f=np.max(abs(y[:,i]-s['ll']))
        assert f<1.e-6
        valid=np.all(y>-1.e80,axis=1)
        w=s['w']*valid
        ratios.append(w.sum());weights.append(w/w.sum())
    off=np.log(ratios[0]/ratios[1])
    base=dict(case=c,assignment=k,law=law,rep=r,code=tag,N=n,turns=turns,support0=ratios[0],
      support1=ratios[1],correction=off,nested=last['lnZ']-first['lnZ'])
    rows=[];trace=[]
    for sense in [0,1]:
        sd=seed(f'{c}/{k}/{law}/{r}/{sense}/{tag}')
        rng=np.random.default_rng(sd)
        uid=resample(weights[sense],n,rng)
        x=build[sense][uid].copy();y=y0[sense][uid].copy()
        sign=[1.,-1.][sense];u=0.;l=0.;nstep=0;inv=0.
        print(base,'reverse=',sense,flush=True)
        while u<1.-1.e-9:
            delta=sign*(y[:,1]-y[:,0])
            ds,ess,w,ln=step(delta,1.-u,threshold)
            z=resample(w,n,rng)
            x=x[z];y=y[z];uid=uid[z];u+=ds;l+=ln
            ac=mutate(m,x,y,rng,(u if sense==0 else 1.-u),turns)
            nstep+=1
            assert nstep<120 and np.all(y>-1.e80)
            t=-(y[:,1]-y[:,0])*ds*sign
            g=logsumexp(t)-np.log(n)
            bw=np.exp(t-g)/n
            count,e,top=frequency(uid,w)
            rec=dict(**base,reverse=sense,seed=sd,stage=nstep,dt=ds,t=u,inc=ln,lnBF=l,
                back=-g,check=ln+g,revess=1./(bw@bw),ess=ess*n,move0=ac[0],move1=ac[1],
                move2=ac[2],move3=ac[3],families=count,ess_ancestor=e,top=top,seconds=time.time()-tik)
            trace.append(rec)
            inv-=g
            print(nstep,round(u,6),round(l,4),round(e),round(top,3),np.round(ac,2),round(time.time()-tik,1),flush=True)
        out=dict(**base,reverse=sense,seed=sd,lnBF=off+sign*l,alternate=off+sign*inv,
            diff=off+sign*l-base['nested'],nstep=nstep,ess_ancestor=e,top=top,seconds=time.time()-tik)
        if not sense:
            v=np.array([m.call(q)[1] for q in x])
            g={z:v[:,m.labels.index(z)] for z in ['Pb','eb','ciB','mb','frac','ms','mtot','alphaB','slopeOdd','Kb']}
            lim=np.minimum(13./np.cbrt(g['mb']*(MJ*g['mtot']-g['mb'])**2),m.high)
            scale=np.where(g['frac']<=lim,np.log(m.high/m.low)/np.log(lim/m.low),0.)
            out.update(cap=np.log(scale.mean()),near=np.mean((g['Pb']>150.)&(g['Pb']<200.)))
            for field in ['Pb','ms','Kb','frac','alphaB','slopeOdd']:out[field+'50']=np.median(g[field])
        rows.append(out)
        print('ratio',out,flush=True)
    key='tempered/'+tag+'_'+c+'_'+k+'_'+law+'_'+str(r)
    (H/'tempered').mkdir(exist_ok=True)
    write(key+'_steps',trace);write(key+'_odds',rows)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:
        _,it,c,k,n,m,t,q=sys.argv
        ids=q.split(',')
        r,i=divmod(int(it),len(ids))
        run(c,k,ids[i],r,int(n),int(m),t)
