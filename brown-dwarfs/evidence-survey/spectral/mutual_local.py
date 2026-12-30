"""Physical neighbourhoods of individual CD-35 2722 B orbital examples.

The experiment samples a local velocity-error ellipsoid. Survival fractions
are sensitivity checks, not Bayesian probabilities. All velocities here are
the same 23 published dates. The six added dates are predictions.
"""
from mutual_screen import *
from scipy.stats import qmc
from scipy.special import ndtri
from functools import lru_cache
FUT=[r for r in csv.DictReader((D/'future_spectra.csv').open()) if r['role']=='future']
tref=np.loadtxt(D/'published.dat')[0,0]
tnew=vec(FUT,'bjd')-tref
assert len(tnew)==6 and tnew[0]>tt[-1]
def one_kep(x,t):
    a=decode(np.r_[x[:3],90.,0.,0.,x[3:]])
    return kep(a,t)
def pfit_one():
    def one(q):
        y=one_kep(q,tt)
        return (y+chi(y)[1]-obs)/sigma
    u=encode(x0)
    trial=np.r_[u[:3],.15,.12]
    best=None
    for v in (trial,trial*np.r_[1.,1.,1.,-1.,-1.],np.r_[171.,300.,1.9,0.,0.]):
        a=least_squares(one,v,bounds=([150.,10.,-20.,-.5,-.5],[200.,500.,20.,.5,.5]))
        if best is None or a.cost<best.cost:best=a
    q=best.x
    return q,2.*best.cost
def selection(key):
    if key=='single':
        x,c=pfit_one()
        return x,None,c
    geo,m=key.split('-');tag=geo+'_31_90'
    rows=list(csv.DictReader((base/('screen_pilot_%s_%s.csv'%(tag,m))).open()))
    r=min((a for a in rows if a['retain_both']=='1'),key=lambda z:float(z['chi']))
    n=int(r['nvar'])-1
    x=np.array([float(r['u%d'%i]) for i in range(n)])
    return x,pars(tag),float(r['chi'])
def profile(v,q,t=tt,tol=1.e-9):
    return one_kep(v,t) if q is None else forward(decode(v),q,t,eps=tol)
def info(v,q):
    def gradient(h):
        G=[]
        for delta in np.diag(h):
            a=profile(v+delta,q,tol=1.e-10)
            b=profile(v-delta,q,tol=1.e-10)
            d=(a-b)/(2*np.max(delta))
            G.append((d-np.average(d,weights=sigma**-2))/sigma)
        return np.stack(G,axis=1)
    d=np.r_[sc[:3],sc[6:8]] if q is None else sc[:len(v)]
    V=gradient(1.e-5*d)
    g=gradient(2.e-5*d)
    assert np.linalg.norm(V-g)/np.linalg.norm(V)<1.e-4
    x=np.linalg.inv(V.T@V)
    return np.linalg.cholesky(x)
names=['single','pro-CC','retro-CC','retro-EC','retro-EE']
def draw(ix,keys,n,batch,yr):
    j,k=divmod(ix,len(keys))
    key=keys[k];v,q,ref=selection(key);tic=time.time()
    L=info(v,q)
    z=qmc.Sobol(len(v),scramble=True,seed=70317451+names.index(key)).random_base2(int(np.log2(n)))
    assert len(z)==n
    u=ndtri(z)
    # Use the same scrambled Gaussian radii at two scales. Rejections
    # and failures to reach the final epoch are explicitly tabulated.
    data=[]
    for i in range(j*batch,min(n,(j+1)*batch)):
        scales=[0.,.25,1.] if i==0 else [.25,1.]
        for s in scales:
            x=v+s*(L@u[i])
            row=dict(key=key,nominal=int(s==0.),ix=i,n=n,scale=s,years=yr,nominal_chi=ref,
                     linear_delta=np.sum(u[i]**2)*s**2,
                     **{'param%d'%l:t for l,t in enumerate(x)})
            if q is None:ok=(150.<x[0]<200.) and (10.<x[1]<500.) and np.linalg.norm(x[3:])<.75
            else:ok=np.all((x>lo[:len(x)])&(x<hi[:len(x)]))
            a=profile(x,q,np.r_[tt,tnew]) if ok else None
            row.update(allowed=int(ok),reached=int(a is not None))
            if a is not None:
                y=a[:len(tt)];V=a[len(tt):]
                score,zero=chi(y);close=score<ref+12.
                if s==0.:assert abs(score-ref)<.001,(key,score,ref)
                row.update(chi=score,fit=int(close),offset=zero,**{'V%d'%i:float(v0-np.mean(V)) for i,v0 in enumerate(V)})
                if q is not None and close:
                    for dt,pref in [(yr,'subseq'),(-yr,'past')]:
                        c=checkspan(decode(x),q,dt)
                        row.update({pref+'_'+w:p for w,p in c.items()})
                    row.update(both=int(row['subseq_retained'] and row['past_retained']),
                               encounters=int(row['subseq_approach']!='none' or row['past_approach']!='none'))
            data.append(row)
        if i%16==0:print(i,key,time.time()-tic,flush=True)
    write_rows('local_%s_%d_%03d'%(key,yr,j),data)
    print('finished',len(data),time.time()-tic,flush=True)
def check():
    tab=[];ts=np.r_[tt,tnew];alts=[]
    for key in names:
        v,q,c=selection(key)
        vel=profile(v,q,ts,1.e-10)
        b=profile(v,q,ts,1.e-11)
        assert max(abs(vel-b))<.01
        yy=vel[:len(tt)];val,z=chi(yy)
        assert abs(val-c)<.002
        L=info(v,q)
        x=np.r_[v[:3],90.,0.,0.,v[3:]] if q is None else v
        P,K,m,e,w=convert(decode(x))
        print(key,'chi',c,'P',P,'K',K,'e',e,'maxerr',max(abs(vel-b)),flush=True)
        tab.append(dict(key=key,chi=val,offset=z,n=len(tt),nvar=len(v)+1,method='velocity-only',
            P=P[0],K=K[0],e=e[0],w=w[0],M=m[0],Pin=P[1] if q else np.nan,Kin=K[1],
            ein=e[1],win=w[1],Min=m[1],maxdiff=max(abs(vel-b)),**{'sd%d'%i:float(h) for i,h in enumerate(np.linalg.norm(L,axis=1))}))
        for i,t in enumerate(ts):
            a=dict(key=key,epoch=i,bjd=t+tref,forecast=int(i>=len(tt)),pred=vel[i]+z)
            if i<len(tt):a.update(rv=obs[i],error=sig[i],residual=obs[i]-vel[i]-z)
            else:a.update(day=FUT[i-len(tt)]['day'],contrast=vel[i]-np.mean(vel[len(tt):]))
            alts.append(a)
    write_rows('compared',tab);write_rows('velocities',alts)
if __name__=='__main__':
    if sys.argv[1]=='check':check()
    else:draw(int(sys.argv[1]),sys.argv[2].split(','),int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]))

