"""Injection and recovery in calibrated absolute sky coordinates.

This diagnostic searches for residual periodic motion. Refit the sky
columns, a local binary orbit, its colour and the known host RV clock.
Generate an independent noise-only search on the identical bank for every
noise/geometry realization. A velocity measurement never appears in the
detection statistic. No signal is removed from one component on the basis
of the fits to a relative-only track.
"""
from hipcal import *
import epoch21 as orbital
from radial import RAWQ
from scipy.stats import qmc,chi2
from scipy.linalg import solve_triangular
from itertools import product
BD=HERE/'recovered'
SAVE=FULL.parent/'recovered'
def col(tt,u,v,p,e,q):
    v0=kepler(tt,p,e,-p*q)
    return np.c_[u[:,None]*v0,v[:,None]*v0]
def state(k,r,op):
    obj=Photo(k,'std')
    with np.load(RAWQ/f'{k}_std_{r%6}.npz')as a:
        # Pick one calibration and jitter from the posterior. Refit the
        # long period basis in local coordinates during every search.
        j=nam(f'anchor_{k}_{r}')%len(a['idx'])
        c=a['U'][a['idx'][j]]
        val={n:float(a[n][j])for n in ('pi','period','ecc','m1','m2','bG','rel','jitA','jitB','alpha')}
    h=obj.h
    if k=='w21'and 'nohip' not in op:joint_photo(obj,'hip')
    if 'floor'in op:
        # Increase the scan floor in quadrature for the sensitivity test.
        h.data[:h.nGaia,4]=np.hypot(h.data[:h.nGaia,4],.20)
    assert obj.decode(c)
    return obj,c,val
def build(obj,c,op):
    h=obj.h
    D,y,C=h.design(c)
    t,u,v,_,_,_,_,b,g,*_=h.data.T
    p,e,f,rel,ci,nd,w=obj.th
    beta=obj.beta[obj.channel]
    amp=obj.frac-beta
    # Free 2 by 2 sky matrix, the three nonlinear derivatives, and
    # a wavelength perturbation. The first-order fit absorbs the change
    # of the binary mass ratio if a new dark body accompanies Ba.
    at=lambda z: col(t,u,v,*z)*(b*g)[:,None]
    z=obj.th[:3]
    sky=check.matrix(obj.th)[:2].ravel()
    X=at(z)
    cols=[X*amp[:,None]]
    if 'fixed'not in op:
        step=np.diag([.0000002*p,1.e-6,1.e-6])
        for i,l in enumerate(step):
            d=(at(z+l)-at(z-l))@sky
            cols.append(d*amp/(2.*l[i]))
        if np.ptp(beta[b==1])>1.e-6:cols.append(X@sky)
    if h.key=='w21':
        per=331.5328;tp=2459962.594
        f0=(orbital.j21.JREF-tp)/per
        cols.append(col(t,u,v,per/(1.-L_B),.9460,f0)*((1.-b)*g)[:,None])
    E=np.column_stack(cols);N=h.ng
    D=np.column_stack((D,np.pad(E,((0,len(D)-N),(0,0)))))
    # Whiten observations and append the original Gaussian priors.
    prior=np.eye(h.extra,D.shape[1])
    W=solve_triangular(np.linalg.cholesky(C),np.eye(len(C)),lower=True)
    X=np.vstack((W@D,prior));y=np.r_[W@y,np.zeros(h.extra)]
    G=np.vstack((W[:,:N],np.zeros((h.extra,N))))
    norm=np.linalg.norm(X,axis=0)
    assert min(norm)>0
    Q,s,_=np.linalg.svd(X/norm,full_matrices=False)
    Q=Q[:,s>s[0]*1.e-10]
    H=G-Q@(Q.T@G)
    C0=y-Q@(Q.T@y)
    assert np.max(abs(H.T@Q))<1.e-8
    # Direct regression check for a sample injected sinusoid.
    add=col(t,u,v,12.35,0.,0.)*(b*g*(1.-beta))[:,None]
    Xi=np.column_stack([X/norm,G@add])
    def chi(Z):
        return np.sum((y-Z@np.linalg.lstsq(Z,y,rcond=1.e-10)[0])**2)
    R=H@add
    inc=chi(X/norm)-chi(Xi)
    check0=abs(inc-np.sum((np.linalg.qr(R)[0].T@C0)**2))
    assert check0<2.e-5,(check0,inc)
    aux=dict(rows=N,nG=h.nGaia,nH=getattr(h,'hip_n',0),nA=int(sum(b[:h.nGaia]==0)),nB=int(sum(b[:h.nGaia]>0)),
             dof=len(y)-Q.shape[1],rank=Q.shape[1],chi=C0@C0,condition=s[0]/s[-1],qr=check0)
    return H,C0,aux
def design(obj,slot):
    h=obj.h
    t,u,v,_,_,_,_,b,g,*_=h.data.T
    good=np.flatnonzero(b==slot)
    amp=g*(1.-obj.beta[obj.channel])if slot else g
    return good,t[good],u[good]*amp[good],v[good]*amp[good]
def harmonics(freq,t,u,v):
    a=T*freq[:,None]*t
    c=np.cos(a);s=np.sin(a)
    return np.stack([c*u,s*u,c*v,s*v],axis=2)
def bank(obj,H,freq,slot):
    good,t,u,v=design(obj,slot)
    h=H[:,good]
    M=h.T@h
    out=np.empty((len(freq),len(t),4),np.float32)
    diag=[]
    for j in range(0,len(freq),160):
        sl=slice(j,j+160)
        X=harmonics(freq[sl],t,u,v)
        q=X.transpose(0,2,1).reshape(-1,len(t))
        C=(q@M).reshape(-1,4,len(t))@X
        L=np.linalg.cholesky(C)
        A=X@np.linalg.inv(L.transpose(0,2,1))
        out[sl]=A
        for r in [0,len(A)-1]:
            V=h@out[sl][r]
            diag.append(abs(V.T@V-np.eye(4)).max())
    assert max(diag)<.0001,max(diag)
    return good,out.transpose(0,2,1).reshape(-1,len(t)).copy(),max(diag)
def search(d,Y,step=256):
    a,x,err=d
    Z=(Y[:,a]).astype(np.float32)
    out=[]
    for j in range(0,len(Y),step):
        s=slice(j,j+step)
        t=(Z[s]@x.T).reshape(len(Z[s]),-1,4)
        q=np.einsum('bni,bni->bn',t,t)
        ii=np.argmax(q,axis=1)
        out.append(np.column_stack([q[np.arange(len(ii)),ii],ii]))
    return np.vstack(out)
def direct(obj,H,C0,slot,freq):
    k,t,u,v=design(obj,slot)
    out=[]
    for p in freq:
        R=H[:,k]@col(t,u,v,1./p,0.,0.)
        out.append(np.sum((np.linalg.qr(R)[0].T@C0)**2))
    return np.array(out)
def injected(obj,val,spec,U,rng):
    # The same dimensionless orbits can be placed on either source.
    n=len(U);a=obj.h.meta[2]*J;m=val['m1'];pi=val['pi']
    g=1.-val['bG']
    lo,hi,kind,mass,slot=spec
    P=lo*(hi/lo)**U[:,0]
    sm=m if slot or kind=='mirror' else a
    scale=np.cbrt((sm+mass)/J*(P/Y)**2)
    emin=(3. if sm==m else 6.)*RJ
    e=U[:,1]*np.minimum(.7,1.-emin/scale)
    assert min(e)>=0.
    f=U[:,2]-.5;ci=2.*U[:,3]-1.;w=T*U[:,4];node=T*U[:,5]
    raw=scale*mass/(sm+mass)
    alpha=pi*raw
    if kind=='mirror':
        # The star gets the opposite short photocentre at G. Therefore
        # the two relative measurements are exactly identical at G.
        alpha*=g;node+=np.pi
    if kind=='signal':
        alpha=np.full(n,mass)/(g if slot else 1.)
    obs=alpha*(g if slot else 1.)
    central=minimum((m if slot else a)/J,alpha,np.full(n,pi),P)
    guard=val['rel']*(1.-val['ecc'])/(scale*(1.+e)) if slot and kind!='signal' or kind=='mirror' else np.full(n,1.e6)
    k,t,u,v=design(obj,slot)
    epoch=np.column_stack([P,e,f,alpha,ci,node,w])
    sky=np.stack([col(t,u,v,p,ee,q)@check.matrix(z)[:2].ravel() for z,(p,ee,q)in zip(epoch,epoch[:,:3])])
    if kind=='mirror':
        t0=np.arange(20.)*.35
        for h in epoch[:3]:
            z=h.copy();z[5]-=np.pi;z[3]/=g
            assert np.max(abs(check.matrix(z)[:2]*g+check.matrix(h)[:2]))<1.e-10
    return k,sky,dict(P=P,e=e,mp=central,guard=guard,alpha=obs)
def specs(how):
    bins=[(.5,2.),(2.,8.),(8.,20.),(20.,40.),(40.,100.),(100.,300.)]
    if how=='trial':bins=bins[2:3]
    for lo,hi in bins:
        for m in (1.,3.,5.,10.,13.,25.):
            yield lo,hi,'mass',m,1
        for m in (1.,5.,13.):yield lo,hi,'mass',m,0
        for m in (5.,13.):yield lo,hi,'mirror',m,0
        for x in (.05,.2,1.,3.):
            for j in (0,1):yield lo,hi,'signal',x,j
def evaluate(obj,H,spec,cal,seed,nn):
    lo,hi,kind,mass,slot=spec
    qseed=nam(f'os_{seed}_{lo}_{kind}_{mass}')
    U=qmc.Sobol(6,seed=qseed).random_base2(nn)
    rng=np.random.default_rng(qseed+9777)
    d,sky,param=injected(obj,cal,spec,U,rng)
    diff=sky@H[:,d].T
    Z=rng.normal(size=diff.shape)+diff
    # Upper bound with known waveform, including its phase and orientation.
    length=np.linalg.norm(diff,axis=1)
    ideal=np.sum(Z*diff,axis=1)/length
    param.update(power=length,ideal=ideal)
    return Z@H,param
def file(k,r,op,label):return f'{label}_{k}_{r}_{op}'
def run(k,r,op,label,bpow,nn,over):
    now=time.time();seed=nam(f'power_{k}_{r}_{op}_{label}')
    rng=np.random.default_rng(seed);name=file(k,r,op,label)
    obj,c,val=state(k,r,op)
    H,y,aux=build(obj,c,op);h=obj.h
    span=np.ptp(h.data[:h.nGaia,0]);dur=np.ptp(h.data[:,0])
    freq=np.linspace(1./300.,2.,int(np.ceil(span*over*(2.-1./300.)))+1)
    if label=='trial':freq=freq[::4]
    cal=dict(tag=label,key=k,rep=r,op=op,seed=seed,span=span,baseline=dur,nfreq=len(freq),**aux,**val)
    print(name,cal,flush=True)
    maps=[bank(obj,H,freq,j)for j in range(2)]
    cal['whiten']=max(a[2]for a in maps)
    raw=rng.normal(size=(2**bpow,len(y)))
    n0=len(raw)
    Y=np.vstack((y,raw))@H
    both=[search(m,Y)for m in maps]
    q0=np.column_stack([x[1:,0]for x in both])
    peaks=np.array([x[0,0]for x in both])
    fre=np.array([freq[int(x[0,1])]for x in both])
    test=max(abs(direct(obj,H,y,j,[fre[j]])[0]-peaks[j])for j in (0,1))
    assert test<.001,test
    all0=q0.max(axis=1)
    for j,member in enumerate('AB'):
        cal[member+'stat']=peaks[j];cal[member+'P']=1./fre[j]
        cal[member+'tail']=(1+sum(q0[:,j]>=peaks[j]))/(n0+1.)
    cut=np.quantile(all0,[.90,.95,.99],method='higher')
    cal.update(single=test,nnull=n0,each=2**nn,peak=peaks.max(),tail=(1.+sum(all0>=peaks.max()))/(n0+1.),
        cut10=cut[0],cut05=cut[1],cut01=cut[2],known=chi2.sf(peaks.max(),4))
    print(name,cal['tail'],cut,time.time()-now,flush=True)
    tests=list(specs(label))
    records=[]
    for i in range(0,len(tests),10):
        which=tests[i:i+10]
        z=[evaluate(obj,H,spec,val,seed,nn)for spec in which]
        q=np.vstack([d[0]for d in z])
        rr=[search(m,q)for m in maps]
        for j,(spec,(_,params))in enumerate(zip(which,z)):
            lo,hi,kind,mass,slot=spec;N=2**nn
            sl=slice(j*N,(j+1)*N)
            p0,p1=rr[slot][sl],rr[1-slot][sl]
            assert len(p1)==N
            rec=dict(lo=np.full(N,lo),hi=np.full(N,hi),kind=np.full(N,kind),test=np.full(N,mass),host=np.full(N,slot),
                     val=p0[:,0],alt=p1[:,0],best=1./freq[p0[:,1].astype(int)],other=1./freq[p1[:,1].astype(int)],**params)
            rec['clock']=abs(1./rec['best']-1./params['P'])*span<1.
            records.append(rec)
    SAVE.mkdir(exist_ok=True);BD.mkdir(exist_ok=True)
    a={key:np.concatenate([v[key]for v in records])for key in records[0]}
    np.savez_compressed(SAVE/(name+'.npz'),**a,null=q0)
    cal['seconds']=time.time()-now
    print(name,cal['seconds'],flush=True)
    write(BD/(name+'.csv'),[cal])
def main():
    idx=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    label,keys,ops,nnull,nn,over,off=sys.argv[1:8]
    z=list(product(keys.split(','),ops.split(',')))
    r,j=divmod(idx,len(z))
    run(z[j][0],r+int(off),z[j][1],label,int(nnull),int(nn),float(over))
if __name__=='__main__':main()
