"""Compare fast coherent modulation with the observed long-period signal.

Integrate every phase of a sinusoid over a normalized full frequency
interval, under the same quadrature in additional white noise as a
model with no sinusoid. Use actual exposure midpoints and finite
integration. Keep separate extractions separate throughout.
"""
import os,sys,time,numpy as np
import clock_fit as cl
from scipy.special import logsumexp
from scipy.linalg import block_diag,helmert
from numpy.polynomial.legendre import leggauss
S=cl.S/'spin'
D=cl.D
tau=2.*np.pi
def frameset():
    r=cl.load(D/'nods/frames.csv')
    a=cl.load(D/'epochs.csv')
    assert len(r)==2*len(a)==46
    f=np.zeros((23,2))
    for i,k in enumerate(a):
        v=[s for s in r if int(s['ix'])==i]
        assert len(v)==2 and all(float(t['dit'])==600. for t in v)
        f[i]=[float(t['bjd'])for t in v]
        assert abs(f[i].mean()-float(k['bjd']))<.002
    return f
def archive_time(t):
    f=frameset()
    b=cl.load(D/'future_spectra.csv');raw=cl.load(D/'raw_inventory.csv')
    T=[]
    for x in t:
        d=abs(f.mean(1)-x)
        if d.min()<.04:
            T.append(f[d.argmin()]);continue
        a,=[v for v in b if abs(float(v['bjd'])-x)<.04]
        assert a['role']=='published'
        pairs=sorted(float(v['mjd_obs']) for v in raw if v['dp_id'] in a['dp_ids'].split('|')and float(v['exposure'])==600.)
        assert len(pairs)==2
        T.append(float(a['bjd'])+np.array(pairs)-np.mean(pairs))
    T=np.vstack(T)
    assert max(abs(np.mean(T,axis=1)-t))<.006
    return T
def sqrtm(C):
    x,y=np.linalg.eigh(C);assert min(x)>0.
    return (y*np.sqrt(x))@y.T
def data(which,mode):
    if which in ('published','reported'):
        t,y,e,_=cl.ref1[0].T
        t=t+cl.T0
        Q=helmert(len(t));V=(Q*e**2)@Q.T
        ft=archive_time(t)
        if which=='reported':ft=ft+(t-ft.mean(1))[:,None]
        return ft,Q,Q@y,V
    a=np.load(cl.H/f'fit_{which}.npz')
    Q=a['Q'];K=len(Q);b=a['v'].reshape(-1,K)*1000.
    T=a['T'];ft=frameset()[T]
    if which.startswith('optA'):ft=ft[:,0:1]
    if which.startswith('optB'):ft=ft[:,1:]
    if mode in ('odd','even','velocity'):
        i=['velocity','even','odd'].index(mode)
        U=np.eye(len(b))[i]
    else:
        # A fixed response for sensitivity only, never an independently
        # estimated response from a second measurement.
        U=np.array([1.,.03,.43])
    G=np.kron(U,np.eye(K))
    return ft,Q,U@b,G@a['C']@G.T*1.e6
def observe(name,component,rho=0.,jcor=.65):
    if name.startswith('both'):
        label='wide' if name=='bothWide' else 'rigid'
        F,Q,x,A=data('optA_'+label,component)
        G,R,y,B=data('optB_'+label,component)
        assert np.array_equal(Q,R) and np.max(abs(F-G))<.03
        # The paired cross-covariance is a sensitivity model. No
        # combined extraction of the same dates is included.
        Q=block_diag(Q,R);C=rho*sqrtm(A)@sqrtm(B)
        X=np.block([[A,C],[C.T,B]])
        J=np.kron(np.array([[1.,jcor],[jcor,1.]]),np.eye(len(x)))
        return np.vstack([F,G]),Q,np.r_[x,y],X,J
    f,q,y,v=data(name,component)
    return f,q,y,v,np.eye(len(y))
def bank(t,f):
    a=(t-cl.T0).reshape(1,*t.shape)
    u=tau*f[:,None,None]*a
    z=np.sinc(f*600./86400.)[:,None]
    return np.cos(u).mean(2)*z,np.sin(u).mean(2)*z
def norms(Y,C,J,n,jmx):
    U=np.linalg.cholesky(J);G=np.linalg.inv(U)
    d,P=np.linalg.eigh(G@C@G.T);assert min(d)>0.
    A=P.T@G;v=A@Y
    q,w=leggauss(n);jit=jmx*(q+1.)/2.
    r=(d[:,None]+jit**2)
    s=1./r
    log=-.5*((v*v)@s+np.log(r).sum(0)+len(v)*np.log(tau))-np.log(np.diag(U)).sum()+np.log(w*.5)
    for i in [0,n//2,n-1]:
        T=C+J*jit[i]**2
        direct=-.5*(Y@np.linalg.solve(T,Y)+np.linalg.slogdet(T)[1]+len(v)*np.log(tau))+np.log(w[i]*.5)
        assert abs(direct-log[i])<1.e-6
    return A,v,s,log,jit
def fitgrid(freq,x,y,unit,arr,val):
    A,v,s,h,jit=arr;Y,C,J,Q=val
    p=Q.T@A.T
    U=x@p;V=y@p
    a=(U*U)@s+1./unit**2;b=(U*V)@s;c=(V*V)@s+1./unit**2
    u=(U*v)@s;w=(V*v)@s
    d=a*c-b*b
    assert d.min()>0.
    f=(c*u-b*w)/d;g=(a*w-b*u)/d
    delta=.5*(f*u+g*w-np.log(d))-2.*np.log(unit)
    err=0.
    for i,k in [(0,2),(len(x)-1,len(jit)//2)]:
        R=Q@np.column_stack((x[i],y[i]))
        T=C+J*jit[k]**2
        def ref(t):return -.5*(Y@np.linalg.solve(t,Y)+np.linalg.slogdet(t)[1])
        change=ref(T+unit**2*R@R.T)-ref(T)
        err=max(err,abs(change-delta[i,k]))
    assert err<2.e-6
    L=logsumexp(delta+h,axis=1);prob=np.exp(delta+h-L[:,None])
    return np.column_stack([L,prob@jit,(prob*f).sum(1),(prob*g).sum(1),
                    (prob*(f*f+g*g+(a+c)/d)).sum(1)]),err
def summary(Q,C,F,H,Y,J,n,unit,jmx,l,h,step,control,tag):
    count=int(np.ceil((h-l)*np.ptp(F)*step/4.))*4
    freq=l+(np.arange(count)+.5)*((h-l)/count)
    products={};checks={}
    for key,cols in control.items():
        A=H[:,cols] if cols else np.zeros((len(Y),0))
        V=C+unit**2*A@A.T
        products[key]=norms(Y,V,J,n,jmx),[Y,V,J,Q]
        checks[key]=[[],0.]
    for first in range(0,len(freq),3200):
        f=freq[first:first+3200];x,y=bank(F,f)
        for key,u in products.items():
            arr,err=fitgrid(f,x,y,unit,*u)
            checks[key][0].append(arr);checks[key][1]=max(err,checks[key][1])
    rows=[];picks=[]
    for key,(args,_) in products.items():
        data,diff=checks[key];A=np.vstack(data)
        base=logsumexp(args[3]);logz=A[:,0]
        w=-np.log(freq)
        def z(v):return logsumexp(logz[v]+w[v])-logsumexp(w[v])
        avg=z(slice(None))
        weights=np.exp(logz+w-logsumexp(logz+w))
        rep=[z(slice(j,None,4))for j in range(4)]
        i=logz.argmax()
        time0=1./freq[i];width=1./np.ptp(F)
        top=abs(freq-freq[i])<=width
        a=dict(**tag,reference=key,n_freq=count,order=n,step=step,range_lo=l,range_hi=h,err=diff,
            log0=base,log1=avg,delta=avg-base,flat=logsumexp(logz)-np.log(len(logz))-base,
            cut=max(rep)-min(rep),edge=max(weights[0],weights[-1]),best=time0,hours=time0*24.,peak=logz[i]-base,
            share=sum(weights[top]),amp=np.hypot(A[i,2],A[i,3]),rms_amp=np.sqrt(weights@A[:,4]),
            J0=np.exp(args[3]-base)@args[4],J1=weights@A[:,1],effective=1./(weights@weights),Jbest=A[i,1])
        for q in (0,1,2,3):a['lane'+str(q)]=rep[q]-base
        rows.append(a)
        m=logz.copy()
        for j in range(12):
            k=np.argmax(m)
            if not np.isfinite(m[k]):break
            sel=abs(freq-freq[k])<width
            picks.append(dict(**tag,reference=key,order=n,j=j,freq=freq[k],P=1./freq[k],delta=logz[k]-base,
              area=weights[sel].sum(),Kcos=A[k,2],Ksin=A[k,3],jitter=A[k,1]))
            m[sel]=-np.inf
        if tag['band']=='fast' and l<2. and h>11.:
            for a0,b0 in [(24./15.6,2.),(2.,3.),(3.,6.),(6.,12.)]:
                use=(freq>=a0)&(freq<b0)
                if use.any():a['band'+str(int(b0))]=z(use)-base
    return rows,picks
def cases():
    a=[]
    for k in ['published','reported','standard','optA_rigid','optB_rigid','bothRigid']:
        a.append((k,'velocity',0.,.65,250.))
    for k in ['d50_s075','nl5','obsFull','ext_wide','optA_wide','optB_wide','bothWide']:
        for c in (['odd','even','velocity','calibrated']if k=='d50_s075'else ['odd','calibrated']):
            a.append((k,c,0.,.65,750. if c in ('even','odd') else 250.))
    for k,c in [('bothRigid','velocity'),('bothWide','odd'),('bothWide','calibrated')]:
        for r,j in [(-.30,0.),(.35,.65),(.65,.95),(0.,.95),(.35,.0)]:
            a.append((k,c,r,j,750. if c=='odd' else 250.))
    for k,c in [('published','velocity'),('standard','velocity'),('d50_s075','odd'),('d50_s075','calibrated')]:
        for scale in [.4,2.]:a.append((k,c,0.,.65,scale*(750. if c=='odd' else 250.)))
    return a
def run(i,mode):
    S.mkdir(exist_ok=True,parents=True);tic=time.time()
    case=cases()[i]
    key,signal,rho,jcor,scale=case
    F,Q,Y,C,J=observe(*case[:4])
    t=F.mean(1)
    H=Q@cl.template(t)
    assert min(np.linalg.eigvalsh(C))>0. and min(np.linalg.eigvalsh(J))>0.
    assert len(F)==len(Q)+(2 if key.startswith('both') else 1)
    hdr=dict(case=i,reduction=key,component=signal,rho=rho,jcor=jcor,scale=scale,nt=len(F),dim=len(Y),
        span=np.ptp(F))
    jmx=1500. if signal in ('odd','even')else 600.
    controls={'no':[],'one':[0],'two':[1,2]}
    frequencies=[('slow',1./300.,.1),('fast',24./15.6,12.)]
    trials=[(36,24),(64,48)]
    if mode=='test':trials=[(12,1)];frequencies=[('slow',1./300.,.1),('fast',24./15.6,1.65)]
    if mode in ('refine','high'):
        trials=[(96,72),(120,96)]
        if mode=='high' and i not in [0,1,2,5,7,9,20,22,27]:frequencies=frequencies[:1]
    if mode=='edge':
        trials=[(128,256),(136,512)]
        frequencies=frequencies[:1]
    rows=[];peaks=[]
    for name,l,h in frequencies:
        for n,j in trials:
            r,p=summary(Q,C,F,H,Y,J,n,scale,jmx,l,h,j,controls,dict(**hdr,band=name))
            rows+=r;peaks+=p
            print(i,name,n,*[round(z['delta'],3) for z in r],max(t['cut']for t in r),time.time()-tic,flush=True)
    cl.put(S/f'{mode}_{i:02d}.csv',rows);cl.put(S/f'peak_{mode}_{i:02d}.csv',peaks)
if __name__=='__main__':
    if sys.argv[1]=='check':
        for i,v in enumerate(cases()):
            F,Q,Y,B,J=observe(*v[:4])
            assert np.isfinite(Q@cl.template(F.mean(1))).all()
            assert np.linalg.eigvalsh(B).min()>0.
            print(i,v,Q.shape)
    else:run(int(os.environ['SLURM_ARRAY_TASK_ID']),sys.argv[1])
