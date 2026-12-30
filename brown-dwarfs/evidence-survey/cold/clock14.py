"""Confirmatory and exploratory diagnostics for the known transit clock.
The ephemeris is always determined outside the velocity data. Linearized
velocity errors remain conditional on the specified long orbit and noise.
"""
from rvscan import *
from tri_transit import ephemeris
from scipy.stats import t as st
from collections import Counter
def clocks():
    s=rd(P/'trio/clock.csv')[0]
    yield 'primary',2457000.+float(s['btjd']),float(s['P'])
    for k in [65,96]:
        a=ephemeris(k);yield str(k),2457000.+a[0],a[1]
def fast(y,x,C,M):
    P=solve_triangular(np.linalg.cholesky(C),np.eye(len(y)),lower=True)
    U,v,_=np.linalg.svd(P@M,full_matrices=True)
    rank=sum(v>v[0]*1.e-10)
    Z=U[:,rank:].T@P
    u=Z@x;a=Z@y
    den=np.sum(u*u)
    K=u@a/den
    err=np.sqrt(np.sum((a-K*u)**2)/(len(a)-1)/den)
    return K,err
def diag(key,case,N):
    start=time.time()
    d,g,q,scales,C,M,W,y=local(key,case)
    seed=nums('confirm_given_toi_'+case)
    rg=np.random.default_rng(seed)
    v=d.v-rv(d.t,q)[0]
    X=solve_triangular(np.linalg.cholesky(C),np.eye(d.n),lower=True)
    Q=np.linalg.qr(X@M)[0]
    resid=np.eye(d.n)-Q@Q.T
    h0=resid@X@v;df=len(y)
    # Generate independent randomizations under the same null fit for
    # each instrument. HC2 wild residuals retain high-leverage visits.
    hc=h0/np.sqrt(np.clip(np.diag(resid),1.e-6,1.))
    assert abs(h0@h0-y@y)<1.e-7
    out=[];drops=[];ph=[];roll=[]
    for name,t,p in clocks():
        alpha=T*(d.t-t)/p
        x=-np.sin(alpha)*np.sinc(d.exposure/p)
        x2=-np.cos(alpha)*np.sinc(d.exposure/p)
        X0=resid@X@x;X1=resid@X@x2
        length=np.linalg.norm(X0);u=X0/length
        v0=u@h0
        sigma=np.sqrt(max(1.e-20,h0@h0-v0*v0)/(df-1))
        a=v0/length;se=sigma/length
        sig=v0/sigma
        f,e=fast(v,x,C,M)
        assert max(abs(a-f),abs(se-e))<1.e-7
        raw=np.c_[X0,X1];b=np.linalg.lstsq(raw,h0,rcond=None)[0]
        inv=np.linalg.inv(raw.T@raw)
        p0=st.sf(sig,df-1)
        header=dict(key=key,case=case,epoch=name,n=d.n,clock=t,period=p,df=df-1,K=a,err=se,z=sig,p1=p0,
            Kquad=b[1],Kcos=b[0],errQuad=sigma*np.sqrt(inv[1,1]),seed=seed)
        # Fold the full clock through all phase offsets. This is not a
        # frequency search and is not independent validation.
        psi=T*np.arange(720)/720.
        H=X0[:,None]*np.cos(psi)-X1[:,None]*np.sin(psi)
        r=(h0@H)/np.linalg.norm(H,axis=0)
        header.update(phase_rank=np.mean(r>=v0-1.e-8),bestphase=psi[np.argmax(r)]/T)
        for dx,group in [('one',np.arange(d.n)),('night',np.floor(d.t+.1)),('week',np.floor(d.t/7.)),('month',np.floor(d.t/30.)),('quarter',np.floor(d.t/90.)),('season',np.floor((d.t-2455350.)/Y)),('site',np.array([w['site']for w in d.rows])),('within',np.arange(d.n))]:
            _,ids=np.unique(group,return_inverse=True);m=ids.max()+1
            exact=m<=12 and dx!='within'
            trials=2**m if exact else N
            counts=np.zeros(2,int);kval=[]
            for i in range(0,trials,1024):
                n=min(1024,trials-i)
                if dx=='within':
                    z=np.empty((n,d.n))
                    for block in d.groups:
                        perm=np.argsort(rg.random((n,block.n)),axis=1)
                        z[:,block.sl]=hc[block.sl][perm]
                else:
                    if exact:
                        sign=(np.arange(i,i+n)[:,None]>>np.arange(m)[None,:])%2
                        z=(2.*sign[:,ids]-1.)*h0
                    else:
                        sign=rg.integers(2,size=(n,m))
                        z=(2.*sign[:,ids]-1.)*hc
                tmp=z@resid
                dot=tmp@u
                w=dot/np.sqrt(np.maximum((tmp*tmp).sum(1)-dot**2,1.e-14)/(df-1))
                counts+=np.array([sum(w>=sig-1.e-9),sum(abs(w)>=abs(sig)-1.e-9)])
                kval.extend(dot/length)
            delta=int(not exact)
            out.append(dict(**header,blocks=dx,units=m,draws=trials,enumerated=int(exact),one=(counts[0]+delta)/(trials+delta),
                       two=(counts[1]+delta)/(trials+delta),std=np.std(kval),q95=np.quantile(kval,.95)))
        if name=='primary':
            for j in range(d.n):
                keep=np.arange(d.n)!=j
                aa,ee=fast(v[keep],x[keep],C[np.ix_(keep,keep)],M[keep])
                r=d.rows[j]
                drops.append(dict(key=key,case=case,src=r['src'],site=r['site'],t=d.t[j],K=a,sd=se,without=aa,err=ee,change=aa-a))
            # Under a locally linear velocity model compare the same phase
            # before and after the median observation date and by facility.
            for label,mask in [('early',d.t<np.median(d.t)),('late',d.t>=np.median(d.t)),('blue',np.array([r['site'].startswith(('H','S'))for r in d.rows])),('red',np.array([r['site'].startswith(('NIR','E'))for r in d.rows]))]:
                if sum(mask)<8:continue
                Y0=resid@X@np.c_[x*mask,x*(~mask)]
                if np.linalg.cond(Y0)>1.e6:continue
                VC=np.linalg.inv(Y0.T@Y0)
                fit=VC@(Y0.T@h0)
                err=np.sqrt(np.sum((h0-Y0@fit)**2)/(df-2))
                diff=np.array([1.,-1.])
                roll.append(dict(key=key,case=case,label=label,n=sum(mask),t=np.median(d.t[mask]),K1=fit[0],K2=fit[1],
                        e1=np.sqrt(VC[0,0])*err,e2=np.sqrt(VC[1,1])*err,zd=(diff@fit)/(np.sqrt(diff@VC@diff)*err)))
    folder=OUT/'clock';folder.mkdir(exist_ok=True,parents=True)
    for lab,data in [('test',out),('influence',drops),('groups',roll)]:save(folder/f'{lab}_{case}.csv',data)
    print(case,out[0],[(r['blocks'],r['one'])for r in out[:8]],time.time()-start,flush=True)
if __name__=='__main__':
    i=int(os.getenv('SLURM_ARRAY_TASK_ID',0))
    diag('w14',sys.argv[1].split(',')[i],int(sys.argv[2]))

