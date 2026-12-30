"""Projection of a Keck circular orbit onto SOPHIE. All linear nuisance
terms are fit independently per observatory. Integrate the common frequency,
the two projected velocities, and one jitter per observatory. No measurement
on one reduction of a Keck spectrum is predicted by its other reduction.
"""
import velocity_scan as vs
from velocity_scan import np,D,Y,T,os,sys,write
from scipy.special import logsumexp
from numpy.polynomial.legendre import leggauss
from scipy.linalg import solve_triangular
cases=[(o,u) for o in ['HIRES','CLS','HIRES-quadratic','HIRES-activity','HIRES-common','CLS-common']
                for u in ['SOPHIE','SOPHIE-all','SOPHIE-quad','SOPHIE-recent']]
periods={'b1':(29.84,30.34),'b0':(120.4,122.8),'peak':(30.06,30.11)}
extra='fine' in sys.argv
out=D/('forecasts_fine' if extra else 'forecasts')
def data(name):
    t,y,e,c,nuis,cols,eq=vs.series('g239',name)
    assert not eq
    if name=='SOPHIE-recent':
        keep=c==cols.index('S5b')
        t,y,e,nuis=t[keep],y[keep],e[keep],nuis[keep]
        nuis=nuis[:,np.any(nuis!=0.,axis=0)]
    if name=='SOPHIE-quad':nuis=np.c_[nuis,((t-2455300.)/Y)**2]
    assert np.linalg.matrix_rank(nuis)==len(nuis[0])
    return t-2455300.,y,e,nuis
def setup(z,n):
    t,y,e,nuis=z
    x,w=leggauss(n);J=.4*2500**(.5*(x+1.));W=1/np.hypot(J[:,None],e[None,:])
    A=nuis[None,:,:]*W[:,:,None];Q,R=np.linalg.qr(A)
    P=(np.eye(len(y))-Q@Q.transpose(0,2,1))*W[:,None,:]
    K=P.transpose(0,2,1)@P;v=K@y
    b=np.log(w*.5)+np.log(W).sum(1)-np.log(abs(np.diagonal(R,axis1=1,axis2=2))).sum(1)-.5*(v@y)
    assert np.max(abs(K@nuis))<1.e-7
    return K,v,b-logsumexp(b),J
def system(z,q,p,lag=0.):
    t,y,e,nuis=z;K,v,b,J=q
    A=(2*np.pi/p[:,None])*(t[None,:]+lag)
    co,si=np.cos(A),np.sin(A)
    # Obtain the information matrix separately for each jitter node.
    B=np.concatenate([co,si])
    U=(K@B.T).transpose(0,2,1)
    i,j=np.split(U,2,axis=1)
    r=np.stack([np.sum(i*co,axis=-1),np.sum(i*si,axis=-1),np.sum(j*si,axis=-1),v@co.T,v@si.T],axis=-1)
    return r
def bf(F,sigma=10.):
    a,b,c,d,e=np.moveaxis(F,-1,0)
    a=a+sigma**-2;c=c+sigma**-2;det=a*c-b*b
    assert (det>0.).all()
    return .5*((c*d*d+a*e*e-2*b*d*e)/det-np.log(det*sigma**4))
def compare(z,q,p):
    # Independent fixed-jitter score from a rank-two RV covariance
    # and an orthonormal basis orthogonal to the trend and offsets.
    t,y,e,nuis=z
    Q=vs.null_space(nuis.T).T
    B=np.c_[np.cos(T*t/p),np.sin(T*t/p)]
    v=Q@y
    comp=bf(system(z,q,np.array([p])))[:,0];err=[]
    for i in [0,len(comp)//2,-1]:
        scores=[]
        for u in (0.,10.):
            G=(e**2+q[-1][i]**2)
            C=Q@(np.diag(G)+u**2*B@B.T)@Q.T
            L=np.linalg.cholesky(C);d=solve_triangular(L,v,lower=True)
            scores.append(-.5*d@d-np.log(np.diag(L)).sum())
        err.append(abs(scores[1]-scores[0]-comp[i]))
    assert max(err)<1.e-6
    return max(err)
def integral(a,b,name,n,m,lags,sigmas):
    q=setup(a,n);r=setup(b,n)
    lo,hi=periods[name]
    p=lo*(hi/lo)**((np.arange(m)+.5)/m)
    A=system(a,q,p)
    error=max(compare(a,q,p[0]),compare(b,r,p[0]))
    for lag in lags:
        B=system(b,r,p,lag)
        for tau in sigmas:
            x=logsumexp(q[2][:,None]+bf(A,tau),axis=0)
            y=logsumexp(r[2][:,None]+bf(B,tau),axis=0)
            # Use all jitter nodes, including tails. A strong common
            # orbit can shift the jitter posterior relative to either null.
            vals=[]
            for j in range(0,len(p),32):
                both=bf(A[:,None,j:j+32,:]+B[None,:,j:j+32,:],tau)
                vals.append(logsumexp(q[2][:,None,None]+r[2][None,:,None]+both,axis=(0,1)))
            z=np.hstack(vals)
            ka,so,joint=[logsumexp(t)-np.log(len(t)) for t in [x,y,z]]
            yield dict(band=name,low=lo,high=hi,day_shift=lag,prior_sigma=tau,ngrid=n,freqs=m,error=error,
                 ln_keck=ka,ln_sophie=so,ln_both=joint,ln_sophie_given_keck=joint-ka,
                 ln_coherent_vs_separate=joint-logsumexp(x+y)+np.log(len(x)),
                 peak_keck=p[x.argmax()],peak_sophie=p[y.argmax()],peak_both=p[z.argmax()])
def run(ix):
    src,dst=cases[ix]
    a=data(src);b=data(dst)
    full=[]
    for tag in periods:
        k=384 if tag!='peak' else 96
        # The input SOPHIE times are integer days. Stress-test the
        # direction with a full day span and two prior widths.
        lags=[-.5,0.,.5] if dst=='SOPHIE' else [0.]
        sigmas=[10.,4.] if dst=='SOPHIE' else [10.]
        rules=((88,k),(144,2*k)) if extra else ((56,k//2),(88,k))
        modes=[list(integral(a,b,tag,n,e,lags,sigmas)) for n,e in rules]
        for old,z in zip(*modes):
            for l in ('ln_keck','ln_sophie','ln_both','ln_sophie_given_keck','ln_coherent_vs_separate'):
                z['err_'+l]=abs(z[l]-old[l])
            full.append(dict(origin=src,test=dst,n_keck=len(a[0]),n_sophie=len(b[0]),**z))
    out.mkdir(exist_ok=True)
    write(out/('keck_'+str(ix)+'.csv'),full)
    print(ix,len(full),max(q['err_ln_sophie_given_keck'] for q in full),flush=True)
if __name__=='__main__':
    if len(sys.argv)>1 and not extra:
        for i in (0,1,2,3,5,8,11,14,16):
            a,b=map(data,cases[i])
            t=list(integral(a,b,'b1',8,17,[0.],[10.]))
            print(i,t[0]['error'])
    else:run(int(os.environ.get('SLURM_ARRAY_TASK_ID','0')))
