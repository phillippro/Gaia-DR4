"""Hold out all stellar RVs from a Gaia+imaging posterior for J1559.
The published short period is a post-selected comparison, not independent data.
"""
from infer import *
from verify import nodes,epoch,initial
from scipy.stats import qmc,norm
from numpy.polynomial.legendre import leggauss
def sky(rep,n,seed):
    m=Fit('j1559','sky',0)
    with np.load(OUT/(file('j1559','sky',0,rep)+'.npz')) as a:
        z=qmc.Sobol(6,seed=seed,scramble=True).random_base2(n)
        ix=np.searchsorted(np.cumsum(a['w']),z[:,0]);xi=a['x'][ix]
        L=a['ll'][ix];V=np.stack([m.result(x)[1] for x in xi])
        assert max(abs(V[:,19]-L))<2.e-8
    g=V[:,35:].reshape(-1,5,5)
    t=V[:,30:35]+np.einsum('ijk,ik->ij',g,norm.ppf(z[:,1:]))
    line=nodes(t)
    assert np.all(line[:,1]<0)
    return xi[:,2:5].T,line.T
def signal(t,name,p,v):
    if name=='constant':return np.zeros((1,len(t))),np.zeros(1)
    if name=='short':
        q=np.deg2rad(148.)
        z=np.atleast_2d([np.sin(q),np.cos(q)]).T
        p=np.array([[13.976,2457532.966-JD,.35]]).T
        v=z*11.*13.976*np.sqrt(1.-.35**2)/TAU/KMS
    P,T,e=p[:,:,None]
    V=epoch(t[None],P,e,-TAU*T/P)[1]
    h=np.sum(v[...,None]*V,axis=0)
    K=TAU*KMS/p[0]*np.linalg.norm(v,axis=0)/np.sqrt(1-p[2]**2)
    return h,K
def integrals(obs,p,z,model,amp,n=32):
    # Marginal likelihoods in the same quotient space of unknown instrument
    # zero points. Repeat on a finer grid; the period and signs are fixed
    # only under the literature comparison.
    a,w=leggauss(n);w*=.5
    jitter=.05*(6./.05)**((a+1)/2.)
    if amp=='constant' or amp=='quoted':
        val=np.ones(1);weight=np.ones(1);sg=1
    else:
        lo,hi=(1.,20.) if amp=='amplitude' else (1.,1.9)
        val=(lo*(hi/lo)**((a+1)/2.) if amp=='amplitude' else lo+(hi-lo)*(a+1)*.5)
        val=np.r_[val,-val];weight=np.tile(.5*w,2);sg=2
    curves=[]
    for t,y,v in obs:
        h,K=signal(t,model,p,z)
        if amp=='amplitude':h/=K[:,None]
        iv=1./(v[None]+jitter[:,None]**2);prec=iv.sum(axis=1)
        den=np.log(iv).sum(axis=1)-np.log(prec)-(len(y)-1)*np.log(TAU)
        A=(iv@y**2)-(iv@y)**2/prec
        B=(h*y)@iv.T-(h@iv.T)*((iv@y)/prec)[None,:]
        D=h**2@iv.T-(h@iv.T)**2/prec
        curves.append((.5*(den-A)[None,:],B,-.5*D))
    N=len(curves[0][1])
    parts=[]
    for i in range(0,N,100):
        def int0(group):
            A=sum(curves[k][0] for k in group)
            B=sum(curves[k][1][i:i+100] for k in group)
            D=sum(curves[k][2][i:i+100] for k in group)
            ll=A[:,None,:]+val[None,:,None]*(B[:,None,:]+val[None,:,None]*D[:,None,:])
            return logsumexp(ll+np.log(w)[None,None,:],axis=2)
        y=int0([0,1]);z1=int0([2])
        parts.append(np.stack([y,z1,y+z1],axis=-1))
    r=np.concatenate(parts)
    t=logsumexp(r,axis=0)-np.log(len(r))
    q=t+np.log(weight[:,None])
    s=logsumexp(q,axis=0)
    signs=np.exp(logsumexp(q[:len(weight)//sg],axis=0)-s)
    return s,signs
def run(rep,n=11,trial=0):
    p,z=sky(rep,n,51762+105*rep+trial)
    out=[]
    for tag in ['full','catalog','xcorr','halfday']:
        obs=[r.T for r in velocities('j1559',tag)]
        for model,amp in [('constant','constant'),('short','quoted'),('short','amplitude'),
                          ('gaia','amplitude'),('gaia','predicted')]:
            y,s=integrals(obs,p,z,model,amp,44)
            r,e=integrals(obs,p,z,model,amp,64)
            err=max(abs(r-y))
            assert err<.005,(model,amp,err)
            for ix,name in enumerate(['visible','infrared','both']):
                out.append(dict(pair='j1559',version=tag,rep=rep,trial=trial,n=2**n,model=model,amplitude=amp,group=name,
                                score=r[ix],positive=e[ix],quad=abs(r[ix]-y[ix])))
            print(tag,model,amp,r,s,err,flush=True)
    save(R/('test_rv_%d_%d.csv'%(rep,trial)),out)
if __name__=='__main__':run(*map(int,sys.argv[1:]))
