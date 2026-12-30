"""Search the stellar velocities of a system fitted with visibility maps.

Condition on common wide-orbit draws from M0 or MB. The added sine and
cosine affect only RVs. Instrument omission is a diagnostic at these draws.
None of these exploratory peaks is counted as an independent discovery.
"""
import os,sys
os.environ['BD_LINKS']='surface'
from map_fit import *
from scipy.linalg import block_diag
from scipy.signal import find_peaks
from scipy.special import logsumexp
def loadmodel(key,which,rep):
    k,nights=setup(key)
    d=config_map(key,which,rep%3);m=Model(k,data=d)
    lib.set_hill.argtypes=[ptr,dbl];lib.set_hill.restype=None;lib.set_hill(m.ptr,.4)
    return m,folder(key,which)
def reference(m,g,rep,j):
    p,t=list(list_results(m.k,j,[g]))[rep]
    assert int(t['task'])==rep*5+j
    with np.load(p) as a:
        X=a['x'];V=a['meta'];W=probability(a['lw'])
    return X,V,W,t
def proj(T,sig,jit,red):
    c=np.exp(-np.abs(T[:,None]-T)/10.)*(jit**2*red)
    c.flat[::len(T)+1]+=(1.-red)*jit**2+sig**2
    f=np.linalg.inv(c);z=f.sum(1)
    return f-np.outer(z,z)/z.sum()
def power(A,tau):
    a,b,c,d,e=A
    a=a+1./tau**2;c=c+1./tau**2
    det=a*c-b*b
    assert det.min()>0.
    u=(c*d-b*e)/det;v=(a*e-b*d)/det
    return .5*(d*u+e*v-np.log(det*tau**4)),u,v
def run(key,which,j,rep,samples=64):
    m,g=loadmodel(key,which,rep)
    tr,ins,ii,er,yr=[m.d[k] for k in ('tr','ins','ii','er','yr')]
    h=HOSTS[j];q=m.nw+len(h)*7
    X,M,W,a=reference(m,g,rep,j)
    rng=np.random.default_rng(66738110+a['seed'])
    k=resamp(W,samples,rng);x=X[k];y=M[k]
    base=dict(key=key,case=which,hd=m.k,j=j,rep=rep,n=samples,seed=a['seed'])
    span=np.ptp(tr)
    if 'A' in h:
        orbital=orbit_values(X,M,h,m.nw,0)
        p=orbital['p'];f=span/p
        edges=np.arange(np.floor(f.min())-1,np.ceil(f.max())+2,.25)
        re=np.histogram(f,edges,weights=W)[0];cent=(edges[:-1]+edges[1:])*.5
        out=[];tmp=re.copy()
        for i in range(16):
            c=cent[np.argmax(tmp)]
            if not tmp.max()>1.e-6:break
            keep=abs(f-c)<.6
            pick=W[keep];pick/=pick.sum()
            values={}
            for col in ('p','K','m','alpha','e'):
                Q=quant(orbital[col][keep],pick,[.05,.50,.95])
                for label,v in zip(('05','50','95'),Q):values[col+label]=v
            out.append(dict(base,rank=i+1,peak=span/c,weight=W[keep].sum(),ess=ess(pick),**values))
            tmp[abs(cent-c)<1.3]=0.
        print(out[0],flush=True);write('valias_orbit_'+key+'_'+which+'_'+str(j)+'_'+str(rep),out)
        return
    V=y[:,16];rv=np.asarray([yr-m.predict(z[:q],h)[0][m.rcol] for z in x])
    noise=x[:,q:]
    # Oversample the Rayleigh resolution by 14. The period prior is log flat.
    N=int(np.ceil(span*.099*14.));df=.099/N
    f=.001+(np.arange(N)+.5)*df
    phase=2.*np.pi*f[None,:]*(tr[:,None]-m.ref)
    basis=np.stack([np.cos(phase),np.sin(phase)],axis=2)
    weights=np.log((f+.5*df)/(f-.5*df))/np.log(100.)
    assert abs(weights.sum()-1.)<1.e-11
    A=np.empty((len(ins),5,samples,N));chi=np.zeros(samples);err=0.
    for z,name in enumerate(ins):
        g=ii==z;t=tr[g];sigma=er[g];Z=basis[g]
        for k,b in enumerate(noise):
            R=proj(t,sigma,b[6+z],b[3]);Y=rv[k,g]
            # Recenter as protection against numerical cancellation.
            Y=Y-Y.mean();chi[k]+=Y@R@Y
            ZZ=R@Z.reshape(len(t),-1)
            ZZ=ZZ.reshape(Z.shape)
            M0=np.einsum('tfi,tfj->ijf',Z,ZZ)
            v=np.einsum('tfi,t->if',ZZ,Y)
            A[z,:,k]=np.stack([M0[0,0],M0[0,1],M0[1,1],v[0],v[1]])
    err=np.max(abs(V-chi))
    assert err<1.e-5,err
    total=A.sum(0);out=[]
    use=[('all',total)]
    for z,name in enumerate(ins):
        if (ii==z).sum()>=6:
            use.extend([('no_'+name,total-A[z]),('only_'+name,A[z])])
    for trial,T in use:
        for tau in ([2.,5.,10.] if trial=='all' else [5.]):
            ll,U,W=power(T,tau);bf=logsumexp(ll,axis=0)-np.log(samples)
            prior=logsumexp(np.log(weights)+bf)
            cand=find_peaks(bf,distance=14)[0]
            sel=sorted(set([0,N-1]+list(cand)),key=lambda v:-bf[v])[:16]
            # Embed the principal common peak in every instrument check.
            if trial=='all' and tau==5.:main=sel[0]
            if trial!='all' and main not in sel:sel+=[main]
            for rank,i in enumerate(sel):
                w=probability(ll[:,i])
                near=abs(f-f[i])*span<.65
                mass=logsumexp(np.log(weights[near])+bf[near])-prior
                out.append(dict(base,trial=trial,tau=tau,rank=rank+1,p=1./f[i],isref=int(tau==5 and i==main),
                   f=f[i],span=span,df=df,ngrid=N,error=err,marginal=prior,peak=bf[i],
                   fraction=np.exp(mass),K=w@np.hypot(U[:,i],W[:,i]),phase=np.arctan2(w@W[:,i],w@U[:,i]),
                   ess=ess(w),largest=max(w),median=np.median(ll[:,i]),log05=np.quantile(ll[:,i],.05),
                   log95=np.quantile(ll[:,i],.95)))
            if trial=='all' and tau==5.:print(trial,N,prior,1./f[main],bf[main],err,flush=True)
    write('valias_scan_'+key+'_'+which+'_'+str(j)+'_'+str(rep),out)
if __name__=='__main__':
    i=int(os.environ['SLURM_ARRAY_TASK_ID'])
    rep,j=divmod(i,4);key,mode=sys.argv[1].split('.')
    run(key,mode,j,rep,*map(int,sys.argv[2:]))

