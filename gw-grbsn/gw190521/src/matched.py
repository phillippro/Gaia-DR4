"""Shape-only comparison with identical spectral and peak-flux priors.

The source flux ceiling is deliberately relaxed for the point lens, so
the fit can use any positive peak amplitude, as for the flare. The table
records how often the implied compact flux would exceed the usual ceiling.
"""
from prediction import *
from shapes_local import alpha,lu
from feasible import prob_leq
import time
def tensor(ev,H):
    # One quadratic form for each pair of passbands. H is normalized
    # in time only. Apply colors after this projection.
    nb=len(BANDS)
    K=np.zeros((len(H),nb))
    Z=np.zeros_like(K)
    Q=np.zeros((len(H),nb,nb))
    ids=[np.flatnonzero(ev.bi[:-1]==k) for k in range(nb)]
    for a,i in enumerate(ids):
        x=H[:,i]
        K[:,a]=x@ev.innov[i]
        Z[:,a]=x@ev.z[i]
        for b,j in enumerate(ids[:a+1]):
            Q[:,a,b]=Q[:,b,a]=np.einsum('ij,ij->i',x@ev.prec[np.ix_(i,j)],H[:,j])
    K[:,-1]+=H[:,-1]*ev.innov[-1]
    return Q.reshape(len(H),-1),Z,K

def bank(nd,name,blocks=4,power=11):
    # Remove the spectral coordinate from the pilot Gaussian mixture.
    # Color is integrated below using the actual common prior.
    w,mu,cov=get_proposal(name)
    proposal=(w,mu[:,:-1],cov[:,:-1,:-1])
    out=[]
    for block in range(blocks):
        v,corr=proposal_draw(proposal,power,248912+17449*block)
        for i in range(0,len(v),512):
            x=ndtr(v[i:i+512])
            u=np.column_stack((x,np.full(len(x),.5)))
            h,d=shape(nd,name,u)
            sed=spectrum(d['colour'],'pl' if name=='pspl' else 'bb')
            peak=d.get('mx',np.ones(len(x)))
            H=h/(sed[:,nd.bi]*peak[:,None])
            Q,Z,K=tensor(nd.ev,H)
            out.append((Q,Z,K,peak,corr[i:i+len(x)],np.full(len(x),block)))
    return tuple(map(np.concatenate,zip(*out)))

def spectral_quadrature(key,n):
    if key=='flat_observed':return np.ones((1,4)),np.ones(1)
    if key=='sdss':return spectrum([0.],'none_full'),np.ones(1)
    u,w=quadrature(n)
    if key=='pl':col=alpha(u[:,None])
    elif key=='bb':col=lu(u,6000.,80000.)
    else:raise ValueError(key)
    return spectrum(col,key),w

def evaluate(ev,name,curves,kind,n):
    Q,Z,K,peak,corr,blocks=curves
    cols,w=spectral_quadrature(kind,n)
    n=len(w)
    b=(cols[:,:,None]*cols[:,None,:]).reshape(n,-1)
    tr=[];jt=[];bad=[]
    base=-ev.Y**2/2-np.log(np.sqrt(2*np.pi)*ev.sd*U)
    for i in range(0,len(corr),512):
        s=slice(i,i+512)
        q=Q[s]@b.T
        z=Z[s]@cols.T
        k=K[s]@cols.T
        train,m,sig=integrate(q,z,np.inf,.5)
        joint=integrate(q+k*k,z+k*ev.Y,np.inf,.5)[0]
        wt=np.log(w)[None,:]
        tr.append(corr[s]+logsumexp(train+wt,axis=1))
        jt.append(corr[s]+logsumexp(joint+wt,axis=1))
        if name=='pspl':
            # For the truncated-at-zero normal, use a stable log survival ratio.
            logtail=log_ndtr((m-1.10*peak[s,None])/sig)-log_ndtr(m/sig)
            bad.append(corr[s]+logsumexp(train+wt+logtail,axis=1))
    t=np.concatenate(tr); j=np.concatenate(jt)
    lpt=base+block_averages(j,blocks)-block_averages(t,blocks)
    rec=dict(model=name,sed=kind,ncolour=n,ncurve=len(t),ess_train=ess(softmax(t)),
             ess_joint=ess(softmax(j)),logp=base+logsumexp(j)-logsumexp(t),
             min_logp=min(lpt),max_logp=max(lpt),
             above_reference=np.exp(logsumexp(np.concatenate(bad))-logsumexp(t)) if bad else '')
    return rec
def run():
    ev=Event();nd=Nodes(ev)
    out=[];start=time.perf_counter()
    for name in ['unrelated','pspl','decay']:
        curves=bank(nd,name)
        for key in ['pl','bb','sdss','flat_observed']:
            for n in ([48,96] if key in ('pl','bb') else [1]):
                rec=evaluate(ev,name,curves,key,n)
                ref=next((r for r in out if r['sed']==key and r['ncolour']==n),rec)
                rec['delta']=ref['logp']-rec['logp']
                out.append(rec)
                print(name,key,n,'logp %.4f diff %.4f block span %.4f ESS %.1f time %.1f'%
                        (rec['logp'],rec['delta'],rec['max_logp']-rec['min_logp'],rec['ess_joint'],time.perf_counter()-start),flush=True)
                write('matched.csv',out)
if __name__=='__main__':run()
