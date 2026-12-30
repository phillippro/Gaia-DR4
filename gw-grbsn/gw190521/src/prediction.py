"""Condition on the complete training set, integrate compact fraction/flux and predict visit 35."""
from phot import *
from scipy.special import softmax,stdtr
from scipy.optimize import brentq
from shapes_local import FIXED,shape,proposal_draw,get_proposal

def sufficient(nd,h):
    # The model is f h where f is positive. Split h into ZTF + eta * Gaia.
    # This gives exact quadratic statistics for every value of eta.
    m=nd.ev.m
    assert not nd.level and h.shape[1]==len(nd.ev.t)
    x=np.ascontiguousarray(h[:,:m]); y=h[:,m:-1]
    Q=nd.Q; z=nd.az; k=nd.k
    dot=lambda a,b:np.einsum('ij,ij->i',a,b)
    return dict(q0=dot(x@Q[:m,:m],x),q1=2*dot(x@Q[:m,m:],y),q2=dot(y@Q[m:,m:],y),
              z0=x@z[:m],z1=y@z[m:],k0=x@k[:m],k1=h[:,m:]@k[m:])

def parameters(d,eta=1.):
    return (d['q0']+eta*(d['q1']+eta*d['q2']),d['z0']+eta*d['z1'],d['k0']+eta*d['k1'])

def smooth(ev,name,power=11,blocks=4,seed=731109):
    nd=Nodes(ev)
    pieces=[]
    if name in FIXED:
        # Deterministic integration over the truncated colour prior.
        v,w=np.polynomial.legendre.leggauss(128)
        inputs=[((v[:,None]+1)*.5,np.log(w*len(w)/2))]
    else:
        p=get_proposal(name,ev.case)
        inputs=[]
        for i in range(blocks):
            x,c=proposal_draw(p,power,seed+i*72467)
            inputs.append((ndtr(x),c))
    for i,(u,corr) in enumerate(inputs):
        for j in range(0,len(u),512):
            x=u[j:j+512]
            h,add=shape(nd,name,x)
            s=sufficient(nd,h)
            pieces.append(dict(**s,**add,offset=corr[j:j+len(x)],block=np.full(len(x),i)))
    return {k:np.concatenate([v[k] for v in pieces]) for k in pieces[0]}

def quant(y,w,p):
    j=np.argsort(y);x=w[j]
    return np.interp(p,(np.cumsum(x)-.5*x)/np.sum(x),y[j])
def ess(w):
    return w.sum()**2/(w@w)
def block_averages(logw,b):
    return np.array([logsumexp(logw[b==i])-np.log(np.sum(b==i)) for i in np.unique(b)])
def gaussian(s):
    return np.exp(-.5*s*s)/np.sqrt(2*np.pi)
@lru_cache(None)
def quadrature(n):
    x,w=np.polynomial.legendre.leggauss(n)
    return (x+1)/2,w/2
def selection(d,k):
    return {a:b[k] for a,b in d.items()}

def posterior(ev,d,eta=1.,mode='default',lo=0.):
    q,z,k=parameters(d,eta)
    cap=d['cap']
    prior=np.inf if np.isfinite(cap[0]) else .5
    if mode=='peak':prior=.5/d['mx']
    if mode=='src_half':prior=.5
    ll,mu,s=integrate(q,z,cap,prior,lo)
    jl,_,_=integrate(q+k*k,z+k*ev.Y,cap,prior,lo)
    # Joint and training integrals are relative to the same zero-signal GP;
    # add the log density of that GP in inverse microjanskys for an absolute score.
    logpred=jl-ll-.5*ev.Y**2-np.log(np.sqrt(2*np.pi)*ev.sd*U)
    return ll,logpred,mu,s,k

def components(ev,m,s,k,cap,weight,lo,n=24):
    done=((m-lo)>7.*s)&((cap-m)>7.*s)
    mz=ev.zero*U
    sd=ev.sd*U
    center=(m[done]*k[done])*sd+mz
    sigma=np.hypot(1.,k[done]*s[done])*sd
    w=weight[done]
    ix=(~done)&(weight>1e-18)
    if ix.any():
        z,wz=quadrature(n)
        a=draws(m[ix,None],s[ix,None],cap[ix,None],z[None,:],lo)
        center=np.r_[center,(a*k[ix,None]*sd+mz).ravel()]
        sigma=np.r_[sigma,np.full(a.size,sd)]
        w=np.r_[w,(weight[ix,None]*wz).ravel()]
    return center,sigma,w/w.sum()

def score(ev,name,d,case='nominal',span=0.,mode='default',lo=0.,mask=None,detail=False,order=16):
    if mask is not None:d=selection(d,mask)
    b=d['block']
    times=[]
    if span>0.:
        x,w=quadrature(order)
        times=list(zip(1+span*(2*x-1),w))
    else:times=[(1.,1.)]
    # Integrate eta separately for each trajectory before computing ESS and block variation.
    train=[];joint=[]; pars=[]
    for eta,wt in times:
        ll,lp,m,s,k=posterior(ev,d,eta,mode,lo)
        imp=ll+d['offset']+np.log(wt)
        train.append(imp);joint.append(imp+lp)
        pars.append((m,s,k))
    tr=logsumexp(train,axis=0); jo=logsumexp(joint,axis=0)
    L=logsumexp(tr)
    lp=logsumexp(jo)-L
    a=softmax(tr);v=softmax(jo)
    lt=block_averages(tr,b)
    lj=block_averages(jo,b)
    bl=lj-lt
    mass=[];txt=[]
    for iw,(m,s,k) in zip(train,pars):
        wt=np.exp(iw-L)
        ix=wt>1e-15
        if not ix.any():continue
        c,z,p=components(ev,m[ix],s[ix],k[ix],d['cap'][ix],wt[ix],lo)
        mass.append((c,z,p*wt[ix].sum()))
        if detail:
            # Stress tests substitute only the last conditional innovation.
            ns,ws=quadrature(32)
            f=draws(m[ix,None],s[ix,None],d['cap'][ix,None],ns,lo)
            r=ev.Y-k[ix,None]*f
            w=wt[ix,None]*ws[None,:]
            norm=1./(ev.sd*U)
            t4=.375*(1+r*r/4.)**(-2.5)
            txt.append(np.array([(w*t4).sum()*norm,(w*stdtr(4.,r)).sum(),
                         (w*gaussian(r/3.)).sum()*norm/3.,(w*ndtr(r/3.)).sum()]))
    c,z,w=map(np.concatenate,zip(*mass))
    w/=w.sum()
    obs=ev.obs*U
    tail=w@ndtr((obs-c)/z)
    mean=w@c
    sd=np.sqrt(w@((c-mean)**2+z*z))
    def quantile(p):
        def cdf(x):return w@ndtr((x-c)/z)-p
        return brentq(cdf,mean-25*sd,mean+25*sd,xtol=.0001)
    rec=dict(dataset=ev.case,name=name,case=case,obs=obs,pred_mean=mean,pred_sd=sd,
          q16=quantile(.16),median=quantile(.5),q84=quantile(.84),tail=tail,logp=lp,
          ess_train=ess(a),ess_joint=ess(v),max_train=a.max(),max_joint=v.max(),
          min_replica=bl.min(),max_replica=bl.max(),n=len(a),blocks=len(bl),
          log_mean_weight=L-np.log(len(a)))
    if detail:
        t4,pt4,g3,pg3=np.sum(txt,axis=0)
        rec.update(t4_logp=np.log(t4),t4_tail=pt4,mixture_logp=np.log(.95*np.exp(lp)+.05*g3),
                   mixture_tail=.95*tail+.05*pg3)
        for k in ['tE','u0','peak','t0','delay','rho','s','q','colour','green','frac','duration']:
            if k in d:
                lo1,med,hi=quant(d[k],a,[.16,.5,.84])
                rec.update({k+'_16':lo1,k+'_50':med,k+'_84':hi})
                rec[k+'_post']=quant(d[k],v,.5)
        rec['logp_quad']=np.log(w@(gaussian((obs-c)/z)/z))
    return rec,(c,z,w),a,v

def density(name,case,comp):
    c,z,w=comp
    for t in np.linspace(77.,115.,381):
        yield dict(name=name,case=case,G=t,pdf=w@(gaussian((t-c)/z)/z),cdf=w@ndtr((t-c)/z))
