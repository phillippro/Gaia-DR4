"""Independent shape time series and cadence-calibrated sinusoid checks.
Project out a *free shift on every night*, including full calibration errors.
The profile measured under the linearized likelihood has a saturated Doppler
vector. Recondition to remove independent shape priors on both moment vectors.
"""
from pathlib import Path
import sys,csv
import numpy as np
from scipy.linalg import cho_solve,cho_factor
from scipy.optimize import minimize_scalar
from scipy.stats import chi2
from scipy.special import logsumexp
D=Path(__file__).resolve().parent
H=D/'profiles'
def inv(A):
    return cho_solve(cho_factor(A),np.eye(len(A)))
def save(fname,r):
    with open(H/(fname+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for d in r for k in d)))
        w.writeheader();w.writerows(r)
def inputs(name,term):
    z=np.load(H/('fit_'+name+'.npz'));T=z['T'];Q=z['Q'];t=z['time']
    n=Q.shape[0]
    M=z['M'].copy();s=z['b'].copy()
    assert len(s)%n==0
    if len(M)>n:
        M[n:,n:]-=np.eye(len(M)-n)/float(z['sd'])**2
    V=inv(M)
    y=V@s
    assert np.max(abs(M@y-s))<1.e-7
    sl=slice(term*n,(term+1)*n);other=np.setdiff1d(np.arange(len(s)),np.arange(len(s))[sl])
    # An additive translation of any spectrum moves no profile coefficient.
    resp=V@z['real'][:,:n]
    assert abs(resp-np.eye(len(M))[:,:n]).max()<1.e-7
    if term:
        W=M[sl,other]@inv(M[other,:][:,other])
        cross=M[sl,sl]-W@M[other,sl]
        assert abs(inv(cross)-V[sl,sl]).max()<1.e-8
        assert abs(cross@y[sl]-s[sl]+W@s[other]).max()<1.e-7
        # The saturated shape likelihood is statistically independent
        # of the rigid-only translation estimate under the Gaussian null.
        assert abs((V[sl]@M[:,:n])).max()<1.e-7
    d=list(csv.DictReader(open(D/'epochs.csv')))
    seasons=np.array([int(d[i]['season']) for i in T]);berv=np.array([float(d[i]['BERV']) for i in T])
    return t-np.mean(t),Q,y[sl],V[sl,sl],T,seasons,berv
def kernel(t,kind,h):
    if kind=='independent':return np.eye(len(t))
    tau=abs(t[:,None]-t)
    if kind=='year':return np.exp(-.5*(365.25/np.pi/h*np.sin(tau*np.pi/365.25))**2)
    if kind=='BERV':return np.exp(-.5*(tau/h)**2)
    a=np.sqrt(3)*tau/h
    return (1+a)*np.exp(-a)
def smooth(t,v,Q,y,C,kind):
    vals=[]
    if kind=='independent':test=[1.]
    else:test=np.geomspace(*dict(BERV=(.5,20.),year=(3.,180.),red=(3.,365.))[kind],42)
    for h in test:
        U=Q@kernel(v if kind=='BERV' else t,kind,h)@Q.T
        def cost(a):
            W=C+a*a*U
            return .5*(np.linalg.slogdet(W)[1]+y@np.linalg.solve(W,y))
        fit=minimize_scalar(cost,bounds=(.0,4.),method='bounded')
        vals.append((fit.fun,h,fit.x,C+fit.x**2*U))
    return min(vals,key=lambda s:s[0])
def centered(z):
    return z/np.linalg.norm(z,axis=0,keepdims=True)
def projectors(freq,t,B):
    phase=2.*np.pi*freq[:,None]*t
    q=np.stack([np.sin(phase),np.cos(phase)],axis=1)@B.T
    a=np.linalg.qr(q.transpose(0,2,1),mode='reduced')[0]
    return np.ascontiguousarray(a.transpose(0,2,1))
def scan(t,Q,y,V,T,season,berv,seed,fast=False,m=8192):
    rng=np.random.default_rng(seed)
    grids=[('fast',.15,.65,4.5)] if fast else [('slow',10.,800.,12.)]
    if not fast:grids.append(('day',.65,10.,5.))
    n=len(y)
    est={k:smooth(t,berv,Q,y,V,k) for k in ('independent','red','year','BERV')}
    # Use the same search statistic for every mock. Fit the independent
    # scatter and smooth alternatives once, then simulate from each at
    # those fixed estimates. This is a sensitivity diagnostic only.
    B=np.linalg.inv(np.linalg.cholesky(est['independent'][-1]))
    yi=B@y;Q0=B@Q
    std={k:dict(kind=k,amplitude=a,scale=h,ln_gain=est['independent'][0]-neg)
         for k,(neg,h,a,_) in est.items()}
    Z={'data':yi[:,None]}
    for k,(_,_,_,G) in est.items():
        if fast and k not in ['independent','red']:continue
        Z[k]=B@np.linalg.cholesky(G)@rng.normal(size=(n,m))
    # Shuffle only within seasons to preserve their actual levels.
    temp=np.tile(Q.T@y,(m,1))
    for s in np.unique(season):
        idx=np.where(season==s)[0]
        temp[:,idx]=np.take_along_axis(temp[:,idx],np.argsort(rng.random((m,len(idx))),axis=1),axis=1)
    Z['shuffle']=Q0@temp.T
    val=np.ascontiguousarray(centered(np.column_stack(list(Z.values()))))
    whole=float(y@np.linalg.solve(V,y))
    summary=[];detail=[]
    for mode,pmin,pmax,over in grids:
        f=np.linspace(1./pmax,1./pmin,1+int(np.ceil((1./pmin-1./pmax)*np.ptp(t)*over)))
        if mode=='slow':f=np.unique(np.r_[f,1./np.array([169.5,171.11,115.,365.25,182.625])])
        per=1./f;L=projectors(f,t,Q0)
        powers=np.zeros(len(f));peak=np.zeros(val.shape[1])
        for st in range(0,len(f),112):
            sl=slice(st,st+112)
            b=L[sl].reshape(-1,n)@val
            prob=b[::2]**2+b[1::2]**2
            powers[sl]=prob[:,0];peak=np.maximum(peak,np.max(prob,axis=0))
        k=np.argmax(powers)
        assert abs(peak[0]-powers[k])<1.e-8
        # Direct regression with a free constant already removed.
        X=Q0@np.column_stack((np.sin(t*2*np.pi*f[k]),np.cos(t*2*np.pi*f[k])))
        a=np.linalg.lstsq(X,yi,rcond=None)[0]
        assert abs(1.-np.linalg.norm(yi-X@a)**2/(yi@yi)-powers[k])<1.e-8
        row=dict(search=mode,n_grid=len(f),pmin=pmin,pmax=pmax,n=len(t),sims=m,seed=seed,
            chi2=whole,dof=n,p_const=chi2.sf(whole,n),rms=np.std(Q.T@y),med_sd=np.median(np.sqrt(np.diag(Q.T@V@Q))),
            period=per[k],power=powers[k],amplitude=np.linalg.norm(a))
        for j,key in enumerate(list(Z)[1:]):
            peaks=peak[1+j*m:1+(j+1)*m];nr=np.sum(peaks>=peak[0]-1.e-13)
            row['p_'+key]=(nr+1)/(len(peaks)+1.)
            row['p99_'+key]=np.quantile(peaks,.99)
        if mode=='slow':
            for key,b,c in [('171',171.11,171.11),('alias',104.,123.),('main',150.,200.),('annual',365.25,365.25)]:
                a=np.where((per>=b-1.e-7)&(per<=c+1.e-7))[0];i=a[np.argmax(powers[a])]
                row[key+'_P']=per[i];row[key+'_power']=powers[i]
            for j in range(len(f)):
                detail.append(dict(P=per[j],power=powers[j]))
        summary.append(row)
    return summary,detail,list(std.values())
def main(k,n):
    opt=[('standard',0),('d50_s075',1),('d50_s075',2),('d35_s075',1),('d35_s075',2)]
    name,term=opt[k%len(opt)]
    x=inputs(name,term)
    summary,detail,curves=scan(*x,seed=2362568+k,fast=k>=len(opt),m=n)
    t,Q,y,V,T=x[:5]
    for d in summary+curves:d.update(name=name,term=['velocity','even','odd'][term])
    save('period_'+str(k),summary)
    if detail:
        save('spectrum_'+str(k),detail)
        save('covtest_'+str(k),curves)
        save('unshrunk_'+str(k),[dict(ix=j,y=u,sd=b) for j,u,b in zip(T,Q.T@y,np.sqrt(np.diag(Q.T@V@Q)))])
    print(name,term,len(summary),[(s['search'],s['period'],s['power'],s['p_independent']) for s in summary],flush=True)
if __name__=='__main__':main(int(sys.argv[1]),int(sys.argv[2]))
