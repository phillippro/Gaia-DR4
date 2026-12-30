"""Predict earlier relative astrometry from two Gaia series.

The primary comparison fits the Gaia streams alone. An extra J1520 run
conditions also on the independent early SpeX visit. The two reductions of
the WFC3 visit are never multiplied. All posterior predictive probabilities
are conditional on model, jitter law, and choice of reduction.
"""
from likelihood import *
import search,sys
from check import design
from scipy.linalg import solve_triangular
from scipy.stats import chi2
def uv(t,p,model,b):
    if not model&(1<<b):return np.zeros((len(p),2))
    period,e,f,a,c,o,w=p[:,14+7*b:21+7*b].T
    x,y=kepler(t,period,e,f)
    d=x*np.cos(w)-y*np.sin(w)
    v=c*(x*np.sin(w)+y*np.cos(w))
    return a[:,None]*np.c_[np.cos(o)*d-np.sin(o)*v,np.sin(o)*d+np.cos(o)*v]
def kepler(t,P0,e,f):
    m=T*((t/P0+f+.5)%1.-.5);E=m.copy()
    for i in range(16):E-=(E-e*np.sin(E)-m)/(1.-e*np.cos(E))
    assert max(abs(E-e*np.sin(E)-m))<1.e-11
    return np.cos(E)-e,np.sqrt(1.-e*e)*np.sin(E)
def rel(h,t,p,b):
    key=h.key
    cat=GA[SYSTEMS[key]['a_id']]
    R=float(cat['radial_velocity'] or (-70. if key=='j1520' else 0))
    pi=float(cat['parallax'])
    g=1.-R*t/KV*(pi/1000.)/206264.806247
    d=uv(t,p,h.model,1)-uv(t,p,h.model,0)
    year=t/Y;xy=b[:,7:11].reshape(-1,2,2)
    if h.close:
        x,y=kepler(t,p[:,0]*Y,p[:,1],p[:,2])
        return g*(xy[:,:,0]*x[:,None]+xy[:,:,1]*y[:,None]+d)
    r=g*(xy[:,:,0]+xy[:,:,1]*year+d*b[:,6,None])
    r+=.5*year**2*(b[:,13:15]-b[:,11:13])
    if h.K==19:r+=year**3/6.*(b[:,17:19]-b[:,15:17])
    return r
def stats(h,p,m,weights,key,c,j,rep,r):
    t,s,a,sr,st=qrow(r,'t','sep','pa','sigma_r','sigma_t')
    u=np.deg2rad(a)
    xy=rel(h,t,p,m)
    east,north=xy.T
    sep=np.hypot(east,north);ang=(np.rad2deg(np.arctan2(east,north))-a+180.)%360.-180.+a
    dr=(east*np.sin(u)+north*np.cos(u)-s)/sr
    dt=(east*np.cos(u)-north*np.sin(u))/st
    z2=dr**2+dt**2
    # A mixture of centered Gaussian errors at the predicted coordinates.
    l=-.5*z2+np.log(weights)-np.log(T*sr*st)
    lp=logsumexp(l);wb=np.exp(l-lp)
    mean=weights@xy;delays=xy-mean
    Q=np.array([[np.sin(u),np.cos(u)],[np.cos(u),-np.sin(u)]])
    Cov=(Q*np.array([sr**2,st**2]))@Q.T+delays.T@(delays*weights[:,None])
    v=mean-s*Q[:,0]
    row=dict(key=key,case=c,j=j,rep=rep,cam=r['cam'],source=r['source'],mjd=r['mjd'],use=r['use'],
             n=len(p),sep=s,pa=a,err_r=sr,err_t=st,log_density=lp,density_ess=1./(wb@wb),largest=wb.max(),
             separation=np.linalg.norm(v),zmean=np.sqrt(v@np.linalg.solve(Cov,v)),radius2=weights@(z2<=4.),radius3=weights@(z2<=9.))
    for k,q in [('sep',sep),('pa',ang),('east',east),('north',north),('r',dr),('t',dt)]:
        for f,b in zip(('05','16','50','84','95'),search.quantile(q,weights)):row[k+f]=b
    return row
def run(which,rnum,n):
    k,_=parse(which);rows=[]
    rr=[r for r in read(D/'images.csv') if r['key']==k]
    for j in (0,1,2,3):
        h=Likelihood(which,j)
        assert not h.law
        obs=[r for r in rr if not any(abs(float(r['t'])-float(a['t']))<.8 for a in h.im)]
        assert obs
        with np.load(search.root(which,j,rnum)) as f:
            p=f['p'];m=f['meta'][:,30:30+h.K];w=f['w']
        if not h.close:
            # The wide Gaussian fit marginalized the linear coefficients.
            # Restore their covariance before extrapolating in time.
            rng=np.random.default_rng(search.seed(which,j,rnum,1900082))
            ii=rng.choice(len(w),n,p=w)
            p=p[ii];m=m[ii];w=np.ones(n)/n
            for idx in range(len(ii)):
                A,b,C=design(h,p[idx])
                Z=solve_triangular(np.linalg.cholesky(C),A,lower=True)
                U=np.linalg.cholesky(Z.T@Z).T
                m[idx]+=solve_triangular(U,rng.normal(size=h.K))
        for r in obs:rows.append(stats(h,p,m,w,k,which,j,rnum,r))
    print(which,rnum,len(rows),flush=True)
    write(P/'results'/('withheld_%s_%d.csv'%(which,rnum)),rows)
if __name__=='__main__':
    keys=sys.argv[1].split(',');i=int(sys.argv[2])
    run(keys[i%len(keys)],i//len(keys),int(sys.argv[3]))

