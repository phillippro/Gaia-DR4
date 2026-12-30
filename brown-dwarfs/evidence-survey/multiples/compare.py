"""Combine repeated draws and test the primary's proposed short period.
No external Gaia orbital summary supplies a second measurement.
"""
from infer import *
from verify import epoch
from scipy.optimize import minimize_scalar
def summary(n,j,tag):
    m=Fit(n,tag,j);samples=[];lw=[];reps=[]
    for f in sorted(OUT.glob('orbit_%s_%s_%d_*.npz'%(n,tag,j))):
        with np.load(f) as a:
            x=a['x'];w=a['w'];ell=a['ll'];z=a['y']
            assert abs(sum(w)-1.)<1e-8
            for k in np.argsort(w)[-3:]:
                y,d=m.result(x[k]);assert abs(y-ell[k])<1.e-6 and max(abs(d[:35]-z[k]))<1.e-6
            samples.append(parameters(m,x,z))
            lw.append(np.log(w)+float(a['logz']));reps.append(len(x))
    if not samples:return []
    a=np.concatenate(lw);w=np.exp(a-logsumexp(a))
    vals={k:np.concatenate([r[k] for r in samples]) for k in samples[0]}
    out=[]
    for k,q in vals.items():
        if not np.any(q):continue
        r=dict(pair=n,tag=tag,model=j,name=BASE[j],runs=len(samples),param=k,ess=1./(w@w),logz=logsumexp(a)-np.log(len(samples)),
               mean=w@q,sd=np.sqrt(w@((q-w@q)**2)))
        r.update({'q'+l:v for l,v in zip(('05','16','50','84','95'),quant(q,w))})
        out.append(r)
    return out
def check_star(n):
    # Fit absolute A independently. The likelihood here is profiled in
    # the linear coefficients, so only differences at equal dimension or
    # straightforward goodness-of-fit diagnostics should be interpreted.
    m=Fit(n,'gaia',0);d=m.dat[0]
    t,u,v,X,y=d['t'],d['u'],d['v'],d['X'],d['y']
    X=np.column_stack([X,d['pf']])
    a=next(r for r in read(R/n/'orbit.csv') if r['solution_type']=='Orbital')
    p=[float(a[q]) for q in ('period','t_periastron','eccentricity')]
    def track(p):
        P,T,e=p
        x1,x2=epoch(t,P,e,-TAU*T/P)[0]
        return np.column_stack([u*x1,u*x2,v*x1,v*x2])
    K=track(p)
    cases=[('none',X),('long',np.column_stack([X,K]))]
    if n=='j1559':
        s=track([13.976,2457532.966-JD,.35])
        cases.extend([('short',np.column_stack([X,s])),('both',np.column_stack([X,K,s]))])
    L=cholesky(d['V'],lower=True);Li=solve_triangular(L,np.eye(len(y)),lower=True)
    lam,Q=eigh(Li@d['J']@Li.T);wh=Q.T@Li
    y=wh@y
    out=[]
    for case,H in cases:
        Z=wh@H
        def calc(logj,allstats=False):
            scale=1.+lam*np.exp(2*logj)
            z=1./np.sqrt(scale)
            x=np.linalg.lstsq(Z*z[:,None],y*z,rcond=None)[0]
            chi=np.sum(((y-Z@x)*z)**2)
            nll=.5*(chi+np.log(scale).sum()+2*np.log(np.diag(L)).sum()+len(y)*np.log(TAU))
            if not allstats:return nll
            r=dict(pair=n,orbit=case,n=len(y),k=len(x),jit=np.exp(logj),pi=x[5],chi=chi,ln=-nll)
            for name,k in [('long',0),('short',4 if case=='both' else 0)]:
                if case in (name,'both'):
                    r['alpha_'+name]=np.linalg.svd(x[6+k:10+k].reshape(2,2),compute_uv=False)[0]
            return r
        ans=minimize_scalar(calc,bounds=(-8.,5.),method='bounded')
        assert ans.success
        out.append(calc(ans.x,True))
    save(R/('primary_'+n+'.csv'),out);print(out,flush=True)
if __name__=='__main__':
    i=int(sys.argv[1])
    if i<2:check_star(NAMES[i])
    else:
        n=NAMES[(i-2)//6];j=(i-2)%6
        obs=[]
        for tag in ('full','gaia','red','scan','freepi','strict','wide','lin','sky','visible','halfday','catalog','xcorr','node'):
            obs.extend(summary(n,j,tag))
        if obs:save(R/('params_%s_%d.csv'%(n,j)),obs)
        print(n,j,len(obs))
