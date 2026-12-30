"""Independent optional ground/JWST constraints. None of these are in the core survey."""
from draws import *
from omissions import add
from sample import run
def table(name):
    with open(D/'inputs'/name) as f:return list(csv.DictReader(f))
def jwdata(floor):
    d=config('182488')
    for r in table('gl758_jwst.csv'):
        add(d,float(r['mjd']),[float(r['east']),float(r['north'])],np.eye(2)*float(r[floor])**2,name=r['camera'])
    return d
def jobs():
    return [('working',i) for i in range(5)]+[(a,j) for a in ('tight','loose') for j in (0,2)]
def fit(i,rep=0):
    case,j=jobs()[i]
    run('182488',j,334901+i+rep*100,540 if rep==0 else 680,'rwalk' if rep==0 else 'rslice',
        1. if rep==0 else .92,'base',None,'jw'+case,.07,65,data=jwdata(case))
def gaia_anchor(m,X,h,exact=None):
    """Conditional systemic velocity for the Gaia RVS subset with an OU covariance."""
    d=m.d;id0=list(d['ins']).index('Gaia');ok=d['ii']==id0
    t=d['tr'][ok];y=d['yr'][ok];e=d['er'][ok]
    sig=X[:,m.nw+7*len(h):];f=sig[:,3];j=sig[:,6+id0]
    a=predict(m,X,h,t)[1][:,:,2] if exact is None else exact[:,ok]
    T=j*j*f;N=j*j-T
    V=T.copy()
    m1=np.zeros(len(X));m2=m1.copy();D=m1.copy();B=m1.copy()
    for k in range(len(t)):
        r=np.exp(-(t[k]-t[k-1])/10.) if k else 0.
        m1*=r;m2*=r;V=T+r*r*(V-T)
        H=N+e[k]**2+V
        u=1.-m1;v=y[k]-a[:,k]-m2
        m1+=V/H*u;m2+=V/H*v;V-=V*V/H
        D+=u*u/H;B+=u*v/H
    return B/D,1./D
def rv_sensitivity(k,model):
    X,M,w,z,*_=load(k,model,minruns=2)
    m=Model(k);h=HOSTS[model]
    src=table('984_timings.csv' if k=='984' else '4747_rvB.csv')
    ts=np.array([float(r['mjd']) for r in src]);vel=np.array([float(r['corrected_mps']) for r in src])
    err=np.array([float(r['error_mps']) for r in src])
    center=[];var=[];V=[]
    for lo in range(0,len(X),1024):
        x=X[lo:lo+1024];b,c=gaia_anchor(m,x,h)
        center.extend(b);var.extend(c)
        V.append(predict(m,x,h,ts)[2][:,:,2]+b[:,None])
    var=np.array(var)
    R=np.vstack(V);y=R-vel
    out=[]
    for sig in (0.,100.,300.,1000.,3000.):
        variance=var[:,None]+sig**2+err[None,:]**2
        # Equal-weight alternatives for the single HD 984 exposure pair. This is
        # one mixture likelihood, never 28 independent velocities.
        lp=logsumexp(-.5*(y*y/variance+np.log(2*np.pi*variance)),axis=1)-np.log(len(ts))
        a=logsumexp(np.log(w)+lp);ww=probability(np.log(w)+lp)
        q=quant(R.mean(1),w)
        out.append(dict(hd=k,model=model,sigma_zero=sig,n_alternates=len(ts),t_avg=np.mean(ts),v_obs=np.mean(vel),v_refmin=np.min(vel),v_refmax=np.max(vel),
            err=err.mean(),gaia_zero=quant(np.asarray(center),w,.5),zero_error=quant(np.sqrt(var),w,.5),v_pre16=q[1],v_pre50=q[2],v_pre84=q[3],v_post50=quant(R.mean(1),ww,.5),
            pre=z,log_predictive=a,post=z+a,ess=ess(ww),max_share=ww.max()))
    return out
def jwsummary():
    data=table('gl758_jwst.csv');ts=[float(x['mjd']) for x in data]
    rows=[];predictive=[];k='182488';m=Model(k)
    for j,h in enumerate(HOSTS):
        X,M,w,z,*_=load(k,j,minruns=2)
        Z=predict(m,X,h,ts)[0][:,:,:2]
        for d,r in enumerate(data):
            a=dict(camera=r['camera'],model=j,mjd=ts[d])
            for l,c in enumerate(['east','north']):
                q=quant(Z[:,d,l],w)
                a.update({c+'_observed':float(r[c]),c+'_p16':q[1],c+'_p50':q[2],c+'_p84':q[3]})
            predictive.append(a)
        for floor in ('tight','working','loose'):
            lw=np.zeros(len(X))
            for t,r in enumerate(data):
                q=np.array([float(r['east']),float(r['north'])])
                v=float(r[floor])**2+X[:,m.nw+7*len(h)+1]**2+.45**2
                lw+=-.5*(np.sum((Z[:,t]-q)**2,axis=1)/v+2*np.log(2*np.pi*v))
            change=logsumexp(lw+np.log(w));w2=probability(lw+np.log(w))
            out=dict(hd=k,model=j,case=floor,ess=ess(w2),maxshare=w2.max(),pre=z,reweighted=z+change,mb50=quant(M[:,5],w2,.5))
            folder=['jw'+floor]
            if list(list_results(k,j,folder)):
                _,b,v,L,G,V=load(k,j,folder)
                out.update(logz=L,nested_err=np.linalg.norm(V)/len(V),spread=np.ptp(G),fit_mb50=quant(b[:,5],v,.5))
            rows.append(out)
    write('jwst_test',rows);write('jwst_predict',predictive)
def all_rv():
    rows=[]
    for k in ['4747','984']:
        for j,h in enumerate(HOSTS):rows+=rv_sensitivity(k,j)
    write('direct_B',rows)
if __name__=='__main__':
    import sys
    if sys.argv[1]=='summary':jwsummary();all_rv()
    else:fit(*[int(x) for x in sys.argv[1:]])

