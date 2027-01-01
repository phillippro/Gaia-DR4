"""Scores for fixed dynamical configurations and idealized power of a known signal."""
import numpy as np
from scipy.special import logsumexp,softmax,ndtr,ndtri
from scipy.linalg import solve_triangular
from shared import ROOT,TEST,MJ,RES,N,jobs,file_for,check,digest,save
from experiment import inputs,TOL,groups
from model import Model

Z=ndtri(.99)

def velocities(m,p,y4,y5):
    """Analytical elimination of five offsets for the velocity measurements on A."""
    rv=m.d["rv"]
    effect=np.zeros(len(p))
    norm=np.zeros(len(p))
    for k in range(5):
        j=rv[:,1]==k
        assert j.sum() and not rv[j,0].any()
        w=1./(rv[j,4]**2+p[:,20+k,None]**2)
        r=rv[j,3]-y4[:,j]
        if k:r+=p[:,2,None]
        delta=y5[:,j]-y4[:,j]
        mass=w.sum(axis=1)+(1./700.**2 if k==0 else 0.)
        q=w*(delta-((w*delta).sum(axis=1)/mass)[:,None])
        d2=np.sum(q*delta,axis=1)
        norm+=d2
        effect+=np.sum(q*r,axis=1)-.5*d2
    assert (norm>=-1.e-14).all()
    return effect,np.maximum(0.,norm)

def grid(m,p,b,y4,y5,law,ref=None,compiled=True):
    n=len(p)
    g=m.d["gaian"]
    a=m.d["observations"]
    assert g==165 and m.n==221 and m.nr==136
    assert np.isfinite(y4).all() and np.isfinite(y5).all()
    delta=y5-y4
    resid=a[:,-1]-y4[:,:m.n]-a[:,5]*b[:,np.where(a[:,0]==0,4,9)]
    dv,rv=velocities(m,p,y4[:,m.n:],y5[:,m.n:])
    log4=np.empty((n,16));gain=np.empty_like(log4)
    gaia=np.empty_like(log4);field=np.empty_like(log4)
    err=0.
    work=p.copy()
    for k,V in enumerate(m.d["covariance"]):
        assert not V[:g,g:].any()
        L=np.linalg.cholesky(V)
        d=solve_triangular(L,delta[:,:m.n].T,lower=True)
        r=solve_triangular(L,resid.T,lower=True)
        log4[:,k]=-.5*(r*r).sum(axis=0)-np.log(np.diag(L)).sum()
        gaia[:,k]=(d[:g]**2).sum(axis=0)
        field[:,k]=(d[g:]**2).sum(axis=0)
        gain[:,k]=(d*r).sum(axis=0)-.5*(gaia[:,k]+field[:,k])+dv
        if compiled:
            work[:,27]=k
            native=m.run(work,b,3,over=y5)-m.run(work,b,3,over=y4)
            err=max(err,np.max(abs(native-gain[:,k])))
    assert err<2.e-7,err
    np.testing.assert_allclose(field,field[:,[0]]+np.zeros((1,16)),rtol=0.,atol=1.e-8)
    base=log4-log4[np.arange(n),p[:,27].astype(int),None]
    if ref is not None:np.testing.assert_allclose(base,ref,atol=2.e-7,rtol=0.)
    labels=np.arange(16)if law=="U"else np.array([9,12,15])
    prob=softmax(log4[:,labels],axis=1)
    l5=logsumexp(log4[:,labels]+gain[:,labels],axis=1)-logsumexp(log4[:,labels],axis=1)
    np.testing.assert_allclose(l5,logsumexp(gain[:,labels],b=prob,axis=1),rtol=0.,atol=1.e-8)
    def ave(y):
        return np.sum(prob*y[:,labels],axis=1)
    d2=gaia+field+rv[:,None]
    each=ndtr(np.sqrt(d2[:,labels])-Z)
    result=dict(best_cell_power=each.max(axis=1),worst_cell_power=each.min(axis=1),log_ratio=l5,d=np.sqrt(ave(d2)),d_gaia=np.sqrt(ave(gaia)),
        d_field=np.sqrt(ave(field)),d_rv=np.sqrt(rv),
        power=ave(ndtr(np.sqrt(d2)-Z)),power_gaia=ave(ndtr(np.sqrt(gaia)-Z)),
        max_gaia_mas=np.abs(delta[:,:g]).max(axis=1),max_field_mas=np.abs(delta[:,g:m.n]).max(axis=1),
        max_host_ms=np.abs(delta[:,m.n:]).max(axis=1))
    return result,err

def precision(m,job,p,b,x,h,y4,y5,ref):
    with np.load(file_for(job,"controls"))as z:
        assert str(z["sha"])==h
        first,sel=z["first"],z["sel"]
        t4=z["t4"];t5=z["t5"];zero=z["zero"]
    tag=dict(**job,n_checked=len(sel),n_zero=len(first))
    for a,y,pred in (("base",y4[sel],t4),("five",y5[sel],t5),("zero",y4[first],zero)):
        tag[a+"_sky_mas"]=np.abs(y[:,:m.n]-pred[:,:m.n]).max()
        tag[a+"_rv_ms"]=np.abs(y[:,m.n:]-pred[:,m.n:]).max()
        assert tag[a+"_sky_mas"]<.001 and tag[a+"_rv_ms"]<.01
    r4,e=grid(m,p[sel],b[sel],t4,t5,job["law"],compiled=False)
    n,e=grid(m,p[first],b[first],y4[first],zero,job["law"],compiled=False)
    tag["zero_absln"]=abs(n["log_ratio"]).max()
    tag["tight_absln"]=abs(r4["log_ratio"]-ref["log_ratio"][sel]).max()
    tag["tight_abs_power"]=abs(r4["power"]-ref["power"][sel]).max()
    assert max(tag["zero_absln"],tag["tight_absln"])<.01
    return tag

def analyze(m,job,do_controls=True):
    p,b,x,h=inputs(job)
    with np.load(file_for(job,"trajectories"))as z:
        assert str(z["sha"])==h and float(z["tol"])==TOL
        y4=z["y4"];y5=z["y5"];diag=z["diag"];e4=z["e4"];e5=z["e5"]
    with np.load(file_for(job,"states"))as a:
        ll=a["log4"];cell=a["grid"];parent=a["parent"];pick=a["pick"];idx=a["idx"]
    baseline=m.run(p,b,3,over=y4)
    np.testing.assert_allclose(baseline,ll,rtol=0.,atol=2.e-7)
    result,err=grid(m,p,b,y4,y5,job["law"],cell)
    tags=precision(m,job,p,b,x,h,y4,y5,result)if do_controls else dict(**job)
    tags.update(base_absln=np.max(abs(baseline-ll)),compiled_absln=err,
        momentum=np.max(diag[:,2]),center=np.max(diag[:,1]),mass=np.max(diag[:,0]),
        energy4=np.max(e4[:,0]),energy5=np.max(e5[:,0]),angular5=np.max(e5[:,1]),light_years=np.max(e5[:,2]))
    rows=[]
    for site,days,rowsel in groups(x):
        for j,i in enumerate(rowsel):
            rows.append(dict(law=job["law"],band=job["band"],name=job["name"],seed=job["seed"],
                host=site,days=days,trial=j,parent=parent[i],pick=pick[i],original_row=idx[i],
                **{k:v[i]for k,v in result.items()},a_au=diag[i,5],min_radius=diag[i,6],max_radius=diag[i,7],
                max_kinetic_ratio=diag[i,8],max_eccentricity=diag[i,9],max_radius_over_separation=diag[i,10],
                events=int(diag[i,11])))
    return rows,tags

if __name__=="__main__":
    check()
    m=Model("g",1,sky="gpGrid")
    out=[];diag=[]
    for j in jobs():
        r,t=analyze(m,j)
        out.extend(r);diag.append(t)
        print("Verified likelihood",j["seed"],len(r),t["compiled_absln"],t["tight_absln"],flush=True)
    save("trials",out)
    save("precision",diag)
    print("Evaluated",len(out),"five-body changes")
