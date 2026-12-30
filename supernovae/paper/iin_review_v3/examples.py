"""Constructive mixed geometries for SN 2015da, offered as existence tests only.

The source power is illustrative, and positions and intercepted luminosity are
free within broad sectors. No extra fitted continuum or fitted temperature per date.
Marginal residuals are feasibility tolerances. They are not a likelihood.
"""
from delays import *
from scipy.integrate import cumulative_trapezoid
from scipy.sparse import csr_matrix,hstack,vstack
from types import SimpleNamespace

def driver(u,peakday=30.):
    # Approximate early bolometric envelope, continuously joined to two declines.
    u=np.asarray(u)
    A=9.59e49*(150.*DAY)**(-.92)
    l0=np.interp(u,[0.,peakday,150.],[0.,PEAK,A])
    return np.where(u<150.,l0,A*(np.maximum(150.,u)/150.)**(-.92)*np.maximum(1.,u/290.)**(-3.06))

@lru_cache(None)
def spectrum(mat,size):
    # Tabulate temperatures, integrated power, incident Q and band signal for R0.
    T=np.geomspace(50.,2400.,501)
    if mat=='grey':
        heat=np.ones(len(T));incident=1.
    else:
        w=np.geomspace(.001,1000.,2401)
        x=h*c*1e6/k/np.r_[T,10000.][:,None]/w
        q=np.exp(cross(mat,size)(np.log(w)))
        m=15/np.pi**4*simpson(x**4/np.expm1(np.minimum(680.,x))*q,x=np.log(w))
        heat=m[:-1];incident=m[-1]
    rad=4.*np.pi*R0*R0*SIG*T**4*heat
    assert np.all(np.diff(rad)>0.)
    b=[]
    for key in ['W1','W2']:
        w,f=filter_response(DA,key)
        eps=1. if mat=='grey' else np.exp(cross(mat,size)(np.log(w)))
        b.append((bb(w,T)@(f*eps))/rad)
    return T,rad,incident,np.array(b)

def library(times,nr=48,angles=24,dt=.5,peakday=30.):
    t=np.arange(0.,np.ceil(max(times))+dt,dt)
    L=driver(t,peakday)
    rr=np.geomspace(15.,2900.,nr)
    pars=[];curves=[]
    for mat in ('grey','Gra','Sil'):
        for a in ([1.] if mat=='grey' else [.01,.1,1.]):
            T,rad,inc,bands=spectrum(mat,a)
            cap=1500. if mat=='Sil' else 1800.
            for r in rr:
                r16=r*c*100*DAY/R0
                signal=L*inc/(4.*r16**2)
                td=np.interp(signal,rad,T,left=0.)
                if td.max()>cap:continue
                # The cell has uniform weight per unit cos(theta).
                lag_edges=np.linspace(0.,2.*r,angles+1)
                sample=np.maximum(times[None,:]-lag_edges[:,None],0.)
                z=[]
                for spec in bands:
                    f=np.interp(td,T,spec,left=0.)*L
                    # Integrate the piecewise-linear light curve exactly in time.
                    integ=cumulative_trapezoid(f,t,initial=0.)
                    j=np.minimum((sample/dt).astype(int),len(t)-2)
                    delta=sample-t[j]
                    sums=integ[j]+delta*(f[j]+.5*(f[j+1]-f[j])*delta/dt)
                    z.append(-np.diff(sums,axis=0)*angles/(2.*r))
                block=np.maximum(np.concatenate(z,axis=1),0.)
                if block.max()<1.e-5:continue
                pars.append(dict(material=mat,size_um=a,r_ld=r,peak_T=td.max()))
                curves.append(block)
    return pd.DataFrame(pars),np.stack(curves)

def compact(t,y,share,cap=1800.):
    # Prescribed turn-on in the unobserved part of the rise. Thereafter the
    # thermal luminosity is a fixed fraction of the driver and the area grows as t^2.
    t0=t[2]
    assert abs(t0-518.)<1.
    active=t>=t0
    temp=cap*(driver(t[active])/driver(t0)*(t0/t[active])**2)**.25
    area=(radius(t[active],2300.)/R0)**2
    full=unit(DA,temp)*area
    fill=y[0,2]*share/full[0,0]
    beta=4*np.pi*SIG*cap**4*radius(t0,2300.)**2*fill/driver(t0)
    assert 0<=fill<=1 and beta+.3<1.
    cc=np.zeros_like(y);cc[:,active]=full*fill
    np.testing.assert_allclose(4*np.pi*SIG*temp**4*area*R0**2*fill,driver(t[active])*beta)
    return cc,fill,beta

def minimize_nonnegative(cost,A,b):
    """min cost @ x, A @ x <= b, x >= 0. Solve the much smaller dual.

    Extract a primal witness from the shadow prices. Check both feasible sets
    and the primal/dual gap on the entire grid for each model.
    """
    for method,presolve in [('highs-ds',True),('highs-ds',False),('highs-ipm',True)]:
        ans=linprog(b,A_ub=-A.T,b_ub=cost,method=method,
                    options={'presolve':presolve,'primal_feasibility_tolerance':1.e-8,
                             'dual_feasibility_tolerance':1.e-8})
        if not ans.success:continue
        x=np.maximum(-ans.ineqlin.marginals,0.)
        if (np.max(A@x-b)<1.e-6 and np.min(cost+A.T@ans.x)>-1.e-6
             and abs(cost@x+ans.fun)<1.e-6):
            return SimpleNamespace(x=x,fun=cost@x)
    raise ArithmeticError(str((ans.message,ans.fun)))

def mix(meta,lib,t,y,sigma,share,nmu,choice):
    u=lib.shape[1]
    assert u%nmu==0
    which=meta.index.values if choice=='all' else meta.index[meta.material=='grey'].values
    L=lib[which].reshape(len(which),nmu,u//nmu,-1).mean(2).reshape(-1,y.size).T
    idx=np.repeat(which,nmu);direc=np.tile(np.arange(nmu),len(which))
    keep=L.max(0)>1.e-4
    L=L[:,keep];idx=idx[keep];direc=direc[keep]
    U=csr_matrix((np.ones(len(idx)),(direc,np.arange(len(idx)))),shape=(nmu,len(idx)))
    C,fill,beta=compact(t,y,share)
    # Minimize the maximum marginal residual, then minimize intercepted power
    # within one marginal error, reserving 0.02 for independent quadrature,
    # or at the best possible residual if larger.
    W=csr_matrix(L/sigma.ravel()[:,None])
    obs=(y-C).ravel()/sigma.ravel()
    A=vstack([W,-W,U],format='csr')
    b=np.r_[obs,-obs,np.full(nmu,.30/nmu)]
    relax=np.r_[np.ones(y.size*2),np.zeros(nmu)]
    f=minimize_nonnegative(np.r_[np.zeros(len(idx)),1.],hstack([A,csr_matrix(-relax[:,None])],format='csr'),b)
    g=minimize_nonnegative(np.ones(len(idx)),A,b+max(.98,f.fun+1e-5)*relax)
    res=(L@g.x).reshape(y.shape)
    maxdev=np.max(np.abs((res+C-y)/sigma))
    assert maxdev<max(.98,f.fun)+.0001 and max(U@g.x)*nmu<.30001
    assert beta+sum(g.x)<1.
    cells=meta.loc[idx[g.x>1.e-10]].copy()
    cells['index']=direc[g.x>1.e-10]
    cells['fraction']=g.x[g.x>1.e-10]
    cells['lo']=cells.index.map(lambda i:meta.loc[i,'r_ld'])*2*cells['index']/nmu
    cells['hi']=cells.lo+2*cells.r_ld/nmu
    record=dict(geometry=nmu,choice=choice,W1_target=share,fill=fill,compact_energy=beta,echo_energy=g.fun,
            maximum_interception=(U@g.x).max()*nmu,minimax=f.fun,maxdev=maxdev,
            cells=len(cells),W1_share=C[0,2]/(C+res)[0,2],W2_share=C[1,2]/(C+res)[1,2])
    curve=pd.DataFrame(dict(t=np.tile(t,2),band=np.repeat(['W1','W2'],len(t)),flux=y.ravel(),sigma=sigma.ravel(),
                             echo=res.ravel(),compact=C.ravel(),model=(res+C).ravel(),resid=((res+C-y)/sigma).ravel()))
    return record,cells,curve

def main():
    cases=[];parts=[];pred=[]
    for table in ['published','forced']:
        t,_,_,y,V=obs(.05,table,0.)
        sigma=np.sqrt(np.diag(V)).reshape(y.shape)
        for nr,peak in [(48,30.),(64,30.),(48,100.)]:
            meta,lib=library(t,nr=nr,peakday=peak)
            print('loaded',table,nr,peak,lib.shape,flush=True)
            for nmu in [1,12,24]:
                for share in [0.,.25,.40]:
                    for choice in ['all','grey']:
                        if choice=='grey' and (nmu!=24 or nr!=48 or peak!=30.):continue
                        r,z,c=mix(meta,lib,t,y,sigma,share,nmu,choice)
                        run=len(cases)
                        cases.append(dict(run=run,table=table,nr=nr,peak=peak,**r))
                        parts.append(z.assign(run=run));pred.append(c.assign(run=run))
            print('completed',table,nr,peak,flush=True)
            save(cases,'example_models');save(pd.concat(parts,ignore_index=True),'example_components')
            save(pd.concat(pred,ignore_index=True),'example_curves')
    assert len(cases)==60
    print(pd.DataFrame(cases).query('nr==48 and peak==30').round(4).to_string(index=False))
if __name__=='__main__':main()
