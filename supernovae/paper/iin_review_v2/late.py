"""Replay the late-time area checks in flux space with finite-difference Jacobians."""
from delays import *
from scipy.optimize import least_squares
from scipy.interpolate import CubicSpline
from scipy.linalg import solve_triangular

def data(n,floor):
    q1,f1,c1=phot(n,'W1',floor,810.,2300.)
    q2,f2,c2=phot(n,'W2',floor,810.,2300.)
    assert np.max(np.abs(q1.phase.values-q2.phase.values))<.2
    C=np.linalg.cholesky(block_diag(c1,c2))
    return (q1.phase.values+q2.phase.values)*.5,np.stack([f1,f2]),solve_triangular(C,np.eye(len(C)),lower=True)

@lru_cache(None)
def model(n):
    T,f,r=grid(n)
    return CubicSpline(T,np.log(f),axis=1)

def fit(n,obs,D,law,cal=.05,extra=0.,ramp=False):
    t,y,W=obs
    m=len(t)
    cap=law=='limit'
    free=law=='unrestricted'
    power=law=='power'
    tgrid,f,col=grid(n)
    frac=extra*(t-t[0])/np.ptp(t) if ramp else extra
    def evalf(temp):
        u=np.exp(model(n)(temp))*(D0/D)**2
        u[1]/=(1.-frac)
        return u
    T0=np.clip(np.interp(y[0]/y[1]/(1.-frac),col,tgrid),200.,1750.)
    areas=(radius(t,2300.)/R0)**2
    ratio=y[1]/evalf(T0)[1]/areas
    a=np.log(np.clip(ratio,.001,1. if cap else 100.)) if cap or free else np.array([np.log(np.median(ratio*areas))])
    z0=np.r_[T0,a,[.5] if power else [],0.,0.]
    l=np.r_[np.full(m,150.),np.full(len(a),-14.),[-4.] if power else [],-6.,-6.]
    h=np.r_[np.full(m,1800.),np.full(len(a),0. if cap else 10.),[5.] if power else [],6.,6.]
    def pred(z):
        if cap or free:ar=areas*np.exp(z[m:2*m])
        else:ar=np.exp(z[m])*(t/1000.)**(2.*z[m+1] if power else 0.)
        return evalf(z[:m])*ar*np.exp(cal*SCALE*z[-2:,None])
    def loss(z):
        return np.r_[W@(pred(z)-y).ravel(),z[-2:]]
    opt=least_squares(loss,z0,bounds=(l,h),x_scale='jac',ftol=2.e-11,gtol=2.e-11,xtol=2.e-11,max_nfev=600)
    assert opt.success
    z=opt.x
    return dict(n=m,chi=2*opt.cost,Tfirst=z[0],Tlast=z[m-1],q=z[m+1] if power else np.nan,
                offset1=z[-2]*cal,offset2=z[-1]*cal,penalty=z[-2:]@z[-2:])

def main():
    rows=[]
    for n in SN:
        for floor in (.05,.1):
            obs=data(n,floor)
            D=SN[n][2]
            def go(law,D=D,cal=.05,extra=0.,ramp=False):
                r=fit(n,obs,D,law,cal,extra,ramp)
                rows.append(dict(name=n,D=D,law=law,cal=cal,floor=floor,extra=extra,ramp=ramp,**r))
                return r
            r=read('radius_power').query('name==@n and beta==0 and floor==@floor').iloc[0]
            z=go('power')
            np.testing.assert_allclose([z['chi'],z['q'],go('fixed')['chi']],[r.chi,r.q,r.constant],rtol=.0001,atol=2e-5)
            if n==DA and floor==.05:
                for dist in (34.8,53.2):
                    for prior in (.05,.10):
                        value=go('limit',D=dist,cal=prior)['chi']-go('unrestricted',D=dist,cal=prior)['chi']
                        ref=read('radius_ceiling').query('floor==.05 and cal==@prior and D==@dist').iloc[0]
                        assert abs(value-ref.chi)<1.e-4
                for ramp in (True,False):
                    code='ramp' if ramp else 'uniform'
                    for law in ('power','fixed'):
                        sol=go(law,extra=.2,ramp=ramp)
                        ref=read('w2_mixture').query('floor==.05 and cal==.05 and D==53.2 and law==@code and radius==@law and bound==.2').iloc[0]
                        assert abs(sol['chi']-ref.chi)<1.e-4
                        assert law!='power' or abs(sol['q']-ref.q)<1.e-4
    d=save(rows,'late_replay')
    print(d[['name','D','law','cal','floor','extra','ramp','chi','q','Tfirst','Tlast']].round(4).to_string(index=False))
if __name__=='__main__':main()
