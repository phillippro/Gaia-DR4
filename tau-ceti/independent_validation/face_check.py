"""Check nearly face-on solutions at and around the published period."""
from study import *
from scipy.optimize import minimize_scalar
from target_checks import harmonics,DAYS
from rv_limits import veclimit,AU

def circle(X,y,alpha):
    if alpha is None:return np.linalg.lstsq(X,y,rcond=None)[0]
    t=np.arange(512)*(2*np.pi/512)
    Z=np.array([np.cos(t),np.sin(t)])
    C=X.T@X
    a=X.T@y/alpha
    loss=np.sum(Z*(C@Z),axis=0)-2.*a@Z
    j=np.flatnonzero((loss<=np.roll(loss,1))&(loss<np.roll(loss,-1)))
    assert len(j) in [1,2]
    def trial(p):
        v=np.array([np.cos(p),np.sin(p)])
        return v@C@v-2*v@a
    z=min([minimize_scalar(trial,bounds=(t[i]-2*np.pi/512,t[i]+2*np.pi/512),
                 method='bounded',options={'xatol':1.e-12}) for i in j],key=lambda z:z.fun)
    assert z.success and z.fun<=min(loss)+1.e-8
    return alpha*np.array([np.cos(z.x),np.sin(z.x)])
def direction(x,sense):
    return x@np.array([[1.,0.],[0.,1.],[0.,-sense],[sense,0.]])
def fit_fold(X,D,y,keep,radius):
    M=residual(X[keep],np.c_[D[keep],y[keep]])
    best=None
    for sign in [1,-1]:
        T=direction(M[:,:4],sign)
        z=circle(T,M[:,4],radius)
        w=y-direction(D,sign)@z
        p=np.linalg.lstsq(X[keep],w[keep],rcond=None)[0]
        r=w-X@p
        rss=r[keep]@r[keep]
        if best is None or rss<best[0]:best=rss,sign,z,p,r
    return best
def checks(s,method,m,model,days,X,kind):
    B=coefs(m,model)
    bias=s.corr(B[0])
    y=s.y[:,m]-bias
    D=wave(s.a,days)[0]
    ev=errors(folds_error(X,s.fold,s.g,s.Z),s,B[0],m)
    hist=table('old_face',ROOT/'training/inputs')
    rows=[]
    for alpha in [590.,None]:
        npos=0
        cv=np.zeros(len(s.g))
        _,sign,z,p,r=fit_fold(X,D,y,np.ones(len(s.g),bool),alpha)
        for i,group in enumerate(np.unique(s.g)):
            keep=s.g!=group
            _,si,zi,pi,d=fit_fold(X,D,s.fold[i,:,m]-bias,keep,alpha)
            cv[~keep]=d[~keep]
            npos+=int(si>0)
        if model=='old' and days==DAYS and kind=='base':
            old=hist[(hist.method==method)&(hist.fixed==(alpha is not None))].iloc[0]
            close([np.linalg.norm(z),rms(cv),rms(r)],1000*old[['alpha','heldout','fit_rms']].values.astype(float),.001)
        rows.append(dict(method=method,model=model,fit=kind,days=days,fixed=alpha is not None,alpha=np.linalg.norm(z),
           sense=sign,east0=z[0],north0=z[1],plx_change=p[4]-np.linalg.lstsq(X,y,rcond=None)[0][4],rms=rms(r),
           no_orbit=rms(ev),with_orbit=rms(cv),gain=rms(ev)-rms(cv),positive_sense=npos))
    return rows

def run():
    s=tau_star()
    f=table('tau_lick',I)
    t=f.t.to_numpy()
    w=1./np.hypot(f.sigma.to_numpy(),5.)
    span=np.array([DAYS+j*5.8 for j in range(-2,3)])
    X=np.c_[pd.get_dummies(f.era,dtype=float),(t-t.mean())/3652.5]
    limits=[]
    out=[]
    for p in span:
        item=veclimit(X,t,f.rv.to_numpy(),w,p,np.random.default_rng(10700242),90.)
        r=item['K95']*p*86400.*1.e3*s.st.parallax/(2.*np.pi*AU)
        angle=np.arcsin(r/590.)
        geom=wave(s.a,p)[0]
        for kind,T in [('base',s.X),('K35',np.c_[s.X,harmonics(s)])]:
            minval=min(np.linalg.svd(residual(T,direction(geom,j)),compute_uv=False).min() for j in [1,-1])
            limits.append(dict(days=p,fit=kind,k95=item['K95'],k_fit=item['K'],a_sini=r,
                tilt_deg=np.degrees(angle),sky_max_uas=590*(1-np.cos(angle)),
                minimum_visible_rms=590.*minval/np.sqrt(len(T))))
            for m,method in enumerate(METHODS):
                for model in (['visits','old'] if p==DAYS else ['visits']):
                    out.extend(checks(s,method,m,model,p,T,kind))
    store_table('face_geometry',limits)
    store_table('face_fits',out)
    print(pd.DataFrame(out).query("days==385.2 and fit=='base'")[['method','model','fixed','alpha','no_orbit','with_orbit','gain']].round(3).to_string(index=False))
if __name__=='__main__':run()
