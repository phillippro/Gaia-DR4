"""Diagnostics on the calibrated interferometric data. These tests concern
recovery of B, not the existence of a moon. Preserve the nuisance space
and the projected complex measurement covariance for each integration.
"""
from raw_bootstrap import *
def plane(s,p):
    return dict(a=s.terms(p),f=np.unique(s.files))
def vector(r,p):
    m=r.L*np.exp(-1j*(r.uv@p)*r.nu)
    a,b,d,e=r.H
    z=np.r_[a*m.real+b*m.imag,d*m.real+e*m.imag]
    return z-r.Q@(r.Q.T@z)
def getfit(s,xy,wt=None):
    A=s.terms(xy)
    W=s.W if wt is None else s.W*wt
    n,b=(W@A).T
    c=np.maximum(n,0.)/np.maximum(b,1.e-16)
    amp=c[s.groups];power=c@n
    assert np.isclose(power,s.get(xy,wt))
    return amp
def diagnostics(s,xy,hd,night):
    z=getfit(s,xy);delta=0.
    baseline=[];integrations=[]
    chi=np.zeros(len(z));ndf=np.zeros(len(z))
    for idx,(r,a) in enumerate(zip(s.r,z)):
        v=vector(r,xy);res=r.y-v*a
        chi[idx]=res@res;ndf[idx]=2*r.n-r.Q.shape[1]
        # In the rotated complex error ellipse, profile both the in-phase
        # and quadrature components of the point source at this one location.
        b0,b1,b2,b3=r.H
        m=1j*r.L*np.exp(-1j*(r.uv@xy)*r.nu)
        u=np.r_[b0*m.real+b1*m.imag,b2*m.real+b3*m.imag]
        u-=r.Q@(r.Q.T@u)
        M=np.stack([v,u]);cov=np.linalg.pinv(M@M.T)
        c=cov@(M@r.y)
        e=np.sqrt(np.maximum(np.diag(cov),0.))
        baseline.append(dict(hd=hd,night=night,file=r.file,dit=r.dit,b=r.b,time=r.time,
              amp=a,u=r.uv[0],v=r.uv[1],fit=c[0],real_sig=e[0],imag=c[1],imag_sig=e[1],snr=c[0]/max(e[0],1.e-9),
              phase=np.arctan2(c[1],c[0]),res_norm=chi[idx]/ndf[idx],power=a*(2*r.y@v-a*(v@v))))
    W=np.empty(len(z))
    for fid in np.unique(s.files):
        for dit in np.unique(s.dits[s.files==fid]):
            keep=(s.files==fid)&(s.dits==dit)
            gain=s.get(xy,keep);p=s.local(xy,keep,margin=1.25)
            close=norm(location(p)-xy)
            scale=sum(chi[keep])/sum(ndf[keep])
            W[keep]=1./max(.5,scale)
            integrations.append(dict(hd=hd,night=night,file=fid,dit=dit,baselines=sum(keep),
                 mjd=np.mean(s.stamps[keep]),nearest=close,at_night=gain,res_norm=scale,
                 amp=getfit(s,xy,keep)[keep][0],**p))
    save('baseline_'+night,baseline)
    save('exposures_'+night,integrations)
    return W
def null(hd,night,s,maps,seed,n=1024):
    rng=np.random.default_rng(seed)
    W=weights(s,rng,'sign',n)
    W=np.vstack([np.ones(len(s.r)),W])
    st=candidates(s,maps,W,num=4,null=True)
    p,z,g,e,k=batch(s,st,W,null=True)
    high=z[1:]>=z[0]
    print('sign diagnostic',high.sum(),n,np.quantile(z[1:],[.5,.95,.99,1.]),z[0],flush=True)
    save('signed_'+night,[dict(hd=hd,night=night,draw=j,east=a[0],north=a[1],gain=b,edge=d,
            delta=b-z[0]) for j,(a,b,d) in enumerate(zip(p,z,e))])
    return p[0]
def translate(s,xy,hd,night):
    a=getfit(s,xy)
    shifts=np.array([[0.,0.]]+[[r*np.cos(ang),r*np.sin(ang)] for r in [.12,.35,.60] for ang in np.arange(8)*np.pi/4.])
    out=[]
    Y=[r.y.copy() for r in s.r]
    z=[vector(r,xy) for r in s.r]
    for shift in shifts:
        choice=xy+shift
        for i,r in enumerate(s.r):
            r.y=Y[i]+a[i]*(vector(r,choice)-z[i])
            # Only the local optimizer runs on a translated image. Use
            # a compact domain containing its box and its Hessian stencil.
            if s.factored:r.spline(xy,3.5,s.ds,True)
            else:r.spline(s.origin,s.radius+2.,s.ds)
        s.refresh()
        # Test the local angular response to the fitted source in the
        # observed calibrated residuals, with no change of angular alias.
        ans=s.local(xy,margin=1.45)
        offset=location(ans)-xy
        out.append(dict(hd=hd,night=night,dx=shift[0],dy=shift[1],length=norm(shift),rx=offset[0],ry=offset[1],
                  error=norm(offset-shift),response=(offset@shift)/max(1.e-20,shift@shift),edge=ans['boundary']))
    for r,y in zip(s.r,Y):
        r.y=y
        r.spline(s.origin,s.radius+2.,s.ds,s.factored)
    s.refresh()
    assert out[0]['error']<.0001
    save('shift_'+night,out)
def run(hd,night,task,subset=None):
    label,s=model(hd,night,0,subset=subset)
    if subset:night=night+'_pilot'
    if task==0:
        grid=get_grid(s)
        p=null(hd,night,s,grid,99303+int(night[:5]))
        w=diagnostics(s,p,hd,night)
        a=candidates(s,grid,w[None,:],num=6)[0]
        top=max([s.local(q,w,margin=.9) for q in a],key=lambda r:r['gain'])
        top.update(hd=hd,night=night,shift=norm(location(top)-p),ref_e=p[0],ref_n=p[1])
        print('empirical weighting',top,flush=True)
        save('weighted_'+night,[top])
    elif task==1:
        axis,z=s.grid()
        p=location(s.top(axis,z['all'],number=4)[0]);print('local injections',p,flush=True)
        translate(s,p,hd,night)
    else:raise ValueError(task)
if __name__=='__main__':run(sys.argv[1],sys.argv[2],int(sys.argv[3]),[int(i) for i in sys.argv[4:]] or None)
