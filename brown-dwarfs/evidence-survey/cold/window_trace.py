"""Sky location, leverage and consistency of any additional light.

Allow calibration and source trajectory to refit for every deleted
transit. Profile at the selected sky coordinates and also rank positions
on the spatial grid. Compute the external predictive density rather than
the in-sample residual. The shape, noise scales and intensity calibration
of this deletion check remain fixed. Full image re-extractions with fresh
calibration are handled separately.
"""
from window_scene_odds import *
def posterior(folder,case,steps):
    v=WIN/folder
    with np.load(v/f'coeff_{case}_{steps}.npz')as z:
        H,X,response,d,a,g,beta=[z[k]for k in ('h','x','response','d','angle','gram','beta')]
    u0,u1,flux,amp=integrate(H,X,(60,12,36),.2)
    xy=np.column_stack([np.cos(a),np.sin(a)])*d[:,None]
    PA=(90.-np.degrees(a))%360.;pos=[]
    for label,m in [('constant',u0),('variable',u1)]:
        i=np.argmax(m)
        mean_offset=vf.norm(m)@xy
        diff=(PA-PA[i]+180.)%360.-180.
        def quantile(v,q):
            order=np.argsort(v)
            return np.interp(q,np.cumsum(vf.norm(m)[order]),v[order])
        key=dict(case=case,steps=steps,tag=label,N=len(m),grid_i=i,logz=logav(m),level=m[i],
           mode_sep=d[i],mode_PA=PA[i],east=xy[i,0],north=xy[i,1],avg_e=mean_offset[0],avg_n=mean_offset[1],
           PA90=quantile(abs(diff),.9),sky_ess=1./np.sum(vf.norm(m)**2),top=vf.norm(m)[i])
        for q,k in [(0.05,'05'),(.5,'50'),(.95,'95')]:key['sep'+k]=quantile(d,q)
        f=compute(H[i],X[i])
        l=constrained(H[i],X[i])
        ap=response[i]@l
        key.update(constant=H[i,0,0]**-1*X[i,0],fitF=l[0],fitAmp=np.linalg.norm(l[1:]),fit_cos=l[1],fit_sin=l[2],
                   sky_spectral=spectral(ap[:4]),photo=np.linalg.norm(ap[4:]),signal0=spectral(response[i,:4,0]*l[0]),
                   astrometric=spectral(beta[:4]),photo_full=np.linalg.norm(beta[4:]),gain_fit=f['gain'])
        pos.append(key)
    return pos
def compute(H,X):
    q=np.linalg.solve(H,X)
    K=X[0]/H[0,0]
    stat=q@X
    f=stat-K*X[0]
    return dict(f=q[0],a=q[1],b=q[2],amp=np.hypot(*q[1:]),upper=K,chi=stat,static=K*X[0],gain=f)
def constrained(H,x):
    from scipy.optimize import minimize
    v=np.linalg.solve(H,x)
    if .001<=v[0]<=.2 and np.hypot(*v[1:])<=v[0]:return v
    # Fit linear combinations in percentage units for conditioning.
    def cost(q):
        return .00005*(q@H@q)-.01*q@x
    z=minimize(cost,np.array([1.,0.,0.]),jac=lambda q:.0001*H@q-.01*x,
           method='SLSQP',bounds=[(.1,20.),(-20.,20.),(-20.,20.)],
           constraints=dict(type='ineq',fun=lambda q:q[0]-np.sqrt(q[1:]@q[1:]+1.e-16)),
           options=dict(ftol=1.e-10,maxiter=180))
    assert z.success and z.x[0]>=np.linalg.norm(z.x[1:])-.0001,(x,z)
    return z.x*.01
def after(H,x,F):
    q=H+np.diag([1.e-5]*3)
    p=np.linalg.solve(q,x)
    return p@x-.5*p@H@p
def delta(B,r):
    # Exact deletion of whitened rows while re-solving all fixed effects.
    s=B.T@r
    return r.T@r+s.T@np.linalg.solve(np.eye(B.shape[1])-B.T@B,s)
def influence(m,xy,kind):
    q=m.q
    V=m.shifted(np.array([xy]))[0].T
    x=np.c_[m.y,V,m.D]
    C=x.T@x
    h=C[1:4,1:4];g=C[1:4,0]
    fit0=compute(h,g)
    full=integrate(h[None],g[None],(96,20,56),.2)
    v=constrained(h,g)
    def sky(H):
        s=H[4:8,4:8];b=H[4:8,0]
        a=np.linalg.solve(s,b)
        h=H[4:10,4:10];z=H[4:10,0]
        return spectral(a),a@b,z@np.linalg.solve(h,z)
    sky0=sky(C)
    res=[]
    t0=values(q.scans,'t')
    windows=np.unique(q.i)
    for j in windows:
        k=np.repeat(q.i==j,12)
        b=m.null[k];a=x[k]
        cut=delta(b,a);train=C-cut
        z=train[1:4,1:4];y=train[1:4,0]
        t=compute(z,y);zero,one,mf,ma=integrate(z[None],y[None],(96,20,56),.2)
        # Validate the deletion identity against direct least squares.
        test=0.
        if j%11==0:
            r=x[~k]
            u=m.null[~k]
            z0=r-u@np.linalg.lstsq(u,r,rcond=None)[0]
            test=np.max(abs(z0.T@z0-train))
            assert test<.0001,test
        q0=q.scans[j];aux=q.aux[j]
        e=float(q0['u']);n=float(q0['v'])
        proj=-18405.48231557*e+16912.78291485*n
        cross=-18405.48231557*n-16912.78291485*e
        ag,pg,tot=sky(train)
        v0=fit0['gain']-t['gain']
        block=dict(key=q.key,version=kind,i=j,transit_id=q0['transit_id'],t=t0[j],fov=aux['fov'],row=aux['row'],
                  shear=aux.get('shear'),sky=aux.get('sky'),ipd=aux.get('ipd'),theta=np.degrees(np.arctan2(e,n))%360.,
                  projection=proj,cross=cross,oproj=e*xy[0]+n*xy[1],resolved=xy[0],north=xy[1],count=sum(q.i==j),
                  full_constant=full[0][0],full_var=full[1][0],train_constant=zero[0],train_var=one[0],
                  train_mod=one[0]-zero[0],pred_mod=full[1][0]-one[0]-full[0][0]+zero[0],
                  pred_static=full[0][0]-zero[0],contribution=v0,chi=cut[0,0],f=mf[0],amp=ma[0],
                  full_axis=sky0[0],full_gain=sky0[1],axis=ag,sky_gain=pg,sky_photo=tot,test=test)
        res.append(block)
    return res
def run(src,dst,case,steps):
    pos=posterior(src,case,steps)
    out=WIN/dst;out.mkdir(exist_ok=True)
    vf.save(out/f'position_{case}_{steps}.csv',pos)
    print(pos[1],flush=True)
    if case in ('free','free_tilt','free_field_flex','free_field_tilt','free_field','free_omit','free_tilt_omit','free_field_tilt_omit'):
        m=Experiment(case);t=pos[1]
        result=influence(m,[t['east'],t['north']],case)
        vf.save(out/f'deletion_{case}_{steps}.csv',result)
        print(max(result,key=lambda r:r['pred_mod']),flush=True)
if __name__=='__main__':
    folder,dest,cases,steps=sys.argv[1:5]
    case=cases.split(',')[int(os.getenv('SLURM_ARRAY_TASK_ID',0))]
    run(folder,dest,case,int(steps))
