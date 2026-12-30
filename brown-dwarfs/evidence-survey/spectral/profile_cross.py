"""Outside-template tests for CD-35 2722 B line deformations.

Template training excludes the complete test date or its season. A reference
shift, depth, continuum and telluric coefficients of each test observation
are fitted before evaluating two residual profile moments. Reflect both
possible signs of injections in the *flux*, never a relabelling of velocities.
"""
from profile_segments import *
from held_template import surface,valid,predict
def feature(t,x,d,grad=False):
    return kernels(lambda v:surface(t,x+v)[3 if grad else 2],d)
def measure(t,r,d,nonlinear=False):
    p,_,var,scatter,_,_=predict(t,r)
    _,a,y,w,l,b,q=r.T
    x=a+t['shiftgrid']
    Z=np.column_stack([np.ones(len(a)),l,l*l-1./3.,b,q])
    diag=np.r_[0.,0.,0.,1./np.array([.30,.09,.055,.043,.35,.70])**2]
    theta=np.r_[p[0],0.,0.,p[1:]];niter=13 if nonlinear else 1
    for it in range(niter):
        grid=x-theta[0];amp=1.+theta[3]
        j,B,f,der=surface(t,grid)
        a2,a3=feature(t,grid,d)
        if it:
            da,db=feature(t,grid,d,True)
            f+=theta[1]*a2+theta[2]*a3
            der+=theta[1]*da+theta[2]*db
        res=y-amp*f-Z@theta[4:]
        iv=w/(1.+w*res**2/16.)
        D=np.column_stack([amp*der,amp*a2,amp*a3,f,Z])
        L=D.T*iv;N=symmetric(L@D+np.diag(diag));s=L@res-diag*theta
        inv=np.linalg.inv(N)
        a=inv@s
        if it==0:
            lin=inv[:3]@L
            hit=np.array([np.bincount(j.ravel(),(B*(amp*u)[:,None]).ravel(),minlength=len(t['spectrum'])) for u in lin])
            C0=banded(t['normal'],hit.T)
            aux=hit@t['cross']
            cal=symmetric(inv[:3,:3]+hit@C0+aux@t['inv']@aux.T)
            assert np.linalg.eigvalsh(cal).min()>0.
            drop=[0,3,4,5,6,7,8]
            assert abs(np.linalg.inv(N[np.ix_(drop,drop)])[0,0]-var)<.001
            direct=theta+a
        theta+=a
        if not nonlinear:break
        if max(abs(theta[:3]))>5.9 or not .1<1.+theta[3]<2.5:break
        if max(abs(a))<1.e-5:break
    z=theta[:3] if nonlinear and max(abs(a))<1.e-4 else np.full(3,np.nan)
    # Use only the linear estimate for aggregation. Single spectra often
    # have a weakly identified nonlinear width against an unconstrained RV.
    return direct[:3],cal,p,var,z
def data(h,cut):
    days,se,big=pixels(h,cut);ix=days[big[:,0].astype(int)]
    folds=np.array([int(r['season']) for r in bg.read(D/'epochs.csv')])
    return days,se,big,ix,folds
def run(h,cut,which):
    rows=[];checks=[];stat=[];H.mkdir(exist_ok=True)
    days,se,big,ix,folds=data(h,cut)
    for g in (days if which=='date' else (1,2,3)):
        train=ix!=g if which=='date' else folds[ix]!=g
        keep=days!=g if which=='date' else folds[days]!=g
        if not np.any(~keep):continue
        if sum(keep)<8:
            stat.append(dict(fold=g,status='few'));continue
        a=big[train].copy();a[:,0]=np.searchsorted(days[keep],ix[train])
        off=15.-a[:,1].min();a[:,1]+=off
        z=days[keep],se[keep],a
        t=solve(z,training=True)
        if not t or t[0]['max_dv']>.01 or t[0]['max_sd']>=2.:
            stat.append(dict(fold=g,status='training'));continue
        t=t[1];other=solve(z,1.45,.013) if which=='date' and cut==.90 else None
        status=dict(fold=g,status='ok',train=len(t['ix']),n=0)
        for m,k in enumerate(days):
            if keep[m]:continue
            assert k not in t['ix']
            r=big[ix==k].copy();r[:,1]+=off
            r=valid(t,r)
            # All translated kernels use the same pixels. Include space
            # for the largest kernel at any accepted velocity.
            x=r[:,1]+t['shiftgrid'];dx=t['step'];mx=(len(t['spectrum'])-3)*dx
            r=r[(x>2.*dx+17.)&(x<mx-17.)]
            if len(r)<180:continue
            for d in ([5.,3.5] if cut==.90 else [5.]):
                meta=dict(h=h,which=which,cut=cut,d=d,fold=g,ix=k,season=folds[k],se=se[m],
                        training=len(t['ix']),npix=len(r))
                try:
                    y,C,p,var,non=measure(t,r,d,True)
                except (ValueError,AssertionError) as e:
                    if isinstance(e,AssertionError):raise
                    rows.append(dict(**meta,status=str(e)));continue
                z=dict(**meta,status='ok',v0=p[0],variance=var,depth=1.+p[1],
                       vel=y[0],even=y[1],odd=y[2],nlvel=non[0],nleven=non[1],nlodd=non[2])
                for i in range(3):
                    for j in range(3):z['c%d%d'%(i,j)]=C[i,j]
                rows.append(z);status['n']+=1
                if d!=5. or other is None or abs(p[0])>4.9:continue
                a=other[1];x=r[:,1]+a['shiftgrid']-p[0];amp=1.+p[1];b=surface(a,x)[2]
                if np.min(x)<16 or np.max(x)>(len(a['spectrum'])-3)*a['step']-11.:continue
                for i in (0,1,2):
                    size=[.24,.40,.50][i];delta=[]
                    for sign in (1.,-1.):
                        k0=sign*size
                        f=surface(a,x-k0)[2]-b if i==0 else k0*feature(a,x,d)[i-1]
                        u=r.copy();u[:,2]+=amp*f
                        try:m1,_,s1,_,_=measure(t,u,d)
                        except ValueError:break
                        delta.append(np.r_[s1[0],m1])
                    if len(delta)!=2:continue
                    a0,v,ev,od=(delta[0]-delta[1])/(2.*size)
                    checks.append(dict(**meta,signal=('velocity','even','odd')[i],amplitude=size,
                                         standard=a0,vel=v,even=ev,odd=od))
        stat.append(status)
    tag='%s_%02d_%02d'%(which,round(100*cut),h)
    bg.save(H/('cross_'+tag+'.csv'),rows)
    bg.save(H/('training_'+tag+'.csv'),stat)
    if checks:bg.save(H/('inject_'+tag+'.csv'),checks)
    print(tag,len(rows),len(checks),sum(q['status']=='ok' for q in rows),flush=True)
if __name__=='__main__':
    k=int(sys.argv[1]);h=eligible()[k]
    for cut,which in [(.90,'date'),(.90,'season'),(.97,'date')]:
        if cut==.97 and pixels(h,cut) is None:continue
        run(h,cut,which)

