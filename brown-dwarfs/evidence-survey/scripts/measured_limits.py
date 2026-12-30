"""Circular signal limits from measured relative images, absolute A and A RVs.
Reuses the local nuisance fits of the known-waveform comparison (Methods 4).
The star has independent sky and velocity coefficients as a conservative
enlargement of the family of physical circular velocities.
"""
import os,sys,time
task=int(os.environ['SLURM_ARRAY_TASK_ID'])
pilot=sys.argv[1]=='check'
sys.argv=[sys.argv[0],str(task)]
import identifiable as old
import host_linear as l
import numpy as np
from scipy.optimize import least_squares

def nonlinear(m,x,h,kp,C,other,target,sup):
    # At a fixed coefficient vector the wide orbit is refitted, retaining
    # the original linear offsets and the same external stellar-mass error.
    offsets=np.vstack([m.A,np.zeros((1,m.A.shape[1]))])
    if other is not None:offsets=np.c_[offsets,other]
    u=12 if m.known else 6
    def y(a):
        return np.r_[m.y-m.predict(a,h)[0],m.d['ma']-a[u]]
    def optimize(delta,free):
        H=np.c_[offsets,target] if free else offsets
        V,_,_=l.whiten(H,C,y(x),kp)
        def fun(a):
            try:return V@(y(a)-delta)
            except ValueError:return np.full(len(V),1.e6)
        est=least_squares(fun,x,x_scale='jac',max_nfev=170,ftol=2.e-10)
        return est.fun@est.fun,int(est.success)
    value,ok=optimize(0.,True)
    edge,ok2=optimize(target@sup[1],False)
    return dict(non_linear_delta=edge-value,edge_minus_target=edge-value-l.LEVEL,converged=int(ok and ok2))

def measure():
    start=time.perf_counter()
    m,x,h,H,C,kp,label,chi=old.model()
    base,params,_=m.predict(x,h);ma,mb,mc,plx=params[4:8]
    prior=m.d['ma']-x[12 if m.known else 6]
    y=np.r_[m.y-base,prior];d=m.d
    main=dict(task=task,hd=m.k,version=label,parallax=plx,mb=mb,ma=ma,mc=mc,chi_start=chi)
    hill=params[0]*(1.-params[1])*(mb/(3.*(ma*l.J+mc)))**(1./3.)
    def star(period):
        return old.rawstar(m,1./np.atleast_1d(period))
    def moon(period):
        q=star(period)[:,:,:4].copy()
        q[:,2*m.ni:,:]=0.
        q[:,:2*m.ni]*=np.repeat(d['bb'],2)[None,:,None]
        return q
    periods=np.array([100.,171.4])if pilot else l.P
    # At four randomly oriented circular tracks, check the externally
    # fitted coefficient signs against the compiled physical predictions.
    checks=[]
    for p in (100.,171.4):
        rng=np.random.default_rng(15151)
        a=rng.uniform(size=(6,5));a[:,0]=0.
        sa,sb,ratio,err=old.signals(m,x,h,p,a)
        for purpose,q,S in [('B',moon(p)[0],sb),('A',star(p)[0],sa)]:
            z=np.linalg.lstsq(q,S.T,rcond=None)[0]
            co=np.linalg.norm(z[:4].T.reshape(-1,2,2),ord=2,axis=(1,2))
            assert np.max(abs(co-l.scale(mb,plx,p)))<1.e-6
            assert np.max(abs(q@z-S.T))<1.e-6
            checks.append(dict(**main,period=p,host=purpose,coef_delta=max(abs(co-l.scale(mb,plx,p))),
                               orbit_delta=err,prediction=np.max(abs(q@z-S.T))))
    # Removing channels is an information and local tangent diagnostic.
    # Keep the same noise solution and orbit center for a fair comparison.
    j=2*m.ni;u=j+m.ng;v=u+m.nh
    gaia=np.zeros(len(y),bool);gaia[j:u]=True
    hip=np.zeros(len(y),bool);hip[u:v]=True
    rv=np.zeros(len(y),bool);rv[v:-1]=True
    ref=np.zeros(len(y),bool);ref[:j]=~np.repeat(d['bb'],2)
    plans={'full':kp,'noGaia':kp&~gaia,'noRV':kp&~rv,'noAst':kp&~(gaia|hip),
           'relB':kp&~(gaia|hip|ref|rv)}
    if m.known:plans.update(noC=kp&~ref,noCnoGaia=kp&~(ref|gaia))
    fixed=[];env=[];audit=[]
    grid=l.competitor_grid(np.r_[d['ti'],d['tg'],d['tr']],periods)
    if pilot:grid=np.unique(np.r_[grid[::24],periods])
    for mode,keep in plans.items():
        M,b,info=l.whiten(H,C,y,keep)
        if mode=='full':
            assert abs(b@b-chi)<.1*max(1.,chi)
            U=l.bank(M,star,grid)
        bb=moon(periods);aa=star(periods)
        for p,B,A in zip(periods,bb,aa):
            z=dict(**main,**info,mode=mode,period=p,k=l.scale(mb,plx,p),
                    hill_ok=int((mb/l.J*(p/l.Y)**2)**(1./3.)<=.4*hill))
            val=M@B;alt=M@A
            no,q=l.fixed(val,b,z['k'])
            both,qq=l.fixed(val,b,z['k'],alt)
            if mode=='relB':
                assert np.array_equal(B[keep],A[keep,:4]) and both['rank']==0,(m.k,p,both)
            fixed.extend([dict(**z,star=tag,**w)for tag,w in [('absent',no),('same',both)]])
            if mode!='full':continue
            sweep=l.envelope(val,b,U,grid,z['k'])
            if sweep['resolved']:
                assert both['rank']==4 and sweep['envelope_mj']>=both['lower_mj']*(1.-1.e-5)
                top,_=l.fixed(val,b,z['k'],M@star(sweep['worst'])[0])
                assert top['lower_mj']<sweep['envelope_mj']*1.0001
                assert top['upper_mj']>=sweep['envelope_mj']*.998
                sweep.update(direct_top=top['upper_mj'],union_mj=max(no['upper_mj'],sweep['envelope_mj']))
            env.append(dict(**z,**sweep))
            if p in (100.,171.4,277.59,500.)or both.get('upper_mj',math_inf)<min(mb/11.,2.):
                for tag,sv,a in [('absent',q,None),('same',qq,A)]:
                    if sv is None:continue
                    record=nonlinear(m,x,h,keep,C,a,B,sv)
                    audit.append(dict(**z,star=tag,**record))
        print(task,mode,len(fixed),round(time.perf_counter()-start,1),flush=True)
    tag=('probe_'if pilot else 'meas_')+str(task)
    for script,records in [('waves',checks),('checks',audit),('fits',fixed),('all',env)]:
        if records:l.emit(tag+'_'+script,records)
math_inf=float('inf')
if __name__=='__main__':measure()
