"""Stress-test actual one-Jupiter-mass examples, including node ambiguity.
Fit the wide system to fixed inner Kepler elements and to an interacting
trajectory at the actual observations. This is a fit check on selected
examples. There is no renormalization as evidence or discovery probability.
"""
import os,sys,csv,time
import numpy as np
from scipy.optimize import least_squares
import host_linear as l
test=sys.argv[1]=='check'
prefix='replica_' if sys.argv[1]=='replica' else ('dynamic_probe_'if test else 'example_')
job=int(os.environ['SLURM_ARRAY_TASK_ID'])
sys.argv=[sys.argv[0],'7']
import identifiable as old
from trajectory import direct,run_one,rebound
from orbit_shape import operator
from host_snapshot import read
from continuous_host import design
# All phase cells above 1 Mj with continuous stellar periods and initial
# geometric screens, plus a just-below-bound circular control.
cases=[(-1,'',0)]
for j in (14,30,32,33,36,37,38,39):
    cases.extend([(j,'A',0),(j,'AB',1),(j,'AB',-1)])
    if j in (14,30,38):cases.extend([(j,'B',1),(j,'B',-1)])
original=len(cases)
assert original==31
follow=[(label,'AB',branch,e)for label in (32,38) for e in (.55,.65,.70,.75,.78)for branch in (1,-1)]
if job>=original:idx,h,sign,override=follow[job-original]
else:idx,h,sign=cases[job];override=None
def elements(q,period,mass,e,phase):
    # q maps the unit orbital basis to east, north, depth. Negative
    # handedness in the east,north projection is the face-on i=0 case.
    n1,n2=q.T
    np.testing.assert_allclose(q.T@q,np.eye(2),atol=1.e-9)
    v=np.cross(n1,n2)
    i=np.clip(-v[2],-1.,1.)
    node=np.arctan2(-v[1],v[0])
    u=np.array([np.sin(node),np.cos(node),0.])
    w=np.arctan2(-u@n2,u@n1)
    return [np.log(period),np.log(mass),e,i,node%(2*np.pi),w%(2*np.pi),2*np.pi*phase]
def run():
    start=time.perf_counter()
    m,x,_,H,C,keep,lab,val=old.model()
    d=read(7)
    V,y,info=l.whiten(H,C,d.r,keep)
    offsets=np.vstack((m.A,np.zeros((1,m.A.shape[1]))))
    W,_,_=l.whiten(offsets,C,d.r,keep)
    obs=m.predict(x)[0]
    Y=m.y
    record=dict(job=job,origin=idx,model=h or '0',sign=sign,ref=m.ref,epoch=m.t0,version=rebound.__version__)
    oa=ob=[]
    if h:
        label='continuous_14_limit' if idx==14 else f'shape_{idx}'
        with (l.R/(label+'.csv')).open()as fp:
            src,=[r for r in csv.DictReader(fp)if float(r['period'])==600.]
        if idx!=14:assert src['pass_a']==src['pass_b']=='1'and src['model']=='continuous'
        if override is not None:src['eB']=str(override)
        pp=float(src['period_lower'])
        e=float(src.get('eB',0.));ph=float(src.get('phaseB',0.))
        a=np.array([float(src['a'+str(j)])for j in range(6)])
        b=np.array([float(src['b'+str(j)])for j in range(4)])
        ma=float(src['mass_a'])
        mass=.75 if idx==14 else 1.
        b=b*(mass/float(src['achieved']))
        sky=b.reshape(2,2)/mass
        _,s,v=np.linalg.svd(sky)
        depth=v[1]*np.sqrt(max(0.,1.-s[1]**2))
        Z=design(d)[1](pp)[0]
        B=operator(d,600.,e,ph,False)[0]
        U=np.linalg.qr(V@Z,mode='reduced')[0]
        X=V@B
        T=np.linalg.qr(X-U@(U.T@X),mode='reduced')[0]
        if 'A'in h:oa=elements(a.reshape(3,2)*13./ma,pp,ma,0.,0.)
        if 'B'in h:ob=elements(np.vstack([sky,sign*depth]),600.,mass/x[13],e,ph)
        u=(Z@a if 'A'in h else 0.)+(B@b if 'B'in h else 0.)
        r=y-V@u
        stat=np.linalg.norm(T.T@r)**2+.25*np.linalg.norm(U.T@r)**2
        record.update(P_A=pp if 'A'in h else '',mass_a=ma if 'A'in h else '',P_B=600 if 'B'in h else '',
                      mass_b=mass if 'B'in h else '',ecc_b=e if 'B'in h else '',phase_b=ph if 'B'in h else '',
                      statistic=stat,pass_T=int(stat<=float(src['cut'])),cut=src['cut'],
                      **{f'A{i}':p for i,p in enumerate(oa)},**{f'B{i}':p for i,p in enumerate(ob)})
    def combine(z):
        q=np.r_[z,oa,ob]
        if 'B'in h:q[-6]=np.log(mass/z[13])
        return q
    if h:
        check=m.predict(combine(x),h)[0]-obs
        delta=np.max(abs(check-u[:-1]))
        assert delta<2.e-6,(delta,job)
        record['initial_delta']=delta
    def raw(model,z,eps):
        q=combine(z)
        if model=='K':pred=m.predict(q,h)[0]
        else:pred=direct(m,q,h,eps=eps)
        return np.r_[Y-pred,d.r[-1]+x[12]-z[12]]
    def fit(model,z,eps=1.e-9):
        calls=0
        def fn(a):
            nonlocal calls
            calls+=1
            try:return W@raw(model,a,eps)
            except (ValueError,rebound.Encounter,rebound.Escape,AssertionError):return np.full(len(W),1.e6)
        f=least_squares(fn,z,x_scale='jac',ftol=1.e-8 if model=='N'else 1.e-11,
                        xtol=1.e-9 if model=='N'else 1.e-11,diff_step=1.e-6,max_nfev=100)
        q=combine(f.x)
        chi=f.fun@f.fun
        assert chi<1.e6 and f.success,(job,model,f.message,chi)
        meta=m.predict(q,h)[1]
        record.update({model+'_chi':chi,model+'_calls':calls,model+'_ok':int(f.success),
                       model+'_ma':meta[4],model+'_mb':meta[5],model+'_plx':meta[7],
                       model+'_e':meta[1],model+'_a':meta[0],model+'_e_c':meta[3],model+'_a_c':meta[2]})
        record.update({model+f'_x{i}':p for i,p in enumerate(q)})
        if model=='N':
            tight=W@raw(model,f.x,1.e-11)
            record['num_norm']=np.linalg.norm(f.fun-tight)
            record['num_chi']=tight@tight-chi
            if h:
                r=V@raw(model,f.x,1.e-11)
                record['score_at_refit']=np.linalg.norm(T.T@r)**2+.25*np.linalg.norm(U.T@r)**2
            record['exec_s']=time.perf_counter()-start
            print(job,model,chi,calls,record['num_norm'],record['exec_s'],flush=True)
        else:print(job,model,chi,calls,time.perf_counter()-start,flush=True)
        return f.x,q,meta
    z,_,_=fit('K',x)
    # An osculating high-eccentricity trajectory may encounter a body
    # before a recorded epoch. Never fit a constant penalty at such a start.
    # Retain the event and try additional nuisance starting points in the
    # segment between the Kepler fit and the original outer solution.
    start_z=z.copy()
    failures=[]
    for f in (1.,.75,.5,.25,0.):
        proposal=x+f*(start_z-x)
        try:
            check=raw('N',proposal,1.e-9)
            assert np.isfinite(check).all()
        except (rebound.Encounter,rebound.Escape)as error:
            name=type(error).__name__
            failures.append(name)
            print('At start',f,name,str(error),flush=True)
            continue
        record['start_fraction']=f
        z,q,meta=fit('N',proposal)
        break
    else:
        record.update(N_ok=0,status='encounter during observation span',start_errors=' '.join(failures))
        l.emit(prefix+str(job),[record])
        return
    record['start_errors']=' '.join(failures)
    for j,side in enumerate(h):
        p=meta[8+3*j];ecc=q[m.nw+j*7+2]
        if side=='A':
            radius=(meta[4]*(p/l.Y)**2)**(1./3.)
            maximum=.30*meta[2]*(1.-meta[3])
        else:
            radius=((meta[5]/l.J)*(p/l.Y)**2)**(1./3.)
            maximum=.40*meta[0]*(1.-meta[1])*(meta[5]/(3.*(l.J*meta[4]+meta[6])))**(1./3.)
        record.update({side+'_apo':radius*(1.+ecc),side+'_limit':maximum,
                       side+'_geom':int(radius*(1.+ecc)<=maximum)})
    u=run_one(m,q,h,meta,cycles=5 if test else 100,epsilon=1.e-9,checks=200 if test else 3200,cap=54000.)
    record.update(u)
    if 'B'in h:
        v=run_one(m,q,h,meta,cycles=5 if test else 100,epsilon=1.e-11,checks=200 if test else 3200,cap=54000.)
        record.update({'tight_'+k:v for k,v in v.items()})
    print(job,idx,h,sign,u['status'],u['wide_cycles'],time.perf_counter()-start,flush=True)
    l.emit(prefix+str(job),[record])
if __name__=='__main__':run()
