"""Flux variability in Gaia images of the J1316 stellar pair.

At each visit move the light fraction, not the components. In all
orbits the reference light fraction is the time-independent parameter.
Brightness on an individual CCD remains a profiled scale, and the Gaia
photometry is used as a template only.
"""
from arc_limit import *
from empirical_arc import skyfit
from psf_pair import spline_eval
from types import MethodType
from itertools import product
def modulation(a,shape):
    table={int(x['tid']):x for x in rd(WIN/'rotation_index.csv')}
    ids=a.obs.ids
    times=np.array([float(table[j]['day'])for j in ids])
    assert max(abs(a.obs.day-times[a.obs.i]))*86400.<34.
    if shape=='none':return np.zeros(len(a.obs.t))
    return np.array([float(table[j][shape])for j in ids])[a.obs.i]
def light(self,pos,d,r,w,full=True):
    k=np.exp(-w[:,None])
    X=(self.grid-pos[:,None]+r*d[:,None])*k
    Y=X-d[:,None]*k
    a,da=spline_eval(self.profile,X)
    b,db=spline_eval(self.profile,Y)
    inv=1./(1.+self.delta[:,None])
    f=(r+self.lam*self.delta[:,None])*inv
    assert f.min()>0. and f.max()<1.
    P=(1.-f)*a+f*b
    H=-((1.-f)*da+f*db)*k
    if not full:return P,H
    D=((1.-f)*r*da-f*(1.-r)*db)*k
    Q=r*(1.-r)*(inv*(b-a)-d[:,None]*H)
    W=-((1.-f)*da*X+f*db*Y)
    return P,H,D,Q,W
def configure(code,shape,lam):
    a,p=skyfit(code)
    old=a.score.copy()
    a.delta=np.zeros(len(a.obs.t))
    a.lam=lam
    a.template=MethodType(light,a)
    a.residual(p);test=np.max(abs(old-a.score))
    assert test<1.e-6
    delta=modulation(a,shape)
    a.delta=delta
    # Refit with one polynomial state for each light hypothesis.
    # Keep the same physical ratio and profile bounds as previously.
    lo=np.r_[a.bounds[0],np.full(a.nf,-np.inf)]
    hi=np.r_[a.bounds[1],np.full(a.nf,np.inf)]
    if len(lo)!=len(p):lo,hi=a.bounds
    res=least_squares(a.residual,p,jac=a.jac,bounds=(lo,hi),x_scale='jac',max_nfev=120,ftol=5.e-11,xtol=1.e-10)
    assert res.status>0,(code,shape,lam,res.message)
    v=res.x;a.residual(v)
    err=a.verify_absolute(v)
    return a,v,dict(check=test,jacobian=err,steps=res.nfev,improvement=old.sum()-a.score.sum())
def empirical(code,shape,lam,form='common'):
    a,p,meta=configure(code,shape,lam)
    arc=Empirical(code,form,external=('a33',a,p,20.715,1.60))
    return arc,meta
def fit_direct(code,shape,lam):
    arc,meta=empirical(code,shape,lam)
    a=arc.a
    d=Detector(code,arc=arc)
    z=Depth(arc,.6).fit()
    start=d.nominal(z.x)
    r=d.fit(start);info=d.info(r)
    assert int(r.status)>0,(r.message,r.nfev)
    trans=d.dx*(lam-d.r)*d.a.delta/(1.+d.a.delta)
    meta.update(info)
    meta.update(low=np.min(d.a.delta),high=np.max(d.a.delta),rms=np.std(d.a.delta),
              rms_AL_mas=np.std(trans),max_AL_mas=np.max(abs(trans)),error=arc.c.err)
    return d,r.x,meta
def scan(d,case,lim,rep):
    r=Residual(d,case)
    g=np.linspace(1./300.,2.,int(np.ptp(r.t)*(2.-1./300.)*8.)+1)
    mass=d.mass*d.p[6]
    seed=zlib.crc32(f'rotation23_{case}_2'.encode())
    z=constrained(r,1,g,mass,lim,5.,3.,rep,seed)
    use=np.array([90.27,90.88918,89.6637,365.25/4.,62.64,117.35,1.03011357534,1.03026035])
    b,K,V,D=r.b[1];H,M=basis(r,1,1./use)
    cap=lim/mass*(mass/J*(use/Y)**2)**(1./3.)*d.arc.plx
    power,x,err,it=capped(H,-M@b,cap)
    fixed=[]
    for j,p in enumerate(use):
        a=np.linalg.svd(x[j].reshape(2,2),compute_uv=False)
        fixed.append(dict(P=p,power=power[j],axis=a[0],cap=cap[j],mass=a[0]*lim/cap[j],gap=err[j]))
    return z,fixed
def initial(tag,code,shape,lam):
    a=WIN/tag;a.mkdir(exist_ok=True)
    d,x,m=fit_direct(code,shape,lam)
    name=f'{code}_{shape}_{lam:g}'
    meta=dict(tag=tag,code=code,shape=shape,lam=lam)
    print(name,*[round(m[k],6)for k in ('improvement','loss','mass','F','period','plx','rms_AL_mas','verify','error')],flush=True)
    save(a/f'fit_{name}.csv',[dict(**meta,**m)])
    q=d.q
    g=np.add.reduceat(d.L,q.first)
    rows=[dict(**meta,tid=tid,t=d.arc.t[i],gain=g[i],dal=d.dx[q.first[i]],theta=q.theta[q.first[i]],
          delta=d.a.delta[q.first[i]],ccds=sum(q.i==i))for i,tid in enumerate(q.ids)]
    save(a/f'vis_{name}.csv',rows)
    np.savez_compressed(a/f'variable_{name}.npz',p=x,poly=d.c.p,ids=q.tid,score=d.L,b=d.B,dx=d.dx,orbit=d.orbit)
def full_traces(tag,orig,code,shape,lam,cases,num):
    arc,meta=empirical(code,shape,lam)
    d=Detector(code,arc=arc)
    name=f'{code}_{shape}_{lam:g}'
    with np.load(WIN/orig/f'variable_{name}.npz')as h:
        d.loss(h['p'])
        assert np.array_equal(d.q.tid,h['ids'])and np.max(abs(d.L-h['score']))<2.e-6
    out=WIN/tag;out.mkdir(exist_ok=True)
    v=[];f=[]
    for case in cases.split(','):
        lab=dict(tag=tag,code=code,shape=shape,lam=lam,case=case)
        z,ref=scan(d,case,13.,num)
        v.append(dict(**lab,**z))
        f.extend(dict(**lab,**m)for m in ref)
        print(name,case,z['P'],z['power'],z['tail'],ref[0]['power'],flush=True)
    save(out/f'search_{name}.csv',v);save(out/f'fixed_{name}.csv',f)
def args(codes,shapes,lams):
    return [(c,f,float(v))for c in codes.split(',')for f in shapes.split(',')for v in lams.split(',')if f!='none'or float(v)==0.]
if __name__=='__main__':
    cmd,tag,codes,shapes,lams=sys.argv[1:6]
    jobs=args(codes,shapes,lams)
    rep,j=divmod(int(os.getenv('SLURM_ARRAY_TASK_ID',0)),len(jobs))
    code,shape,lam=jobs[j]
    if cmd=='fit':initial(tag,code,shape,lam)
    elif cmd=='cap':full_traces(tag,sys.argv[6],code,shape,lam,sys.argv[7],int(sys.argv[8]))
    else:raise ValueError(cmd)
