"""Measure both October spectra without using either October target in a template.

A local conditional velocity estimate, labelled using the early inner orbit.
Repeat the two-speed fit from a coarse grid, verify curvature and a second
optimizer, test additive velocity response in either coordinate, and split
the two nod-pair products of each epoch. No formal information is added
across reductions of the same science files.
"""
from template import *
from copy import copy
from scipy.optimize import minimize
TASKS=[0,1,3,23,4,12,9,15,10,14,11,13,16,17,42,45,48,51,54,57]
def profiles(index,ep):
    spec=designs[index]
    assert not any(k in spec for k in ['inject','omit'])
    tag=spec.get('tag',0);v=spec.get('variant','mixed')
    ratio=spec.get('ratio',.65);velocity=cat if spec.get('source')=='published' else nominal
    data=processed(tag,v,spec.get('threshold',.78))
    train=epochs_to_train(ep,True)
    ids=np.flatnonzero((E==ep)&(ROLE=='B'))
    assert len(train)==17 and len(ids)==2 and set(E[train])==set(range(7))
    assert max(T[train])<min(T[ids])-160
    fits=[]
    for seg in data:
        tm=make_template(seg,train,velocity,ratio,split=spec.get('split',False),reg=spec.get('reg',1.),lowpass=spec.get('lowpass',0.))
        fits.append(Profile(seg,ids,tm,ratio))
    return ids,fits,tag,v
def renew(fits,product=None):
    result=[]
    for g in fits:
        z=copy(g);z.records=[]
        for i,x,y,s,Q,F,G in g.records:
            if product is None or i==product:z.records.append((i,x,y.copy(),s,Q,F,G))
        assert z.records
        result.append(z)
    return result
def displace(fits,d,adj):
    # Numeric response to an imposed displacement of the two fitted
    # velocity components on top of the measured residuals.
    delta=d[0]+np.array([-f,1.-f])*d[1]
    offsets=adj[0]+np.array([-f,1.-f])*adj[1]
    moved=renew(fits)
    for p in moved:
        for (i,x,ry,s,Q,F,G),beta in zip(p.records,p.eval(d,return_scales=True)):
            base=nominal[i]+delta
            def theory(velocity):return beta@np.stack([F(x-velocity[0]),G(x-velocity[1])])*s
            a=theory(base+offsets)-theory(base)
            ry+=a-Q.T@(Q@a)
    return moved
def loss(fits):
    return lambda a:sum(p.eval(a) for p in fits)
def find(fits,guess):
    objective=loss(fits)
    r=minimize(objective,guess,jac='3-point',method='L-BFGS-B',bounds=[(-5,5),(-6,6)],options={'ftol':1.e-13,'gtol':1.e-5,'maxiter':75,'maxls':40})
    if not r.success or max(abs(r.jac))>.003:
        r=minimize(objective,r.x,method='Nelder-Mead',options={'fatol':1.e-9,'xatol':1.e-7,'maxiter':300})
    assert r.success and abs(r.x[0])<4.999 and abs(r.x[1])<5.999,(r.x,r.message)
    return r
def curvature(fun,d,h):
    e=np.eye(2)*h
    a,b=e
    s=fun(d)
    H=np.diag([(fun(d+t)+fun(d-t)-2*s)/h**2 for t in e])
    H[0,1]=H[1,0]=(fun(d+a+b)+fun(d-a-b)-fun(d+a-b)-fun(d-a+b))/(4*h*h)
    G=np.array([(fun(d+t)-fun(d-t))/(2*h) for t in e])
    assert np.linalg.eigvalsh(H).min()>0.
    return np.linalg.inv(H),G
def run(index):
    rows=[]
    for ep in [7,8]:
        ids,F,band,var=profiles(index,ep)
        ref=read(D/('joint_%02d.csv'%index))[ep]
        assert int(ref['epoch'])==ep
        d0=np.array([float(ref['shift']),float(ref['relative'])])
        obj=loss(F)
        np.testing.assert_allclose(obj(d0),float(ref['free_cost']),rtol=1.e-8,atol=1.e-6)
        grid=np.array([(u,v) for u in np.arange(-2.,2.1,.5) for v in np.arange(-4.,4.1,.5)])
        costs=np.array(list(map(obj,grid)))
        top=grid[costs.argmin()]
        pts=[top,d0,np.zeros(2)]
        for i in np.argsort(costs):
            if all(np.linalg.norm(grid[i]-p)>.85 for p in pts):pts.append(grid[i])
            if len(pts)>=5:break
        minima=[find(F,d) for d in pts]
        best=min(minima,key=lambda r:r.fun)
        d=best.x;vv=best.fun
        y=minimize(obj,d,method='Nelder-Mead',options={'fatol':1.e-9,'xatol':1.e-7,'maxiter':300})
        assert y.success and abs(y.fun-vv)<1.e-6
        C,G=curvature(obj,d,.002)
        C0,_=curvature(obj,d,.01)
        other=[z.fun-vv for z in minima if np.linalg.norm(z.x-d)>.20]
        r=dict(epoch=ep,design=index,label=designs[index]['name'],band=band,calibration=var,
             ntrain=17,nproducts=len(ids),common=mu+d[0],relative=REL[ids].mean()+d[1],
             sigma_common=C[0,0]**.5,sigma_relative=C[1,1]**.5,cov=C[0,1],
             hcheck=np.max(abs(C0-C))/np.abs(C).max(),change=np.linalg.norm(d-d0),
             previous_ok=ref['ok'],cost_gain=obj(d0)-vv,method_error=max(abs(y.x-d)),
             gradient=max(abs(C@G)),alternatives=len(other),gap=min(other) if other else '')
        assert abs(obj(d)-vv)<1.e-8 and max(abs(y.x-d))<1.e-4
        p=np.array([find(renew(F,i),d).x for i in ids])
        r.update(nod_common=.5*abs(p[0,0]-p[1,0]),nod_relative=.5*abs(p[0,1]-p[1,1]))
        for i,n in enumerate(['common','relative']):
            step=np.eye(2)[i]*.35
            a,b=[find(displace(F,d,t),d+t).x for t in (step,-step)]
            for j,what in enumerate(['common','relative']):
                r[n+'_to_'+what]=(a[j]-b[j])/.70
                r[n+'_bias_'+what]=.5*(a[j]+b[j])-d[j]
        rows.append(r)
        print(r,flush=True)
    write('late_lines_%02d'%index,rows)
if __name__=='__main__':run(TASKS[int(sys.argv[1])])

