"""Short perturbations in primary-star images.

Work on the original detector samples, not catalogue positions. Keep
an independent astrometric and colour reference for each component
when checking the parallax difference. Optionally absorb detector
effects that follow the measured projected separation of the pair.
"""
from arc_checks import *
from host_arc import host
from host_detector import baseline_host
from types import SimpleNamespace
def levels(k,kind):
    j=.53 if k.startswith('h23')else .39
    return dict(fixed=(j,0.,0.),optical=(j,.010,.025),wide=(j,.03,.06),
                large=(j*2.,.025,.05),flux=(j,0.,.06),width=(j,.03,0.),
                free=(j,.2,.3))[kind]
def template(code,kind,additional='base',train='all',source=None):
    a=host(code) if source is None else source
    d=SimpleNamespace(arc=a,a=a.a,c=a.c,q=a.c.q)
    r=SimpleNamespace(a=d,first=d.q.first,t=a.t*Y,U=a.U,n=a.n)
    r.all=lambda z:np.add.reduceat(z,r.first,axis=0)
    j,w,s=r.set=levels(code,kind)
    p=a.a
    d.H=p.Jraw;d.y=p.raw;d.db=p.Jz;d.dd=p.Jd+p.r*p.Jz
    d.chi=p.chi
    r.weight=fixed_weights(d)
    r.opt=p.Jraw[:,:,p.f+1]
    r.frac=p.Jraw[:,:,p.f]+d.db*(a.c.r*(p.r*(1.-p.r)))[:,None]
    d.mass=780. if code.startswith('h23')else 178.
    d.orbit=np.array([45.,.5])if d.mass>400. else np.array([90.,.82])
    r.separation=a.c.r.copy()
    r.status=0
    r.design=['p'+str(i) for i in range(d.H.shape[2])]
    def add(X,v,label):
        d.H=np.concatenate([d.H,v[:,:,None]*X[:,None,:]],axis=2)
        r.design.extend(label+str(i)for i in range(X.shape[1]))
    # Compare separate image components, each with its own
    # parallax and colour. Keep the system position defined at
    # component 1 when perturbing only component 2.
    if 'dcolor'in additional:add(d.q.cf[:,None],d.dd,'dc')
    if 'dplx'in additional:add(d.q.pf[:,None],d.dd,'dpi')
    if 'strip'in additional:
        q=d.q
        Z=np.column_stack([q.fov-1.5]+[(q.j==i).astype(float)for i in np.unique(q.j)[1:]]+
                 [(q.row==i).astype(float)for i in np.unique(q.row)[1:]])
        add(Z,d.dd,'strip')
    if 'odd'in additional:
        h=d.q.theta[:,None]*np.array([3.,5.])
        add(np.c_[np.sin(h),np.cos(h)],d.dd,'odd')
    if 'scan'in additional:
        # Detector displacement with generic AL scan orientation.
        h=d.q.theta[:,None]*np.arange(2,9)
        add(np.c_[np.sin(h),np.cos(h)],d.dd,'scan')
    if 'distort'in additional:
        # Odd and even functions of the actual AL separation,
        # allowing a centroid bias as a pair crosses the window.
        # The constant relative AL term is also allowed.
        Z=r.separation/norm(a.ref[:2])
        add(np.polynomial.chebyshev.chebvander(Z,8)[:,[0,2,3,4,5,6,7,8]],d.dd,'distort')
    if 'edge'in additional:
        # Position of the second peak relative to the physical edges.
        x=p.pos+(1.-p.r)*p.dx;mn=p.m-1
        zp=np.c_[x,mn-x]
        Z=np.c_[np.exp(-.8*np.maximum(.0,zp)),np.exp(-.22*np.maximum(.0,zp)**2)]
        add(Z,d.dd,'edge')
    if 'phot'in additional:
        h=d.q.theta[:,None]*np.arange(1,7)
        add(np.c_[np.cos(h),np.sin(h)],r.frac,'flux')
    if 'phase'in additional:
        x=p.pos+(1.-p.r)*p.dx
        h=T*np.c_[x,2.*x,p.pos-p.r*p.dx]
        add(np.c_[np.cos(h),np.sin(h)],d.dd,'phase')
    if 'fluxstate'in additional:
        # Ratios relative to the median measured CCD intensity. Do
        # not use this data-informed variant as discovery evidence.
        x=np.log(np.maximum(.1,p.amp)/np.median(p.amp))
        add(np.c_[x,x*x],r.frac,'fluxchange')
    r.m=d.H.shape[-1]
    r.Z=np.concatenate([d.y[:,:,None],d.H,(d.db-d.dd)[:,:,None],d.dd[:,:,None],
                   d.db[:,:,None]*j,r.opt[:,:,None]*w,r.frac[:,:,None]*s],axis=2)
    z=r.Z
    if 'shape'in additional:
        x=d.db
        z-=x[:,:,None]*(np.einsum('ij,ijk->ik',x,z)/np.sum(x*x,axis=1)[:,None])[:,None,:]
        z[:,:,1+p.pdim1:1+p.num]=0.
        z[:,:,-3]=0.
    r.H=G(r.all((z.transpose(0,2,1)@z)*r.weight[:,None,None]),3)
    if 'shape'in additional:assert np.max(abs(r.H[:,:,-2:].sum(2)))<1.e-5
    return r
def parameters(y):
    # Sandwich uncertainty clustered over visits. The agreement
    # test uses a separate refit without the parallax difference.
    d=y.a
    p=y.r
    st=y.inv@(y.beta.T@y.beta)@y.inv
    ref=d.arc.c.p
    a=d.a
    x=y.cal
    j=a.pdim1
    z=dict(chi=sum(y.H[:,0,0]),projection=-x@y.H[:,1:y.meta,0].sum(0),
           parallax=ref[j+4]+x[j+4],colour=ref[j+5]+x[j+5],se_plx=np.sqrt(max(0.,st[j+4,j+4])),
           min_weight=min(y.r.weight),max_weight=max(y.r.weight))
    for name,label in [('dpi0','dplx'),('dc0','dc')]:
        if name in p.design:
            k=p.design.index(name)
            z[label]=x[k];z['se_'+label]=np.sqrt(max(0.,st[k,k]))
            z['profile_'+label]=np.sqrt(max(0.,y.inv[k,k]))
            if name=='dpi0':
                # Position in the first source is fixed when only
                # source two receives the differential parallax.
                z['pi1']=z['parallax']
                z['pi2']=z['parallax']+x[k]
        else:
            z[label]=z['se_'+label]=z['profile_'+label]=''
            if name=='dpi0':z['pi1']=z['pi2']=z['parallax']
    z['shape']=int(y.rank<y.m)
    return z
def spot(y,k,period,mass,limit):
    M=harmonic(y.t,y.U,1./np.array([period]))
    g,K,V,D=y.b[k]
    H=(M.transpose(0,2,1)@K)@M
    b=-M.transpose(0,2,1)@g
    cap=limit/mass*(mass/J*(np.array([period])/Y)**2)**(1./3.)*y.a.arc.plx
    v,x,gap,it=capped(H,b,cap)
    de,z,zero,raw,shift=y.compare(k,1./period,x[0])
    sol=np.linalg.solve(H[0],b[0])
    p=np.linalg.svd(x[0].reshape(2,2),compute_uv=False)
    return dict(P=period,power=v[0],cap=cap[0],axis=p[0],minor=p[1],
       mass=limit*p[0]/cap[0],free=sol@b[0],free_mass=limit*np.linalg.norm(sol.reshape(2,2),2)/cap[0],
       test=sum(de[~y.keep]),n_test=sum(~y.keep),wins=sum(de[~y.keep]>0.),
       rank=y.rank,extrapolate=int(np.any(shift[~y.keep]>raw[~y.keep])),
       **{'x'+str(i):f for i,f in enumerate(x[0])})
def run_search(tag,code,model,setup,sides,plan,step):
    r=template(code,model,setup)
    stem=f'{code}_{model}_{setup}.csv'
    path=WIN/tag;path.mkdir(exist_ok=True)
    scores=[];visits=[];cal=[];at=[]
    for name,keep in folds(r,'base'if plan=='cal'else plan).items():
        y=Subset(r,'joint',keep)
        label=dict(tag=tag,code=code,model=model,setup=setup,plan=plan,fold=name)
        cal.append(dict(**label,ntrain=y.n,m=y.m,rank=y.rank,**parameters(y)))
        if plan=='cal':continue
        for k in sides:
            mass=[620.,155.,780.][k-1] if code.startswith('h23')else [56.,125.,178.][k-1]
            q=dict(**label,side=k,host=mass)
            for period in (79.5,160.,90.27):
                at.append(dict(**q,**spot(y,k-1,period,mass,13.)))
            if name!='all'and plan=='cv':continue
            for item,delta in select(y,k-1,mass,13.,step,True):
                if item['mode']!='search':continue
                scores.append(dict(**q,**item))
                if name=='all':
                    print(code,model,setup,k,*[round(item[p],5)for p in ('P','power','mass','free_mass')],flush=True)
                    for i,z in enumerate(delta):
                        ix=r.a.q.i==i
                        p=r.a.a
                        visits.append(dict(**q,tid=r.a.q.ids[i],time=r.t[i],fov=int(r.a.q.fov[r.first[i]]),
                            angle=np.rad2deg(np.arctan2(*r.U[i])),gain=z,dist=np.mean(r.separation[ix]),
                            median=np.median(p.amp[ix]),center=np.median((p.pos+(1.-p.r)*p.dx)[ix]),
                            score=np.mean(p.score[ix]),quads=sum(p.chi[ix])))
    save(path/('cal_'+stem),cal)
    if scores:
        save(path/('search_'+stem),scores)
        save(path/('visits_'+stem),visits)
        save(path/('reference_'+stem),at)
if __name__=='__main__':
    tag,codes,models,setups,sides,plan,step=sys.argv[1:8]
    jobs=list(product(codes.split(','),models.split(','),setups.split(',')))
    run_search(tag,*jobs[int(os.getenv('SLURM_ARRAY_TASK_ID',0))],list(map(int,sides.split(','))),plan,int(step))
