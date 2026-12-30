"""One epoch of consistent Cartesian initial conditions and short IAS15 diagnostics."""
import rebound,time,sys,warnings
from draws import *
TAU=2*np.pi
def relative(x,m,dt,side):
    # A companion orbits the primary with positive displacement.
    # A satellite relative to B has the opposite displacement from B's positive reflex.
    P=np.exp(x[0]);f,e,co,Om,w,l=x[1:]
    a=(m*(P/YR)**2)**(1./3.)
    state0=state([a,e,np.arccos(co),w,Om,l],m,1.,dt)
    sign=1 if side=='A' else -1
    return state0[[0,1,4,2,3,5]]*sign
def initialize(m,x,h,epsilon=1.e-9):
    """Masses are total side masses. Split them without changing the outer orbit."""
    w=x[:m.nw]
    b,c,ma,mb,mc,plx=unp(w);mb/=MJ;mc/=MJ
    total=ma+mb+mc
    centerA=-mb/total*b
    centerB=(ma+mc)/total*b
    out={'A':[ma,centerA.copy()],'B':[mb,centerB.copy()]}
    check=[]
    if c is not None:
        out['c']=[mc,centerA+ma/(ma+mc)*c]
        out['A'][1]-=mc/(ma+mc)*c
        check.append(('c','A',0.))
    kids=[]
    for j,t in enumerate(h):
        i=m.nw+7*j;o=x[i:i+7]
        mass=ma if t=='A' else mb
        mk=np.exp(o[1])/MJ if t=='A' else np.exp(o[1])*mass
        diff=relative(o,mass,m.t0-m.ref,t)
        out[t][0]-=mk;out[t][1]-=diff*mk/mass
        kids.append((t+str(j),t,mk,diff))
    for key,t,mk,diff in kids:
        out[key]=[mk,out[t][1]+diff]
        check.append((key,t,0.))
    assert out['A'][0]>.2 and out['B'][0]>0.
    # Verify the observable identity at the osculation epoch.
    obs=predict(m,x,h,[m.t0])
    for i,key in enumerate(('A','B')):
        a=out[key][1]
        assert np.allclose(obs[i+1][0],[plx*a[0],plx*a[1],AU/(86400*YR)*a[-1]],rtol=1.e-9,atol=1.e-7)
    assert np.linalg.norm(sum([p*mk for mk,p in out.values()]))<1.e-10
    S=rebound.Simulation();S.G=TAU**2;S.integrator='ias15';S.ri_ias15.epsilon=epsilon
    for key,(mk,s) in out.items():
        S.add(m=mk,x=s[0],y=s[1],z=s[2],vx=s[3],vy=s[4],vz=s[5],hash=key)
    S.move_to_com()
    return S,check,total
def run_one(m,x,h,meta,cycles=3,epsilon=1.e-9,checks=96,cap=15000.):
    s,check,total=initialize(m,x,h,epsilon)
    energy=s.energy()
    outer=np.sqrt(meta[0]**3/total)
    period=meta[8:8+3*len(h):3]/YR if h else np.array([outer])
    inner=min(period)
    # Usually three outer periastra. Limit rare short-period posterior draws.
    years=min(outer*cycles,inner*cap)
    s.exit_min_distance=.00072 if 'B' in h else .0047
    s.exit_max_distance=max(200.,8.*meta[0]);s.dt=inner*.01
    particles=s.particles
    # The motion of the visible star or BD around its own subsystem is never used
    # as the velocity of the whole subsystem in an outer two-body diagnostic.
    children=[k for k,t,_ in check if k!='c']
    Aa=['A']+[k for k in children if k.startswith('A')]
    Bb=['B']+[k for k in children if k.startswith('B')]
    labels=Aa+(['c'] if m.known else [])+Bb
    obj=[particles[k] for k in labels]
    mass=np.array([p.m for p in obj])
    def com(keys):
        u=mass*np.isin(labels,keys)
        return u/u.sum(),u.sum()
    pairs=[([k],[t],k,t) for k,t,_ in check if k!='c']
    if m.known:pairs.append((['c'],Aa,'c','A'))
    pairs+=[(Bb,Aa+(['c'] if m.known else []),'B','A')]
    W=np.array([com(child)[0]-com(host)[0] for child,host,_,_ in pairs])
    mu=np.array([com(child)[1]+com(host)[1] for child,host,_,_ in pairs])*s.G
    def elements():
        data=np.array([[p.x,p.y,p.z,p.vx,p.vy,p.vz] for p in obj])
        rel=W@data;r=rel[:,:3];v=rel[:,3:]
        rr=np.sum(r*r,axis=1);vv=np.sum(v*v,axis=1);rv=np.sum(r*v,axis=1)
        inv=2./np.sqrt(rr)-vv/mu
        ecc=np.sqrt(np.maximum(0.,1.-inv*(rr*vv-rv*rv)/mu))
        return 1./inv,ecc
    init,ec=elements()
    assert np.isclose(init[-1],meta[0],rtol=1.e-8)
    result='retained';event='';max_drift=0.;min_peri=np.inf;visits=0
    try:
        for t in np.linspace(0.,years,checks+1):
            if t>0.:s.integrate(t)
            visits+=1
            aval,evals=elements()
            for j,(_,_,k,host) in enumerate(pairs):
                a,e=aval[j],evals[j]
                if not 0.<a or not 0.<=e<1.:
                    result='unbound';event=k;break
                width=abs(a/init[j]-1.)
                max_drift=max(max_drift,width)
                if a/init[j]<.5 or a/init[j]>2.:
                    result='large_change';event=k;break
                d=a*(1.-e)
                min_peri=min(min_peri,d)
                if d<(.00072 if host=='B' else .0047):result='pericentre';event=k;break
            if result!='retained':break
    except rebound.Escape:result='escape'
    except rebound.Encounter:result='close'
    return dict(status=result,event=event,wide_yr=outer,planned_yr=years,integrated_yr=abs(s.t),partial_span=years<cycles*outer-1.e-6,
                inner_cycles=abs(s.t)/inner,wide_cycles=abs(s.t)/outer,max_change=max_drift,min_peri=min_peri,
                de=abs((s.energy()-energy)/energy),visits=visits,epsilon=epsilon)
def survey(i,n=128):
    start=time.time()
    k=IDS[i%6];model=i//6+1;folder='science';folders=('main','slice')
    if i>=24:k='206893';model=[0,2,3][i-24];folders=('fixed',) if i>24 else folders;folder='fixed' if i>24 else 'science'
    X,M,w,z,_,_=load(k,model,folders);m=Model(k);h=HOSTS[model]
    rng=np.random.default_rng(239011+i)
    pick=rng.choice(len(X),p=w,size=n,replace=True)
    vals=[orbit_values(X,M,h,m.nw,l) for l in range(len(h))]
    rows=[]
    for j,r in enumerate(pick):
        u=dict(hd=k,model=model,case=folder,sample=j,index=r,a=M[r,0],e=M[r,1],mb=M[r,5])
        for tag,v in enumerate(vals):
            u.update({key+str(tag):v[key][r] for key in ('p','m','a','e','K','apo','limit')})
        base=run_one(m,X[r],h,M[r])
        u.update(base)
        if j<4:
            test=run_one(m,X[r],h,M[r],epsilon=1.e-11)
            u.update(refined=test['status'],refined_de=test['de'])
        rows.append(u)
        if j%16==0:print(i,k,model,j,int(time.time()-start),base['status'],base['de'],flush=True)
    write('stability_'+str(i),rows)
    print('DONE',rebound.__version__,k,model,folder,len(rows),sum(r['status']=='retained' for r in rows),round(time.time()-start,2))
if __name__=='__main__':survey(*[int(q) for q in sys.argv[1:]])

