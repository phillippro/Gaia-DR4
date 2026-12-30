"""Direct three-body propagation of an archived two-Keplerian CD-35 2722 fit.

Use the deposited 88-day solution from commit fd648c9, not the rounded
values of arXiv v1 or marginal posterior quantiles. Check every original
residual and use the same 23 epoch times as the archived two-signal fit.
The stellar tide, light from the secondaries, oblateness, and relativity
are outside this conditional, point-mass test.
"""
from mutual import *
from itertools import product as cross
from scipy.optimize import least_squares
D=H.parent
OUT=H/'mutual'
def read(f):return list(csv.DictReader((H/f).open()))
def vec(q,k):return np.array([float(r[k]) for r in q])
d=read('updated88.csv')
tt=vec(d,'time');obs=vec(d,'velocity');sig=vec(d,'sd')
p={r['parameter']:float(r['value']) for r in read('updated88_params.csv')}
def elements(p):
    return np.array([[p[k+' '+str(i)] for k in ('Period','Amplitude','Phase','Ecc_sin','Ecc_cos')] for i in (1,2)])
def convert(x):
    P,K,f,l,h=x.T
    e=l*l+h*h
    w=np.arctan2(l,h)
    return P,K,f,e,w
def kep(x,t=tt):
    P,K,f,e,w=convert(x)
    M=TAU*t/P[:,None]+f[:,None]
    E=M.copy()
    for _ in range(14):E-=(E-e[:,None]*np.sin(E)-M)/(1.-e[:,None]*np.cos(E))
    a=1-e*e
    return (K[:,None]*(np.cos(w)[:,None]*a[:,None]*np.cos(E)-
             (np.sin(w)*np.sqrt(a))[:,None]*np.sin(E))/(1.-e[:,None]*np.cos(E))).sum(axis=0)
x0=elements(p)
def chi(pred,jitter=None,y=obs,err=sig):
    if jitter is None:jitter=p['Jitter 1']
    w=1./(err*err+jitter*jitter)
    c=w@(y-pred)/w.sum()
    return np.sum(w*(y-pred-c)**2),c
def initial(x,b=31.,cos1=0.,cos2=0.,node=0.,epsilon=1.e-9):
    """Mass in MJup, angles in radians, position AU and time days."""
    P,K,f,e,w=convert(x)
    si=np.sqrt(1.-np.array([cos1,cos2])**2)
    scales=P*86400.*K*np.sqrt(1.-e*e)/(TAU*AU*si)
    # Find the Jacobi masses backward. The exterior orbit uses the total
    # mass, the interior orbit the mass of B+inner satellite alone.
    ao=(G*b*(P[0]/TAU)**2)**(1./3.);mo=b*scales[0]/ao
    ai=(G*(b-mo)*(P[1]/TAU)**2)**(1./3.);mi=(b-mo)*scales[1]/ai
    assert ao>ai>0. and b>mi+mo
    s=rebound.Simulation();s.G=G;s.integrator='ias15';s.ri_ias15.epsilon=epsilon
    s.add(m=b-mi-mo)
    s.add(m=mi,a=ai,e=e[1],inc=np.arccos(cos2),Omega=node,omega=w[1]+np.pi,M=f[1])
    s.add(m=mo,a=ao,e=e[0],inc=np.arccos(cos1),Omega=0.,omega=w[0]+np.pi,M=f[0])
    s.move_to_com()
    rh=(mi+mo)/(3.*(b-mi-mo))
    hill=(ai+ao)*rh**(1./3.)/2.
    cosmut=cos1*cos2+si[0]*si[1]*np.cos(node)
    v=dict(mass=b,host=b-mi-mo,m_out=mo,m_in=mi,cos1=cos1,cos2=cos2,node=node,
              tilt=np.degrees(np.arccos(np.clip(cosmut,-1.,1.))),a_out=ao,a_in=ai,hill=hill,spacing=(ao-ai)/hill)
    return s,v
def evolve(x,b=31.,cos1=0.,cos2=0.,node=0.,epsilon=1.e-9,yr=1000,t=tt,details=False):
    s,z=initial(x,b,cos1,cos2,node,epsilon)
    ai=z['a_in'];ao=z['a_out'];hill=z['hill']
    ideal=kep(x,t);rv=np.full(len(t),np.nan)
    E0=s.energy();s.exit_min_distance=hill;s.exit_max_distance=20.*ao
    first=-1.;end='end';pair='none';jobs=t if yr==0 else np.r_[t,YR*yr]
    assert t[0]==0. and np.all(np.diff(jobs)>0.)
    for j,stamp in enumerate(jobs):
        if j:
            while True:
                try:s.integrate(stamp)
                except rebound.Encounter:
                    r=pdist(xyz(s));which=['B-in','B-out','in-out'][np.argmin(r)]
                    if first<0.:
                        first=s.t;pair=which;s.exit_min_distance=.00105
                        if min(r)>.00105:continue
                    end='close_'+which
                except rebound.Escape:end='far'
                break
        if end!='end':break
        if j<len(t):rv[j]=s.particles[0].vz*AU/86400.
    de=abs(s.energy()/E0-1.)
    assert de<1.e-4 and abs(ideal[0]-rv[0])<1.e-5
    oi,oo=s.orbits()
    ok=end=='end' and 0.<oi.a<oo.a and max(oi.e,oo.e)<1.
    stable=ok and max(abs(oi.a/ai-1.),abs(oo.a/ao-1.))<.2
    good=np.isfinite(rv).all()
    z.update(years=yr,approach=pair,first_warning_d=first,outcome=end,stop_d=s.t,ordered=int(ok),retained=int(stable),
             afin_in=oi.a,afin_out=oo.a,efin_in=oi.e,efin_out=oo.e,
             energy_drift=de,n_rv=np.isfinite(rv).sum(),rms_dv=np.std(rv-ideal))
    if np.array_equal(t,tt):
        z.update(kepler_chi=chi(ideal)[0],nbody_chi=chi(rv)[0],dchi=chi(rv)[0]-chi(ideal)[0])
    if details:return z,ideal,rv
    return z
def checks():
    t,v,w=np.loadtxt(D/'published.dat').T
    np.testing.assert_allclose(tt,t-t[0],atol=1.e-8)
    np.testing.assert_allclose(v-v.mean(),obs-obs.mean(),atol=1.e-6)
    np.testing.assert_allclose(w,sig,atol=1.e-6)
    err=max(abs(obs-kep(x0)-p['Offset 1']-vec(d,'residual')))
    assert err<1.e-6,err
    # Prove that the two independent constructions agree in the same
    # circular-inner limit with arbitrary orientation and eccentric outer.
    for flip in [False,True]:
        for ci in [0.,-.64]:
            x=x0.copy();x[1,2]+=np.arctan2(*x[1,3:]);x[1,3:]=0.
            c2=-ci if flip else ci
            S,ref=initial(x,31.,ci,c2,float(flip)*np.pi)
            P,K,f,e,w=convert(x)
            a=dict(Pb=P[0],Pin=P[1],mb=31.,frac=ref['m_out']/31.,
                fin=ref['m_in']/31./(1.-ref['m_out']/31.)**(2./3.),
                ciB=ci,phiB=f[0],eb=e[0],g0=K[0]*np.cos(w[0]),g1=-K[0]*np.sin(w[0]),
                gx=K[1]*np.cos(f[1]),gy=-K[1]*np.sin(f[1]))
            T=setup(a,flip)[0]
            for j in range(3):
                for k in ['xyz','vxyz']:
                    np.testing.assert_allclose(getattr(S.particles[j],k),getattr(T.particles[j],k),atol=1.e-9)
            z,_,u=evolve(x0,31.,ci,c2,float(flip)*np.pi,yr=0,details=True)
            f,_,v=evolve(x0,31.,ci,c2,float(flip)*np.pi,1.e-11,yr=0,details=True)
            np.testing.assert_allclose(u,v,atol=2.e-3,rtol=0.,equal_nan=True)
            print('test',flip,ci,'nights',z['n_rv'],'first',z['first_warning_d'],'rms',z['rms_dv'],'dchi',z['dchi'],flush=True)
    print('archive agreement',err,'chi',chi(kep(x0)),flush=True)
def save(label,rows):
    OUT.mkdir(exist_ok=True)
    with (OUT/(label+'.csv')).open('w') as f:
        w=csv.DictWriter(f,list(rows[0]));w.writeheader();w.writerows(rows)
def series(ix,tier,n,yr):
    tic=time.time();samples=[]
    if tier=='co':
        for b,inc,m in cross([23.,31.,39.],[90.,75.,60.,45.,30.,25.],[0,1]):
            c=np.cos(np.radians(inc))
            samples.append((b,c,-c if m else c,m*np.pi))
    elif tier=='angle':
        samples=[(31.,0.,0.,u) for u in np.linspace(0.,TAU,360,endpoint=False)]
    elif tier=='iso':
        from scipy.stats import qmc
        U=qmc.Sobol(4,seed=177316,scramble=True).random_base2(10)
        # Orientation diagnostic only. Uniform cosines and nodal difference.
        # The mass range is a bounded sensitivity test.
        samples=[(23.+16.*z[0],2.*z[1]-1.,2.*z[2]-1.,TAU*z[3]) for z in U]
        samples=[u for u in samples if min(1.-u[1]**2,1.-u[2]**2)>.01]
        samples=[u for u in samples if initial(x0,*u)[1]['host']>u[0]/1.1]
    rows=[];curves=[]
    for i in range(ix*n,min(len(samples),(ix+1)*n)):
        z,a,v=evolve(x0,*samples[i],yr=yr,details=True)
        rows.append(dict(tier=tier,id=i,ntotal=len(samples),**z))
        if tier=='co' and abs(samples[i][1])<1.e-6:
            for j in range(len(tt)):
                curves.append(dict(id=i,t=tt[j],mass=z['mass'],tilt=z['tilt'],measured=obs[j],sd=sig[j],
                         offsetK=chi(a)[1],offsetD=chi(v)[1],VKepler=a[j],Vnbody=v[j]))
        if len(rows)%10==1:print(i,z['outcome'],time.time()-tic,flush=True)
    if rows:save('arch_%s_%02d'%(tier,ix),rows)
    if curves:save('curve_%s_%02d'%(tier,ix),curves)
    print('done',tier,len(rows),len(samples),time.time()-tic)
if __name__=='__main__':
    if sys.argv[1]=='check':checks()
    else:series(int(sys.argv[1]),sys.argv[2],int(sys.argv[3]),int(sys.argv[4]))
