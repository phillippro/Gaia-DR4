"""A second initialization, calendar and observation operator for the first trial of each cell.

The IAS15 library and observation table are common to both paths. This path makes
no calls to the native initial-state, light-time or projection routines.
"""
import sys,math,argparse
import numpy as np
from scipy.optimize import brentq
from scipy.integrate import solve_ivp
import rebound
from shared import ROOT,MJ,SITES,TEST,N,check,jobs,file_for,digest,save,store
from measurements import inputs as make_data
TAU=2.*math.pi
G=TAU**2
V=149597870700./(86400.*365.25)
C=299792458./V
MAS=3600.*180.*1000./math.pi
SELECT=(22201,22221,25201,25221)
def state(b,d,radial,basis):
    los=basis.T@np.r_[b[:2]/MAS,1.]
    n=np.linalg.norm(los)
    axis=los/n
    sky=basis.T@np.r_[b[2:4]*(1.+radial/299792458.)/MAS,0.]
    return np.r_[axis*d,axis*radial/V+d*(sky-axis*(axis@sky))/n]

def wide(p,b,basis,mass):
    """Transport B back to the A reference time by short independent Cartesian ODE solves."""
    r0=MAS/b[10]
    a=state(b,r0,p[2],np.eye(3))
    bref=state(b[5:],r0+p[4],p[2]+p[3],basis)
    tB=-p[4]/C
    # Solve for A at tB. Its position and velocity at t=0 are constrained.
    def rhs(t,y):
        y=y.reshape(2,6)
        ds=y[1,:3]-y[0,:3]
        u=G*ds/np.linalg.norm(ds)**3
        return np.c_[y[:,3:],np.outer([mass[1],-mass[0]],u)].ravel()
    a0=a.copy();a0[:3]+=tB*a0[3:]
    for k in range(5):
        sol=solve_ivp(rhs,(tB,0.),np.r_[a0,bref],method="DOP853",rtol=1.e-13,atol=1.e-14)
        assert sol.success
        A,B=sol.y[:,-1].reshape(2,6)
        err=a-A
        a0+=err
        a0[:3]+=tB*err[3:]
        if max(abs(err))<2.e-9:break
    assert max(abs(a-A))<5.e-8
    return np.average([a,B],axis=0,weights=mass),B-a

def inner(params,period,elapsed,mass):
    # Form the six-dimensional relative primary-minus-secondary state.
    _,ecc,mean,omega,ci,node,_=params
    M=math.remainder(mean+TAU*elapsed/period,TAU)
    E=brentq(lambda z:z-ecc*np.sin(z)-M,-4.,4.,xtol=1.e-15)
    si=math.sqrt(1.-ci*ci)
    plane=np.array([[np.sin(node),np.cos(node),0.],
                    [np.cos(node)*ci,-np.sin(node)*ci,si]])
    sw,cw=np.sin(omega),np.cos(omega)
    rot=np.array([[cw,sw],[-sw,cw]])@plane
    offset=np.array([[np.cos(E)-ecc,np.sin(E)],[-np.sin(E),np.cos(E)]])
    offset[1]*=TAU/period/(1.-ecc*np.cos(E))
    offset[:,1]*=math.sqrt(1.-ecc*ecc)
    return (np.cbrt(mass*period**2)*offset@rot).reshape(2,3)

def initialize(p,b,x,R):
    pa=p[5]/365.25/(1.+p[2]/299792458.)
    pb=p[12]/365.25/(1.+(p[2]+p[3])/299792458.)
    def kratio(m):
        a=np.cbrt((p[0]+m)*pa*pa)
        return TAU*V*a*m/(p[0]+m)/pa*math.sqrt((1.-p[9]**2)/(1.-p[6]**2))-p[11]
    mp=brentq(kratio,0.,1.,xtol=5.e-16)
    m=np.array([p[0],mp,p[1]/MJ,p[18]/MJ,0.])
    pairs=m[:4].reshape(2,2).sum(axis=1)
    center,sep=wide(p,b,R,pairs)
    units=np.empty((5,6))
    for k,(t,u,dt,rot) in enumerate(((p[5:12],pa,0.,np.eye(3)),(p[12:19],pb,p[4]/C,R))):
        rel=(inner(t,u,dt,pairs[k])@rot).ravel()
        middle=sep*(k-pairs[1]/sum(pairs))
        units[k*2]=middle+rel*(m[2*k+1]/pairs[k])
        units[k*2+1]=middle-rel*(m[2*k]/pairs[k])
    # Put host and satellite at the desired relative phase, maintaining their mass center.
    j=1+int(x[0])
    mass=m[j]
    a=np.cbrt(mass*(x[2]/365.25)**2)
    dv=np.r_[x[3:6]*a,x[6:]*TAU*a*365.25/x[2]]
    m[-1]=x[1]/MJ
    m[j]-=m[-1]
    units[-1]=units[j]+m[j]/mass*dv
    units[j]-=m[-1]/mass*dv
    assert np.max(np.abs(m@units))<1.e-9 and min(m)>0.
    return m,units,center

def predict(d,p,b,x):
    R=d["rotation"].reshape(3,3)
    m,units,center=initialize(p,b,x,R)
    sky=d["observations"];rv=d["rv"];n=len(sky)
    events=[]
    for i,r in enumerate(np.r_[sky[:,1],rv[:,2]]):
        B=(i<n and sky[i,0] in (1,3))
        assert B or i>=n or sky[i,0]==0.
        s=(r-p[4]*B/C)/(1.+(p[2]+B*p[3])/299792458.)
        events.append((s,i,r,B))
    span=np.ptp([v[2] for v in events])
    y=np.zeros(len(events));shifts=[];late=[]
    for direction in [-1,1]:
        sim=rebound.Simulation()
        sim.G=G
        sim.integrator="ias15"
        sim.ri_ias15.epsilon=1.e-9
        sim.dt=direction*7.e-5
        for mass,u in zip(m,units):
            sim.add(m=mass,x=u[0],y=u[1],z=u[2],vx=u[3],vy=u[4],vz=u[5])
        order=[e for e in events if (e[0]<0.)==(direction<0)]
        for s,i,t,B in sorted(order,key=lambda r:abs(r[0])):
            if abs(sim.t-s)>1.e-14:sim.integrate(s,exact_finish_time=1)
            a=np.array([h.xyz for h in sim.particles])
            v=np.array([h.vxyz for h in sim.particles])
            for k,w in ([(2,1.-p[19]),(3,p[19])] if B else [(0,1.)]):
                sep=a-a[k]
                dist=np.linalg.norm(sep,axis=1)
                dist[k]=np.inf
                acc=G*((m/dist**3)@sep)
                pos=center[:3]+s*center[3:]+a[k]
                vel=center[3:]+v[k]
                dt=0.
                for step in range(5):
                    pt=pos+(vel+.5*acc*dt)*dt
                    vt=vel+acc*dt
                    r=np.linalg.norm(pt)
                    radial=vt@pt/r
                    rem=s+dt+(r-MAS/b[10])/C-t
                    if abs(rem)<5.e-14:break
                    dt-=rem/(1.+radial/C)
                shifts.append(abs(dt));late.append(abs(rem))
                if i>=n:y[i]=V*radial
                else:
                    if B:pt=R@pt
                    obs=sky[i]
                    y[i]+=w*MAS*(pt[:2]@obs[2:4]+obs[4])/(pt[2]-d["observer"][i,2])
    assert len(shifts)==492 and max(late)<1.e-11
    return y,dict(span_yr=span,max_shift_s=max(shifts)*365.25*86400.,residual_s=max(late)*365.25*86400.)

def run(j,d):
    file=file_for(j,"trajectories")
    states=file_for(j,"states")
    with np.load(states)as z:p=z["p"];b=z["b"];x=z["x"]
    with np.load(file)as z:
        assert digest(states.read_bytes())==str(z["sha"])
        y=z["y5"]
    out=[]
    for i in range(0,4*N,N):
        xx=x[i]
        assert int(xx[0])==SITES[i//(2*N)]and int(xx[2])==TEST[i//N%2]
        pred,tag=predict(d,p[i],b[i],xx)
        delta=abs(pred-y[i])
        assert delta.shape==(357,)
        v=dict(seed=j["seed"],law=j["law"],band=j["band"],host=int(xx[0]),days=int(xx[2]),trial=0,
             sky_mas=max(delta[:221]),rv_ms=max(delta[221:]),**tag)
        print("Independent projection",v,flush=True)
        assert v["sky_mas"]<1.e-3 and v["rv_ms"]<.05
        out.append(v)
    return out

if __name__=="__main__":
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--seeds",type=int,nargs="+",choices=SELECT)
    args=cli.parse_args()
    check()
    d=make_data("g",sky="gpGrid")
    result=[]
    for j in jobs():
        if j["seed"]in (args.seeds or SELECT):
            result.extend(run(j,d))
    if not args.seeds:
        assert len(result)==16
        save("independent",result)
