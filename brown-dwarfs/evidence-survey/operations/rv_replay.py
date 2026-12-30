"""Independent reconstruction of the first eight posterior orbits from
each set. Needs REBOUND 4, NumPy and SciPy, no project native library.
"""
from pathlib import Path
import math,numpy as np,rebound
from scipy.optimize import brentq
D=Path(__file__).resolve().parents[1]
MJ=1047.35
def simulate(q,epoch,reference,times):
    ma,mb,mc,pl=q[12:16]
    mb/=MJ;mc/=MJ
    def physical(s):return s[[0,1,4,2,3,5]]/[pl,pl,1.,pl,pl,1.]
    # The stored wide displacement is relative to A's subsystem.
    b=physical(q[:6]);c=physical(q[6:12])
    initial=[(ma,np.zeros(6)),(mb,b),(mc,c)]
    if len(q)==23:
        logp,logm,e,ci,node,omega,M=q[16:]
        mu=math.exp(logm)/MJ
        period=math.exp(logp)
        phase=(M+math.tau*(epoch-reference)/period+math.pi)%math.tau-math.pi
        E=brentq(lambda u:u-e*math.sin(u)-phase,-4.5,4.5,xtol=1.e-14)
        basis=np.array([[math.sin(node),math.cos(node),0.],
                        [ci*math.cos(node),-ci*math.sin(node),math.sqrt(1.-ci*ci)]])
        rot=np.array([[math.cos(omega),math.sin(omega)],[-math.sin(omega),math.cos(omega)]])@basis
        axis=(ma*(period/365.25)**2)**(1./3.)
        pos=np.array([math.cos(E)-e,math.sqrt(1.-e**2)*math.sin(E)])@rot*axis
        vel=np.array([-math.sin(E),math.sqrt(1.-e**2)*math.cos(E)])@rot*(axis*math.tau*365.25/(period*(1.-e*math.cos(E))))
        u=np.r_[pos,vel]
        initial[0]=(ma-mu,-(mu/ma)*u)
        initial.append((mu,((ma-mu)/ma)*u))
    sim=rebound.Simulation();sim.G=math.tau**2;sim.integrator='ias15';sim.ri_ias15.epsilon=1.e-11
    for mass,y in initial:
        sim.add(m=mass,x=y[0],y=y[1],z=y[2],vx=y[3],vy=y[4],vz=y[5])
    sim.move_to_com();sim.dt=.002
    rv=[]
    for t in times:
        sim.integrate((t-epoch)/365.25)
        rv.append(sim.particles[1].vz*149597870700./31557600.)
    return np.array(rv)
if __name__=='__main__':
    errs=[]
    for j in range(8):
        with np.load(D/'tables'/'hostlimits'/f'rv_run_{j}.npz',allow_pickle=False)as f:
            for i,q in enumerate(f['states']):
                v=simulate(q,float(f['osculation']),float(f['mean_anomaly_epoch']),f['epochs'])
                errs.append(np.max(abs(v-f['direct'][i])))
    assert len(errs)==64 and max(errs)<1.e-4
    print('Velocity controls',len(errs),'max error in m/s',max(errs))
