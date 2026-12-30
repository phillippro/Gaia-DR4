"""Propagate Cartesian states using only REBOUND 4, NumPy and the archive.
No project native library, sampler or network access. Grouped observations
are independently sorted, combined and propagated once per direction.
"""
import math,csv,sys
from collections import defaultdict
from pathlib import Path
import numpy as np
import rebound
D=Path(__file__).resolve().parents[1]
H=D/'tables'/'hostlimits'
def collect(file):
    q=defaultdict(list)
    with file.open()as f:
        for t in csv.DictReader(f):q[int(t['job'])].append(t)
    return q
def main():
    sys.path.insert(0,str(D/'scripts'))
    from example_costs import build
    build()
    epoch=collect(H/'direct_states.csv')
    curves=collect(H/'held_predictions.csv')
    cases=collect(D/'results'/'host_examples.csv')
    spectra=collect(H/'held_spectra.csv')
    kpic=D/'inputs'/'kpic_marks.csv'
    with kpic.open()as g:kt=np.array([float(v['mjd_approx'])for v in csv.DictReader(g)])
    with np.load(H/'direct_data.npz',allow_pickle=False)as d:
        t0=float(d['epoch']);ti,tg,tr,bb,scan,pf=[d[k]for k in ('ti','tg','tr','bb','scan','pf')]
        ids=d['ids'];pred=d['pred']
    assert len(ids)==len(epoch)==50
    count=0;err=[];projected=[];vk=[]
    for i,j in enumerate(ids):
        r,=cases[j];q,=spectra[j]
        sim=rebound.Simulation()
        sim.integrator='ias15';sim.G=4*math.pi**2;sim.ri_ias15.epsilon=3.e-12
        for k,state in enumerate(epoch[j]):
            assert k==int(state['order'])
            sim.add(m=float(state['mass']),**{key:float(state[key]) for key in 'x y z vx vy vz'.split()})
        assert sim.N==3+len(r['model'].replace('0',''))
        assert np.linalg.norm([sim.com().x,sim.com().y,sim.com().z])<1.e-10
        pl=float(r['N_plx']);ma=float(r['N_ma'])
        t=np.array([float(d['time'])for d in curves[j]])
        extra=np.r_[kt,float(q['yh'])]
        times=np.unique(np.r_[ti,tr,tg,t,extra])
        z={}
        for sign in (-1,1):
            a=sim.copy();a.dt=sign*.002
            for u in sorted(times[(times-t0)*sign>=0],reverse=sign<0):
                a.integrate((u-t0)/365.25)
                z[u]=np.array([[p.x*pl,p.y*pl,p.vz*149597870700./31557600.]for p in a.particles[:3]])
        v=lambda dates:np.array([z[key]for key in dates])
        xy=v(ti)[:,:,:2]
        rel=xy[np.arange(len(ti)),np.where(bb,1,2)]-xy[:,0]
        al=np.sum(v(tg)[:,0,:2]*scan,axis=-1)+pf*pl
        expected=np.r_[rel.flatten(),al,v(tr)[:,0,2],ma]
        err.append(np.max(abs(expected-pred[i])))
        b=v(extra)[:,1,2]
        vk.append(abs(b[-1]+float(q['gamma'])-float(q['rvh'])))
        vk.append(abs(b[1]-b[0]-float(q['prediction_B'])))
        if len(t):
            count+=len(t)
            a,b,c=np.moveaxis(v(t),1,0)
            test=np.column_stack([a,b,b-a,c-a])
            check=np.array([[float(p[k+'_'+u])for k in ('a','b','rel','c')for u in ('e','n','rv')]for p in curves[j]])
            projected.append(np.max(abs(test-check)))
    assert count==10176 and max(err+vk+projected)<2.e-5
    print('REBOUND',rebound.__version__,'cases',len(err),'future rows',count,'KPIC marks',len(kt))
    print('Max absolute differences (mas or m/s)',max(err),max(vk),max(projected))
if __name__=='__main__':main()
