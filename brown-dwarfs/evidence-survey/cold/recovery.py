"""Short clocks: projection, blind search, A clones and simultaneous orbits.
Use a second, independent noise experiment and all periods on both components.
The 1 Mj and 0.2-fraction injections are stress tests where indicated.
"""
from orbit import *
import geometry as g
from pathlib import Path
g.R=HERE/'recovery'
g.NSS=nss
g.KEYS=list(primary)
def axes(k):
    a,b=ll.SCALES[k]
    return float(ll.GA[systems[k]['a_id']]['parallax']),a*J,b
g.axes=axes
scan_base=g.scans
def scans(k,tags):
    sc=scan_base(k,tags|({'all'}if k=='w30' else set()))
    rows,attrs,rho=sc
    r=np.array(rows)
    # Use unconstrained offsets and motions as in geometry.py. Pre-centering
    # here uses the *same* column span to avoid large constants on wide pairs.
    t,u,v,y,_,_,_,b,_,_,_=r.T
    x=np.c_[u,v,u*t/Y,v*t/Y,b*u,b*v,b*u*t/Y,b*v*t/Y]
    r[:,3]-=x@np.linalg.lstsq(x,y,rcond=None)[0]
    return r,attrs,rho
g.scans=scans
proto=g.columns
def col(key,j,t,u,v,pf,c,degree,condition,angle):
    b=proto(key,j,t,u,v,pf,c,degree,condition,angle)
    if key=='w21' and j==0 and condition:
        x=kepler(t,331.526,.9462,2459962.586-ll.JD)
        b=np.c_[b,u*x[:,0],u*x[:,1],v*x[:,0],v*x[:,1]]
    return b
g.columns=col
g.CLOSE={k for k,x in primary.items() if 'jerk' in x}
class Dual(g.Dual):
    def __init__(self,k,setting,over=5):
        super().__init__(k,setting,over)
        self.meta.update(planet331=int(k=='w21' and 'raw' not in setting))
        g.FRACTIONS=[.003,.01,.03,.1,.2,1./self.MB]
        assert len(set(g.FRACTIONS))==len(g.FRACTIONS)
    def host_signal(self,rng,n):
        U=rng.random((n,7))
        _,_,z=self.signal(U,10.,300.,0)
        return z*(.03/self.MA*(13./.03)**U[:,6,None])
g.Dual=Dual
def compare(setting,keys):
    rows=[]
    for k in keys:
        m=Dual(k,setting);rnd=np.random.default_rng(77284)
        U=rnd.uniform(size=(97,6))
        p,b,z=m.signal(U,10.,300.,1)
        t,a,c=m.signal(U,10.,300.,0)
        assert np.max(abs(t-p))<1.e-10
        wave=m.shape(U[:,1:],p)
        ref=(wave*b[:,None])@m.H.T
        err=np.max(abs(ref-z-c*(b/a)[:,None]))
        assert err<1.e-7 and np.isfinite(m.res).all()
        rows.append(dict(**m.meta,mirror=err))
        print(k,setting,m.meta['err'],err,flush=True)
    ll.write(HERE/f'verify_{setting}.csv',rows)
def main():
    action,v,spec=sys.argv[1:4]
    i=int(os.environ.get('SLURM_ARRAY_TASK_ID',0))
    keys=g.KEYS if spec=='full' else spec.split(',')
    if action=='test':return compare(v.split(',')[i],keys)
    g.run(keys[i%len(keys)],v.split(',')[i//len(keys)],int(sys.argv[4]),int(sys.argv[5]))
if __name__=='__main__':main()
