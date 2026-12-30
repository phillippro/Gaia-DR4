"""Put one shared physical reflex orbit either on A or on B.

First letter assigns the absolute sky signal. Second letter assigns the
Doppler signal. Only AA and BB are physical. Controls keep all observations,
noise models and normalized priors. All outputs use the positive relative
orbit and its B-equivalent mass fraction, even on A.
"""
from physical_direct import *
import physical_direct as phys
from multibody import ct,ptr,D,fc,P0,MJ,AU,YR,TAU,motion
from functools import lru_cache
alloc=['BB','BA','B0','AA','AB','A0']
patterns=['joint','fixed','nl5X','nl5V','vel','extX']
for opt in patterns:
    for scope in regions:
        for lab in alloc:
            cases[opt+'_'+scope+'_'+lab]=cases[opt]
@lru_cache(None)
def assignedlib():
    p=ct.CDLL(str(D.parent/'lib'/'assigned.so'))
    p.alt_profile.argtypes=[ptr,ptr,ct.c_int,ptr,ct.c_int,ptr,ptr,ptr]
    p.alt_profile.restype=ct.c_double
    return p.alt_profile
class Swap(Conditional):
    def __init__(self,case,law,j=2):
        label,self.assignment=case.rsplit('_',1)
        assert j==2 and self.assignment in alloc
        super().__init__(label,law,j)
        self.h.flag+=256*(self.assignment[0]=='A')
        self.shift[3]=['B','A','0'].index(self.assignment[1])
        self.evaluate=assignedlib()
def native(h,x,w):
    # Convert a canonical B reflex vector into the opposite orbit
    # on A at the original code's different reference time.
    p=w['Pb'];f=w['frac'];m=w['mtot']*MJ-w['mb']
    actual=f*(w['mb']*m*m)**(1./3.)
    t=x.copy()
    t[11:18]=[np.log(p/10.)/np.log(100.),np.log(actual/.03)/np.log(13./.03),
            w['eb']/.8,x[16],x[17],(.5-x[15])%1.,(x[13]+(P0-h.rvb[0][0])/p)%1.]
    return t,actual
def verify():
    rng=np.random.default_rng(29051);rows=[]
    for opt in ['joint','fixed']:
        for tag in ['target','allfraction']:
            base=opt+'_'+tag
            for law in laws:
                a=[Swap(base+'_'+u,law) for u in alloc]
                alt=Conditional(base,law,2)
                h=mb.Shape(opt,law,1)
                assert h.dim==alt.dim and h.intA==(10.,1000.)
                tests=[]
                for _ in range(4000):
                    u=rng.uniform(.01,.99,alt.dim)
                    x=alt.transform(u)
                    d=[m.call(x) for m in a]
                    if min(q for q,_ in d)<-1.e80:continue
                    raw,z=alt.call(x)
                    err=[abs(raw-d[0][0]),max(abs(z-d[0][1]))]
                    for m,(y,p) in zip(a,d):
                        w=dict(zip(m.labels,p));r,q=phys.slow(m,x)
                        err+= [abs(y-q),max(abs(w[g]-r[g]) for g in r)]
                    w=dict(zip(a[3].labels,d[3][1]))
                    v,actual=native(h,x,w);j,p=h.call(v)
                    k=dict(zip(h.labels,p))
                    jac=0. if a[3].local else fc.period('broad',x[11])[1]
                    err+=[abs(j+jac-d[3][0]),abs(k['ma']-actual)]
                    for s,r in [('Pb','Pa'),('alphaB','alphaA'),('Kb','Ka'),('ciB','ciA'),
                                ('east','east'),('north','north'),('La','La'),('chi','chi')]:
                        err.append(abs(w[s]-k[r]))
                    # Verify the relative displacement at fixed parallax at
                    # every imaging and Gaia epoch using two orbital clocks.
                    t=h.z['t']
                    def orb(P,e,c,i,o,g,t):
                        return motion(t,np.array([[P,0.,e,i,0.]]),np.array([[*g,0.,0.]]),
                            np.array([c]),np.array([o]),'E')[0]
                    A=orb(k['Pa'],k['ea'],k['ciA'],v[17],TAU*v[15],
                        [k['Ka']*np.cos(TAU*v[16]),-k['Ka']*np.sin(TAU*v[16])],t-P0)
                    B=orb(w['Pb'],w['eb'],w['ciB'],x[13],TAU*x[17],
                        [w['g0'],w['g1']],t-h.rvb[0][0])
                    clip=np.max(abs(A+B))*w['plx'];err+=[clip]
                    assert clip<1.e-7 and np.isfinite(err).all() and max(err)<3.e-5,(base,law,err)
                    tests.append((max(err),clip))
                    if len(tests)==8:break
                assert len(tests)==8
                row=dict(base=base,law=law,n=len(tests),checks=6*len(tests),maxerror=max(t[0] for t in tests),
                         relative_mas=max(t[1] for t in tests))
                print(row,flush=True);rows.append(row)
    bg.save(H/'check_assignment.csv',rows)
if __name__=='__main__':
    if sys.argv[1]=='check':verify()
    else:
        main.Shape=Swap;main.slow=phys.slow
        s,l=divmod(int(sys.argv[1]),len(laws))
        tags=sys.argv[2].split(',')
        r,i=divmod(s,len(tags))
        for k in range(int(sys.argv[4])):
            main.trial(tags[i],laws[l],2,r*int(sys.argv[4])+k,int(sys.argv[3]))
