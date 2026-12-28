"""Independent validation of geometry, rank tests and orbit code."""
from common import *
from astrometry import Orbit
from smc import smc
from arcs import model_inputs
from figures_check import exact_test
from geometry import ratio,med_tilt
from ranks import test,centered
from itertools import permutations
import platform,scipy,matplotlib
def ranks():
    a=[r for r in build_joint() if r['planetary']]
    x=col(a,'abs_lambda');y=col(a,'tilt_min')
    u=centered(x);v=centered(y)
    z=np.array(list(permutations(v)),dtype='int16')
    brute=(abs(z@u)>=abs(v@u)).mean()
    assert brute==exact_test(x,y)['p_exact']==test(x,y)['p_two_sided']
    print('All',math.factorial(len(x)),'permutations agree with both exact recursions',brute,flush=True)
    x=np.array([1.,1.,1.2,2.,3.,4.]);y=np.array([8.,6.,2.,2.,3.,4.]);u=centered(x);v=centered(y)
    brute=np.mean(abs(np.array(list(permutations(v)))@u)>=abs(v@u))
    assert brute==exact_test(x,y)['p_exact']==test(x,y)['p_two_sided']
    for name in ['positive','negative']:
        r=read(R/'node_examples.csv')
        th=actual(col(r,'in_i_chosen'),col(r,'out_i'),col(r,name+'_node_difference'))
        assert np.allclose(th,col(r,name+'_tilt'),rtol=1e-10)
        assert np.isclose(abs(test(th,col(r,'abs_lambda'))['rho']),1)
    print('Exact ties and both node constructions verified',flush=True)
def geom():
    # Direct node average of the axial density, independent numerical quadrature.
    rng=np.random.default_rng(581218);mx=0.;ints=[]
    for i,o,k in zip(rng.random(12),rng.random(12),np.geomspace(.1,10000,12)):
        node=np.linspace(0,2*np.pi,100000,endpoint=False)
        c=i*o+np.sqrt((1-i*i)*(1-o*o))*np.cos(node)
        ref=k*np.mean(np.exp(k*(c-1))+np.exp(-k*(c+1)))/(-np.expm1(-2*k))
        mx=max(mx,abs(ref-ratio(i,o,k)))
    from scipy.integrate import quad
    for i in [0.,.05,.18]:
        for k in [.1,1,10,100,1.e4]:
            ints.append(quad(lambda v:ratio(i,v,k),0,1,epsabs=1e-9)[0])
    assert np.allclose(ints,1) and mx<1e-9
    print('Normalized node likelihood and direct integration agree. Max error',mx,flush=True)
def orbit():
    rng=np.random.default_rng(1627)
    h,r,s,o,p,x=next(a for a in model_inputs() if a[0]=='TOI-1130')
    model=Orbit(s,o)
    target=np.array([2.44,.28,.5,3.8,.4,1.12,2.19])
    P,e,ci,m,mu,w,node=target
    p0,dp,m0,dm=model.conf[:4]
    vec=np.array([[(np.log(P)-p0)/dp,e/.85,(1+ci)/2,(np.log(m)-m0)/dm,(mu+w)/2/np.pi,w/2/np.pi,node/2/np.pi]])
    assert np.allclose(model.convert(vec)[0],target)
    signal=model.signal(vec)[:,0]
    z=signal+rng.normal(size=len(signal))*.75
    receiver=Orbit(s,dict(o,z=z-o['q']@(o['q'].T@z)))
    u,ll,lz,stat=smc(receiver,29463,n=2048,steps=14)
    v=receiver.convert(u);v[:,2]=np.rad2deg(np.arccos(abs(v[:,2])))
    q=np.quantile(v[:,:4],[.025,.5,.975],axis=0)
    print('Injected [years, e, folded i, Jupiter masses]',[P,e,60.,m],flush=True)
    print('Recovered quantiles 2.5 / 50 / 97.5 percent',q,flush=True)
    assert abs(q[1,0]-P)<.2 and abs(q[1,2]-60)<18 and abs(q[1,3]-m)<1.5
    print('Synthetic orbit check passed',flush=True)
if __name__=='__main__':
    print(platform.python_version(),np.__version__,scipy.__version__,matplotlib.__version__,flush=True)
    ranks();geom();orbit()
