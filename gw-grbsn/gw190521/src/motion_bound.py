"""Peak-averaged variant of the thermal inequality for a time-independent source.

The unknown impact parameter is immaterial: it translates the whole map.
Use positive peak weights only. A positive reference contribution is discarded.
"""
from thermal import *
from scipy.special import roots_legendre

def norm_integral(positions,weights,n=128):
    x=np.asarray(positions,float)
    w=np.asarray(weights,float)
    assert (w>0.).all() and np.isclose(w.sum(),1.)
    unique,ix=np.unique(x,return_inverse=True)
    x,w=unique,np.bincount(ix,weights=w)
    # Partition into vertical strips about each lens position. The singularity
    # in each strip is at its own origin. Reflect in the trajectory. In the
    # first quadrant r=(s/(1-s))^(3/2) cancels the r^(-4/3) singularity
    # after including area. Only radial integration limits depend on angle.
    u,v=roots_legendre(n)
    u=(1.+u)/2;v=v/2
    ct=np.cos(u*np.pi*.5)[:,None]
    res=0.
    for j,y in enumerate(x):
        for side in (-1,1):
            z=j+side
            if z<0 or z>=len(x):
                bound=np.ones_like(ct)
            else:
                bound=1./(1.+(2.*ct/abs(x[j]-x[z]))**(2/3))
            s=u[None,:]*bound
            r=(s/(1.-s))**1.5
            k=np.zeros_like(r)
            for m,a in zip(w,x):
                dx=a-y
                d2=np.maximum(r*r+dx*dx-2.*dx*side*r*ct,0.)
                g=np.sqrt(d2*(d2+4.))
                k+=m*4./(g*(d2+2.+g))
            f=1.5*s*s/(1.-s)**4*k**(4/3)
            res+=np.pi*(v@((f*bound)@v))
    return res

def run():
    a=rows('weights.csv',RES)
    t,w=np.array([(float(v['day']),float(v['weight'])) for v in a
                  if v['band']=='r' and float(v['weight'])>0.]).T
    J0=J(4/3)
    assert abs(norm_integral([0.],[1.])-J0)<1.e-10
    assert abs(norm_integral([0.,0.],[.1,.9])-J0)<1.e-10
    # At infinite separation, the pth moments add with weights raised to p.
    asym=np.sum(w**(4/3))*J0
    assert abs(norm_integral(t*1.e6,w)-asym)<1.e-8
    contrast=float(rows('contrasts.csv',RES)[0]['delta'])
    out=[]
    for te in [3.,6.,12.,19.6,23.9,33.50626061086423,33.9,60.,120.,365.]:
        x=(t-t[0])/te
        vals=[norm_integral(x,w,n) for n in [48,96,192,384]]
        delta=abs(vals[-2]/vals[-1]-1.)
        assert asym<vals[-1]<J0 and delta<3.e-6
        r=(vals[-1]/J0)**.75
        ab=maxF(1.e48)*r
        l=minL(contrast)/r**4
        out.append(dict(tE=te,n=len(t),span=t.max()-t.min(),limit_far=asym,J_point=J0,
               J48=vals[0],J96=vals[1],J192=vals[2],J384=vals[3],rel_step=delta,flux_ratio=r,
               Fmax_1e48=ab,L_min=l,V_min_1e48=vmin(contrast/r,1.e48,te)))
        print('tE %.2f ratio %.6f delta %.3g Fmax %.4g Lmin %.4g'%(te,r,delta,ab,l),flush=True)
    write('static_map.csv',out)
if __name__=='__main__':run()
