"""Path-independent flux cap for a thermal patch behind a wide binary.

All radii are in total-mass Einstein units. The source can occupy any subset
of the disk, with an arbitrary (possibly diluted) thermal temperature map.
The proof is analytic. Numerical lens maps are separate checks on the scale.
"""
from fractions import Fraction as F
from math import sqrt,asin,pi,isfinite
import argparse,csv
import numpy as np
from scipy.optimize import brentq
from scipy.stats import qmc
from phot import DATA,RES,rows,write
from thermal import J,maxF,radius
from feasible import compact_flux

T=.05
R=.82
RADIAL=1.52
SLOPE=3.2
ANGLE=1.13*pi
TOTAL=26.6
SEP=20.
LO=.00002
CENTRAL=.00026
HI=.00206
MAX_RHO=.003

def certify():
    """Exact rational checks on outward rounding in the geometric proof."""
    m,n=F('.484'),F('.516')
    t=F('.05')
    d,D=F('2.45'),F('2.57')
    a,b=F('.974'),F('1.025')
    # min(m_i), max(m_i) and min |S|, max |S| on |det| < t
    assert m<F(94,194) and n>F(100,194)
    assert a*a<1-t and b*b>1+t
    assert max(1-a,b-1)<=F('.026')
    # r is the distance to the nearer mass. Start with |S| <= 1/r^2.
    upper=F('1.014')
    assert upper**2*a>1
    for next_r in [F('.85'),F('.82')]:
        assert (a-n/(d-upper)**2)*next_r**2>n
        upper=next_r
    h=F('.195')
    assert n/(d-upper)**2<h
    lower=F('.62')
    assert lower**2*(b+h)<m
    src=upper*(F('.026')+h)+n/(d-upper)
    assert src<F('.5') and 2*(F('.5')+F('.003'))<d
    rot=1+m/upper**2-h
    slope=4*a*((a-h)/upper-h/(d-upper))
    assert rot>F('1.52') and slope>F('3.2')
    # Opposite rays have well-separated perpendicular projections when
    # |sin(theta)| and |cos(theta)| both exceed .1.
    assert (D**2+upper**2+D*(upper-lower))**2<61
    assert F('.099')**2 < F('.1')**2*(1-F('.1')**2)
    separation=m*d*2*lower*(2*d*F('.099')-(upper-lower))/61
    assert separation>F('.006')
    # asin .1 <= .1/sqrt(.99) < .101, and pi > 3.14.
    assert F('.101')**2*F('.99')>F('.1')**2
    assert 4*F('.101')<F('.13')*F('3.14')
    assert pi+4*asin(.1)<ANGLE
    assert [float(v) for v in (t,upper,F('1.52'),F('3.2'),F('.003'))]==[T,R,RADIAL,SLOPE,MAX_RHO]
    return dict(max_source_offset=float(src),min_radial_projection_slope=float(rot),
        min_jacobian_slope=float(slope),min_opposite_ray_distance=float(separation),
        max_angle_over_pi=1+4*asin(.1)/pi)

def cap(rho,lum=1.e48):
    if not (0<rho<=MAX_RHO and isfinite(lum) and lum>0.):raise ValueError('Outside certified range')
    width=2*rho/RADIAL
    near=1.5*ANGLE*R*(2/SLOPE)**(1/3)*width**(2/3)
    far=5*pi*rho*rho*T**(-4/3)
    moment=5**(1/3)*(near+far)
    f=maxF(lum,md=TOTAL*SEP)*(moment/J(4/3))**.75
    # A separate simpler upper bound for a uniform-brightness disk.
    mag=5/T+ANGLE*R*width/(pi*rho*rho)
    src=compact_flux(radius(TOTAL,SEP)*rho,lum)
    return dict(rho=rho,L=lum,near=near,far=far,J_cap=moment,thermal_ujy=f,
            uniform_A_cap=mag,source_ujy=src,uniform_excess_ujy=(mag-1.)*src)

def centers():
    """Profiles through critical images. Reflect the second component when needed."""
    for q,s in [(.94,2.45),(.94,2.57),(.98,2.51),(1.,2.45),(1.,2.57)]:
        for side in ([1,-1] if q<1 else [1]):
            m=(1. if side==1 else q)/(1.+q)
            n=1.-m
            for theta in [0.,pi/4.,pi/2.,pi]:
                direction=np.exp(1j*theta)
                def det(r):
                    z=r*direction
                    return 1.-abs(m/z**2+n/(z-s)**2)**2
                r=brentq(det,.61,.84,xtol=1.e-14)
                z=r*direction
                w=z-(m/z+n/(z-s)).conjugate()
                assert abs(det(r))<2.e-13 and abs(w)<.5
                y=side*(w-n*s)
                for rho in [CENTRAL,HI]:
                    yield dict(q=q,s=s,side=side,angle=theta,radial=r,rho=rho,x=y.real,y=y.imag)

def compute():
    """Optional, requires VBMicrolensing. The map test uses its point-source
    solver at scrambled points. The uniform mean uses a contour calculation.
    No sampling result is used to choose the analytic bound.
    """
    from VBMicrolensing import VBMicrolensing
    v=VBMicrolensing()
    v.Tol=1.e-5
    v.RelTol=1.e-7
    records=[]
    for i,c in enumerate(centers()):
        q,s,x,y,rho=[c[k] for k in ('q','s','x','y','rho')]
        uniform=v.BinaryMag(s,q,x,y,rho,1.e-5)
        assert 1.<uniform<cap(rho)['uniform_A_cap']
        for j in range(4):
            seed=33700+4*i+j
            u=qmc.Sobol(d=2,scramble=True,seed=seed).random_base2(12)
            z=x+1j*y+rho*np.sqrt(u[:,0])*np.exp(2j*pi*u[:,1])
            a=np.fromiter((v.BinaryMag0(s,q,x0,y0) for x0,y0 in zip(z.real,z.imag)),float,len(z))
            assert np.isfinite(a).all() and np.min(a)>.9999
            moment=pi*rho**2*np.mean(np.maximum(a-1.,0.)**(4./3))
            records.append(dict(**c,uniform=uniform,seed=seed,n=len(z),mean_A=a.mean(),
                           max_A=a.max(),disk_moment=moment))
        if i%8==7:print('Completed',i+1,'disk centers and sizes',flush=True)
    with (DATA/'binary_support_checks.csv').open('w',newline='') as fp:
        w=csv.DictWriter(fp,list(records[0]),lineterminator='\n')
        w.writeheader()
        w.writerows(records)

def report():
    print('Geometry',certify(),flush=True)
    numbers=[]
    obs=float(rows('contrasts.csv',RES)[0]['delta'])
    for rho in (LO,CENTRAL,HI,MAX_RHO):
        limits=cap(rho)
        limits['mass_at_20kpc']=TOTAL*(obs/limits['thermal_ujy'])**(4/3)
        limits['lum_needed']=1.e48*(obs/limits['thermal_ujy'])**4
        numbers.append(limits)
    write('binary_support.csv',numbers)
    records=rows('binary_support_checks.csv')
    assert len(records)==256 and len({r['seed'] for r in records})==256
    out=[]
    for i,c in enumerate(centers()):
        x=records[4*i:4*i+4]
        for j,row in enumerate(x):
            for name,val in c.items():assert abs(float(row[name])-val)<1.e-11
            assert int(row['n'])==4096 and int(row['seed'])==33700+4*i+j
        selected=lambda k:np.array([float(r[k]) for r in x])
        v=selected('uniform')[0]
        mean=selected('mean_A').mean()
        obs=selected('disk_moment')
        limit=cap(c['rho'])
        assert 1.<v<limit['uniform_A_cap'] and 0.<obs.mean()<limit['J_cap']
        out.append(dict(**c,A_contour=v,A_sampled=mean,mean_relative=mean/v-1.,
                    uniform_ratio=v/limit['uniform_A_cap'],J_est=obs.mean(),
                    J_min=obs.min(),J_max=obs.max(),J_ratio=obs.mean()/limit['J_cap']))
    write('binary_support_numerics.csv',out)
    for k in ('mean_relative','uniform_ratio','J_ratio'):
        x=np.abs([r[k] for r in out])
        print(k,'median',np.median(x),'max',x.max(),flush=True)

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--compute',action='store_true')
    if parser.parse_args().compute:compute()
    report()
