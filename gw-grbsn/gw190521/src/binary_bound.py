"""A conservative mass-ratio and separation independent thermal bound for two lenses.

The sector estimate in Appendix A is implemented in sector.py. We retain
a less restrictive check with partial fractions. The sampled areas and both
inverse-square identities below test the algebra without calibrating it.
"""
from math import pi,sqrt
import json
import numpy as np
from scipy.stats import qmc
from thermal import J,maxF,LEDD
from phot import RES,rows,write
from sector import H,N,scaled_area,moment_bound,certify

def residue_bound(t=1/8,V=5/6):
    if not 0<t<1 or V<=0:raise ValueError
    # Area(E_u) <= 4 sqrt(2) pi V sqrt(u/(1-u^2)).
    # Replace the slowly varying denominator throughout by its value at t.
    return 5**(1/3)*(2*pi*t**(-1/3)+8*sqrt(2)*pi*V*t**(1/6)/sqrt(1-t*t))

def area_bound(t,V=5/6):return 4*sqrt(2)*pi*V*sqrt(t/(1-t*t))

def geometry(q,s):
    if q<=0 or s<=0:raise ValueError
    u=1./(1.+q); v=q/(1.+q)
    a=u**(1/3); b=v**(1/3)
    B=b*np.exp(2j*pi/3*np.arange(3))
    poles=np.r_[0.,s,s*a/(a+B)]
    residues=np.r_[-.5*u,-.5*v,a*B*(a+B)/6]
    return u,v,poles,residues

def shear(z,s,m,n):
    return m/z**2+n/(z-s)**2,-2*(m/z**3+n/(z-s)**3)

def residue_error(q,s):
    m,n,p,r=geometry(q,s)
    rng=np.random.default_rng(401)
    z=s*(rng.normal(size=4096)+1j*rng.normal(size=4096))
    w,d=shear(z,s,m,n)
    a=w*w/d
    b=np.sum(r/(z[:,None]-p),axis=1)
    return float(np.max(np.abs(a-b)/(np.abs(a)+1./s)))

def compare_sector(z, s, m, n, w, d):
    """Evaluate F and its majorant at complex image positions, vectorized."""
    a = m**(1/3)
    B = n**(1/3) * np.exp((2j*pi/3)*np.arange(3))
    poles = s*a/(a+B)
    r = a*np.abs(B*(a+B))/6
    # Choose the cube root for which arg(-B z/[a(z-s)]) is in [-pi/3,pi/3].
    k = np.argmin(np.abs(a*(z-s)[:,None] + z[:,None]*B), axis=1)
    assert np.all(np.abs(np.angle(-B[k]*z/(a*(z-s)))) <= pi/3+1.e-12)
    F = np.abs(w)**1.5 / np.abs(d)
    bound = .75 + r[k]/(np.sqrt(np.abs(w))*np.abs(z-poles[k]))
    return F, bound


def annulus(q,s,t=1/8,power=16,nrep=4):
    # E_t is contained in the union of two disks from the triangle inequality.
    # Integrate in lens-plane polar coordinates in each disk, assigning overlaps
    # to the smaller disk. This resolves the large gradient at a light secondary.
    m,n,p,r=geometry(q,s)
    rr=2*np.array([m,n])/sqrt(1-t)
    vals=[]
    max_sector_ratio=0.
    count=0
    for i in range(nrep):
        val=np.zeros(4)
        for j in range(2):
            unit=qmc.Sobol(2,scramble=True,seed=8700+10*i+j).random_base2(power)
            z=p[j]+np.sqrt(rr[j]*unit[:,0])*np.exp(2j*pi*unit[:,1])
            w,d=shear(z,s,m,n)
            keep=np.abs(1.-np.abs(w)**2)<t
            if not j:keep&=(np.abs(z-p[1])**2>rr[1])
            h=np.abs(w[keep])**2/np.abs(d[keep])
            weight=np.full(len(h),pi*rr[j]/len(z))
            F,cap=compare_sector(z[keep],s,m,n,w[keep],d[keep])
            count+=len(F)
            max_sector_ratio=max(max_sector_ratio,float(np.max(F/cap,initial=0)))
            val+=np.array([weight.sum(),weight@(1./h**2),weight@h,weight@(F**-2)])
        vals.append(val)
    ar,inv,h,new_inv=np.mean(vals,axis=0)
    new_expect=8*pi*(1/sqrt(1-t)-1/sqrt(1+t))
    new_area=scaled_area(t)*sqrt(t)
    assert max_sector_ratio<1. and ar<new_area
    assert abs(new_inv/new_expect-1)<.04
    expect=8*pi*t/(1-t*t)
    V=np.abs(r).sum()
    err=residue_error(q,s)
    assert err<2.e-10 and V<=5/6+1.e-14
    assert ar<area_bound(t,V) and h<2*V*sqrt(pi*ar)
    assert abs(inv/expect-1)<.04,(q,s,inv,expect)
    return dict(q=q,s=s,t=t,residue_error=err,V=V,area=ar,area_bound=area_bound(t,V),
               integral_abs_H=h,int_H_bound=2*V*sqrt(pi*ar),inverse_square=inv,
               expected_inverse_square=expect,relative_error=inv/expect-1,
               sector_area_bound=new_area,sector_inverse_square=new_inv,sector_expected=new_expect,
               sector_relative_error=new_inv/new_expect-1,max_sector_ratio=max_sector_ratio,
               evaluated=count,residue_J43_bound=residue_bound(t,V),J43_bound=moment_bound(),
               per_disk=2**power,scrambles=nrep)
def main():
    # Include both topology transitions of a symmetric binary and one unequal pair.
    cases=[(1.,1./sqrt(2)),(1.,1.),(1.,2.),(.1,1.),(.1,2.51),(.002,.874),(.98,2.51)]
    report=[annulus(q,s,power=20 if s<.8 else (19 if q<.01 else 17)) for q,s in cases]
    write('binary_integrals.csv',report)
    k=moment_bound()
    certified=float(certify())
    assert k<certified<33.45
    ratio=(k/J(4/3))**.75
    f=ratio*maxF(1.e48)
    d=float(rows('contrasts.csv',RES)[0]['delta'])
    out=dict(total_mass_solar=.1,host_separation_kpc=20.,cutoff=H,upper_sum_bins=N,
         residue_only_bound=residue_bound(),max_sector_residue_square_sum=1/24,
         upper_sum_outward=certified,binary_J43_upper=k,point_J43=J(4/3),flux_ceiling_ratio=ratio,
         max_r_1e48=f,max_r_eddington_1e9=ratio*maxF(LEDD*1.e9),required_Liso=1.e48*(d/f)**4)
    (RES/'binary_bound.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out,flush=True)
if __name__=='__main__':main()
