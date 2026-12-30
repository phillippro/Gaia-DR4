"""Independent normalizations and numerical extremizers. Cross-checks require Astropy."""
from feasible import *
from astropy.cosmology import Planck15
from astropy import units as un, constants as con
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import expit

def test_geometry():
    obs=float(rows('contrasts.csv',RES)[0]['delta'])
    # Independent SI flux conversion through luminosity distance and rest frequency.
    da=Planck15.angular_diameter_distance(Z)
    dl=Planck15.luminosity_distance(Z)
    re=(4*con.G*(.1*con.M_sun)*(20*un.kpc)/con.c**2)**.5
    fr=(con.c/(wave*un.nm)*(1+Z)).to('Hz')
    x=(2*con.k_B*fr**2/con.c**2).to(un.J/un.K/un.m**2)
    si_slope=(W[2]@x)*(1+Z)/dl.to(un.m)**2
    kern=numeric(4/3)
    lsi=(4*con.sigma_sb*(obs*un.uJy/si_slope)**4/(re**6*kern**3)).to('erg/s')
    assert abs(lsi.value/minL(obs)-1)<5.e-8
    re2=re.to_value(un.cm)
    assert abs(re2/radius()-1)<2.e-9
    xx=[]
    for r in rows('response.csv'):
        if r['family'] not in ('bb','bbdust'):continue
        T=float(r['parameter']); R=float(r['R_cm'])
        fl=np.pi*(R/DA)**2*1.e29*intensity(T,'r',.1 if r['family']=='bbdust' else 0.,.0115)
        xx.append(abs(fl/U-1.))
    assert max(xx)<.00001
    return dict(luminosity_SI_to_cgs=lsi.value,re_SI_to_cm=re2,
          luminosity_cgs=minL(obs),relative_error=abs(lsi.value/minL(obs)-1),
          n_band_crosschecks=len(xx),max_delta_response=max(xx))
def exact_profile(L):
    # T proportional to (A-1)^(1/3) saturates the Rayleigh-Jeans variational bound.
    # Evaluate the FULL Planck integral on this profile as a lower bound on the
    # supremum, and integrate its bolometric luminosity independently.
    re=radius()
    a=(L/(4*SB*re**2*J(4/3)))**.25
    def values(y):
        u=np.exp(y)
        s=u*np.sqrt(u*u+4)
        k=4/(s*(u*u+2+s))
        t=a*k**(1./3.)
        area=2*np.pi*re**2*u*u
        with np.errstate(over='ignore',under='ignore'):
            flux=area/DA**2*1e29*k*intensity(t)
        return flux,area*4*SB*t**4,area*k*rj()*t/DA**2*1e29
    v=[quad(lambda x:values(x)[j],-65.,40.,points=[0.],epsabs=1e-11,epsrel=1e-9)[0] for j in range(3)]
    assert np.isclose(v[1],L,rtol=1e-7) and np.isclose(v[2],maxF(L),rtol=1e-8)
    assert v[0]<v[2]
    return dict(L=L,planck=v[0],reintegrated=v[1],max_RJ=v[2],ratio=v[0]/v[2])
def limits():
    r=rows('contrasts.csv',RES)[0]
    records=[]
    for key in ['delta','lower95']:
        f=float(r[key])
        for L in [3.e45,1.e46,1.e47,1.e48]:
            md=product(f,L);rmin=radius(md,1.)
            for v in [200.,300.,600.,1000.]:
                for te in [19.6,23.9,33.9]:
                    # General foreground geometry in a flat cosmology with effective
                    # speed in the lens plane, including relative source/observer motion.
                    dr=DA*v*1.e5*te*86400./rmin
                    if dr>=DA*(1+Z):zmax=Z
                    else:zmax=brentq(lambda z:Planck15.comoving_transverse_distance(z).to_value(un.cm)-dr,0.,Z)
                    records.append(dict(case=key,L=L,tE=te,v=v,zmax=zmax,Rmin_source_cm=rmin,
                            min_mass_distance=md,min_v=vmin(f,L,te),recovered_tE_days=rmin*(1+Z)/(v*1.e5*86400.)))
    write('locations.csv',records)

def main():
    checks=test_geometry()
    x=[exact_profile(l) for l in [3e45,1e47,1e48,checks['luminosity_cgs']]]
    write('extremizer.csv',x)
    limits()
    print(checks);print(x[-1])
    (RES/'physical_validation.json').write_text(json.dumps(checks,indent=2)+'\n')
if __name__=='__main__':main()
