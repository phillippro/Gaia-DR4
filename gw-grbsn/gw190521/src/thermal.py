"""Luminosity required of a thermal source given the difference flux of an isolated point lens.

The optical bound follows from B_nu <= 2 nu^2 kT/c^2, followed by Holder with
exponents 4/3 and 4. No assumptions about the radial temperature law or a
sharp edge are required. Apparent isotropic luminosity is in the quasar frame.
"""
from brightness import *
from scipy.special import beta as betafn
from scipy.integrate import quad
from scipy.constants import Stefan_Boltzmann as SB_SI
SB=SB_SI*1.e3
LEDD=4*np.pi*GMS*1.67262192369e-24*C/6.6524587321e-25
def J(p):
    assert .5<p<2.
    return np.pi*2.**(p-1)*betafn(p-.5,2-p)
def numeric(p):
    # Independently integrate in log radius using the rationalized A-1.
    def f(logu):
        u=np.exp(logu)
        s=u*np.sqrt(u*u+4)
        return 2*np.pi*u*u*(4/(s*(u*u+2+s)))**p
    return quad(f,-100,60,epsabs=1e-11,epsrel=1e-11,points=[0])[0]
def rj(b='r',host=0.,mw=0.):
    # units per kelvin, redshift included, before angular factors
    return W[BANDS.index(b)+1]@(2*K*(NU/C)**2/(1+Z)*atten(wave,mw)*atten(wave/(1+Z),host))
def minL(excess,md=2.,band='r',host=0.,mw=0.):
    re=radius(md,1.)
    return 4*SB*(excess*1e-29*DA**2/rj(band,host,mw))**4/(re**6*J(4/3)**3)
def maxF(L,md=2.,band='r',host=0.,mw=0.):
    return (L/minL(1.,md,band,host,mw))**.25
def product(excess,L,band='r'):
    return (minL(excess,1.,band)/L)**(1./3)
def vmin(excess,L,te,b='r'):
    return radius(product(excess,L,b),1.)*(1+Z)/(te*86400.e5)
def main():
    r=rows('contrasts.csv',RES)
    out=[];cr=[]
    for rec in r:
        d=float(rec['delta']);s=float(rec['sigma']);b=rec['band']
        for k,ex in [('measured',d),('low95',max(0.,float(rec['lower95']))),('low3sigma',max(0.,d-3*s))]:
            L=minL(ex,band=b)
            out.append({**{x:rec[x] for x in ['case','band','window','baseline','fields']},'which':k,'contrast':ex,
                  'L_iso_min':L,'over_Edd_1e9':L/(LEDD*1e9),'min_M_kpc_1e47':product(ex,1e47,b),
                  'min_M_kpc_1e48':product(ex,1e48,b),'vmin_kms_1e47_t23p9':vmin(ex,1e47,23.9,b),
                  'vmin_kms_1e48_t23p9':vmin(ex,1e48,23.9,b)})
    write('energy.csv',out)
    d=float(r[0]['delta'])
    for L in [1e45,1e46,LEDD*1e8,1e47,LEDD*1e9,1e48,1e49]:
        for vel in [300.,1000.,2000.]:
            for t in [19.6,23.9,33.9]:
                md=(vel*1e5*t*86400./(1+Z)/radius(1.,1.))**2
                cr.append(dict(L=L,v=vel,tE=t,md=md,delta_max=maxF(L,md),table_max=maxF(L),table_frac=maxF(L)/d,
                     min_v=vmin(d,L,t),min_tE=vmin(d,L,t)*t/vel))
    write('kinematics.csv',cr)
    check={'J1':J(1.),'J1_numeric':numeric(1.),'J43':J(4/3),'J43_numeric':numeric(4/3),
           'SB':SB,'rj':rj(),'LEdd_solar':LEDD,'max_at_1e47':maxF(1e47),
           'max_at_1e48':maxF(1e48),'max_at_1e48_0p1_100':maxF(1e48,10.),
           'max_at_1e48_300_23p9':maxF(1e48,(23.9*86400.*3e7/(1+Z)/radius(1.,1.))**2)}
    assert np.allclose([check['J1'],check['J43']],[numeric(1.),numeric(4/3)],rtol=1e-11)
    (RES/'moments.json').write_text(json.dumps(check,indent=2)+'\n')
    print(json.dumps(check,indent=2))
    for x in out[:2]:print(x)
if __name__=='__main__':main()
