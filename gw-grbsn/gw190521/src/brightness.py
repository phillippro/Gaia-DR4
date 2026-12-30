"""A geometric upper bound on excess flux from an isolated positive-mass lens.
All physical quantities in cgs apart from tabulated distances, speeds and fluxes.
"""
from phot import *
from scipy.optimize import brentq
from scipy.constants import h as h_SI, c as c_SI, k as k_SI, parsec
from scipy.stats import norm
H=h_SI*1.e7; C=c_SI*100; K=k_SI*1.e7
GMS=1.3271244e26
KPC=1.e5*parsec
DA=SET['da_mpc']*1.e3*KPC
W=np.loadtxt(DATA/'responses.csv',skiprows=1,delimiter=',').T
wave=W[0]
NU=C/(wave*1e-7)
TEMP=np.array([15000.,30000.,100000.,300000.,500000.,1.e6,3.e6])
def intensity(T,band='r',host=0.,mw=0.):
    # Liouville invariance of I_nu/nu^3. T is in the source rest frame.
    w=W[BANDS.index(band)+1]
    if host or mw:
        w=w*atten(wave/(1+Z),host)*atten(wave,mw)
    t=np.asarray(T)[...,None]
    return (2*H*NU**3/C**2/np.expm1(H*NU*(1+Z)/(K*t)))@w
def atten(lam,ebv):
    x=1.e3/lam
    y=x-1.82
    a=np.polynomial.polynomial.polyval(y,[1,.17699,-.50447,-.02427,.72085,.01979,-.77530,.32999])
    b=np.polynomial.polynomial.polyval(y,[0,1.41338,2.28305,1.07233,-5.38434,-.62251,5.30260,-2.09002])
    a=np.where(x<1.1,.574*x**1.61,a)
    b=np.where(x<1.1,-.527*x**1.61,b)
    a=np.where(x>=3.3,1.752-.316*x-.104/((x-4.67)**2+.341),a)
    b=np.where(x>=3.3,-3.090+1.825*x+1.206/((x-4.62)**2+.263),b)
    return 10**(-.4*ebv*(3.1*a+b))
def radius(mass=.1,dls=20.):
    return np.sqrt(4*GMS/C**2*mass*dls*KPC)
def capacity(T,band='r',mass=.1,dls=20.,host=0.,mw=0.):
    return 2*np.pi*(radius(mass,dls)/DA)**2*intensity(T,band,host,mw)*1.e29
def invert(excess,b='r',mass=.1,dls=20.,host=0.,mw=0.):
    if excess<=0:return 0.
    return brentq(lambda t:capacity(t,b,mass,dls,host,mw)-excess,500.,1.e13)
def contrast(ev,b,window=(40.,52.),base=(-40.,15.),per_field=None):
    """Convex peak average minus a convex comparison average with identical field weights."""
    f=np.array([x['field'] for x in rows({'catalog':'catalog','difference':'subtracted'}.get(ev.case,'forced')+'.csv')])
    peak=(ev.b==b)&(ev.t>=window[0])&(ev.t<window[1])
    ref=(ev.b==b)&(ev.t>=base[0])&(ev.t<base[1])
    if per_field is not None:peak&=f==per_field
    common=np.intersect1d(f[peak],f[ref])
    peak&=np.isin(f,common);ref&=np.isin(f,common)
    assert peak.any() and ref.any()
    w=peak/ev.e**2;w/=w.sum()
    for field in common:
        x=ref&(f==field)
        w[x]=-w[f==field].sum()*(ev.e[x]**-2)/np.sum(ev.e[x]**-2)
    assert abs(w[w>0].sum()-1)<1e-12 and abs(w[w<0].sum()+1)<1e-12 and abs(w@ev.cal@w)<1e-11
    se=lambda C:np.sqrt(w@C@w)*U
    delta=w@ev.flux*U
    sig=se(ev.C)
    lower=delta-norm.isf(.05)*sig
    rec=dict(case=ev.case,band=b,window='%g..%g'%window,baseline='%g..%g'%base,fields='+'.join(common),
          n_peak=int(peak.sum()),n_base=int(ref.sum()),peak=np.maximum(w,0)@ev.flux*U,
          baseline_flux=-np.minimum(w,0)@ev.flux*U,delta=delta,measurement=se(ev.noise),continuum=se(ev.gp),sigma=sig,
          lower95=lower,T_required=invert(delta,b),T_lower95=invert(lower,b),
          T_lower95_100kpc=invert(lower,b,dls=100),one_MK_fraction=capacity(1e6,b)/delta)
    return rec,w
def ss_max(m=1e8,ledd=1.,eta=.1,r_in=6.):
    # illustrative Newtonian thin disk with zero torque and H plasma
    R=r_in*GMS*m/C**2
    edd=4*np.pi*GMS*m*1.67262192369e-24*C/6.6524587321e-25
    mdot=ledd*edd/(eta*C*C)
    temp=(3*GMS*m*mdot/(8*np.pi*5.670374419e-5*R**3))**.25
    return temp*(6/7)**1.5/7**.25
def main():
    allc=[];tw=[];ref=Event()
    for name in ['base','difference','catalog','prior','rough','matern','rapid','broad','long']:
        ev=ref if name=='base' else Event(name)
        for b in 'rg':
            r,w=contrast(ev,b)
            allc.append(r)
            if name in ('base','difference','rapid'):print(name,b,*[round(r[k],3) for k in ['delta','measurement','continuum','sigma','lower95','T_required','T_lower95']])
            if name=='base':
                for i in np.flatnonzero(w):
                    tw.append(dict(band=b,id=ev.ids[i],day=ev.t[i],flux=ev.flux[i]*U,weight=w[i]))
                for window,base in [((40,52),(-115,-40)),((40,52),(100,182)),((38,55),(-40,15)),((42,50),(-40,15)),((34,60),(-40,15))]:
                    allc.append(contrast(ev,b,window,base)[0])
                for f in ['672','673']:
                    allc.append(contrast(ev,b,per_field=f)[0])
    write('contrasts.csv',allc)
    write('weights.csv',tw)
    r=allc[0]
    result=[]
    for t in TEMP:
        for ebv in [0,.1,.3]:
            for mass,d in [(.1,20.),(.1,100.),(.12,20.),(1.,1.),(26.6,20.)]:
                a=capacity(t,'r',mass,d,host=ebv)
                md=mass*d*r['delta']/a
                re=radius(md,1.)
                result.append(dict(T=t,host_ebv=ebv,mass=mass,dls_kpc=d,r_max=a,max_fraction=a/r['delta'],
                  min_M_kpc=md,min_M_kpc_lower95=md*r['lower95']/r['delta'],min_einstein_cm=re,
                  speed_for_23p9d_kms=(1+Z)*re/(23.9*86400.*1e5),tE_min_300d=(1+Z)*re/(300.*1e5*86400.)))
        print('T',t,'max',round(capacity(t),5),'M_kpc',round(2*r['delta']/capacity(t),2))
    write('bounds.csv',result)
    out=dict(z=Z,DA_Mpc=SET['da_mpc'],RE_cm=radius(),RE_light_days=radius()/C/86400,
            area_sr=2*np.pi*(radius()/DA)**2,T_Newtonian_6rg=ss_max(),T_Newtonian_1p24rg=ss_max(r_in=1.24,eta=.3),
            T_Newtonian_1rg=ss_max(r_in=1.,eta=.057),
            table_tE_observer_days=(1+Z)*radius()/3e7/86400,
            inferred_Md_300=(23.9*86400*3e7/(1+Z)/radius(1.,1.))**2)
    print(out)
    (RES/'geometry.json').write_text(json.dumps(out,indent=2)+'\n')
if __name__=='__main__':main()
