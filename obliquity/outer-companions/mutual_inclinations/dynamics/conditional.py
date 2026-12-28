"""Design sensitivity to a specific surviving companion population.
This is not an estimate of the fraction of obliquities caused by perturbations."""
from physics import *
from scipy.optimize import brentq
from scipy.stats import binom
def cdf(k,probs):
    a=np.zeros(k+1);a[0]=1.
    for x in probs:
        a[1:]=a[1:]*(1.-x)+a[:-1]*x
        a[0]*=1.-x
    return a.sum()
def limit(k,v):
    c=lambda u:cdf(k,u*v)
    return 1. if c(1.)>=.05 else brentq(lambda x: c(x)-.05,0.,1.)
def run():
    assert np.isclose(binom.cdf(4,42,.3),cdf(4,[.3]*42))
    S=by(HERE/'host_limits.csv')
    D=np.load(HERE/'paired.npz')
    T=by(HERE/'stellar.csv','pl_name')
    A=[S[h] for h in D['host']]
    dates=D['period'][:,None,:]; e=D['ecc'][:,None,:]; ms=D['mass'][None,:,None]
    base=D['valid'][:,None,:] & (dates>=2**.5)&(dates<2**2.5)&(ms<=10.)
    hv=lambda k:np.array([float(r[k])for r in A])
    s=np.array([star(T[r['planet']])for r in A]).T[:,:,None,None]
    spin0=np.array([num(r['Pmax_day']) for r in A])[:,None,None]
    funcs=core(s,ms,dates*365.25,e)
    u=eps(funcs,spin0)
    assert np.all(np.sum((u>=1)&base,axis=(1,2))==hv('n_eps_ge1'))
    sep=((s[0]+ms*JUP)/s[0])**(1/3)*(dates*365.25/s[-1])**(2/3)*(1.-e)
    outcomes=hv('motion_flag')
    groups=[]
    for name,elig,extra in [
        ('reference',base&(u>=1),True),
        ('threshold_0.3',base&(u>=.3),True),
        ('half_spin_period',base&(eps(funcs,.5*spin0)>=1),True),
        ('lower_quadrupole',base&(eps(core(s,ms,dates*365.25,e,kq=.003),spin0)>=1),True),
        ('small_mass',base&(u>=1)&(ms<=3),True),
        ('large_mass',base&(u>=1)&(ms>=5),True),
        ('separated',base&(u>=1)&(sep>=5),True),
        ('isolated',base&(u>=1)&(sep>=5),hv('single_no_known_close_planet')>0)]:
        n=elig.sum((1,2)); hits=(elig&D['hit']).sum((1,2))
        for threshold in ([1,32,64,128,256] if name=='reference' else [64]):
            for hi in [True,False]:
                ids=(n>=threshold)&(hv('direct_mass_and_vsini')>0)&((hv('high_angle')>0)==hi)&extra
                k=int(outcomes[ids].sum()); v=hits[ids]/n[ids]
                if name=='reference':
                    assert np.allclose(v,np.array([num(a['conditional_flag'])for a in A])[ids])
                nstar=len(v);upper=limit(k,v)
                line=dict(scenario=name,min_eligible_per_host=threshold,angle='high' if hi else 'low',
                    N=nstar,observed_flags=k,expected_if_every_host=v.sum(),mean_sensitivity=v.mean(),
                    cdf_if_every_host=cdf(k,v),conditional_upper95=upper,
                    hosts=' | '.join(D['host'][ids]))
                groups.append(line)
                if hi:print(name,threshold,nstar,k,round(v.sum(),2),round(upper,4))
    save('conditional.csv',groups)
if __name__=='__main__':run()
