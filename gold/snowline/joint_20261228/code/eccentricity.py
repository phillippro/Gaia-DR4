"""Reweight the survey and measured-orbit quadratures to Gilbert et al. mass-dependent eccentricity means."""
from likelihood import *
from scipy.special import ndtr
from dataclasses import replace

@lru_cache(None)
def tilt(mu):
    def expectation(k):
        if abs(k)<1.e-4:return .5+k/12-k**3/720
        return -1./np.expm1(-k)-1./k
    return brentq(lambda k:expectation(k)-mu/.9,-100,100)

def weight(c,table,model):
    x=c.q if table=='mass' else c.q/(MS*c.m)
    e=c.e
    tab=read(D/('gilbert_'+table+'.tsv'))
    base=arr(tab,'low')
    col={'lower':'mean_lo75','upper':'mean_hi75'}.get(model,'mean')
    means=arr(tab,col)
    i=np.searchsorted(base,x,side='right')-1
    ok=(i>=0)&(x<float(tab[-1]['high']))
    if model=='mix':
        a=.20;b=.53;s=.12
        n1=-np.expm1(-.5*(.9/a)**2)
        n2=ndtr((.9-b)/s)-ndtr(-b/s)
        m1=(a*np.sqrt(C)*(ndtr(.9/a)-.5)-.9*np.exp(-.5*(.9/a)**2))/n1
        m2=b+s*(np.exp(-.5*(b/s)**2)-np.exp(-.5*((.9-b)/s)**2))/(np.sqrt(C)*n2)
        f=(means[i]-m1)/(m2-m1)
        assert f.min()>0 and f.max()<1
        z=.9*((1-f)*e*np.exp(-.5*(e/a)**2)/(a*a*n1)+f*np.exp(-.5*((e-b)/s)**2)/(np.sqrt(C)*s*n2))
    else:
        k=np.array([tilt(u) for u in means])[i]
        z=np.divide(k,np.expm1(k),out=np.ones_like(k),where=k!=0)*np.exp(k*e/.9)
    return np.where(ok,z,ecc(e,2.))

def modify(d,table,law):
    def reweight(c):
        return replace(c,w=c.w*weight(c,table,law))
    return replace(d,event=reweight(d.event),selection=reweight(d.selection))

def run():
    both=[gdata(draws=128,ecc_power=0.),rdata(draws=128,ecc_power=0.,blocks=2)]
    out=[]
    for table in ('mass','ratio'):
        for law in ('exp','mix','lower','upper'):
            a,b=[Likelihood(modify(d,table,law)) for d in both]
            for model,band in [('fixed','planet'),('small_grains','planet'),('fixed','heavy')]:
                group=Joint(a,b).template(model,band)
                rec=group.report()
                out.append(dict(e_by=table,law=law,**rec,Gaia_doubling=Joint(a).delta(1.),RV_doubling=Joint(b).delta(1.)))
                print(table,law,model,band,round(rec['A'],3),round(rec['doubling'],3),flush=True)
            save(R/'gilbert_checks.csv',out)
if __name__=='__main__':run()
