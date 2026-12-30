"""Kinematic checks independent of a period search.

For a bound Kepler orbit the parabolic transfer time for the same endpoints
is a lower bound on the flight time. The semiperimeter s is at least the
chord length d. Therefore
  dt >= sqrt(2)/(3 sqrt(mu)) [s^(3/2) - (s-d)^(3/2)]
     >= sqrt(2)/(3 sqrt(mu)) d^(3/2).
See https://people.unipi.it/tommei/wp-content/uploads/sites/124/2019/04/spacemechanics.pdf#page=127
The same bound applies to the projected chord and any subinterval.
For a wide binary use the measured scale to bound its escape speed.
"""
from robust_summary import *
import math
MJ=1047.35
def chord(m,t):return (4.5*math.tau**2*m*(t/365.25)**2)**(1/3)
def envelope(dt,parallax,min_wide,star_lo,star_hi,b_hi=125.,q=.10,nplan=1,pl_hi=13.):
    pmass=pl_hi/MJ
    mt=star_hi+b_hi/MJ+nplan*pmass
    total=chord(mt,dt)
    mind=min_wide/parallax-total
    wide=total
    if mind>0:wide=min(wide,math.sqrt(2.*math.tau**2*mt/mind)*dt/365.25)
    # B is the entire inner mass. Use q=0.10 of total as a looser
    # limit than q=0.10 of the primary. The planet term is maximized
    # at minimum stellar mass in a two-body orbit.
    b=q*chord(b_hi/MJ,dt)
    a=nplan*pmass/star_lo*chord(star_lo,dt)
    return dict(parallax_max=parallax,min_initial_mas=min_wide,dt_max=dt,star_lo=star_lo,star_hi=star_hi,
        Bmax=b_hi,qmax=q,nmax=nplan,Amax=pl_hi,wide_max=wide*parallax,A_max=a*parallax,
        B_max=b*parallax,total_max=(wide+b+a)*parallax)
def test():
    import numpy as np
    rng=np.random.default_rng(477666)
    e=1-rng.random(200000)**3
    m=rng.random(len(e))*np.pi*2
    h=10.**rng.uniform(-6,.49,len(e))
    # Stable form of both Keplerian elapsed time and sky-plane chord.
    d=2*np.sin(h)*np.sqrt(1-(e*np.cos(m))**2)
    t=2*(h-e*np.cos(m)*np.sin(h))
    ratio=d/(4.5*t*t)**(1/3)
    assert min(t)>0 and max(ratio)<1.+1.e-9
    return max(ratio)
def run():
    worst=test()
    path='gravity/astrometry/'
    a,b=[read(path+'quality_'+k+'.csv')[0] for k in ['59802','59804']]
    x,y=[read(path+'exposures_'+k+'.csv') for k in ['59802','59804']]
    dt=float(b['mjd'])-float(a['mjd'])
    upper=max(floats(y,'mjd'))-min(floats(x,'mjd'))+120./86400.
    assert dt<upper<2.1
    ext=[('broad',envelope(upper,55.,400.,.50,1.2)),('twoA_and_B',envelope(upper,55.,400.,.50,1.2,nplan=2)),
         ('reference',envelope(dt,53.05,500.,.84,.84,67.)),('barycentres',envelope(dt,53.05,500.,.84,.84,67.,0.,0))]
    dx=float(b['east'])-float(a['east']);dy=float(b['north'])-float(a['north'])
    r=math.hypot(dx,dy)
    out=[dict(name=k,night1=a['night'],night2=b['night'],dt=dt,dE=dx,dN=dy,distance=r,excess=r-o['total_max'],
        max_numerical_ratio=worst,**o) for k,o in ext]
    summary('kinematics',out)
    expect=[s for s in read('results/raw_ephemeris.csv') if s['j']=='0' and s['key']=='before' and s['case']=='main' and int(float(s['mjd']))==59804]
    assert len(expect)==1
    e=expect[0];de=float(e['dE50_mid'])*dt/(float(e['mjd'])-float(a['mjd']));dn=float(e['dN50_mid'])*dt/(float(e['mjd'])-float(a['mjd']))
    rows=[]
    f=lambda n:read(path+'mixture_'+str(n)+'_standard.csv')
    l,r=f(59802),f(59804)
    for prior in ['main','hot','wide','narrow','quoted','bootstrap']:
        alt=prior=='bootstrap';kind='main' if alt else prior;weight='bootstrap' if alt else 'weight'
        A=[s for s in l if s['prior']==kind and float(s[weight])>0]
        B=[s for s in r if s['prior']==kind and float(s[weight])>0]
        for x in A:
            for y in B:
                p=float(x[weight])*float(y[weight])
                d=float(y['east'])-float(x['east']);t=float(y['north'])-float(x['north'])
                sc=math.hypot(d,t)
                rows.append(dict(prior=prior,rank1=x['rank'],rank2=y['rank'],weight_product=p,
                  dE=d,dN=t,separation=sc,predicted_dE=de,predicted_dN=dn,residual=math.hypot(d-de,t-dn),
                  within_envelope=int(sc<=ext[0][1]['total_max'])))
    summary('kinematic_modes',rows)
    sums=[]
    for (prior,),g in group(rows,'prior').items():
        sums.append(dict(prior=prior,total=sum(floats(g,'weight_product')),within=sum(float(r['weight_product']) for r in g if r['within_envelope']),
           residual_lt1=sum(float(r['weight_product']) for r in g if r['residual']<1.),
           closest=min(floats(g,'residual')),blind_dE=de,blind_dN=dn))
    summary('kinematic_checks',sums)
if __name__=='__main__':run()
