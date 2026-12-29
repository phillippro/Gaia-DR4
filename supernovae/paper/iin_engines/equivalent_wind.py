"""Two continuous circumstellar profiles with the same input heating.

Take one sampled parameter vector per M3e fit (highest sampled likelihood).
Use a time integral for construction, then a separate radius integral to
recover the swept mass and check momentum and power in the alternative.
No additional fit and no prior weighting of the constructed profile.
"""
from collections import defaultdict
from math import ceil, sqrt
from catalog import OUT,read,write

DAY=86400.
MS=1.98847e33

def construct(key,p,example=False):
    m=p['Mej']*MS
    v0=p['v0']*1.e5
    mass_ratio=p['Mcsm']/p['Mej']
    duration=p['duration1']
    w=duration/(mass_ratio+.5*mass_ratio**2)
    e0=.5*m*v0**2
    initial=p['eff']
    final=p['lateEff']
    constant=max(initial,final)
    def eta(t):
        return final+(initial-final)/(1+(t/p['transitionDay'])**p['steepness'])
    def fraction_per_day(t):
        return eta(t)/constant/w/(1+2*t/w)**1.5

    # The original steady wind has lambda0 = dM/dr = M0/(v0 w).
    lambda0=m/(v0*w*DAY)
    frac=1.
    r=0.
    mass=m
    prev_lam=lambda0*initial/constant
    prev_v=v0
    max_v,max_q=0.,0.
    rows=[]
    dt=.1
    for j in range(ceil(duration/dt)+1):
        b=min(j*dt,duration)
        if j:
            a=(j-1)*dt
            h=b-a
            frac-=h*(fraction_per_day(a)+4*fraction_per_day((a+b)/2)+fraction_per_day(b))/6
        if frac<=0:raise ValueError('exhausted kinetic energy')
        v=v0*frac
        q=constant*e0*fraction_per_day(b)/DAY
        lam=2*q/(constant*v**3)
        if lam<=0:raise ValueError('empty zone')
        if j:
            dr=.5*(v+prev_v)*h*DAY
            r+=dr
            mass+=.5*(lam+prev_lam)*dr
        # Forward sweep of the constructed radial mass profile.
        v_check=m*v0/mass
        q_check=.5*constant*lam*v_check**3
        max_v=max(max_v,abs(v_check/v-1))
        max_q=max(max_q,abs(q_check/q-1))
        if example and (j%50==0 or b==duration):
            rows.append(dict(run=key,day=b,v_wind_kms=v0/sqrt(1+2*b/w)/1.e5,
                             v_profile_kms=v_check/1.e5,r_profile_1e16cm=r/1.e16,
                             eta_wind=eta(b),eta_profile=constant,
                             lambda_profile_over_steady=lam/lambda0,
                             wind_1e43=q/1.e43,profile_1e43=q_check/1.e43))
        prev_lam=lam
        prev_v=v
    if max_q>1.e-5 or max_v>1.e-5:raise ValueError((key,max_q,max_v))
    if mass>m*(1+mass_ratio)*1.00001:raise ValueError('mass budget')
    return dict(run=key,duration=duration,steady_mass_msun=p['Mcsm'],
                profile_mass_msun=(mass-m)/MS,eta_fixed=constant,dt_days=dt,
                max_rel_speed=max_v,max_rel_heat=max_q),rows

def calculate():
    pars=defaultdict(dict)
    for row in read(OUT/'parameters.csv'):
        pars[row['run']][row['name']]=float(row['best'])
    checks=[];example=[]
    for key,p in sorted(pars.items()):
        if 'lateEff' not in p:continue
        check,rows=construct(key,p,key=='run_6_3_0')
        checks.append(check)
        example.extend(rows)
    return checks,example

if __name__=='__main__':
    checks,example=calculate()
    if len(checks)!=24 or not example:raise ValueError('incomplete M3e collection')
    write(OUT/'equivalence_check.csv',checks)
    write(OUT/'equivalent_wind.csv',example)
    print('Continuous alternative verified for',len(checks),'best particles')
    print('Maximum relative heating error',max(x['max_rel_heat'] for x in checks))
