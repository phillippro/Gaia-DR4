"""Conditional upper limits for a specified surviving companion population."""
from reduce import R,csvread,write
from scipy.optimize import brentq
from scipy.stats import binom
import numpy as np
from collections import defaultdict
def prob_le(k,prob):
    # Truncated exact Poisson-binomial recursion, all hosts independent.
    z=np.zeros(k+1);z[0]=1.
    for p in prob:
        z[1:]=z[1:]*(1-p)+z[:-1]*p
        z[0]*=1-p
    return z.sum()
def run():
    assert abs(prob_le(5,[.18]*74)-binom.cdf(5,74,.18))<1e-12
    sel=[r for r in csvread(R/'selection.csv') if int(r['use'])]
    by_star=defaultdict(lambda:np.zeros(2))
    for r in csvread(R/'nonannual_injections.csv'):
        if float(r['period_center_yr']) not in [2.,4.]:continue
        by_star[r['host'],int(float(r['mass_mj']))]+=np.array([int(r['n']),int(r['flagged'])])
    output=[]
    for label,subset in [('all_primary',sel),('larger',[r for r in sel if abs(float(r['lambda_deg']))>30]),
                         ('smaller',[r for r in sel if abs(float(r['lambda_deg']))<=30])]:
        k=sum(int(r['outcome'])for r in subset)
        for m in [1,3,5,10,13,20]:
            a=np.vstack([by_star[r['host'],m]for r in subset])
            assert np.all(a[:,0]>0)
            e=a[:,1]/a[:,0]
            if m in [5,10]:assert np.allclose(e,[float(r['eff%d'%m]) for r in subset])
            cdf=lambda f:prob_le(k,f*e)
            limit=1. if cdf(1.)>=.05 else brentq(lambda f:cdf(f)-.05,0.,1.)
            output.append(dict(group=label,N=len(e),flags=k,mass_mj=m,
               expected_flags_if_universal=sum(e),conditional_upper95=limit))
            print(label,len(e),k,m,round(sum(e),2),round(limit,4))
    write(R/'conditional_bounds.csv',output)
if __name__=='__main__':run()
