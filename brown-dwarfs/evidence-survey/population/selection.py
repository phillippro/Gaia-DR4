"""Stress tests for selection on host status. This does not measure selection.
Assume the residual distribution within each status is unchanged by inclusion.
"""
from files import *
from scipy.integrate import quad
from scipy.optimize import brentq
from population import posterior

def case(b,odds):
    def selected(f):return odds*f/(1.-f+odds*f)
    def prob(f):
        g=selected(f)
        return math.prod(1.+g*(v-1.) for v in b)
    def area(f):return quad(prob,0,f,epsabs=2.e-13,epsrel=1.e-11)[0]
    norm=area(1.)
    endpoint=brentq(lambda x:area(x)/norm-.95,0.,1.)
    if odds==1.:assert abs(endpoint-posterior(b)['upper95'])<1.e-10
    return dict(inclusion_ratio=odds,n=len(b),upper95_parent=endpoint,
                selected_at_endpoint=selected(endpoint),p_below50_parent=area(.5)/norm)

def run():
    src=read(O/'target_evidence.csv')
    out=[]
    for law in ('q03to10','q05to10','q08to10','oneMJ'):
        b=[float(r['BF']) for r in src if r['method']=='nominal' and
            r['low']=='100' and r['law']==law]
        assert len(b)==22
        for factor in (.25,.5,1.,2.,4.):
            out.append(dict(law=law,**case(b,factor)))
            if law=='q05to10':print(factor,out[-1]['upper95_parent'])
    save(O/'selection.csv',out)
if __name__=='__main__':run()
