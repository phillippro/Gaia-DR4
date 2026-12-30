"""Validate and tabulate the joint HD 4747 visit likelihood diagnostics."""
from robust_summary import *
import math
def paired():
    a=stack('gravity/astrometry/twin_[0-9][0-9].csv')
    s=stack('gravity/astrometry/twin_sensitivity_[0-9][0-9].csv')
    assert len(a)==42 and len(s)==42*13,(len(a),len(s))
    for m in a:
        assert abs(float(m['ln_tied_over_relaxed'])-float(m['ln_predictive'])+float(m['ln_relaxed']))<1e-8
        assert 0<=float(m['fraction_possible'])<=1
        t=[r for r in s if r['task']==m['task'] and r['prior']==m['prior']]
        assert len(t)==13
        assert max(abs(math.log(float(r['density']))-float(m['ln_predictive'])-float(r['ln_over_tied'])) for r in t)<1e-7
        sub=[r for r in a if r['variant']=='standard' and r['prior']==m['prior']]
        assert len(sub)==2
        m['grid_check']=abs(float(sub[0]['ln_tied_over_relaxed'])-float(sub[1]['ln_tied_over_relaxed']))
    summary('adjacent',a)
    summary('adjacent_scale',s)
if __name__=='__main__':
    paired()
