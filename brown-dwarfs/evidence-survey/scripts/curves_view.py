"""Tabulate recovery without interpolating or extrapolating mass limits."""
from robust_summary import *
import numpy as np
def recover():
    null=stack('multiples/calib_[0-9].csv')
    rows=stack('multiples/curve_[0-9].csv')
    assert len(null)==16 and len(rows)==8*2*9*3*13
    out=[];cuts=[]
    for (p,c,s,b,m),h in sorted(group(rows,'pair corr sample band m').items(),key=lambda i:(i[0][0:3],int(i[0][3]),float(i[0][4]))):
        assert len(h)==2 and len(set(g['seed'] for g in h))==2
        r=dict(pair=p,correlation=float(c),sample=s,band=int(b),lo=float(h[0]['lo']),hi=float(h[0]['hi']),
               mass=float(m),q=float(h[0]['q']),n=int(sum(floats(h,'n'))),threshold=float(h[0]['cut']),alpha=median(floats(h,'alpha50')))
        for k in ['power','location','recovered','wrong']:
            v=floats(h,k);r[k]=np.mean(v);r['split_'+k]=abs(v[0]-v[1])
        assert abs(r['power']-r['wrong']-r['location'])<1.e-7
        out.append(r)
    for (p,c,s,b),h in group(out,'pair correlation sample band').items():
        h.sort(key=lambda r:r['mass'])
        row={k:h[0][k] for k in ('pair','correlation','sample','band','lo','hi','n')}
        for r in h:
            if r['mass'] in (.5,1.,2.,3.,5.,7.,13.):
                for k in ('power','recovered','wrong'):row['%s_%g'%(k,r['mass'])]=r[k]
        for level in [50,90]:
            for k in ('power','recovered'):
                # First tested mass with the requested recovery there and for
                # every larger tested mass. A blank means it was never attained.
                vals=[g[k] for g in h]
                label='%s_%d_MJ'%(k,level)
                above=[i for i in range(len(h)) if min(vals[i:])>=level/100.]
                row[label]=h[min(above)]['mass'] if above else ''
        row['largest_split']=max(floats(h,'split_recovered'))
        cuts.append(row)
    summary('resolved_limits',cuts);summary('resolved_calibration',null);summary('resolved_curves',out)
if __name__=='__main__':recover()
