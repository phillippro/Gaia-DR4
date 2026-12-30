"""Influence of each GRAVITY position and each Gaia observing group."""
from periods import *
from datetime import date,timedelta

def asdate(mjd):
    return (date(1858,11,17)+timedelta(days=int(mjd))).isoformat()

def run():
    base=params('gaia')
    m0=Joint()
    rows=[]
    tests=[]
    for r in m0.base.g:
        if r['mjd']>58000 and r['mjd'] in table('gravity.csv')['mjd']:
            tests.append(('GRAVITY '+r['body'],r['mjd'],1,dict(omit=r['mjd'])))
    for group in np.unique(m0.groups):
        g=m0.g[m0.groups==group]
        tests.append(('Gaia A',g['mjd_tcb'][0],len(g),dict(al_drop=g['transit_id'])))
    for k,(channel,t,n,kwargs) in enumerate(tests):
        m=Joint(**kwargs)
        null=m.fit(base['none'])
        out=dict(channel=channel,first_mjd=t,date=asdate(t),omitted=n,known=2*null.cost)
        for h in ['A','B']:
            fits=[m.fit(base[h],h)]
            # Independent starts for all imaging omissions and when the local fit is weaker than the null.
            if channel!='Gaia A' or fits[0].cost>=null.cost or not fits[0].success:
                fits.extend(m.fit(q,h) for q in seeds(m,null,h))
            v=min(fits,key=lambda f:f.cost)
            out[h+'_score']=2*v.cost
            out[h+'_gain']=2*(null.cost-v.cost)
            out[h+'_mas']=abs(v.x[17])
            out[h+'_converged']=v.success
        out['A_minus_B']=out['A_score']-out['B_score']
        rows.append(out)
        if k%8==0:print(k,channel,asdate(t),round(out['A_minus_B'],2),flush=True)
        write('influence.csv',rows)
    assert len(rows)==47
if __name__=='__main__':run()
