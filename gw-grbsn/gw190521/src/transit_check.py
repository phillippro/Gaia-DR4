"""Predict each Gaia rise transit with the *entire* visit excluded from training.

The single-transit scores are mutually correlated diagnostics. The shared
calibration uncertainty is applied in full to each. No BP or RP datum is used.
"""
from prediction import *
NAMES=['unrelated','pspl','decay']
def evaluate():
    ids=[r['transit'] for r in rows('transits.csv') if r['visit']=='35']
    parent=Event()
    assert len(ids)==2
    output=[]
    for id in ['both']+ids:
        ev=parent if id=='both' else Event(rise_transit=id)
        np.testing.assert_array_equal(parent.C[:-1,:-1],ev.C[:-1,:-1])
        np.testing.assert_array_equal(parent.y[:-1],ev.y[:-1])
        values={}
        for j,name in enumerate(NAMES):
            d=smooth(ev,name,power=11,blocks=4,seed=751991+8951*j)
            r,comp,_,_=score(ev,name,d,detail=True)
            values[name]=r,comp
        def logdensity(name,y):
            mu,s,w=values[name][1]
            return np.log(w@(gaussian((y-mu)/s)/s))
        h=lambda y:logdensity('unrelated',y)-logdensity('pspl',y)
        first=values['unrelated'][0]
        equal=brentq(h,first['median'],values['pspl'][0]['median'])
        for name in NAMES:
            r=values[name][0]
            diff=first['logp']-r['logp']
            rec=dict(transit=id,day=ev.t[-1],observed=ev.obs*U,error=ev.e[-1]*U,name=name,
                  median=r['median'],tail=r['tail'],logp=r['logp'],dlog=diff,
                  t4=first['t4_logp']-r['t4_logp'],equal_free_point=equal,shift=equal-ev.obs*U,
                  span=r['max_replica']-r['min_replica'],n=r['n'],ESS_train=r['ess_train'],ESS_joint=r['ess_joint'])
            output.append(rec)
            print(id,name,*(round(rec[k],5) for k in ['observed','error','median','dlog','t4','shift','span']),flush=True)
    write('transit_check.csv',output)
if __name__=='__main__':evaluate()
