"""Blind, multiple-trial confirmation test at site-specific times, optionally
fitting independent new astrometry and B-velocity offsets for every season.
The star's injected planet, searched residual to the stellar orbit, and calendar
are propagated to every simulated additional visit. No use of a true period in fitting.
"""
import recovery as r
import sys
def slots(k,mode):
    tag=mode.split(':')[-1]
    dates=[q for q in r.csv.DictReader(open(r.D/'inputs'/'campaigns.csv')) if q['hd']==k and q['mode']==tag]
    assert all(int(q['meets'])==1 for q in dates) and len(dates)>=6
    return r.np.array([float(q['bmjd_tdb']) for q in dates])
def configurations(k):
    tests=[('current',None,None,'general')]
    for plan in ['general']+(['conditional'] if k=='206893' else [])+['w12_2','w16_3']:
        for noise in ([100,50] if plan in ['general','conditional'] else [100,50,30]):
            for method in ['common','seasonal']:
                mode=plan if method=='common' else 'blocks:'+plan
                tests.append((plan+'_'+str(noise)+'_'+method,noise/1000.,float(noise),mode))
    return tests
def main(i):
    k=r.IDS[i]
    r.cadence=slots
    r.SCHEDULES=configurations(k)
    r.PERIODS=r.np.array([100.,171.4,277.59,500.])
    r.MASSES=r.np.array([.4,1.])
    r.run(k,N=8192,n=1024,prefix='timed_',seed=921904)
if __name__=='__main__':main(int(sys.argv[1]))

