"""Blind detection tests for seven additional wide fits and four core systems.
Recalibrate HD 206893 with the raw replacement and independent annual
reference errors. Repeat HD 4747 with all GRAVITY positions removed.
Use the same cadence and common random numbers for the M0 comparisons.
"""
import os,sys
keys=['13724','19467','33632','174429','176535','112863','206505','206893','4747','984','190406','72946','182488']
task=int(sys.argv[1]) if __name__=='__main__' else 0
k=keys[task%len(keys)]
os.environ['BD_LINKS']='flex' if k=='206893' else 'fringe' if k=='4747' else 'more' if k in keys[1:7] else 'normal'
import recovery as r
import numpy as np
def settings():
    if k=='206893':
        from replaced import replace,directory
        return replace(),[directory(k,'bracket',0)],'campaigns.csv','replacement'
    if k=='4747':
        from fringe import data,directory
        return data('before')[0],[directory('before','main','hill')],'campaigns.csv','exclude'
    if k in keys[9:]:return None,['main','slice'],'campaigns.csv','reference'
    return None,['supplement' if k=='13724' else 'added' if k in keys[1:4] else 'shortarc'],'extension_sites.csv','expanded'
def plan(start):
    tests=[('current',None,None,'w12_2')]
    for d in ['w12_2','w16_3']:
        for a in [100,50,30]:
            for f,g in [(1,1),(1,0),(0,1)]:
                for seasonal in ([False,True] if f*g else [True]):
                    t='pair' if f*g else 'sky' if f else 'velocity'
                    e='seasonal' if seasonal else 'common'
                    tests.append((d+'_'+str(a)+'_'+e+'_'+t,a*.001 if f else None,float(a) if g else None,
                                 ('blocks:' if seasonal else '')+d))
    return tests
def one(smoke):
    d,folders,calendar,label=settings()
    def slots(key,mode):
        tag=mode.split(':')[-1]
        with open(r.D/'inputs'/calendar) as f:y=[q for q in r.csv.DictReader(f) if q['hd']==key and q['mode']==tag]
        assert all(q['meets']=='1' for q in y) and len(y) in [12,16]
        return np.array([float(q['bmjd_tdb']) for q in y])
    r.cadence=slots
    z=r.setup_model(k,data=d,folders=folders)
    z['calendar']=calendar
    var=r.np.array(z['s']);m=z['m']
    print(k,label,folders,m.nw,len(var),var,flush=True)
    assert len(var)==6+m.nj
    r.PERIODS=np.array([100.,171.4,277.59,500.])
    r.MASSES=np.array([.4,1.])
    r.SCHEDULES=plan(label)
    short=len(np.unique(m.d['ti'][m.d['bb']]))<=2
    # Two epochs cannot identify a frequency with free sine and cosine
    # coefficients on both axes. No detection rate at an arbitrary alias.
    if short:r.SCHEDULES=r.SCHEDULES[1:]
    if smoke:
        r.SCHEDULES=r.SCHEDULES[:5]
        r.run(k,N=128,n=12,small=True,seed=921904,z=z)
    else:
        r.run(k,N=8192,n=1024,prefix='extended_',seed=921904,z=z)
    r.write(('test_' if smoke else '')+'extended_context_'+k,[dict(hd=k,variant=label,
      dates=calendar,n_obs=len(m.d['ti']),unidentified=int(short),ma=z['meta'][4],mb=z['meta'][5],plx=z['x'][-1],
      chi=float(z['rw']@z['rw']),sigma_gr=var[0],sigma_other=var[1],sigma_day=var[2],sigma_era=var[4])])
if __name__=='__main__':one(len(sys.argv)>2)
