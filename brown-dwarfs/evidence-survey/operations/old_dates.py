"""Propagate the older three-season calendar, including 12 windows outside
the later grid. Compare four overlapping dates per trajectory.
"""
from direct_replay import H,D,np,math,rebound,collect,sys,csv
sys.path.insert(0,str(D/'scripts'))
from host_summary import read
def main(write=False):
    states=collect(H/'direct_states.csv')
    cases=collect(D/'results'/'host_examples.csv')
    older=collect(H/'held_predictions.csv')
    days=[r for r in read(D/'inputs/sum_dates.csv')if r['hd']=='206893' and r['program']=='three']
    assert len(older)==48 and len(days)==16
    with np.load(H/'direct_data.npz')as z:t0=float(z['epoch'])
    out=[];over=[]
    for j in sorted(older):
        q,=cases[j];pl=float(q['N_plx'])
        a=rebound.Simulation()
        a.integrator='ias15';a.G=math.tau**2;a.ri_ias15.epsilon=1.e-11;a.dt=.002
        for r in states[j]:
            a.add(m=float(r['mass']),**{k:float(r[k])for k in 'x y z vx vy vz'.split()})
        by={v['date']:v for v in older[j]}
        for row in days:
            k=row['utc'];a.integrate((float(row['bmjd'])-t0)/365.25)
            A,B,C=np.array([[p.x,p.y]for p in a.particles[:3]])*pl
            rec=dict(job=j,date=k)
            for key,v in [('a',A),('b',B),('rel',B-A),('c',C-A)]:
                for coord,x in zip('en',v):rec[key+'_'+coord]=float(x)
            if k in by:
                over.append(max(abs(x-float(by[k][f]))for f,x in rec.items()if f not in ('job','date')))
            else:out.append(rec)
    assert len(out)==576 and len(over)==192 and max(over)<1.e-6
    file=H/'prior_dates.csv'
    if write:
        with file.open('w',newline='')as fp:
            w=csv.DictWriter(fp,list(out[0]));w.writeheader();w.writerows(out)
    else:
        compare=read(file)
        assert len(compare)==len(out)
        for a,b in zip(out,compare):
            for k,v in a.items():
                if k in ('date','job'):assert str(v)==b[k]
                else:assert abs(v-float(b[k]))<1.e-6
    print('Older calendar',len(out),'new positions',len(over),'common max error in mas',max(over))
if __name__=='__main__':main('--write'in sys.argv)
