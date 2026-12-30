"""Provenance, registration tests, and adjacent dates for HD 206893, in mas.

Compare the tabulated means with the per-order measurements, keeping
the independent full-field reductions separate. No optimization uses
a published point to choose a fringe. All tests here are diagnostics.
"""
from robust_summary import *
from chord import chord, MJ
from statistics import mean
from math import hypot,dist,tau,pi
import numpy as np
A='gravity/astrometry/'
def xy(r,e='east',n='north'):return float(r[e]),float(r[n])
def src(h):
    return read('gravity/'+('' if h=='206' else h+'_')+'recipe_associations.csv')
def identifier(t,body='B'):
    return str(int(float(t)))+('c' if body=='c' else '')
def visits(allow_missing=False):
    points={identifier(r['mjd'],r['body']):r for r in read('inputs/gravity.csv')}
    standard={r['night']:r for r in stack(A+'quality_*csv') if '206' in r['hd']}
    expected=set(points)|{'60127c','60462c','60465c','60491c','60834c'}
    assert len(expected)==22
    assert set(standard)==expected or (allow_missing and expected-set(standard)=={'59504c'})
    extra=group(read('inputs/reductions.csv'),'mjd')
    out=[];order=[];pairs=[];times={};obs={};ref={};allids=set()
    for n,r in sorted(standard.items()):
        h=r['hd']
        files=[s for s in src(h) if s['hd']==h and s['night']==n[:5]]
        science=[s for s in files if s['role']=='off_axis']
        references=[s for s in files if s['role']=='on_axis']
        if h=='206c':
            # The last stellar pointing from the preceding field was reused.
            add,=[s for s in src('206') if s['hd']=='206' and s['ix']=='5']
            assert add['role']=='on_axis';references.append(add)
        ref[n]={z['raw'] for z in references}
        ids={s['raw'] for s in science}
        assert len(ids)==len(science)==int(r['n_files'])
        assert ids.isdisjoint(allids)
        allids|=ids
        p=read(A+'exposures_'+n+'.csv')
        assert {z['file'] for z in p}=={s['ix'] for s in science}
        assert len(p)==len({(z['file'],z['dit']) for z in p})
        assert sum(int(z['baselines']) for z in p)==int(r['n_rows'])
        y=read(A+'solutions_'+n+'_standard.csv')[0]
        assert y['hd']==h and y['test']=='all' and abs(float(y['peak_error']))<.30
        assert dist(xy(r),xy(y))<1.e-8
        times[n]=floats(p,'mjd')
        t=float(y['avg_epoch'])
        assert min(times[n])<=t<=max(times[n]) and int(t)==int(n[:5])
        z=dict(hd=h,night=n,body='c' if n.endswith('c') else 'B',mjd=t,first=min(times[n]),last=max(times[n]),
             hours=(max(times[n])-min(times[n]))*24.,science=len(ids),ref=len(ref[n]),dit=len(p),
             rows=y['nrow'],n=y['valid'],gain=y['gain'],gap=y['gap'],peak_error=y['peak_error'],
             direct=y['dense'],published=int(n in points),standard=int(n in points and n!='59454c'))
        for k in ['east','north','formal_E','formal_N','ref_delta','omit_file','omit_baseline','omit_scope',
                     'earlylate','parity','bootstrap_dit','bootstrap_file','bootstrap_nested','scale_nested']:
            z[k]=r.get(k)
        fits={}
        for label,k in [('order6',6),('standard',4),('order3',3)]:
            v=read(A+'solutions_'+n+'_'+label+'.csv')[0]
            assert v['test']=='all' and v['hd']==h and v['variant']==label
            fits[k]=xy(v)
        z['polyspread']=max(dist(x,v) for x in fits.values() for v in fits.values())
        if n in points:
            pub=points[n]
            assert abs(float(pub['mjd'])-t)<.1
            g=extra[pub['mjd'],]
            poly={int(x['order']):xy(x) for x in g}
            assert set(poly)=={3,4,6}
            avg=tuple(map(mean,zip(*poly.values())))
            valid=[v for k,v in poly.items() if n!='59454c' or k!=3]
            good=tuple(map(mean,zip(*valid)))
            z.update(table_e=pub['east'],table_n=pub['north'],diff=dist(xy(r),xy(pub)),
                     mean_e=avg[0],mean_n=avg[1],mean_error=dist(avg,xy(pub)),
                     valid_e=good[0],valid_n=good[1],valid_error=dist(xy(r),good))
            assert abs(z['diff']-float(r['delta_pub']))<1.e-7
            assert z['mean_error']<.015
            for i in [3,4,6]:
                order.append(dict(night=n,order=i,usable_in_paper=int(n!='59454c' or i!=3),
                          paper_E=poly[i][0],paper_N=poly[i][1],raw_E=fits[i][0],raw_N=fits[i][1],
                          dist_to_order=dist(poly[i],fits[i]),raw4_to_order=dist(poly[i],fits[4]),
                          order_vs_mean=dist(poly[i],xy(pub))))
        out.append(z);obs[n]=z
    assert not allids.intersection(set.union(*ref.values()))
    for n in sorted(obs):
        if n+'c' not in obs:continue
        a=obs[n];b=obs[n+'c']
        # Measured minus apparent. The direct A term is an identical
        # subtraction in both images at equal times. At differing times
        # a residual is bounded by a projected chord of the A orbit.
        dt=abs(a['mjd']-b['mjd'])
        t=max(max(times[n])-min(times[n+'c']),max(times[n+'c'])-min(times[n]))+120/86400.
        assert dt<t
        bound=30.*13./MJ/.35*chord(.35,t)
        pairs.append(dict(night=n,mjdB=a['mjd'],mjdc=b['mjd'],dt_minutes=1440*dt,dt_span=t,
           shared_ref=len(ref[n]&ref[n+'c']),field_B=a['science'],field_c=b['science'],
           B_minus_c_E=float(a['east'])-float(b['east']),B_minus_c_N=float(a['north'])-float(b['north']),
           max_extra_A=bound,max_extra_A_midepoch=30.*13./MJ/.35*chord(.35,dt),
           unstable_c=bool(float(b['polyspread'])>1.),spread_c=b['polyspread']))
    assert len(pairs)==4
    summary('hd206893_fields',out)
    summary('hd206893_polynomial',order)
    summary('hd206893_simultaneous',pairs)
    print(len(allids),'unique off-axis records',sum(z['dit'] for z in out),'DIT',sum(int(z['n']) for z in out),'channels')
    return obs,times
def kinematics(obs,times):
    base=group(read('results/bracket_variants.csv'),'night case')
    out=[]
    for a,b in [('60461','60462'),('60515','60516')]:
        t=max(times[b])-min(times[a])+120./86400.
        mt=2.2+(125.+40.+2.*13.)/MJ
        # Bound the wide orbit using an initial projected separation of
        # at least 100 mas, then use the minimum radius over this interval.
        d=100./30.-chord(mt,t);assert d>0
        wide=min(chord(mt,t),sqrt(2.*tau*tau*mt/d)*t/365.25)*30.
        # Deliberately allow the full 40 Mj on c, two extra planets
        # on A and a 0.1 fraction on B, even on the alternative branches.
        astar=30.*(40.+2.*13.)/MJ/.35*chord(.35,t)
        bmax=30.*.10*chord(125./MJ,t)
        total=wide+astar+bmax
        for c in ['printed','standard','brackets','careful','close','files']:
            def point(z):
                if c=='standard':return xy(obs[z])
                if c=='printed':return xy(obs[z],'table_e','table_n')
                r,=base[z,c];return xy(r,'E','N')
            s,u=point(a),point(b);z=dist(s,u)
            out.append(dict(first=a,second=b,case=c,dt=t,dE=u[0]-s[0],dN=u[1]-s[1],chord=z,wide=wide,
                 A=astar,B=bmax,total=total,ratio=z/total,exceeds=int(z>total)))
    summary('hd206893_chords',out)
def metrology():
    tab=stack(A+'mettest_*.csv')
    stars=stack(A+'refstable_*.csv')
    grouped=group(stars,'night mode')
    assert len(tab)==len(grouped) and max(floats(tab,'err'))<.00001
    for r in tab:
        rows=grouped[r['night'],r['mode']]
        assert int(r['stars'])==len(rows)
        assert abs(median(floats(rows,'absphase'))-float(r['absphase']))<1.e-10
        assert abs(median([abs(v) for v in floats(rows,'delay_um')])-float(r['median_delay']))<1.e-9
        assert abs(sum(p>pi/2. for p in floats(rows,'absphase'))/len(rows)-float(r['incoherent']))<1.e-8
    summary('hd206893_metrology',tab)
    summary('hd206893_reference',stars)
if __name__=='__main__':
    kinematics(*visits('--partial' in sys.argv));metrology()
