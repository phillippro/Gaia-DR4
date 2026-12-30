"""Audit the J1316 space photometry checks and retain individual events.

The discovery data are reused. Formal errors are conditional and never
replace the global trial calibration. Never stack cadences of the same
sector from the two products or from different extraction methods.
"""
from pathlib import Path
from collections import defaultdict,Counter
from math import pi,sqrt,asin
import numpy as np
from scipy.optimize import brentq
import csv
S=Path(__file__).resolve().parent.parent
F=S/'cold/ffi'
def rd(f):
    with open(f)as h:return list(csv.DictReader(h))
def rows(p,n=None):
    x=sorted(F.glob(p))
    assert x and (n is None or len(x)==n),(p,len(x))
    return [r for f in x for r in rd(f)]
def output(name,d):
    path=S/'results'/f'{name}.csv'
    assert d
    with path.open('w',newline='')as f:
        w=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in d for k in r)))
        w.writeheader();w.writerows(d)
    print(name,len(d))
def grouped(d,keys):
    g=defaultdict(list);cols=keys.split()
    for r in d:g[tuple(r[k]for k in cols)].append(r)
    return [(dict(zip(cols,v)),z)for v,z in sorted(g.items())]
def check(g,key,b):
    assert max(abs(float(v[key]))for v in g)<b
def summary(g):
    assert len({(r['sector'],r['cycle'])for r in g})==len(g)
    x=np.array([float(r['loss'])for r in g])
    s=np.array([float(r['error'])for r in g])
    weight=s**-2;w=weight/sum(weight)
    y=w@x;err=np.sqrt(w@(s*s*w))
    # Dependence stress. Correlation one within a sector in the
    # reported error, leaving point weights unchanged.
    v=defaultdict(float)
    for t,r in zip(w*s,g):v[r['sector']]+=t
    upper=np.linalg.norm(list(v.values()))
    return dict(events=len(g),sectors=len(v),depth=y,error=err,within_sector=upper,scatter_chi=sum(((x-y)/s)**2),
                range_min=min(x),range_max=max(x),brightening=sum(x<0),fraction_max=max(w))
def maps():
    forms=rows('mapping/models.csv');ids=rows('mapping/sources.csv')
    a=rows('mapping/sectors.csv');b=rows('mapping/coherent/coherent_*csv',18)
    assert [len(g)for g in (forms,ids,a,b)]==[40,120,2016,144]
    check(forms,'projection',1.e-8);check(forms,'test',1.e-8);check(ids,'check',1.e-7);check(b,'check',1.e-6)
    for r in b:
        assert int(r['n'])==8191
        assert all(0.<float(r[k])<=1. for k in ('gap_p','add_p','joint_p'))
        v=[x for x in a if all(x[k]==r[k]for k in ('source','model','method','name','site'))]
        assert len(v)==int(r['sectors'])
        assert abs(sum(float(x['score'])for x in v)-float(r['score']))<1.e-6
    grid=np.load(F/'mapping/center_maps.npz')
    g=[]
    for key,h in grouped(a,'source method model name'):
        z=dict(**key,n=len(h)//4)
        by={}
        for site in 'ABCD':
            values=[v for v in h if v['site']==site]
            assert len(values)==z['n']
            # Use the geometric norm only as an image diagnostic.
            # The signed amplitude on a channel reports a separate fit.
            sig=np.array([float(r['response']) for r in values])**2
            u=np.array([float(r['inphase'])for r in values])
            z[site+'_phase']=np.average(u,weights=sig);z[site+'_median']=np.median(u)
            z[site+'_score']=sum(float(v['score'])for v in values)
            z[site+'_positive']=sum(u>0.)
            by[site]=z[site+'_score']
        win=sorted(by,key=by.get,reverse=True)
        z.update(winner=win[0],next=win[1],difference=by[win[0]]-by[win[1]])
        if key['method']=='slow'and key['model']=='shape':
            prefix=key['source']+'_'+key['name']
            q=grid[prefix]
            y=sum(grid[k]for k in grid.keys() if k.startswith(prefix+'_'))
            assert np.max(abs(y-q))<1.e-6
            ix=np.argmax(q);x0,x1=grid['offset'][ix]
            z.update(local_along=x0,local_across=x1,local_score=q[ix],at_edge=int(max(abs(x0),abs(x1))>.66))
        g.append(z)
    for lab,x in [('images',forms),('geometry',ids),('sectors',a),('summary',g),('bootstrap',b)]:
        output('localization_'+lab,x)
def dips():
    a=rows('native/localFull/loss_*.csv',12)
    b=rows('native/localFull/both_*.csv',4);c=rows('native/localFull/profiles_*.csv',12)
    check(a,'test',1.e-6);check(b,'test',1.e-6)
    length=rows('native/compressed.csv');s=rows('native/sectors.csv');events=rows('native/events.csv')
    assert len(length)==len(s)==10
    check(s,'check',1.e-5);check(s,'max_abs_s',.15)
    assert sum(int(x['native'])for x in length)==sum(int(x['used'])for x in s)
    assert all(int(r['refs'])>30 for r in a if r['refs'])
    main=[x for x in a if x['fit']=='line'and x['channel']=='B']
    assert len(main)==sum(int(r['n'])>0 for r in events)
    for r in main:
        t,=[v for v in events if all(v[k]==r[k]for k in ('sector','cycle','source','name'))]
        assert t['btjd']==r['center']
    roll=[]
    for key,h in grouped([r for r in a if r['error']and r['complete']=='1'],'name source fit channel'):
        for cut in ['all','early','late','no76','no22','separate']:
            e=[r for r in h if cut=='all' or (cut=='early'and int(r['sector'])<70) or
               (cut=='late'and int(r['sector'])>=70)or(cut=='no76'and r['sector']!='76')or
               (cut=='no22'and r['sector']!='22')or(cut=='separate'and not(r['name']=='box'and r['cycle']=='14'))]
            if not e:continue
            if len(e)==len(h)and cut!='all':continue
            roll.append(dict(**key,selection=cut,**summary(e)))
    for name,d in [('coverage',events),('sectors',s),('native',a),('profiles',c),('shared',b),('combined',roll)]:
        output('dip_'+name,d)
def wide():
    a=rows('wide/area*/stats_*.csv',20)
    v=rows('wide/area*/flux_*.csv',12)
    status=rows('wide/status_*.csv',4);tests=rows('wide/test_*.csv',4)
    for k in ('baseline','max_leakage','outside','flux_check','error_check'):check(status,k,.00001)
    check(tests,'error',1.e-5)
    check(a,'check',1.e-6);check(a,'projection',1.e-5)
    assert len(tests)==28 and min(float(r['rank']) for r in tests)>1.e-6
    assert min(int(r['controls'])for r in a)>20
    assert min(float(r['noise_gain'])for r in a)>=1.
    assert all(len(h)==5 for _,h in grouped(a,'sector mode name cycle baseline model'))
    assert all(len(h)==5 for _,h in grouped(a,'sector name cycle baseline model site'))
    mono=[r for r in a if r['name']=='box'and r['complete']=='1'and r['site']in ('A','B','C','D','N')]
    rr=[]
    for key,g in grouped(mono,'mode model site baseline'):
        for test,omit in [('all',[]),('no76',['76']),('no75',['75']),('early',['75','76']),('late',['15','22']),('no22',['22'])]:
            h=[r for r in g if r['sector']not in omit]
            if not h:continue
            rr.append(dict(**key,selection=test,**summary(h)))
    for label,data in [('source',status),('tests',tests),('events',a),('profiles',v),('combined',rr)]:
        output('wide_dip_'+label,data)
def physical():
    p,=set(float(r['period'])for r in rd(S/'results/dip_external.csv')if r['name']=='box')
    duration,=set(float(r['width_h'])for r in rd(S/'results/dip_external.csv')if r['name']=='box')
    grid=[]
    for m in [8,13,20,35,50,65,80,100]:
        a=(1.2668653e8*m*(p*86400./(2.*pi))**2)**(1./3.)/71492.
        for R in [.8,1.,1.2,1.6]:
            for k in [0.,.15,.2,.25,.3,.4,.5,.8,1.]:
                H=R*(1.+k)
                def hours(e):
                    # An edge-on central conjunction at apastron.
                    # Equal projected displacements on the two sides
                    # give eccentric anomalies pi minus/plus u.
                    u=asin(H/(a*sqrt(1.-e*e)))
                    return 24.*p*(u+e*np.sin(u))/pi
                lim=1.-max(3.,H)/a
                circ=hours(0.)
                v=dict(mass=m,host=R,ratio=k,radius=k*R,semimajor=a,duration=duration,circular=circ,
                       probability=H/a,apo_max=hours(lim),guard=lim,depth=k*k,loss24=k*k*24.,loss12=k*k*12.)
                if hours(lim)>duration:
                    ecc=0. if circ>=duration else brentq(lambda x:hours(x)-duration,0.,lim)
                    assert circ>=duration or abs(hours(ecc)-duration)<1.e-7
                    v.update(e_apo=ecc,peri=a*(1.-ecc),prob_apo=H/(a*(1.+ecc)))
                grid.append(v)
    output('dip_geometry',grid)
if __name__=='__main__':
    import sys
    maps();dips();physical()
    if '--full'in sys.argv:wide()

