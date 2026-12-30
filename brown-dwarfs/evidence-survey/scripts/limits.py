"""Confidence intervals, mass-grid crossing reports, and observing design comparisons.
Crossings refer to the separate screening algorithm, not posterior confidence limits.
"""
from pathlib import Path
from collections import defaultdict
from math import sqrt
import csv,glob
D=Path(__file__).resolve().parents[1];R=D/'tables'
def read(f):return list(csv.DictReader(open(f)))
def save(name,records):
    with open(R/(name+'.csv'),'w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for v in records for k in v)))
        w.writeheader();w.writerows(records)
def group(t,cols):
    q=defaultdict(list)
    for r in t:q[tuple(r[key] for key in cols.split())].append(r)
    return q
def ci(n,k,z=1.95996398454):
    if n<=0:return None,None
    a=k/n;b=1.+z*z/n
    d=z*sqrt((a*(1-a)+z*z/4./n)/n)
    return (max(0.,(a+z*z/2./n-d)/b),min(1.,(a+z*z/2./n+d)/b))
def bands(t):
    r=dict(t)
    for key,name in [('detected','flag'),('recovered','period')]:
        assert int(r[key])<=int(r['n'])
        lo,hi=ci(int(r['n']),int(r[key]))
        r[name+'_lo']=lo;r[name+'_hi']=hi
    return r
def first(u,key,cut):
    # Require every larger physically admissible tested mass to meet the target.
    for j,r in enumerate(u):
        if all(float(s[key])>=cut for s in u[j:]):return r['m']
    return ''
def run():
    limits=[];vis=[];neg=[];totals=[];current=[]
    for pre,tag in [('','initial'),('design_','design')]:
        ck=sum([read(p) for p in sorted(R.glob(pre+'checks_*.csv'))],[])
        rec=sum([read(p) for p in sorted(R.glob(pre+'recovery_*.csv'))],[])
        assert len(set(r['hd'] for r in rec))==6
        assert all(int(r['detected'])>=int(r['recovered']) for r in rec)
        for k,g in group(ck,'hd schedule').items():
            assert len(g)==4
            hit=max(g,key=lambda r:float(r['B_false']))
            lo,hi=ci(int(hit['n0']),int(hit['B_false_count']))
            neg.append(dict(test=tag,hd=k[0],schedule=k[1],catalog=hit['catalog'],n=hit['n0'],nfalse=hit['B_false_count'],worst=hit['B_false'],
                 lower=lo,upper=hi,threshold=hit['threshold'],peak=hit['observed_peak'],score=hit['observed_score'],
                 cutoff_pass=int(float(hit['observed_score'])>float(hit['threshold']) and int(hit['obs_veto'])==0) if k[1]=='current' else '',
                 min_p=min(float(r['p_observed']) for r in g) if k[1]=='current' else '',
                 max_p=max(float(r['p_observed']) for r in g) if k[1]=='current' else ''))
        for (hd,s,a,p),g in group(rec,'hd schedule planet p').items():
            z=sorted([bands(r) for r in g if float(r['q'])<=1/9+1.e-8],key=lambda r:float(r['m']))
            assert z and len(set(float(r['m']) for r in z))==len(z)
            assert len(set(r['hill_fraction'] for r in z))==1
            h=float(z[0]['hill_fraction'])
            r=dict(test=tag,hd=hd,schedule=s,planet=a,p=p,n=z[0]['n'],hill_fraction=h,max_grid=z[-1]['m'],
                   max_flag=z[-1]['detect'],max_period=z[-1]['recover'])
            for metric,key in [('flag','detect'),('period','recover')]:
                for pct in [50,90,95]:
                    r[metric+str(pct)]=first(z,key,pct/100.)
                    r[metric+str(pct)+'_lower95']=first(z,metric+'_lo',pct/100.)
            limits.append(r)
            for item in z:
                if float(item['m'])==1.:vis.append(dict(test=tag,**item))
                if s=='current' and tag=='initial':current.append(item)
        totals.append(dict(test=tag,cells=len(rec),screened=sum(int(r['n']) for r in rec),
          null_heldout=sum(int(r['n0']) for r in ck),combinations=len(ck)//4,
          n_unique_per_hd_per_period=int(rec[0]['n']),max_observed_false=max(float(r['B_false']) for r in ck)))
    save('mass_thresholds',limits);save('one_jupiter',vis);save('false_alarms',neg);save('trial_counts',totals)
    save('current_recovery',current)
    for a in totals:print(a)
    for r in neg:
        if r['schedule']=='current' and r['test']=='initial':print(r['hd'],*[round(float(r[key]),4) for key in ['score','threshold','worst','max_p']])
if __name__=='__main__':run()

