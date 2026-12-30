"""Withholding and calibration sensitivity for the capped J1316 scan."""
from pair_views import *
import numpy as np
def name(r):
    t=r['fold']
    if t.startswith('day')or t.startswith('omit'):return t.split('_')[0]
    return t[:-1]if t!='all'else t
def read_all():
    out=[];scans=[];folds=[]
    root='code model case side mode'
    caps=read('results/arc_cap.csv')
    for tag,nc in [('alias53',24),('angles53',20),('common53',6),('omit53',6),('qalias53',36)]:
        g=rows(tag,'stability')
        v=rows(tag,'visits')
        sel=group(v,root)
        assert len(sel)==3*nc
        raw=[r for r in g if r['fold']=='all']
        assert len(raw)==3*nc
        assert all(float(z['axis'])<=float(z['cap'])+2.e-6 and float(z['mass'])<=13.00002 for z in g)
        if tag in ('alias53','common53','qalias53'):assert len(g)==nc*19*3
        if tag=='angles53':assert len(g)==3*nc
        for r in raw:
            key=tuple(r[k]for k in root.split())
            data=sel[key]
            assert len(data)==int(r['ntrain'])==len(set(x['tid']for x in data))
            assert abs(sum(floats(data,'gain'))-float(r['power']))<3.e-5
            if r['case']=='joint':assert r['rank']==r['dim']
            if r['case']=='shape':assert int(r['rank'])==11
            if tag=='alias53' and r['case']=='joint' and r['mode']=='search':
                t,=[x for x in caps if all(x[k]==r[k]for k in ('code','model','side'))
                   and float(x['group'])==1. and float(x['maxmass'])==13. and (r['code']=='a1'or float(x['host'])==65.)]
                assert all(abs(float(r[s])-float(t[s]))<2.e-5 for s in ('P','power','axis'))
            row=dict(r)
            for size in (1,3,30):
                a=defaultdict(float)
                for z in data:a[int(float(z['time'])//size)]+=float(z['gain'])
                row['n'+str(size)]=len(a);row['wins'+str(size)]=sum(x>0. for x in a.values())
                row['best'+str(size)]=max(a.values());row['omit'+str(size)]=sum(a.values())-max(a.values())
            out.append(row)
        for k,a in labels([dict(r,scheme=name(r))for r in g if r['fold']!='all'],root+' scheme'):
            assert len(a)==len({r['fold']for r in a})
            if not k['scheme'].startswith('omit'):
                assert len(a)==(2 if k['scheme']=='half'else 4)
                assert sum(floats(a,'ntest'))==(92 if k['code'][0]=='a'else 89)
            b=floats(a,'test');p=floats(a,'P')
            pos=sum(x>0. for x in b)
            caution=sum(floats(a,'extrapolation'))
            r=dict(tag=tag,**k,splits=len(a),full_grid=min(floats(a,'broad')),extrapolate=caution,
                  overlap=int(k['scheme'].startswith('omit')),visited=sum(floats(a,'ntest')),positive=pos,best=max(b),worst=min(b),
                  med=median(b),gain=sum(b)if not k['scheme'].startswith('omit')else '',null=sum(floats(a,'null_test')),
                  near90=sum(85.<v<97. for v in p),minP=min(p),maxP=max(p),
                  minpower=min(floats(a,'power')),maxpower=max(floats(a,'power')))
            if r['gain']!='':r['relative']=r['gain']/r['null']
            else:r['relative']=''
            folds.append(r)
        scans+=g
    summary('arc_stability',out);summary('arc_folds',folds);summary('arc_repeats',scans)
if __name__=='__main__':read_all()
