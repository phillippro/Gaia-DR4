"""Turn optical likelihood multipliers into explicit evidence comparisons."""
from pair_views import *
from statistics import mean,stdev
from math import cosh
import numpy as np
def get(t):return read('results/sdss_op_'+t+'.csv')
def run():
    a=rows('opSigns','terms');b=rows('opSigns','bounds');c=rows('opSigns','checks')
    assert len(a)==272 and len(b)==100 and len(c)==14
    bound(c,'algebra',1.e-6);bound(c,'schwarz',1.e-6)
    d=get('dates');v=get('exposures')
    assert len(d)==11 and len(v)==49 and len(set((r['spec'],r['id'])for r in v))==len(v)
    for r in d:
        t=[x for x in v if x['spec']==r['spec']]
        assert len(t)==int(r['n'])and abs(sum(floats(t,'exptime'))-float(r['header']))<3.
        for w in ('w','time_weight'):assert abs(sum(floats(t,w))-1.)<1.e-6
    for r in b:
        R,z,L,U=floats([r],'R')[0],float(r['z']),float(r['low']),float(r['high'])
        assert L<=1.<=U and U<=float(r['signed_high'])+1.e-8
        x=np.linspace(0.,z,5001)
        q=np.exp(-.5*x*x)*np.cosh(x*R)
        assert min(q)>=L-1.e-9 and max(q)<=U+1.e-9 and abs(U-max(q))<2.e-5*U
    old={q['id']:q for q in read('results/overview.csv')}
    ir={r['method']:r for r in read('results/sdss_joint_models.csv')if r['key']=='w32'and r['mode']=='native'and r['support']=='full'}
    state={};data=[];both=[]
    for lab,g in labels(a,'key case model primary method'):
        k=lab['key'];host=lab['primary']
        assert len(g)==len({x['rep'] for x in g})==(6 if k=='w33'else 2)
        contrast='AB_A'if lab['model']=='3'else 'B0'
        prev=float(old[k][contrast])
        if host!='original':
            assert k=='w32'and contrast=='AB_A'
            prev=float(ir[host]['BF_AB_A'])
        delta=mean(floats(g,'factor'))
        q=dict(**lab,test=contrast,previous=prev,factor=delta,updated=prev*delta,
            reps=len(g),min_ess=min(floats(g,'ess')),max_peak=max(floats(g,'peak')),
            low=min(floats(g,'factor')),high=max(floats(g,'factor')),scatter=stdev(floats(g,'factor')),
            n=int(g[0]['visits']),exposures=int(g[0]['red_exposures']))
        for t in ('mean_before','m_before','m_after','gt1_before','gt1_after'):q[t]=mean(floats(g,t))
        q['flag']=int(q['min_ess']<250 or q['max_peak']>.01 or q['high']-q['low']>.01)
        if lab['method']=='split'and k in ['lp216','w12','w33']:assert abs(delta-1.)<1.e-9
        if lab['method']=='cal'and host=='original':state[k,contrast]=q
        data.append(q)
    for k in sorted({r['key']for r in b}):
        u=state[k,'B0'];w=state[k,'AB_A']
        z=dict(key=k,Gaia_A=old[k]['Gaia_A'],Gaia_B=old[k]['Gaia_B'],coadds=u['n'],red=u['exposures'],
               original_B0=u['previous'],original_AB_A=w['previous'],update_B=u['factor'],update_AB=w['factor'],
               B0=u['updated'],AB_A=w['updated'])
        if k=='w32':
            other,=[x for x in data if x['primary']=='cal'and x['method']=='cal']
            z.update(A_IR=int(max(int(x['nIR'])for x in read('results/sdss_joint_checks.csv')if x['key']==k)),
                     prior_IR=other['previous'],update_IR=other['factor'],combined=other['updated'])
        for label in ('unit','ratio'):
            r,=[e for e in b if e['key']==k and e['method']=='cal' and e['law']==label]
            z[label+'_low']=float(r['low']);z[label+'_high']=float(r['high'])
        z.update(largest_weight=max(u['max_peak'],w['max_peak']),warning=max(int(x['warning'])for x in d if x['key']==k),
              qualified=int(k in ('lp216','w12','w32','w33')))
        both.append(z)
        print(k,u['factor'],w['factor'],z.get('combined',''))
    for name,z in [('limits',b),('signed',data),('proof',c),('combined',both)]:summary('sdss_op_'+name,z)
if __name__=='__main__':run()
