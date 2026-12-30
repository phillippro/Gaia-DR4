"""Quality checks and pooling under the 13 Jupiter-mass ceiling."""
from pair_views import *
from state_view import aggregate
import numpy as np
DESIGN='tag component primary law rho guard minimum'
def key(row,cols):return tuple(row[k]for k in cols.split())
def quality(g):
    for k in ('posterior','mirror','error','check'):bound(g,k,1.e-5)
    for t in g:
        assert abs(float(t['coverage'])-float(t['reference']))<.01
        assert all(abs(float(t[k])-.5)<.01 for k in ('unitP','unitm'))
        assert 0.<float(t['prior'])<=int(t['n'])
def process(full):
    controls=[];comparison=[];zones=[];test=[]
    for tag in ['rotSmall','vrLegal','stLegal','vrXLegal']:
        g=rows(tag,'compare')
        if not g and not full:continue
        n=1 if tag=='rotSmall'else 8
        assert len(g)==32*n
        quality(g);controls+=g
        per=rows(tag,'parts')
        assert len(per)==72*n
        scores={key(t,DESIGN+' rep'):t for t in g};assert len(scores)==len(g)
        for lab,subset in labels(per,DESIGN+' rep'):
            assert len(subset)==9
            for k in ('zero','A','B'):
                assert abs(sum(exp(x)for x in floats(subset,k))-1.)<1.e-7
            assert abs(sum(floats(subset,'share'))-1.)<1.e-8
        for lab,h in labels(g,DESIGN):
            assert len(h)==len(set(t['seed']for t in h))==n and len(set(t['rep']for t in h))==n
            d=dict(**lab,reps=n,nominal=sum(floats(h,'n')),used=sum(floats(h,'used')),
                   volume=sum(floats(h,'prior'))/sum(floats(h,'n')))
            for k in ('A','B','zero'):
                l=np.array([float(a[k])+log(float(a['prior']))for a in h])
                w=np.exp(l-lse(l))
                d[k+'_ess_min']=min(floats(h,k+'_ess'))
                d[k+'_peak_max']=max(floats(h,k+'_peak'))
                d[k+'_peak']=max(w*floats(h,k+'_peak'))
                d[k+'_ess']=1./sum(w*w/floats(h,k+'_ess'))
            for a,b,c in [('A','zero','A0'),('B','zero','B0'),('B','A','BA')]:
                contrast(d,h,a,b,c,'prior')
                d['half_'+c]=max(abs(float(t[a+'_half'])-float(t[b+'_half']))for t in h)
            d['flag']=int(n<8 or any(d[q+'_ess_min']<100 or d[q+'_peak_max']>.05 for q in ('A','B','zero')))
            comparison.append(d)
        for lab,h in labels(per,DESIGN+' left right'):
            assert len(h)==n
            d=dict(**lab,reps=n)
            prior=np.array(floats(h,'prior'))
            d['volume']=(prior@floats(h,'share'))/sum(prior)
            for k in ('zero','A','B'):
                ln=np.log(prior)+[float(scores[key(t,DESIGN+' rep')][k])for t in h]
                d[k]=np.exp(ln-lse(ln))@np.exp([float(t[k])for t in h])
            zones.append(d)
    for i,g in labels(zones,DESIGN):
        for j in ('A','B','zero','volume'):assert abs(sum(floats(g,j))-1.)<1.e-7
    for t in comparison:
        if t['tag']not in ('stLegal','vrLegal')or float(t['guard'])!=5 or float(t['minimum'])!=0 or float(t['rho'])!=0:continue
        path='linked_mass'if t['tag']=='stLegal'else 'rotation_mass'
        r,=[u for u in read('results/'+path+'.csv') if t['component']==u['component']and t['primary']==u['primary']
                and float(u['lim'])==13 and u['law']=='high'and u['model']=='photocentre']
        test.append({**t,'previous':r['BF_BA'],'old_ess':r['min_ess'],'old_peak':r['max_peak'],
                     'old_se':r['se_BA'],'shift':t['ln_BA']-float(r['ln_BA'])})
    for s,v in [('audit',controls),('matched',comparison),('matched_period',zones),('matched_checks',test)]:
        if v:summary('rotation_'+s,v)
    print('flagged matched',sum(t['flag']for t in comparison if t['tag']!='rotSmall'))
    if full:aggregate(True,{'vrXState':(8,8)},'rotation_amplified')
if __name__=='__main__':process('--full'in sys.argv)
