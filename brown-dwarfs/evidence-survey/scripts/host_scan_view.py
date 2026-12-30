"""Validate host displacement searches and calibration tests.

Shape-only models have no parallax zero point. Empty those fields.
The differential parallax remains identifiable from the two images.
"""
from pair_views import *
from collections import Counter
ID='tag code model setup'
CELL=ID+' side'
def match(d,keys):return tuple(d[k]for k in keys.split())
def gather():
    scale=[];all_peaks=[];at=[];visits=[]
    for tag,n,ng,nr,nv in [('hScan',12,36,108,6354),('hDisp',12,24,72,4236),
                       ('hControl',304,16,912,3856),('hOptic',608,32,1824,6164)]:
        g=rows(tag,'cal');p=rows(tag,'search');v=rows(tag,'visits');w=rows(tag,'reference')
        assert (len(g),len(p),len(w),len(v))==(n,ng,nr,nv)
        z=group(v,CELL)
        for d in g:
            if tag=='hDisp':
                assert int(d['rank'])==int(d['m'])-23
                for field in 'pi1 pi2 parallax colour se_plx'.split():d[field]=''
            if d['fold']=='all' and tag!='hDisp':assert d['rank']==d['m']
            for name in ('dplx','dc'):
                if d[name]:
                    assert float(d['se_'+name])>0.
                    d[name+'_snr']=float(d[name])/float(d['se_'+name])
            scale.append(d)
        for d in p:
            v=z.pop(match(d,CELL))
            assert len(v)==len(set(r['tid']for r in v))==int(d['ntrain'])
            assert abs(sum(floats(v,'gain'))-float(d['power']))<2.e-5
            d['cap_hit']=int(float(d['mass'])>12.9999)
            d['high5']=sum(sorted(floats(v,'gain'))[-5:])
            d['low5']=sum(sorted(floats(v,'gain'))[:5])
            d['near161']=int(abs(1./float(d['P'])-1./161.00673736)<.5/(max(floats(v,'time'))-min(floats(v,'time'))))
            all_peaks.append(d)
            if d['tag']in ('hScan','hControl')and d['side']=='2':
                visits.extend(sorted(v,key=lambda a:-abs(float(a['gain'])))[:12])
        assert not z
        for lab,t in labels(w,CELL+' P'):
            for name in ('all','day3','day30','day60','season','half'):
                a=[r for r in t if r['fold'].split('_')[0]==name or (name in ('season','half')and r['fold'].startswith(name))]
                if not a:continue
                if name=='all':assert len(a)==1
                else:
                    assert len(a)==(2 if name=='half'else 4)
                    assert sum(floats(a,'n_test'))==(112 if lab['code'].startswith('h23')else 241)
                x=dict(**lab,split=name,folds=len(a),test=sum(floats(a,'test')),wins=sum(floats(a,'wins')),
                       caution=sum(floats(a,'extrapolate')),ntest=sum(floats(a,'n_test')))
                join(x,a,'power free free_mass mass')
                at.append(x)
    summary('host_offsets',scale);summary('host_periods',all_peaks);summary('host_trials',at);summary('host_visit_leverage',visits)
    trials=[]
    for tag,n in [('hc23',24),('hc30',24),('hc30p',8)]:
        g=rows(tag,'cap');assert len(g)==n
        bound(g,'maxgap',1.1e-6)
        for r in g:
            assert int(r['reps'])==1023
            assert abs(float(r['tail'])*1024-1-int(r['exceed']))<1.e-6
            assert float(r['mass'])<=float(r['maxmass'])+1.e-6
            trials.append(r)
    for k,t in labels(trials,CELL):
        assert len(set(u['seed']for u in t))==len(t)
        assert max(floats(t,'power'))-min(floats(t,'power'))<2.e-5
        c=[r for r in all_peaks if all(r[x]==k[x]for x in 'code model setup side'.split())]
        if c:
            assert len(c)==1
            assert abs(float(c[0]['power'])-float(t[0]['power']))<2.e-5
    summary('host_false_alarm',trials)
if __name__=='__main__':gather()
