"""Empirical-PSF fits, visit-level predictions and camera controls.

Only compare the sums over exactly the same held-out CCD samples.
A visit belongs to one test fold per complete scheme. Never combine
the schemes, which reuse the same data, into one significance test.
"""
from pair_views import *
from math import floor
from collections import Counter
N={'A33':(97,731),'B33':(94,711),'A34':(58,445)}
preferred={'A33':'jerk_drift','B33':'arc_drift','A34':'linear_drift'}
single='single_drift_angle'
def oriented(r):
    x=float(r['ratio'])
    if not x:return r.copy()
    a=int(x>1.)
    z=r.copy()
    z.update(faint_ratio=min(x,1./x),reversed=a)
    for k in ('early','mid','late'):
        z['faint_pa_'+k]=(float(r['pa_'+k])+180.*a)%360.
    for k in 'E N vE vN aE aN jE jN'.split():
        if r.get(k,'')!='':z['faint_'+k]=(-1.)**a*float(r[k])
    return z
def images():
    x=rows('epBest','fit')
    assert len(x)==54
    bound(x,'verify',1.e-6);bound(x,'gradient',1.e-5)
    assert all(int(r['status'])>0 and float(r['fail'])==0 and int(r['bad'])==0 for r in x)
    summary('ep_shape',[oriented(r)for r in x])
    out=[]
    for tag,n in [('skyTrial',12),('skyCamera',6),('skyParts',24)]:
        a=rows(tag,'joint');assert len(a)==n
        for k in ('check','numeric','derivative'):bound(a,k,1.e-5)
        assert all(int(r['status'])>0 and r['rank']==r['npar'] for r in a)
        out.extend(oriented(r)for r in a)
    summary('ep_joint',out)
def family(k):
    if k[:4]in ('drop','skip'):return k[:4]
    if k[:3]=='fov':return 'camera'
    if k in ('even','odd'):return 'alternating'
    assert k in ('low','high')
    return 'strips'
def compare(a,m,ref=single):
    delta=[float(r[ref])-float(r[m]) for r in a]
    s=sum(delta);L=sum(floats(a,ref))
    return dict(test_n=len(a),nccds=sum(floats(a,'n')),total=L-s,baseline=L,
                gain=s,fraction=s/L,win=sum(t>0. for t in delta),mid=median(delta),
                worst=min(delta),best=max(delta),remove_largest=s-max(delta))
def check_folds(tag,expected,additional_fixed=None):
    F=rows(tag,'fit');v=rows(tag,'visit')
    if additional_fixed:
        # The stationary null was run separately on the identical observations.
        fixed=rows(additional_fixed,'fit')
        assert len(fixed)==2*expected and all(t['model']=='fixed_drift' for t in fixed)
        F+=fixed
        by_id=group(rows(additional_fixed,'visit'),'code method train held tid')
        assert len(by_id)==len(v)
        for r in v:
            s,=by_id.pop(tuple(r[k]for k in 'code method train held tid'.split()))
            assert r['n']==s['n'] and 'fixed_drift'not in r
            r['fixed_drift']=s['fixed_drift']
        assert not by_id
    bound(F,'verify',1.e-6);bound(F,'gradient',1.e-5)
    d=group(v,'code train held')
    assert len(d)==expected
    out=[]
    for lab,a in labels(F,'code train held model'):
        key=lab['code'];cv=lab['train'];mod=lab['model'];h=lab['held']
        f,t=sorted(a,key=lambda r:r['sample'])
        assert [f['sample'],t['sample']]==['fit','test']
        obs=d[key,cv,h]
        assert len(obs)==int(t['visits'])==len(set(r['tid']for r in obs))
        assert abs(sum(floats(obs,mod))-float(t['loss']))<1.e-6
        assert sum(floats(obs,'n'))==int(t['n'])
        if int(h)<0:
            assert int(t['n'])+int(f['n'])==N[key][1]
            assert int(f['status'])>0 and int(t['bad'])==0 and float(t['fail'])==0.
            if family(cv)!='strips':assert int(t['visits'])+int(f['visits'])==N[key][0]
        rec=dict(**lab,scheme=family(cv),train_n=f['visits'],train_ccd=f['n'],fit_loss=f['loss'],
                  fit_bad=f['bad'],test_bad=t['bad'],fit_fail=f['fail'],test_fail=t['fail'],
                  split_visits=int(family(cv)!='strips'),**compare(obs,mod))
        for c in ('status','iter','seedE','seedN','seedvE','seedvN','sep_mid','pa_mid','ratio','faint_pa_mid','faint_ratio','E','N','vE','vN'):
            rec[c]=oriented(f).get(c,'')
        rec['warning']=int(int(f['status'])==0 or max(int(f['bad']),int(t['bad']))>0 or max(float(f['fail']),float(t['fail']))>.001)
        out.append(rec)
    return out,v
def predictions():
    d,v=check_folds('epFoldMain',42)
    assert len(d)==252
    summary('ep_validation',d)
    dates={}
    for code,k in [('A33','a33'),('B33','w33'),('A34','a34')]:
        for r in read(W+k+'_images.csv'):dates[code,r['tid']]=float(r['time'])/8.64e13
    x=[]
    for r in v:
        if family(r['train'])=='strips':continue
        x.append(dict(**r,scheme=family(r['train']),day=dates[r['code'],r['tid']]))
    summary('ep_visit_predictions',x)
    totals=[]
    for lab,g in labels(x,'code scheme'):
        key=lab['code'];n,ccds=N[key]
        assert len(g)==n==len(set(r['tid']for r in g)) and sum(floats(g,'n'))==ccds
        for mod in ('linear_drift','arc_drift','jerk_drift'):
            for ref in ('single_drift',single,'fixed_drift','linear_drift','arc_drift'):
                if ref==mod:continue
                rec=dict(**lab,model=mod,reference=ref,**compare(g,mod,ref))
                for size,q in [(1.,'day'),(3.,'three_day'),(30.,'month')]:
                    bins=defaultdict(float)
                    for r in g:bins[floor(r['day']/size)]+=float(r[ref])-float(r[mod])
                    h=list(bins.values())
                    rec[q+'_count']=len(h);rec[q+'_wins']=sum(t>0. for t in h)
                    rec[q+'_omit_best']=sum(h)-max(h)
                totals.append(rec)
    summary('ep_prediction_totals',totals)
    return d
def controls(science):
    g,_=check_folds('epField',64)
    td=[r for r in science if r['train']=='odd'and r['code']!='A34'and r['model']in ('linear_drift','arc_drift','jerk_drift',single)]
    meta=read('results/gaia_profile_holdouts.csv')
    ids={(r['code'],r['star']):r['source_id']for r in meta if r['method']=='field'}
    a=[];b=[]
    for key,t in labels(td+g,'code model'):
        ref,=[z for z in t if z['held']=='-1']
        others=[z for z in t if z['held']!='-1']
        assert len(others)==32
        for z in t:a.append(dict(source_id=ids[key['code'],z['held']],**z))
        if key['model']==single:continue
        for quality in ('all','clean'):
            v=[z for z in others if quality=='all' or not z['warning']]
            rank=dict(**key,quality=quality,n=len(v),excluded=32-len(v),test_visits=ref['test_n'])
            for c in ('gain','fraction','mid','remove_largest'):
                rank[c]=ref[c];rank[c+'_rank']=1+sum(z[c]>=ref[c] for z in v)
                rank[c+'_control_max']=max(z[c]for z in v)
            b.append(rank)
    summary('ep_field_checks',a);summary('ep_field_ranks',b)
if __name__=='__main__':
    images();d=predictions()
    if '--full'in sys.argv:controls(d)
