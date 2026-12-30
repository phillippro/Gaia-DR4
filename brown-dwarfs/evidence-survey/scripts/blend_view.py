"""Audit J2325 and J1316 two-spectrum fits.

Signed columns refer to an apparent change of measured velocity per
milliarcsecond of *observed* along-scan displacement. Preserve legacy
identifiers only for matching individual input files.
"""
from ground_view import *
from scipy.special import logsumexp
from math import log
R=S/'cold/rvs_control'
SIG={'wrong':'plus','physical':'minus','reverse':'alplus','geometry':'alminus','null':'static','motion':'doppler'}
def field(d,k):return np.array([float(r[k])for r in d])
def table(tag,kind,count=None):
    files=sorted((R/tag).glob(kind+'*.csv'))
    assert files and (count is None or len(files)==count),(tag,kind,len(files))
    return [r for path in files for r in rd(path)]
def diff(x,y,e=1.e-6):assert abs(x-y)<e,(x,y)
def convert(d):
    return [{**{k:v for k,v in a.items()if k!='model'},'scenario':SIG[a['model']]}for a in d]
def receipt():
    src=[];epochs=[];checks=[];inputs=[];data=[]
    for key,N,N0,valid,m in [('w30',126,102,0,2),('w33',59,49,26,1)]:
        for row in rd(R/(key+'_sources.csv')):
            file=S.parent/row['file']
            assert file.stat().st_size==int(row['bytes']) and sha256(file.read_bytes()).hexdigest()==row['sha256']
            src.append(dict(key=key,**row))
        d=rd(R/(key+'_epochs.csv'));s=rd(R/(key+'_scans.csv'))
        assert N==len(d)==len(set(r['tid']for r in d))
        assert sum(int(x['keep'])for x in d)==N0 and sum(int(x['valid'])for x in d)==valid
        check(d,'offset_s',5.)
        assert max(abs(hypot(n(x,'U'),n(x,'V'))-1.)for x in d)<5.e-5
        q=[n(r,'diff')for r in s if np.isfinite(n(r,'diff'))]
        assert len(q)>40 and max(q)<.01
        assert len([r for r in d if r['frame']=='neighbour_times'])==m
        pf=[abs(n(x,'pf')-n(x,'estimate'))for x in d if x['frame']=='AF']
        assert max(pf)<.012
        inputs.append(dict(key=key,epochs=N,keep=N0,valid=valid,computed=m,comparisons=len(q),
            max_scan=max(q),max_pf=max(pf),max_dt=max(abs(field(d,'offset_s')))))
        epochs+=d;checks+=s
        with np.load(R/(key+'.npz'))as z:
            assert [int(x['tid'])for x in d]==list(z['id'])
    output('blend_inputs',src);output('blend_match',inputs);output('blend_epochs',epochs);output('blend_angles',checks)
    lines=table('mixLine','w',12);output('blend_constant',lines)
def compare():
    out=[];sensitivity=[]
    for tag,count in [('mixMain',48),('mixTypes',24),('mixTestS',32),('mixTestU',32),('mixTestSx',16),('mixTestUx',16)]:
        q=table(tag,'results_',count)
        assert len(q)==count*(630 if tag.endswith('x')else 270)
        for k in ['origin_err','orbit_err','engine']:check(q,k,1.e-5)
        for k in ['check','dot','norm']:check(q,k,.01)
        keys='tag key pair mask weight vis form N gstep scatter kind prior'
        for lab,g in grouped(q,keys):
            reps=len(set(t['rep']for t in g))
            # First integrate the common line fraction and both RV
            # signs. Equal numbers of orbit samples per replicate.
            for flux in (['mean']+sorted(set(v['f']for v in g))if tag=='mixMain' else ['mean']):
                d=[t for t in g if flux=='mean'or t['f']==flux]
                base=[t for t in d if t['ref']=='cat'and t['s']==t['node']=='0']
                offset=logsumexp(field(base,'log'))-log(len(base))
                stat=defaultdict(list)
                for r in d:
                    node=int(r['node'])
                    sc={(0,0):'static',(0,1):'doppler',(1,0):'alplus',(1,1):'plus',(-1,0):'alminus',(-1,1):'minus'}
                    stat[r['ref'],r['corr'],sc[int(r['s']),abs(node)]].append(r)
                for (origin,corr,trial),u in stat.items():
                    ns=2 if trial in ('plus','minus','doppler')else 1
                    assert len(u)==reps*ns*(3 if flux=='mean' else 1)
                    a=field(u,'log');p=np.exp(a-logsumexp(a))
                    y=logsumexp(a)-log(len(a))
                    err=[]
                    for h in sorted(set(x['rep']for x in u)):
                        def byrep(t):
                            v=[b for b in t if b['rep']==h]
                            return logsumexp(field(v,'log'))-log(len(v))
                        err.append(byrep(u)-byrep(base))
                    point=dict(**lab,flux=flux,origin=origin,correction=corr,scenario=trial,
                        reps=reps,ln=y,baseline=offset,change=y-offset,
                        spread=np.ptp(err),min_ess=min(field(u,'ess')),max_share=max(field(u,'top')),
                        flag_edge=int(p@field(u,'edge')>.03),**{k:p@field(u,k)for k in ('edge','f','varRV','reversed')})
                    if origin=='cat'and corr=='0':out.append(point)
                    else:sensitivity.append(point)
    output('blend_integrated',out);output('blend_reference',sensitivity)
def validation():
    h='key pair method mask vis'
    folds=[];sums=[];points=[];delta=[];models=[]
    for tag,m,dn in [('mixHold',36,36),('mixDemean',8,32),('mixMoving',4,4),('mixFine',4,4)]:
        d=convert(table(tag,'delta_',dn));c=convert(table(tag,'full_',m))
        for tab in [d,c]:
            check(tab,'err',.0004);check(tab,'inject_check',.0002)
        delta.extend(dict(tag=tag,**x) for x in d)
        models.extend(dict(tag=tag,**x) for x in c)
        z=by(c,h+' scenario')
        unique(c,h+' scenario')
        for typ,store in [('fold_',folds),('visit_',points)]:
            b=convert(table(tag,typ,m))
            for lab,g in grouped(b,h+' scenario block'):
                r=z[tuple(lab[k]for k in (h+' scenario').split())][0]
                assert sum(int(x['n'])for x in g)==n(r,'epochs')
                assert max(abs(field(g,'diff')+field(g,'train')-n(r,'gain')))<1.e-5
                a=field(g,'diff')
                sums.append(dict(tag=tag,**lab,blocks=len(g),rows=r['epochs'],ln=n(r,'gain'),predict=a.sum(),
                    low=min(a),high=max(a),least_train=min(field(g,'train')),greatest_train=max(field(g,'train')),
                    positive=sum(a>1.e-8)))
                for t in g:
                    row={k:t[k]for k in 'key num pair mask vis block k scenario n tmin tmax train observed diff'.split()}
                    if typ=='visit_':
                        row.update({k:t[k]for k in ['tid','sn','sigma']})
                        # Stored pair coordinates here are the negative-AL trial.
                        row['plus1']=-n(t,'pair1');row['plus2']=-n(t,'pair2')
                    store.append(dict(tag=tag,**row))
    output('blend_variable',delta);output('blend_full',models);output('blend_checks',sums)
    output('blend_folds',folds);output('blend_visits',points)
    coarse=by([t for t in models if t['tag']=='mixHold'],h+' scenario')
    resolution=[]
    for r in models:
        if r['tag']!='mixFine':continue
        q=coarse[tuple(r[k]for k in (h+' scenario').split())][0]
        resolution.append(dict(key=r['key'],num=r['num'],scenario=r['scenario'],coarse=q['gain'],fine=r['gain'],
                                change=n(r,'gain')-n(q,'gain')))
    output('blend_resolution',resolution)
    score={**SIG,'signed':'minus_vs_alplus','increment':'minus_vs_alminus','rotation':'minus_vs_plus',
       'both':'pooled_AL','largest':'maximum','best':'peak'}
    seed={'geom':'alminus','edge':'alplus','null':'static','orbit1':'minus1','orbit2':'minus2'}
    power=[]
    for tag,num in [('mixPower',36),('mixBands',24),('mixSeasons',32)]:
        d=table(tag,'power_',num)
        verify(d)
        for r in d:
            r['score']=score[r['score']];r['insert']=seed[r['insert']]
        power+=d
    output('blend_transfer',power)
def scope():
    score=[];levels=[];tests=[]
    for tag,num in [('mixShape',12),('mixShapeBands',24),('mixShapeSeasons',12)]:
        d=convert(table(tag,'score_',num));q=convert(table(tag,'level_',num))
        z=convert(table(tag,'test_',num))
        assert len(q)==161*(len(d)-num)
        for r in d:diff(n(r,'stat')+n(r,'ln'),n(r,'total'))
        check(d,'checked',.012);check(z,'injection',.001)
        for r in z:
            for k,v in [('pupper','gt'),('plower','lt')]:diff(n(r,k),(n(r,v)+1.)/(n(r,'n')+1.))
        score+=d;levels+=q;tests+=z
    lookup=by(score,'key mask method num scenario')
    for lab,g in grouped(levels,'key mask method num scenario'):
        diff(n(g[80],'scale'),0.);diff(n(g[80],'ln'),0.)
        diff(n(g[120],'scale'),1.)
        diff(n(g[120],'ln'),n(lookup[tuple(lab.values())][0],'ln'))
    d=table('scopeRVS','raw_',48);a=rd(R/'scopeRVS/maxima.csv')
    for r in d:
        if r['scenario']=='zero':r['scenario']='doppler'
    for r in a:
        if r['scenario']=='zero':r['scenario']='doppler'
    assert len(d)==2*5*84 and len(a)==2*5*10
    for r in d+a:
        m=1.-n(r,'exact')
        diff(n(r,'p'),(n(r,'ge')+m)/(n(r,'n')+m))
        assert n(r,'n')=={'half':4096,'year':64}.get(r['block'],32768)
        if not r.get('group'):
            t=lookup[tuple(r[k]for k in 'key mask method num scenario'.split())][0]
            diff(n(t,'ln'),n(r,'ln'));diff(n(t,'stat'),n(r,'stat'))
    for lab,h in grouped(d,'key block'):
        assert len(set(r['checksum']for r in h))==1
        for r in a:
            if not all(r[k]==v for k,v in lab.items()):continue
            assert r['checksum']==h[0]['checksum']
            if r['group']=='any_model':
                diff(n(r,'ln'),max(field(h,'ln')))
                assert n(r,'trials')==len(h)
    output('blend_conditioned',score);output('blend_amplitudes',levels);output('blend_injected',tests)
    output('blend_signs',d);output('blend_scope',a)
if __name__=='__main__':
    receipt();scope();validation();compare()
