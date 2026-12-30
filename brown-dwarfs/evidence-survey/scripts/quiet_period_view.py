"""Compare the J1316 signals with absolute astrometry of other sources.

Report per-star local tests, not a combined detection significance.
The detector and official positions describe overlapping data and the
nearby stars can share many scan groups. Keep template direction and
scale when testing a common vector rather than counting peaks alone.
"""
from pair_views import *
from hashlib import sha256
from urllib.parse import urlparse,parse_qs
import numpy as np
MODES='gaia image matched matchGaia difference'.split()
def provenance():
    d=read(W+'quiet_geometry.csv')
    s={(r['field'],r['order']):r['source_id']for r in read(W+'quiet_stars.csv')}
    assert len(d)==64 and len(group(d,'source_id'))==64
    for key,t in labels(d,'file'):
        p=D/'cold'/'data'/'windows'/key['file']
        digest=sha256(p.read_bytes()).hexdigest()
        assert len(t)==4
        for x in t:
            assert x['sha256']==digest and p.stat().st_size==int(x['bytes'])
            assert x['source_id']==s[x['field'],x['order']]
            query=parse_qs(urlparse(x['url']).query)
            assert query['RETRIEVAL_TYPE']==['EPOCH_ASTROMETRY']
            assert set(query['ID'][0].split(','))==set(a['source_id']for a in t)
            assert float(x['max_sec'])<2. and float(x['max_angle'])<.001
        with np.load(W+key['file'][:-4]+'.npz')as a,np.load(W+key['file'][6:-4]+'.npz')as b:
            assert np.array_equal(a['tid'],b['tid']) and np.array_equal(a['ccd'],b['Z'][:,3])
    print('verified',len(d),sum(floats(d,'ccds')),sum(floats(d,'agis')))
    return s
def vec(t):return np.array([float(t['x'+str(i)])for i in range(4)])
def summarize(g,s):
    v=rows('epPeriod','visits')
    byid=group(v,'code star mode')
    assert len(g)==64*5*7 and len(byid)==320
    raw=[];templates=[];med=[]
    refs=rows('alias53','stability')
    for (key,j,mode),t in group(g,'code star mode').items():
        data=byid[key,j,mode]
        assert len(t)==7
        assert all(int(r['n'])==len(data)and s[key,j]==r['source_id']for r in t)
        assert all(r['rank']==r['dim']for r in t)
        assert len({r['tid']for r in data})==len(data)
        if mode in ('matched','matchGaia'):
            assert set(r['tid']for r in data)==set(r['tid']for r in byid[key,j,'difference'])
        for r in t:
            x=vec(r)
            H=np.array([[float(r[f'H{i}_{k}'])for k in range(4)]for i in range(4)])
            b=np.array([float(r[f'b{i}'])for i in range(4)])
            assert max(abs(H@x-b))<1.e-5
            assert abs(x@b-float(r['power']))<1.e-5
            assert abs(np.linalg.norm(x.reshape(2,2),2)-float(r['axis']))<1.e-7
            tail=float(r['tail'])
            assert abs(round(tail*512.)-tail*512.)<1.e-8
            z=dict(r)
            if abs(float(r['period'])-90.27)<.0001:
                for ref in refs:
                    if ref['fold']!='all' or ref['case']!='joint' or ref['mode']!='reference' or ref['code'][0]!=key[0].lower():continue
                    h=vec(ref);F=h@H@h
                    estimate=(h@b)/F
                    corr=(h@b)/np.sqrt(F*max(1.e-15,x@b))
                    templates.append(dict(code=key,star=j,source_id=r['source_id'],mode=mode,
                         prescription=ref['model'],side=ref['side'],period=r['period'],
                         reference_axis=ref['axis'],axis=r['axis'],local_tail=tail,scale=estimate,
                         scale_geometric=(h@x)/(h@h),weight=F,rhs=h@b,alignment=corr,
                         fixed_gain=2.*(h@b)-F,free_gain=(h@b)**2/F))
            raw.append(z)
    summary('nearby_periods',raw)
    summary('nearby_waveforms',templates)
    def spread(r,x,k):
        q=np.quantile(x,[.16,.5,.84]);r[k+'16'],r[k+'50'],r[k+'84']=q
    for lab,t in labels(raw,'code mode period'):
        q=dict(**lab,stars=len(t),n05=sum(p<.05 for p in floats(t,'tail')),n01=sum(p<.01 for p in floats(t,'tail')))
        assert len(t)==32
        for k in ('tail','axis','power','n','typical','med','x0','x1','x2','x3'):spread(q,floats(t,k),k)
        med.append(q)
    summary('nearby_period_summary',med)
    scores=[]
    for lab,t in labels(templates,'code mode side prescription'):
        F=np.array(floats(t,'weight'));b=np.array(floats(t,'rhs'))
        assert len(F)==32
        loo=(sum(b)-b)/(sum(F)-F)
        s=dict(**lab,stars=len(t),positive=sum(b>0.),improve=sum(2.*b>F),
               common=sum(b)/sum(F),axis=float(t[0]['reference_axis']),loo_min=min(loo),loo_max=max(loo),
               biggest=max(F)/sum(F),above=sum(b>F))
        for k in ('scale','scale_geometric','alignment','fixed_gain'):spread(s,floats(t,k),k)
        scores.append(s)
    summary('nearby_template_summary',scores)
if __name__=='__main__':
    s=provenance()
    summarize(rows('epPeriod','field'),s)
