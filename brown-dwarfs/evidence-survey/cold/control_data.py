"""Prepare local field checks of the recurring short-period projection.

The catalogue only publishes a selected subset of period maxima. The
separate epoch panel is defined by position and colour-magnitude cuts.
It is independent of any published period or astrometric diagnostics.
"""
from neighbours import *
from unique_visits import reduce as dedup
import warnings
W=P/'windows'
def field():
    stars={r['key']:r['b_id']for r in rd(P/'targets.csv')}
    v=[r for r in rd(P/'input/w27.csv')if r['mode']=='standard'and r['body']=='B']
    span=np.ptp([float(r['t'])for r in v])*(1.-1.550519768e-8)
    nu=float(next(r for r in rd(D/'spurious.csv')if r['source_id']==stars['w27'])['astro_circ_freq'])
    summary=[];near=[];histo=[];manifest=[]
    for key,name in [('w27','joined27'),('w25','red25'),('w03','red03')]:
        tab=rd(W/(name+'.csv'))
        assert len(tab)==len(set(t['source_id']for t in tab))
        sid=stars[key]
        ref,=[t for t in tab if t['source_id']==sid]
        ctl=[t for t in tab if t['source_id']!=sid]
        manifest.append(dict(key=key,stem=name,rows=len(tab),sha256=sha(W/(name+'.csv')),adql=sha(W/(name+'.adql'))))
        for h in (0,5):
            field='astro_circ_scanangle_freq_fap' if h else 'astro_circ_freq_fap'
            def get(t):
                if not t[field]:return np.nan
                assert int(t['astro_n_obs'])>=15 and float(t[field])<=-.29999
                return float(t['astro_circ_freq'])+(float(t['astro_circ_scanangle_freq_offset'])if h else 0.)
            c=[t for t in ctl if t[field]]
            f=np.array([get(t)for t in c]);y=np.array([float(t[field])for t in c])
            assert np.all((f>0.)&(f<.1001))
            bins=np.floor((f-nu)*span*.5+.5).astype(int)
            m=(bins==0)
            assert np.array_equal(m,abs(f-nu)<1./span)
            for k in np.flatnonzero(m):
                r=c[k]
                near.append(dict(field=key,harm=h,source_id=r['source_id'],p=1./f[k],delta=(f[k]-nu)*span,
                     log10fap=y[k],distance=angular(r,ref),n=r['astro_n_obs'],ruwe=r['ruwe']))
            num=[]
            for k in range(-16,17):
                t=(bins==k)
                histo.append(dict(field=key,harm=h,bin=k,nu=nu+2.*k/span,control=t.sum(),deep=sum(y[t]<-1.89)))
                if k:num.append(t.sum())
            summary.append(dict(field=key,harm=h,controls=len(ctl),available=sum(bool(t['astro_n_obs'])for t in ctl),
                      published=len(c),near=m.sum(),deep=sum(y[m]<-1.89),uniform=len(c)*2./(span*(.1-2.e-5)),
                      side=np.mean(num),side_std=np.std(num),side_ge=sum(np.array(num)>=sum(m)),side_n=len(num),
                      star=sid,span=span,selected=1./nu,target=1./get(ref),log10fap=ref[field]))
    for name,vals in [('catalog',summary),('hits',near),('sidebands',histo),('queries',manifest)]:
        save(W/('local_'+name+'.csv'),vals)
    for r in summary:print(r['field'],r['harm'],r['controls'],r['published'],r['near'],r['side'])
def controls(part=False):
    manifest=rd(W/'control_fetch.csv')
    raw=[];m=[];counts=[]
    for x in manifest:
        f=D/'windows'/x['file']
        if part and not f.exists():continue
        ids=x['ids'].split(',')
        with warnings.catch_warnings():
            warnings.simplefilter('ignore')
            z=from_xml(f,'w27')
        count=0;by=Counter()
        for a in parse(str(f)).iter_tables():
            assert dict((p.name,str(p.value))for p in a.params)['release']=='Gaia DR4'
            for i in a.array['source_id']:by[str(i)]+=1
            count+=len(a.array)
        assert not set(by)-set(ids)
        m.append(dict(**x,raw=count,keep=len(z),size=f.stat().st_size,sha256=sha(f)))
        raw.extend(z)
        for i in ids:
            g=[v for v in z if v['source_id']==i]
            counts.append(dict(source_id=i,raw=by[i],core=len(g),ccd=sum(t['n']for t in g)))
    assert len(raw)==len(set((r['source_id'],r['transit_id'])for r in raw))
    cat=rd(W/'comparison.csv')
    if not part:assert [v['source_id']for v in cat]==[r['source_id']for r in counts]
    d,drop=dedup(raw);n=Counter(a['source_id']for a in d)
    for r in counts:r['keep']=n[r['source_id']]
    dest=W/'sample' if part else W
    dest.mkdir(exist_ok=True)
    for f,items in [('dates',d),('duplicates',drop),('receipts',m),('counts',counts)]:
        if items:save(dest/('control_'+f+'.csv'),items)
    print('extracted',len(m),len(raw),len(d),len(drop),sum(r['keep']>=20 for r in counts))
if __name__=='__main__':
    if 'catalog' in sys.argv:field()
    else:controls('part' in sys.argv)
