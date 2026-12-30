"""Alternative Gaia likelihood inputs built by exact transit ID, preserving
the original tangent frame, broad perspective correction and Hipparcos rows.
Where the scan time convention changes, the catalog perspective adjustment
is evaluated to first order by keeping the previous per-transit term. No
Gaia catalogue astrometric prior is added. The HD 206893 baseline is
already strict so that system instead gets the reduced cache comparison.
"""
from audit_gaia import *
GOUT=D/'inputs'/'gaia'
def source_file(k):
    if k=='206893':return S/'reference'/'206893_al.csv'
    if k.isdigit():return S/'source'/(k+'_al.csv')
    return S/('source' if k=='gqlup' else 'young')/(k+'_xml.csv')
def snapshot():
    for r in read(P/'reductions.csv'):
        k=r['hd'];f=source_file(k);b=G/(k+'_source.csv')
        if not b.exists():shutil.copyfile(f,b)
        assert digest(b)==digest(f)
def records(k):
    source=read(G/(k+'_source.csv'));strict=read(G/(k+'_qc.csv'))
    old,fresh=(strict,source) if k=='206893' else (source,strict)
    entries={r['transit_id']:r for r in fresh}
    select=np.array([v['transit_id'] in entries for v in old])
    rows=[entries[v['transit_id']] for v in old if v['transit_id'] in entries]
    assert len(rows)==sum(select)==len(fresh)
    assert len(set(x['source_id'] for x in rows+old))==1
    def field(r,k):return np.array([float(a[k]) for a in r])
    assert max(abs(field(old,'mjd_tcb')[select]-field(rows,'mjd_tcb')))<.0065
    time=field(rows,'mjd_tcb')
    assert np.all(np.diff(time)>0.)
    r=dict(time=time,dy=field(rows,'y')-field(old,'y')[select],
      dangle=field(rows,'psi')-field(old,'psi')[select],pa=field(rows,'psi'),
      pf=field(rows,'pf'),factor=field(rows,'tmpl'),sigma=field(rows,'sig'),
      ids=np.array([str(a['transit_id']) for a in old]),keep=select,
      yr=field(rows,'t'),fp=digest(G/(k+'_source.csv')))
    return r
def convert(k):
    g=records(k);iswide=k.isdigit() or k=='pztel';kk=k if k!='pztel' else '174429'
    dst=GOUT if iswide else D/'young'/'data'
    path=dst/(kk+'.npz' if iswide else kk+'_strict.npz')
    src=(D/('inputs' if iswide else 'young/data'))/(kk+'.npz')
    with np.load(src,allow_pickle=False) as z:d=dict(z)
    s=g['keep'];n=sum(s)
    assert np.array_equal(g['ids'],d['transits' if iswide else 'ids'])
    assert max(abs(g['yr']-(g['time']-57936.375)/365.25))<1.e-8
    floor=0. if k=='206893' else .035
    u,v=np.sin(g['pa']),np.cos(g['pa'])
    H=np.c_[u,v,u*g['yr'],v*g['yr'],g['factor']]
    if iswide:
        ix=np.flatnonzero(np.r_[s,np.ones(len(d['tg'])-len(s),bool)])
        for key in ['tg','yg','s','c','pf','H']:d[key]=d[key][ix]
        d['Cg']=d['Cg'][np.ix_(ix,ix)];d['ng']=np.asarray(n)
        d['transits']=g['ids'][s]
        sel=slice(n);d['tg'][sel]=g['time'];d['yg'][sel]+=g['dy'];d['pf'][sel]=g['pf']
        d['H'][sel]=H;d['s'][sel]=u;d['c'][sel]=v
        d['Cg'][sel,sel]=np.diag(g['sigma']**2+floor**2)
        assert np.allclose(d['H'][:,0],d['s']) and len(d['H'])==len(d['tg'])
    else:
        keep=np.ones(len(d['y']),bool);keep[d['category']==2]=s
        ix=np.flatnonzero(keep)
        for key in ['y','t','category','lag','ux','uy','pf','rv_days','H']:d[key]=d[key][ix]
        d['C']=d['C'][np.ix_(ix,ix)];d['ids']=g['ids'][s]
        a=d['category']==2
        d['y'][a]+=g['dy'];d['t'][a]=g['time'];d['pf'][a]=g['pf']
        d['ux'][a]=u;d['uy'][a]=v;d['H'][a,:5]=H
        d['C'][a,a]=g['sigma']**2+floor**2
        if k=='hd1160':
            # Update C in the tangent frame of A. Rotate the small scan-angle
            # difference by recalculating the full two-frame projection.
            c=records('hd1160c');assert c['keep'].all()
            def axes(tag):
                q=read(G/(tag+'_source.csv'))[0]
                ra,dec=np.deg2rad([float(q[z]) for z in ('ra0','dec0')])
                a,b,x,y=np.cos(ra),np.sin(ra),np.cos(dec),np.sin(dec)
                return np.array([[-b,a,0],[-a*y,-b*y,x],[a*x,b*x,y]])
            mat=axes('hd1160')@axes('hd1160c').T
            os=mat[:2,2]/mat[2,2]*(180./np.pi*3600000.)
            a=d['category']==4
            u,v=mat[:2,:2]@np.vstack([np.sin(c['pa']),np.cos(c['pa'])])
            du=u-d['ux'][a];dv=v-d['uy'][a]
            assert max(np.hypot(du,dv))<1.e-5
            d['y'][a]+=c['dy']+os[0]*du+os[1]*dv
            d['t'][a]=c['time'];d['pf'][a]=c['pf']
            d['ux'][a]=u;d['uy'][a]=v;d['C'][a,a]=c['sigma']**2+.50**2
            for q in [0,6]:d['H'][a,q:q+4]=np.c_[u,v,u*c['yr'],v*c['yr']]
            d['H'][a,10]=c['factor']
        # Previous predictions used for one-time verification have old row counts.
        for key in ['xold','yold','chiold']:d.pop(key,None)
        assert (np.linalg.eigvalsh(d['C'])>0.).all() and len(d['t'])==len(d['H'])
    np.savez_compressed(path,**d)
    return dict(key=k,hd=kk,variant='cache' if k=='206893' else 'strict',original=len(s),alternative=n,
        largest_centroid_change=max(abs(g['dy'])),floor=floor,source_file_sha256=g['fp'],file=path.relative_to(D),sha256=digest(path))
if __name__=='__main__':
    if '--capture' in sys.argv:snapshot()
    GOUT.mkdir(exist_ok=True)
    out=[]
    for a in read(P/'reductions.csv'):
        if a['hd']=='hd1160c':continue
        print(a['hd'],flush=True)
        out.append(convert(a['hd']))
    assert len(out)==20
    summary('alternative_inputs',out)

