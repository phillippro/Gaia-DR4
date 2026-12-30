"""Brightness and colour matched local Gaia controls.

The selection intentionally does not use residuals, RUWE, parallax,
proper motion, binary classifications or archive flags. Only positions
and magnitudes set the order, before any epoch fit.
"""
from epochs import *
from pathlib import Path
F=D/'field'
Z=P/'near'
Z.mkdir(exist_ok=True)
fields={'w14':'hip14field','w03':'w03bright','w13':'w13bright','w07':'w07bright','w21':'w21bright','w25':'w25bright','h206':'h206bright'}
names={r['key']:r['a_id']for r in rd(P/'targets.csv')}
names['h206']='6843672087120107264'
def angular(r,z):
    p,d,x,y=np.radians([float(r[k])for k in ('ra','dec')]+[float(z[k])for k in ('ra','dec')])
    return np.degrees(2.*np.arcsin(np.sqrt(np.sin((d-y)*.5)**2+np.cos(d)*np.cos(y)*np.sin((p-x)*.5)**2)))
def color(r):return float(r['phot_g_mean_mag'])-float(r['phot_rp_mean_mag'])
def plan():
    calls=[];sample=[];alltargets=set(names.values())
    for key,name in fields.items():
        f=F/(name+'.csv')
        if not f.exists():continue
        rows=rd(f)
        main,=[r for r in rows if r['source_id']==names[key]]
        base=[]
        for r in rows:
            if r['source_id'] in alltargets or not r['phot_rp_mean_mag']:continue
            dm=float(r['phot_g_mean_mag'])-float(main['phot_g_mean_mag']);dc=color(r)-color(main)
            if abs(dm)>.71 or abs(dc)>.30:continue
            base.append(dict(field=key,distance=angular(r,main),dG=dm,dc=dc,**r))
        base.sort(key=lambda r:(r['distance'],r['source_id']))
        g=base[:40]
        for i,r in enumerate(g):r['rank']=i+1
        print(key,len(rows),len(base),len(g))
        sample.extend(g)
        for i in range(0,len(g),8):
            ids=','.join(t['source_id']for t in g[i:i+8])
            url='https://gea.esac.esa.int/data-server/data?ID='+ids+'&RELEASE=Gaia+DR4&RETRIEVAL_TYPE=EPOCH_ASTROMETRY&FORMAT=csv&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
            calls.append(dict(key=key,ids=ids,file=f'{key}_epoch{i//8}.csv',url=url))
    assert len(set(r['source_id']for r in sample))==len(sample)
    save(Z/'sample.csv',sample,list(dict.fromkeys(k for r in sample for k in r)))
    save(Z/'requests.csv',calls)
def parse_file(f,ids):
    rows=rd(f)
    assert all(r['source_id']in ids for r in rows)
    assert len(rows)==len(set((r['source_id'],r['transit_id'])for r in rows))
    return rows
def reduce_one(r,tag):
    t,y,e,h,c,use,fl=map(lambda z:arr(r[z]),('obs_time_tcb','centroid_pos_al','centroid_pos_error_al','scan_pos_angle','colour_factor_al','used_by_agis_al','ccd_proc_flags'))
    mask=(use==1.)&(e>0)&(t>0)&np.isfinite(t+y+e+h+c)
    if sum(mask)<4:return
    m,b=int(token(r['multipeak'])),int(token(r['blended']))
    if m+b:return
    err=np.hypot(e,np.median(e[mask]))
    mask&=abs(y-np.median(y[mask]))<=5.*err
    n=sum(mask)
    if n<4:return
    pf,corr=float(r['parallax_factor_al']),float(r['obs_time_bary_corr'])
    assert abs(pf)<1.1 and abs(corr)<6.e11
    w=e[mask]**-2
    def avg(v):return (w@v[mask])/w.sum()
    theta=np.deg2rad(h)
    day=(avg(t)+corr)/8.64e13
    a=avg(y)
    face=1./np.sqrt(w.sum())
    chi=w@((y[mask]-a)**2)/(n-1)
    return dict(field=tag,source_id=r['source_id'],transit_id=r['transit_id'],bjd=day+2455197.5,t=day-7.5*Y,y=a,
                u=avg(np.sin(theta)),v=avg(np.cos(theta)),colour=avg(c),pf=pf,n=n,formal=face,chi=chi,scaled=face*np.sqrt(max(1.,chi)))
def from_xml(file,k):
    names=('obs_time_tcb','centroid_pos_al','centroid_pos_error_al','scan_pos_angle','colour_factor_al','used_by_agis_al','ccd_proc_flags')
    rows=[]
    for table in parse(str(file)).iter_tables():
        for r in table.array:
            v={a:str(r[a])for a in ['source_id','transit_id','multipeak','blended','parallax_factor_al','obs_time_bary_corr']}
            for a in names:
                v[a]=','.join(str(z)for z in np.ma.asarray(r[a],float).filled(np.nan))
            x=reduce_one(v,k)
            if x is not None:rows.append(x)
    return rows
def prepare(root,partial=False):
    out=[];recs=[];counts=[]
    for q in rd(Z/'requests.csv'):
        f=root/q['file'];ids=q['ids'].split(',')
        if partial and not f.exists():continue
        rows=parse_file(f,ids)
        h={v for v in ids if not any(a['source_id']==v for a in rows)}
        recs.append(dict(**q,size=f.stat().st_size,sha256=sha(f),transits=len(rows),missing=' '.join(sorted(h))))
        k=q['key']
        for i in ids:
            g=[r for r in rows if r['source_id']==i]
            t=[v for v in (reduce_one(r,k)for r in g) if v is not None]
            counts.append(dict(field=k,source_id=i,n=len(g),kept=len(t),ccd=sum(v['n']for v in t)))
            out.extend(t)
    folder=Z/'test' if partial else Z
    folder.mkdir(exist_ok=True)
    ref=from_xml(S.parent/'multi-host/input/reference/206893.xml','h206')
    guard={r['transit_id']:r for r in rd(S.parent/'multi-host/input/reference/206893_xml.csv')}
    assert len(guard)==56
    cross=[(r,guard[r['transit_id']])for r in ref if r['transit_id']in guard]
    print('HD 206893',len(ref),len(cross),'delta',max(abs(r['y']-float(a['y']))for r,a in cross))
    # Populate target aperture with the same reduction as controls.
    for k in fields:
        if k=='h206':continue
        peak=[r for r in rd(P/'input'/(k+'.csv'))if r['body']=='A' and r['mode']=='standard']
        for r in peak:
            v={b:r[b]for b in out[0].keys() if b in r}
            assert r['source_id']==names[k] and abs(float(r['shift']))<1.e-6
            v.update(field=k,bjd=float(r['day'])+2455197.5)
            ref.append(v)
    save(folder/'targets.csv',ref)
    save(folder/'times.csv',sorted(out,key=lambda a:(a['field'],a['source_id'],a['t'])))
    save(folder/'archive.csv',recs);save(folder/'counts.csv',counts)
    print(len(out),len(counts),sum(r['kept']>=20 for r in counts),sum(r['n']for r in counts))
if __name__=='__main__':
    if sys.argv[1]=='plan':plan()
    else:prepare(Path(sys.argv[1])/'ngref','partial' in sys.argv)

