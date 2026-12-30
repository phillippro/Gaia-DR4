"""Verify the source IDs and all Gaia AL visits used for the twenty host fits.

The strict CCD check is a separate sensitivity reduction. Preserve the
model's frame and perspective correction in every transfer. Gaia A, C and
RVS are separate inputs. A subset of scans with three good measurements
may remain after censoring blended transits and low-quality CCDs.
"""
from robust_summary import *
from astropy.io.votable import parse
import hashlib,shutil,numpy as np
P=D/'provenance'
G=P/'gaia'
S=D.parent/'multi-host'/'input'
def digest(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()
def collect():
    G.mkdir(exist_ok=True,parents=True)
    used=[]
    def take(fp,dst,verify=None):
        if verify:assert digest(fp)==verify
        if not dst.exists():shutil.copyfile(fp,dst)
        assert digest(fp)==digest(dst)
        used.append(dict(input=fp.relative_to(S.parent.parent),copy=dst.relative_to(D),bytes=dst.stat().st_size,sha256=digest(dst)))
    for v in ['local_sources.csv','additional_sources.csv','audit/reductions.csv','reference/206893_al.csv',
              'reference/gaia_rv.csv','reference/epoch_match.csv','source/frame.json','young/hd1160c_xml.csv']:
        if (S/v).exists():take(S/v,P/Path(v).name)
    for a in read(P/'reductions.csv'):
        k=a['hd'];f,=S.glob('*/'+k+'.xml')
        take(f,G/(k+'.xml'),a['sha256'])
        take(S/'audit'/(k+'_qc.csv'),G/(k+'_qc.csv'))
    summary('provenance',used)
def measure(q):
    name=q['hd'];sid=q['source_id'];src=G/(name+'.xml')
    assert q['sha256']==digest(src)
    tab=parse(str(src)).get_first_table().to_table(use_names_over_ids=True)
    assert np.all(tab['source_id']==int(sid))
    assert len(np.unique(tab['transit_id']))==len(tab)==int(q['raw'])
    s={};raw=set();count=0
    for r in tab:
        i=str(int(r['transit_id']));raw.add(i)
        if any(np.ma.is_masked(r[z]) or bool(r[z]) for z in ['blended','multipeak']):continue
        def a(k,missing=np.nan,dtype=float):return np.ma.asarray(r[k],dtype=dtype).filled(missing)
        y=a('centroid_pos_al');sig=a('centroid_pos_error_al');c=a('colour_factor_al')
        theta=a('scan_pos_angle');time=a('obs_time_tcb')
        use=a('used_by_agis_al',False,bool);use[0]=False
        mask=np.ma.getmaskarray(r['ccd_proc_flags'])
        flag=a('ccd_proc_flags',-1,np.int64)&65535
        ok=(flag&80)==0
        if q['G'] and float(q['G'])<6:
            f=a('gates',-1,int);j=np.arange(len(f))
            ok|=(f==4)&(((j==1)&np.isin(flag,[9024,9040]))|((j>1)&(flag==832)))
        cut=~mask&use&ok&np.isfinite(y+theta+sig+time)&(sig>0)
        if sum(cut)<3:continue
        cut&=(abs(y-np.median(y[cut]))<=5*sig)
        if sum(cut)<3:continue
        w=sig[cut]**-2
        av=lambda x:np.average(x[cut],weights=w)
        t=55197.+(av(time)+float(r['obs_time_bary_corr']))/8.64e13
        angle=np.angle(av(np.exp(1j*np.deg2rad(theta))))
        s[i]=dict(mjd_tcb=t,y=av(y),psi=angle,pf=float(r['parallax_factor_al']),sig=1./np.sqrt(sum(w)),tmpl=av(c),n_ccd=int(sum(cut)))
        count+=int(sum(cut))
    rows=read(G/(name+'_qc.csv'))
    assert len(s)==len(rows)==int(q['kept']) and count==int(q['ccds'])
    assert set(s)=={r['transit_id'] for r in rows}
    for v in rows:
        assert v['source_id']==sid
        b=s[v['transit_id']]
        for k,x in b.items():assert abs(x-float(v[k]))<2.e-8,(name,k,x,v[k])
    return s,raw
def used(q,positions,raw):
    k=q['hd'];num='174429' if k=='pztel' else k;iswide=num.isdigit()
    f=('inputs/'+num if iswide else 'young/data/'+('hd1160' if k=='hd1160c' else k))+'.npz'
    with np.load(D/f,allow_pickle=False) as z:g=dict(z)
    if iswide:
        j=np.arange(int(g['ng']))
        o=g['transits'];t=g['tg'][j];y=g['yg'][j];sn=g['s'][j];cs=g['c'][j];pf=g['pf'][j]
        er=np.sqrt(np.diag(g['Cg'])[j]);col=g['H'][j,4]
    else:
        j=np.where(g['category']==(4 if k=='hd1160c' else 2))[0]
        t=g['t'][j];y=g['y'][j];sn=g['ux'][j];cs=g['uy'][j];pf=g['pf'][j]
        er=np.sqrt(np.diag(g['C'])[j]);col=g['H'][j,10 if k=='hd1160c' else 4]
        if k=='hd1160c':
            children=read(P/'hd1160c_xml.csv');assert np.allclose(t,[float(a['mjd_tcb']) for a in children],rtol=0,atol=2.e-6)
            # Compare in the local tangent frame, before the known C to A rotation.
            sn,cs=np.sin([float(v['psi']) for v in children]),np.cos([float(v['psi']) for v in children])
            y=np.array([float(v['y']) for v in children])
            o=np.array([a['transit_id'] for a in children])
        else:o=g['ids']
    assert len(o)==len(j)==len(set(o)) and set(o)<=raw,k
    use=[r for r,i in enumerate(o) if i in positions]
    a=[positions[o[i]] for i in use]
    z=lambda key:np.array([r[key] for r in a])
    mp=[max(abs(t[use]-z('mjd_tcb'))),max(abs(sn[use]-np.sin(z('psi')))),max(abs(cs[use]-np.cos(z('psi')))),max(abs(pf[use]-z('pf')))]
    # The older, directly ingested XML series uses on-board TCB instead
    # of the light-time corrected transit epoch. Identify the convention.
    assert mp[0]<.0065 and max(mp[1:])<.001,(k,mp)
    tab=parse(str(G/(k+'.xml'))).get_first_table().to_table(use_names_over_ids=True)
    corr={str(int(r['transit_id'])):float(r['obs_time_bary_corr'])/8.64e13 for r in tab if str(int(r['transit_id'])) in set(o[use])}
    ud=np.max(abs(t[use]+np.array([corr[i] for i in o[use]])-z('mjd_tcb')))
    time_form='barycentric' if mp[0]<ud else 'spacecraft'
    assert min(mp[0],ud)<.0003,(k,mp[0],ud)
    x=dict(key=k,source_id=q['source_id'],file=f,raw=len(raw),accepted_strict=len(positions),baseline=len(o),
           time_form=time_form,day_error_after=min(mp[0],ud),overlap=len(use),strict_only=len(positions)-len(use),baseline_only=len(o)-len(use),
           ccd_strict=q['ccds'],min_date=min(t),max_date=max(t),strict_t_delta=mp[0],scan_delta=max(mp[1:3]),parallax_delta=mp[3],
           y_diff_max=max(abs(y[use]-z('y'))),sig_median=np.median(er),strict_median=np.median(z('sig')),
           color_diff_max=max(abs(col[use]-z('tmpl'))))
    if k=='206893':
        old={v['transit_id']:v for v in read(P/'206893_al.csv')}
        assert len(positions)==len(o)==56 and set(positions)==set(old)
        x['cache_position_difference']=max(abs(positions[i]['y']-float(old[i]['y'])) for i in positions)
        assert x['cache_position_difference']<5.e-11
        x['gaia_rvs']=len(read(P/'gaia_rv.csv'));assert x['gaia_rvs']==51
    return x
def check():
    rows=[]
    for q in read(P/'reductions.csv'):
        s,r=measure(q)
        report=used(q,s,r);rows.append(report)
        print(q['hd'],report['overlap'],report['strict_only'],report['baseline_only'],round(report['y_diff_max'],4),round(report['color_diff_max'],4),flush=True)
    assert len(rows)==21 and len(set(x['source_id'] for x in rows))==21
    summary('gaia_replay',rows)
if __name__=='__main__':
    if '--capture' in sys.argv:collect()
    check()

