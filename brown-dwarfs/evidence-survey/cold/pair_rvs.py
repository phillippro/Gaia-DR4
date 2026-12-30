"""Index each J1316 A and J2325 A RVS exposure, including invalid pipeline RVs.

The per-visit pipeline and raw data are overlapping reductions. A bad
pipeline velocity is never substituted for a spectral shift. The
spectral masks depend on the pixels and archive flags alone.
"""
from kspectrum import *
from astropy.time import Time
from collections import defaultdict,Counter
from subprocess import run
F=P/'rvs_control'
from scan_rvs import angles,compare
def get(key,sid):
    files=[]
    for product,extension,filename in [('EPOCH_SPECTRUM_RVS','votable','w33RV.vot'),('EPOCH_PARAMETERS_RVS_SINGLE','csv','w33prv.csv')]:
        filename=filename.replace('w33',key)
        ids=sid+(',1938529473262751232'if key=='w30'else '')
        url=f'https://gea.esac.esa.int/data-server/data?ID={ids}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={product}&FORMAT={extension}&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
        f=DATA/filename
        if not f.exists():
            name=f.with_suffix('.part')
            run(['curl','-fL','--max-time','160','--retry','2','--connect-timeout','15','-o',str(name),url],check=True)
            assert name.stat().st_size>1200;name.rename(f)
        files.append(meta(f,url,sid))
    url=(DATA/f'{key}field.url').read_text().strip()
    path=DATA/f'{key}field.csv'
    if not path.exists():run(['curl','-fL','--retry','2','--max-time','350','-o',str(path),url],check=True)
    files.append(meta(path,url,'neighbours'))
    save(F/f'{key}_sources.csv',files)
def main(key):
    sid=next(r['a_id']for r in rd(P/'targets.csv')if r['key']==key)
    get(key,sid)
    t,y,e,m,n,s,sn,g,a=pixels(sid,DATA/f'{key}RV.vot')
    r={b['transit_id']:b for b in rd(DATA/f'{key}prv.csv')}
    v={b['transit_id']:b for b in rd(P/'input/stellar_rv.csv')if b['key']==key}
    h={b['transit_id']:b for b in rd(P/f'input/{key}.csv')if b['mode']=='agis' and b['body']=='A'}
    vis=defaultdict(list)
    for u in rd(P/'windows'/f'a{key[1:]}_images.csv'):vis[u['tid']].append(u)
    dt=t['obs_time_rv'].data.astype(float)
    td=Time(dt+2455197.5,format='jd',scale='tcb').tdb.jd
    order=np.argsort(dt)
    assert len(t)==len(r)==(59 if key=='w33'else 126) and len(v)==(26 if key=='w33'else 0)
    assert len(set(r)&set(h))>=45
    assert set(v)=={k for k,b in r.items()if b['rv_validity_flag']=='true'}
    out=[]
    for i in order:
        b=t[i];tid=str(b['transit_id']);u=r[tid]
        valid=tid in v
        assert u['source_id']==sid
        if valid:assert abs(float(v[tid]['rv_kms'])-float(u['radial_velocity']))<1.e-5
        al,ac,ref=np.nan,np.nan,''
        if tid in vis:
            angle=np.deg2rad([float(z['image_angle'])for z in vis[tid]])
            x=np.mean(np.exp(1j*angle))
            al,ac=x.imag/abs(x),x.real/abs(x)
            ref='AF'
        if tid in h:
            d=h[tid]
            y0,x0=float(d['u']),float(d['v'])
            if ref:assert np.hypot(al-y0,ac-x0)<.003
            else:al,ac,ref=y0,x0,'agis'
        out.append(dict(key=key,sid=sid,tid=tid,day=dt[i],tRC=u['obs_time_rv'],BJD_TDB=td[i],
            offset_s=(float(u['obs_time_rv'])-dt[i])*86400.,n=n[i],scale=s[i],snr=sn[i],
            total=int(b['combined_ccds']),deblend=int(b['deblended_ccds']),contaminated=int(b['is_contaminated']),
            good=int(g[i]),keep=int(a[i]),valid=int(valid),reason=u['rv_invalid_reason'],
            v=u['radial_velocity']if valid else '',err=u['radial_velocity_error']if valid else '',
            out=u['outlier_status'],sb2=u['rv_assumed_sb2'],grvs=u['grvs_mag'],correction=u['rv_systematic_corr'],
            bary=u['rad_vel_bary_corr'],U=al,V=ac,frame=ref))
    print(key,'transits',len(t),'good',sum(g),'spectral',sum(a),'RV',len(v),'orientations',Counter(q['frame']for q in out),
        'max time (sec)',max(abs(q['offset_s'])for q in out),'bad',[(q['tid'],q['keep'])for q in out if not q['frame']])
    a0=compare(angles(key),out)
    errors=[row['diff']for row in a0.values()if np.isfinite(row['diff'])]
    print('scan tests',len(errors),np.median(errors),max(errors))
    assert len(errors)>40 and max(errors)<.01
    for rec in out:
        if rec['frame']:continue
        ref=a0[rec['tid']]
        assert abs(ref['norm']-1.)<.01 and ref['cond']<12. and ref['rms']<.004
        rec.update(frame='neighbour_times',U=ref['U'],V=ref['V'])
    from astropy.coordinates import get_body_barycentric
    from scan_rvs import axis
    ref=next(r for r in rd(P/'data/gaia.csv')if r['source_id']==sid)
    center=next(r for r in rd(P/'field/clocks/centres.csv') if r['id']==sid)
    A=axis(dict(ra=center['ra0'],dec=center['dec0']))
    shift=A[:2]@axis(ref)[2]*(180.*3600000./np.pi)
    earth=get_body_barycentric('earth',Time(td[order],format='jd',scale='tdb')).xyz.value.T
    delta=[]
    for x,rec in zip(earth,out):
        pf=-(A[:2]@x)@np.array([rec['U'],rec['V']])
        value=[float(w['pf'])for w in vis[rec['tid']]if np.isfinite(float(w['pf']))]
        if value:delta.append(np.mean(value)-pf)
        rec.update(pf=np.mean(value)if value else pf,estimate=pf,E0=shift[0],N0=shift[1],
                   pmE=ref['pmra'],pmN=ref['pmdec'],plx=ref['parallax'])
    assert np.max(np.abs(delta))<.012
    print('parallax and reference offsets',len(delta),np.max(np.abs(delta)),shift)
    save(F/f'{key}_epochs.csv',out)
    save(F/f'{key}_scans.csv',list(a0.values()))
    np.savez_compressed(F/f'{key}.npz',y=y[order],e=e[order],mask=m[order],id=t['transit_id'].data[order])
if __name__=='__main__':
    import sys
    for key in (sys.argv[1:]or ['w33','w30']):main(key)
