"""Fetch and check actual Gaia RVS spectra for UCAC4 660-056582."""
from kspectrum import *
from astropy.time import Time
from subprocess import run
from collections import defaultdict
F=P/'rvs_control'
def fetch():
    sid=next(r for r in rd(P/'targets.csv')if r['key']=='w23')['a_id']
    assert sid=='1501955221669073920'
    f=DATA/'w23RV.vot';v=DATA/'w23prv.csv'
    info=[]
    for fn,kind,fmt in [(f,'EPOCH_SPECTRUM_RVS','votable'),(v,'EPOCH_PARAMETERS_RVS_SINGLE','csv')]:
        url=f'https://gea.esac.esa.int/data-server/data?ID={sid}&RELEASE=Gaia+DR4&RETRIEVAL_TYPE={kind}&FORMAT={fmt}&DATA_STRUCTURE=DATAMODEL_GAIA&VALID_DATA=false'
        if not fn.is_file():
            tmp=fn.with_suffix('.part')
            run(['curl','-fL','--max-time','120','--retry','2','--connect-timeout','12','-o',str(tmp),url],check=True)
            assert tmp.stat().st_size>1200
            tmp.rename(fn)
        info.append(meta(fn,url,sid))
    save(F/'w23_sources.csv',info)
    t,y,e,m,n,s,sn,g,a=pixels(sid,f)
    rv={r['transit_id']:r for r in rd(v)}
    raw={r['transit_id']:r for r in rd(P/'input/stellar_rv.csv')if r['key']=='w23'}
    vis=defaultdict(list)
    for u in rd(P/'windows/a23_images.csv'):vis[u['tid']].append(u)
    assert len(t)==len(rv)==len(raw)==70 and set(raw)==set(rv)
    assert g.sum()==70 and a.sum()==57
    tv=t['obs_time_rv'].data.astype(float)
    time=Time(tv+2455197.5,format='jd',scale='tcb').tdb.jd
    j=tv.argsort();rows=[]
    for i in j:
        b=t[i];tid=str(b['transit_id'])
        r=rv[tid];orig=raw[tid]
        assert sid==orig['source_id']==r['source_id']
        assert abs(float(orig['rv_kms'])-float(r['radial_velocity']))<1.e-5
        assert abs(float(orig['sigma_kms'])-float(r['radial_velocity_error']))<1.e-5
        sec=(float(r['obs_time_rv'])-tv[i])*86400.
        assert abs(sec)<45.
        x=vis[tid];angle=fov=''
        if x:
            assert len(set(t['fov']for t in x))==1
            fov=x[0]['fov']
            h=np.radians([float(t['image_angle'])for t in x])
            angle=np.arctan2(np.mean(np.sin(h)),np.mean(np.cos(h)))
        rows.append(dict(key='w23',sid=sid,tid=tid,BJD_TDB=time[i],tRC=tv[i],offset_s=sec,n=n[i],scale=s[i],snr=sn[i],total=b['combined_ccds'],
            deblend=b['deblended_ccds'],norm=b['normalisation_method'],good=int(g[i]),keep=int(a[i]),valid=int(r['rv_validity_flag']=='true'),
            v=r['radial_velocity'],err=r['radial_velocity_error'],vcor=r['rad_vel_bary_corr'],out=r['rv_outlier_probability'],
            broad=r['vbroad'],bvalid=int(r['vbroad_validity_flag']=='true'),flag=r['outlier_status'],mag=r['grvs_mag'],spectrum_id=b['solution_id'],parameters_id=r['solution_id'],fov=fov,theta=angle))
    assert len({r['tid']for r in rows})==70
    assert sum(r['theta']!=''for r in rows)==68
    np.savez_compressed(F/'w23.npz',y=y[j].astype('f'),e=e[j].astype('f'),mask=m[j],id=t['transit_id'].data[j])
    save(F/'w23_epochs.csv',rows)
    print(len(rows),a.sum(),np.median(sn),max(abs(float(r['offset_s']))for r in rows))
if __name__=='__main__':fetch()
