"""Join each independent comparison image to its DR4 astrometry.

Keep official and image-based centres separate. Preserve source and
transit identifiers as integers. Record every match at the CCD level.
"""
from psf_prepare import *
def join(r):
    image=r['file'][:-4]
    file='astro_'+r['file']
    url=r['url'].replace('EPOCH_IMAGE','EPOCH_ASTROMETRY')
    path=D/'windows'/file
    sig=sha(path);size=path.stat().st_size
    meta={int(row['order']):row for row in rd(N/(image+'.csv'))}
    obs=dict(index(path,list(map(int,r['ids'].split(',')))))
    assert len(obs)==sum(int(t['nTransit'])for t in meta.values())
    with np.load(N/(image+'.npz'))as d:
        Z=d['Z'];ids=d['tid']
    x=[]
    for z,tid in zip(Z,ids):
        j=int(z[3])
        sid=meta[int(z[0])]['sid']
        a=obs[sid,str(tid)]
        mid=(values(a,'obs_time_tcb')[j])/8.64e13
        t=mid+value(a['obs_time_bary_corr'])/8.64e13
        ang=values(a,'scan_pos_angle')[j]
        pf=value(a['parallax_factor_al'])
        cf=values(a,'colour_factor_al')[j]
        assert abs(z[4]-mid)<2./86400.
        assert abs((z[5]-ang+180.)%360.-180.)<.001
        y=values(a,'centroid_pos_al')[j];e=values(a,'centroid_pos_error_al')[j]
        ok=int(nflag(a,'used_by_agis_al')[j]==1)
        x.append((t,ang,pf,cf,y,e,ok,mid))
    X=np.asarray(x)
    assert np.isfinite(X[:,:4]).all()
    np.savez_compressed(N/('astro_'+image+'.npz'),X=X,tid=ids,ccd=Z[:,3].astype(np.int16))
    out=[]
    for k,q in meta.items():
        i=np.flatnonzero(Z[:,0]==k);v=X[i]
        out.append(dict(file=file,field=q['field'],order=k,source_id=q['sid'],visits=len(np.unique(ids[i])),ccds=len(i),
                    agis=int(sum(v[:,6])),finite=int(np.sum(np.isfinite(v[:,4]))),max_sec=86400.*np.max(abs(Z[i,4]-v[:,7])),
                    max_angle=np.max(abs((Z[i,5]-v[:,1]+180.)%360.-180.)),sha256=sig,bytes=size,url=url))
    save(N/('astro_'+image+'.csv'),out)
    print(file,len(out),len(x),sum(X[:,6]),flush=True)
def main():
    out=[]
    for r in rd(N/'quiet_calls.csv'):
        if '_A34_'in r['file']:continue
        path=D/'windows'/('astro_'+r['file'])
        if not path.exists()and '--partial'in sys.argv:continue
        report=N/('astro_'+r['file'][:-4]+'.csv')
        if not report.exists()or report.stat().st_mtime<path.stat().st_mtime:join(r)
        out+=rd(report)
    if out:save(N/'quiet_geometry.csv',out)
    if '--partial'not in sys.argv:assert len(out)==64
if __name__=='__main__':
    import sys
    main()
