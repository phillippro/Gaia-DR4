"""Independent precision check. The ETC estimates pixel S/N, never RV precision."""
from common import *
from ingest import channels,stellar_models,response
import numpy as np
def assess():
    rows=[]
    stats={}
    a=stellar_models()
    for tag,r in channels():
        n=int(r['order'])
        w=np.array(r['wavelength'])*1.e9
        s=np.asarray(r['plots']['snr']['snr'])
        assert w.shape==s.shape and np.isfinite(s).all()
        flag=r['saturation']
        assert not flag['saturationflag'] and not flag['nonlinearflag']
        ref=1610 if tag=='H'else 2345
        band=np.abs(w-ref)<.5
        rows.append(dict(band=tag,order=n,chip=r['detector_name'],DIT_s=300,
            min_nm=fmt(w.min(),3),max_nm=fmt(w.max(),3),p10=fmt(np.quantile(s,.1)),median=fmt(np.median(s)),
            p90=fmt(np.quantile(s,.9)),ref_nm=ref,median_1nm=fmt(np.median(s[band])) if band.any() else '',
            saturation=flag['saturationflag'],nonlinear=flag['nonlinearflag']))
        if band.any():print(rows[-1])
        # Single-DIT S/N shape across pixels, capped via normalization per band.
        # Reject deep sky lines using the *relative* S/N within each detector
        # as a proxy. It cannot reproduce a physical atmospheric transmission mask.
        # Protect against edges and under-sampling of low-throughput stretches.
        mask=(s>=.7*np.percentile(s,90))&(np.arange(s.size)>25)&(np.arange(s.size)<len(s)-26)
        ramp=np.linspace(-1,1,len(w))
        for vs in (9.6,15.):
            profiles=response(r,a[vs])
            for j,(f,d,even,odd) in enumerate(profiles):
                for family in ['translation','width_skew']:
                    X=np.column_stack([np.ones(len(w)),ramp,ramp**2,f]+([]if family=='translation'else[even,odd]))
                    x=X[mask]*s[mask,None]
                    y=np.float64(d[mask])*s[mask]
                    resid=y-x@np.linalg.lstsq(x,y,rcond=1e-9)[0]
                    J=resid@resid
                    for use in [tag,tag+str(n)]:
                        k=(use,vs,family,j)
                        stats[k]=stats.get(k,0.)+J
    save(O/'etc.csv',rows)
    levels={b:np.median(np.concatenate([r['plots']['snr']['snr']for tag,r in channels() if tag==b]))for b in 'HK'}
    h=[float(r['pix_snr'])for r in read(I/'Hband.csv') if r['date']!='2024-10-21']
    print('ETC per DIT',levels,'historic H',len(h),np.median(h))
    info=[]
    for use,vs,family in sorted(set(k[:3]for k in stats)):
        snr=levels[use[0]]
        for realized in [12.,18.,25.]:
            sigma=np.array([1000/np.sqrt(stats[use,vs,family,j]) for j in range(21)])*snr/realized
            row=dict(set=use,vsini=vs,basis=family,ref_single_DIT_snr=fmt(snr),assumed_effective_snr=int(realized),
                alignment_p10_ms=fmt(np.quantile(sigma,.1)),median_ms=fmt(np.median(sigma)),alignment_p90_ms=fmt(np.quantile(sigma,.9)))
            info.append(row)
            if use in ('H','K','K24') and realized==18. and vs==9.6:print(use,family,row['median_ms'])
    save(O/'rv_information.csv',info)
if __name__=='__main__':assess()
