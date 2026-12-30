"""Build source-specific uncertainty and quality data from the CD−35 VOTables.

Use independent CCD errors to set the formal per-transit scale before
adding source-specific jitter, as a sensitivity test. The processing flags
are a second check on the astrometry of the faint companion.
"""
import numpy as np
from pathlib import Path
from astropy.io.votable import parse
import csv,sys
D=Path(__file__).resolve().parent
def make():
    src=D/'astro'
    with np.load(src/'cd_astrometry.npz') as f:cat=dict(f)
    out=[];n=0
    for label in 'AB':
        table=parse(str(src/(label+'_epoch.xml'))).get_first_table().to_table(use_names_over_ids=True)
        h=[]
        for j,t in enumerate(table):
            def v(k,dtype=float,fill=np.nan):return np.ma.asarray(t[k],dtype=dtype).filled(fill)
            ok=v('used_by_agis_al',bool,False)
            if not ok.any():continue
            sig=v('centroid_pos_error_al')
            w=sig**-2;y=v('centroid_pos_al');colour=v('colour_factor_al')
            def av(x,b=ok):return np.average(x[b],weights=w[b])
            strict=ok.copy();strict[0]=False
            flags=v('ccd_proc_flags',int,-1)&65535
            isolated=not any(np.ma.is_masked(t[a]) or bool(t[a]) for a in ['blended','multipeak'])
            strict&=isolated & ((flags&80)==0)&np.isfinite(y+sig)&(sig>0.)
            if sum(strict)>=3:strict&=abs(y-np.median(y[strict]))<=5*sig
            if sum(strict)<3:strict[:]=False
            center=av(y)
            assert abs(center-cat['y'][n])<1.e-8 and int(cat['body'][n])==int(label=='B')
            err=1./np.sqrt(w[ok].sum())
            r=dict(body=label,scan=n,source_row=j,transit_id=str(int(t['transit_id'])),jd=cat['jd'][n],
                y=center,tmpl=av(colour),nccd=int(sum(ok)),err=err,isolated=int(isolated),
                ccd_rms=np.sqrt(av((y-center)**2)),strict=int(sum(strict)),
                strict_shift=(av(y,strict)-center) if strict.any() else '',
                strict_err=1./np.sqrt(w[strict].sum()) if strict.any() else '')
            if strict.any():
                from astropy.time import Time
                day=av(v('obs_time_tcb'),strict)/8.64e13
                angle=np.angle(av(np.exp(1j*np.deg2rad(v('scan_pos_angle'))),strict))
                jd=Time(2455197.5+day+float(t['obs_time_bary_corr'])/8.64e13,format='jd',scale='tcb').tdb.jd
                r.update(sday=day,sjd=jd,spsi=angle,scol=av(colour,strict))
            h.append(r);out.append(r)
            n+=1
        print(label,len(h),sum(t['nccd'] for t in h),'strict',sum(t['strict']>0 for t in h),
            'errors',np.quantile([a['err'] for a in h],[0.,.16,.50,.84,1.]))
    with (D/'scan_errors.csv').open('w') as f:
        w=csv.DictWriter(f,list(dict.fromkeys(k for a in out for k in a)));w.writeheader();w.writerows(out)
if __name__=='__main__':make()
