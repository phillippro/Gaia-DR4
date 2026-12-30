"""Prepare the secondary scan choice, without ever accepting a blended transit.
Store the clocks of the seven resolved images and the eclipsing pair separately.
"""
from prepare_wide import *
from astropy.time import Time
def run():
    for name,ids in systems.items():
        rows=[];s=[];root=W/name/'data'
        for lab,sid in zip('AB',ids):
            _,t=table(root/(sid+'_EPOCH_ASTROMETRY.votable'))
            bl=pk=use=0
            for r in t:
                if np.ma.is_masked(r['blended']) or r['blended']:bl+=1;continue
                if np.ma.is_masked(r['multipeak']) or not r['multipeak']:continue
                pk+=1
                val=lambda k:np.ma.asarray(r[k],dtype=float).filled(np.nan)
                y,e,a,q,c=map(val,['centroid_pos_al','centroid_pos_error_al','scan_pos_angle','obs_time_tcb','colour_factor_al'])
                ok=(val('used_by_agis_al')==1)&np.isfinite(y+e+a+q+c)&(e>0)
                if ok.sum()<4:continue
                ok&=abs(y-np.median(y[ok]))<5*np.hypot(e,np.median(e[ok]))
                if ok.sum()<4:continue
                w=1./e[ok]**2
                m=lambda x:np.average(x[ok],weights=w)
                s0=w.sum()**-.5
                ch=w@((y[ok]-m(y))**2)/(ok.sum()-1.)
                rows.append(dict(body=lab,transit_id=int(r['transit_id']),day=(m(q)+r['obs_time_bary_corr'])/8.64e13,
                  y=m(y),u=m(np.sin(np.deg2rad(a))),v=m(np.cos(np.deg2rad(a))),colour=m(c),pf=r['parallax_factor_al'],
                  formal=s0,scaled=s0*np.sqrt(max(1.,ch)),chi=ch))
                use+=1
            s.append(dict(name=name,source=lab,blended=bl,peaks=pk,extra=use))
        save(root/'multi.csv',s);print(s,flush=True)
        if rows:save(root/'peaks.csv',rows)
    root=W/'m1510'/'data'
    a=Time(2459070.5568,format='jd',scale='tdb').tcb.jd-JD
    b=(Time(2459170.5568,format='jd',scale='tdb').tcb.jd-JD-a)/100.
    save(root/'time.csv',[dict(peritcb=a,clock=b)])
    rows=read(root/'images.csv')
    for r in rows:
        assert r['time_standard']=='MJD'
        r['tcb']=Time(float(r['epoch']),format='mjd',scale='utc').tcb.jd-JD
    save(root/'images_clock.csv',rows)
if __name__=='__main__':run()
