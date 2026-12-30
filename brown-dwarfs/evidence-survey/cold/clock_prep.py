"""Assemble separate Gaia brightness checks at TESS, RV and ZTF frequencies."""
from select_list import *
import numpy as np
from collections import defaultdict
from ffi_fixed import test_list
U=P/'ffi'
def main():
    w=P/'windows';a=rd(P/'input/epoch_flux.csv')
    dat={};rows=[];clocks=[]
    for key in ('w23','w30','w33'):
        for k,per in test_list(key).items():clocks.append(dict(key=key,name=k,period=per))
        g=rd(P/'input'/(key+'.csv'))
        img=rd(w/('a'+key[1:]+'_images.csv'))
        h=defaultdict(list)
        for v in img:
            if not int(v['imageflag']):h[v['tid']].append(float(v['image_angle']))
        for site in 'AB':
            z=sorted([r for r in a if r['key']==key and r['body']==site],key=lambda r:float(r['g_obs_time']))
            scan={r['transit_id']:np.arctan2(float(r['u']),float(r['v']))for r in g if r['mode']=='agis'and r['body']==site}
            errors=[]
            if site=='A':
                for tid,angles in h.items():
                    u=np.angle(np.mean(np.exp(1j*np.deg2rad(angles))))
                    if tid in scan:errors.append(abs(np.angle(np.exp(1j*(u-scan[tid])))))
                    scan[tid]=u
                assert len(errors)>45 and max(errors)<.005,(key,max(errors))
            angle=np.array([scan.get(r['transit'],np.nan)for r in z])
            for band in ('g','rp','bp'):
                x=lambda name:np.array([float(v[band+'_'+name]or 'nan')for v in z])
                t=x('bjd')-2457000.;y=x('flux');e=x('flux_error')
                ok=np.isfinite(y+e+t)&(y>0.)&(e>0.)
                if sum(ok)<32:continue
                ids=[int(v['transit'])for i,v in enumerate(z)if ok[i]]
                raw=x('obs_time')
                # The archive light curves have already been converted to TDB.
                timecheck=np.ptp((t[ok]-raw[ok]*(1.-1.550519768e-8))*86400.)
                assert timecheck<.002,timecheck
                tag=key+site+'_'+band
                v=np.c_[t[ok],y[ok],e[ok],angle[ok]]
                assert len(set(ids))==len(v)and min(np.diff(t[ok]))>0.
                dat[tag]=v;dat[tag+'_id']=np.array(ids,dtype='i8')
                rows.append(dict(key=key,site=site,band=band,id=z[0]['source'],total=len(z),n=sum(ok),
                        known=np.sum(ok&np.isfinite(angle)),first=v[0,0],last=v[-1,0],
                        scale=np.median(v[:,1]),clock_s=timecheck,diff=max(errors,default=0.)))
    assert len(rows)==18
    save(U/'clock_input.csv',rows);save(U/'clock_periods.csv',clocks)
    np.savez_compressed(U/'pack/gaia.npz',**dat)
    print(len(rows),len(clocks),sum(r['n']for r in rows))
if __name__=='__main__':main()
