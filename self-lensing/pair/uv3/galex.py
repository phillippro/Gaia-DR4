"""GALEX MIS and AIS per-visit measurements matched after propagating proper motion."""
import io, gzip, requests
import pandas as pd
import numpy as np
from astropy.io import fits
from astropy.time import Time
from astropy.coordinates import SkyCoord
from fetch import targets

def collect():
    source=pd.read_csv('raw/gaia_source.csv').set_index('source_id')
    for tic,(sid,ra,dec) in targets.items():
        d=source.loc[sid]
        u="https://mast.stsci.edu/vo-tap/api/v0.1/caom/sync"
        q=f"""SELECT DISTINCT target_name, s_ra, s_dec, t_min,t_exptime,access_url
        FROM ivoa.ObsCore WHERE obs_collection='GALEX' AND
        s_ra BETWEEN {ra-0.9} AND {ra+0.9} AND s_dec BETWEEN {dec-.75} AND {dec+.75} AND access_url LIKE '%-nd-int.fits.gz'"""
        r=requests.get(u,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),timeout=90)
        r.raise_for_status()
        print(tic,len(r.content),r.content[:60],flush=True)
        if not r.content.strip():
            pd.DataFrame(columns=['target_name','s_ra','s_dec','t_min','t_exptime','access_url','sep_deg']).to_csv(f'{tic}_footprints.csv',index=False)
            continue
        dat=pd.read_csv(io.BytesIO(r.content))
        dat['sep_deg']=SkyCoord(ra,dec,unit='deg').separation(SkyCoord(dat.s_ra,dat.s_dec,unit='deg')).deg
        dat=dat[(dat.sep_deg<.65) & (dat.access_url.str.contains('00-visits'))].drop_duplicates('access_url')
        dat.to_csv(f'{tic}_footprints.csv',index=False)
        hits=[]
        for row in dat.itertuples():
            dt=Time(row.t_min,format='mjd').jyear-d.ref_epoch
            pos=SkyCoord(d.ra+dt*d.pmra/(3.6e6*np.cos(np.deg2rad(dec))),d.dec+dt*d.pmdec/3.6e6,unit='deg')
            url=row.access_url.replace('http://','https://').replace('-nd-int','-xd-mcat').replace('-fd-int','-xd-mcat')
            url=url.replace('https://galex.stsci.edu/data/','https://archive.stsci.edu/missions/galex/')
            r=requests.get(url,timeout=45)
            if not r.ok:
                url=url.replace('https://archive.stsci.edu/missions/galex/','https://galex.stsci.edu/data/')
                r=requests.get(url,timeout=45)
            print(tic,url,r.status_code,len(r.content),flush=True)
            r.raise_for_status()
            with fits.open(io.BytesIO(gzip.decompress(r.content)),memmap=False) as f:
                m=f[1].data
                sep=pos.separation(SkyCoord(m.alpha_j2000,m.delta_j2000,unit='deg')).arcsec
                for i in np.argsort(sep)[:3]:
                    keys=['ggoid_dec','alpha_j2000','delta_j2000','E_bv','nuv_mag','nuv_magerr','nuv_flux','nuv_fluxerr','nuv_artifact','fuv_mag','fuv_magerr','fuv_flux','fuv_fluxerr','fuv_artifact','fov_radius']
                    keys+=[f'{b}_{k}_aper_{n}' for b in ['fuv','nuv'] for k in ['mag','magerr'] for n in [4,5]]
                    keys+=['fuv_ncat_mag','fuv_ncat_magerr','fuv_flags','nuv_flags']
                    hit={k:m[k][i] for k in keys}
                    hit.update(field=row.target_name,mjd=row.t_min,exptime_s=row.t_exptime,sep_arcsec=sep[i],ra_predict=pos.ra.deg,dec_predict=pos.dec.deg,archive_url=url)
                    hits.append(hit)
        assert len(hits)==3*len(dat)
        pd.DataFrame(hits).to_csv(f'{tic}_galex_match.csv',index=False)
if __name__=='__main__':collect()
