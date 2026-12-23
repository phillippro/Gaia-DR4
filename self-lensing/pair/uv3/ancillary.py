"""UV and X-ray matching and sanity checks, no sky survey sensitivity inferred."""
import numpy as np
import pandas as pd
from astropy.time import Time
from astropy.coordinates import SkyCoord
from fetch import targets
from pathlib import Path
g=pd.read_csv('raw/gaia_source.csv').set_index('source_id')
summary=[]
for tic,(sid,ra,dec) in targets.items():
    d=g.loc[sid]
    for cat in ['4xmm','sxps','erass','rosat','xmm','uvot','galex','lamost','apogee','skymapper']:
        raw=Path(f'raw/{tic}_{cat}.tsv').read_text().splitlines()
        table=next(line[7:] for line in raw if line.startswith('#Title:'))
        lines=[s for s in raw if s.strip() and not s.startswith('#')]
        nearest=float(lines[3].split()[0]) if len(lines)>=4 else np.nan
        summary.append(dict(tic=tic,catalog=cat,title=table,
            radius_arcsec=(30 if cat in ['4xmm','sxps','erass','rosat'] else (180 if cat=='galex' else 18)),
            first_match_arcsec_J2017_5=nearest))
pd.DataFrame(summary).to_csv('archive_summary.csv',index=False)
tic=63082902
x=pd.read_csv('raw/63082902_4xmm.tsv',sep='\t',comment='#',dtype=str).iloc[2]
d=g.loc[targets[tic][0]]
dt=Time(float(x.MJD0),format='mjd').jyear-d.ref_epoch
pos=SkyCoord(d.ra+dt*d.pmra/(3.6e6*np.cos(np.deg2rad(d.dec))),d.dec+dt*d.pmdec/3.6e6,unit='deg')
sep=pos.separation(SkyCoord(float(x.RA_ICRS),float(x.DE_ICRS),unit='deg')).arcsec
rows=[]
for j,band in [(8,'0.2–12.0'),(9,'0.5–4.5')]:
    fx=float(x[f'Flux{j}'])
    efx=float(x[f'e_Flux{j}'])
    fac=4*np.pi*(138.16*3.08567758e18)**2
    rows.append(dict(source=x['4XMM'],band_keV=band,sep_arcsec=sep,ePos_arcsec=float(x.ePos),mjd=float(x.MJD0),
        flux_erg_s_cm2=fx,error_flux=efx,apparent_luminosity_erg_s=fx*fac,error_L=efx*fac))
pd.DataFrame(rows).to_csv('63082902_xray.csv',index=False)
print(pd.DataFrame(rows).to_string(index=False))
uv=pd.read_csv('63082902_galex_match.csv')
sel=uv.loc[(uv.sep_arcsec<2)&(uv.nuv_artifact==0)&(uv.fuv_artifact==0)]
if 'fuv_mag_aper_4' not in sel:
    sel=sel.merge(pd.read_csv('63082902_apertures.csv'),on=['field','mjd'],validate='one_to_one')
from scipy.stats import chi2
out=[]
for band in ['fuv','nuv']:
    for tag in ['','_aper_4','_aper_5']:
        if band+'_mag'+tag not in sel:continue
        m=sel[band+'_mag'+tag].values
        if tag: m=m+{'fuv':18.82,'nuv':20.08}[band]
        e=sel[band+'_magerr'+tag].values
        if not all((m>0)&(e>0)):continue
        for floor in [0,.05]:
            w=1./(e**2+floor**2)
            mu=np.average(m,weights=w)
            c2=np.sum(w*(m-mu)**2)
            out.append(dict(band=band+tag,added_floor_mag=floor,n=len(m),mean_mag=mu,chi2=c2,p=chi2.sf(c2,len(m)-1)))
p=pd.DataFrame(out)
p.to_csv('63082902_galex_constancy.csv',index=False)
print(p.to_string(index=False))
