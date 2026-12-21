import pandas as pd,numpy as np,sys
from astropy.io import fits
from astropy.coordinates import SkyCoord
import astropy.units as u
from pathlib import Path
def match(g,rc):
 g=g[g.source_id!='3425577610762832384'].copy()
 sky=SkyCoord(g.ra,g.dec,unit='deg');ii,dr,_=sky.match_to_catalog_sky(SkyCoord(rc['RA'],rc['DEC'],unit='deg'))
 ok=dr.arcsec<1; g=g[ok].copy(); ii=ii[ok];g['match_arcsec']=dr[ok].arcsec
 for k in ['APOGEE_ID','RC_DIST','SNR','ADDL_LOGG_CUT','NVISITS','VSCATTER','FE_H','AK_TARG']:g[k]=list(rc[k][ii])
 g['sep_deg']=sky[ok].separation(SkyCoord(94.2787658,23.7302172,unit='deg')).deg
 g['external_plx']=1/g.RC_DIST;g['offset']=g.parallax-g.external_plx
 assert g.APOGEE_ID.is_unique
 return g.sort_values('sep_deg')
if __name__=='__main__':
 rc=fits.getdata('sas3');p=next(p for p in map(Path,['g5.csv','g3.csv','gaia3deg','/tmp/g34ref/refs']) if p.exists() and p.read_bytes().startswith(b'source_id'))
 g=match(pd.read_csv(p,dtype={'source_id':str}),rc);g.to_csv('matches.csv',index=False);print(p,len(g));print(g[['sep_deg','ADDL_LOGG_CUT','SNR','NVISITS','VSCATTER','external_plx','offset']].head(35).to_string(index=False))
