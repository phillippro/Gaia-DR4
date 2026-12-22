"""Check release provenance of the selected Gaia DR4 star IDs directly at ESA."""
import csv,requests
from pathlib import Path
from io import StringIO
def fetch(root=Path('results')):
    ids=[r['star'] for r in csv.DictReader((root/'targets.csv').open())]
    q=('SELECT source_id,winning_source_id_astro,winning_source_id_phot,'
       'astrometry_origin,unreliable_astrometry,unreliable_g_photometry,'
       'astrometric_matched_transits,g_photometry_origin,phot_g_n_obs,phot_g_mean_mag,'
       'ra,dec,ref_epoch,pmra,pmdec,parallax,ra_error,dec_error,parallax_error,'
       'pmra_error,pmdec_error,ra_dec_corr,ra_parallax_corr,ra_pmra_corr,ra_pmdec_corr,'
       'dec_parallax_corr,dec_pmra_corr,dec_pmdec_corr,parallax_pmra_corr,'
       'parallax_pmdec_corr,pmra_pmdec_corr FROM gaiadr4.gaia_source WHERE source_id IN ('
       +','.join(ids)+')')
    r=requests.get('https://gea.esac.esa.int/tap-server/tap/sync',
                   params={'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':q},timeout=140)
    r.raise_for_status()
    rows=list(csv.DictReader(StringIO(r.text)))
    assert len(ids)==len(rows) and {row['source_id'] for row in rows}==set(ids)
    (root/'source_check.csv').write_bytes(r.content)
    print(len(rows),'DR4 source matches')
if __name__=='__main__':fetch()
