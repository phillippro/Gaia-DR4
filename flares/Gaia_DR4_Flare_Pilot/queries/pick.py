from dl import *
from glob import glob
import ast
def targets():
 ids=[r['source_id'] for r in rows('m_vim_fl')+rows('high')[:5]]
 for f in ['m_two_body_orbit','m_acceleration_astro']:
  ids+=[i['source_id'] for i in sorted(rows(f),key=lambda r:-int(r['num_flares']))[:24]]
 return list(dict.fromkeys(ids))
def sel(ids):
 run(('stars.csv','https://gea.esac.esa.int/tap-server/tap/sync','SELECT f.source_id,f.flares_time,f.relative_flux_g,f.num_flares,g.phot_g_mean_mag,g.bp_rp,g.parallax,g.ruwe,a.has_epoch_astrometry,a.has_epoch_photometry FROM gaiadr4.vari_flaring_star f JOIN gaiadr4.gaia_source g ON g.source_id=f.source_id JOIN gaiadr4.all_source_flags a ON f.source_id=a.source_id WHERE f.source_id IN ('+','.join(ids)+')'))
sel(targets())
