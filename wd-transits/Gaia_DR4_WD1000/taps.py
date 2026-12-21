from probe import *
from urllib.parse import quote
def tap(q):return 'https://gea.esac.esa.int/tap-server/tap/sync?REQUEST=doQuery&LANG=ADQL&FORMAT=csv&QUERY='+quote(q)
def data(ids,fmt='CSV',typ='EPOCH_PHOTOMETRY'):return 'https://gea.esac.esa.int/data-server/data?RETRIEVAL_TYPE='+typ+'&ID='+ids+'&RELEASE=Gaia%20DR4&FORMAT='+fmt
def run(d):list(cf.ThreadPoolExecutor(6).map(get,d.items()))
if __name__=='__main__':run(dict(stars=tap("SELECT TOP 5 source_id,ra,dec,phot_g_mean_mag,parallax,bp_rp FROM gaiadr4.gaia_source WHERE parallax>25 AND phot_g_mean_mag>14 AND bp_rp<0.4"),wd='https://cygnus.astro.warwick.ac.uk/phrtxn/TableA1_full_sample.csv',cols=tap("SELECT table_name FROM TAP_SCHEMA.tables WHERE table_name LIKE 'gaiadr4.%epoch%'"),a=data('2206765230458246528'),b=data('2206765230458246528','VOTABLE'),fov=tap("SELECT TOP 1 * FROM gaiadr4.epoch_photometry")))
