import concurrent.futures as cf
from pathlib import Path
from tap import tap
def get(j):
 a=j*2**58
 q=f"""SELECT TOP 200000 source_id,ra,dec,pmra,pmdec,parallax,parallax_error,pmra_error,pmdec_error,radial_velocity,phot_g_mean_mag,bp_rp,ruwe FROM gaiadr4.gaia_source WHERE source_id>={a} AND source_id<{a+2**58} AND phot_g_mean_mag<10.0 AND ruwe<1.25 AND parallax_error<0.3 AND ipd_frac_multi_peak<=2"""
 f=f'cal/c{j:02d}.csv'
 if Path(f).exists():return
 try:tap(q,f,200000,115)
 except:print('bad',j)
if __name__=='__main__':
 with cf.ThreadPoolExecutor(3) as e:list(e.map(get,range(24)))
