from tap import fetch
from concurrent.futures import ThreadPoolExecutor
def do(tab):
 fetch('a',f"SELECT TOP 20 * FROM gaiadr4.{tab} WHERE source_id IN (421894538713931008,1636540873747617152,423919628666835712)",tab)
with ThreadPoolExecutor(3) as pool:list(pool.map(do,['all_source_astrometry','all_source_match','gaia_source_environment']))
