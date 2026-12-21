from tap import *
from concurrent.futures import ThreadPoolExecutor
os.makedirs('rel',exist_ok=True)
def download(arg):
 k,l,u=arg
 p=f'rel/{k}{l}'
 if os.path.exists(p):return
 q="select obs_id,obs_release_date"+(',observing_mode' if k=='j' else '')+f" from ivoa.obscore where dataproduct_type='image' and calib_level=2 and t_min>={l} and t_min<{u}"
 if not fetch(k,q,p):fetch(k,q.replace('select','SELECT'),p)
with ThreadPoolExecutor(4) as ex:list(ex.map(download,[('j',i,i+160) for i in range(59600,61400,160)]+[('h',i,i+300) for i in [60500,60800,61100]]))
