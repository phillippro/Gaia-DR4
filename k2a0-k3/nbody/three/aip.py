from pull import *
import concurrent.futures as cf
def f(k):
 d={};exec(open('getal.py').read().split('def jobs')[0].replace("'epoch_astrometry'",repr(k)),d);d['run']((k,ids.split(',')))
with cf.ThreadPoolExecutor(5) as ex:list(ex.map(f,['rvs_epoch_spectrum','rvs_mean_spectrum']))
