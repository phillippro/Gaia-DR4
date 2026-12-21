from get import *
import csv,os
r=sorted(set(z['gaia_dr3_id'].split()[-1] for z in csv.DictReader(open('nasa.csv')) if z['gaia_dr3_id']))
print(len(r))
def run(i):
 get((f'match{i}',f"select {cols} from gaiadr4.gaia_source where source_id in ({','.join(r[i:i+240])})"))
with concurrent.futures.ThreadPoolExecutor(4) as p:list(p.map(run,[i for i in range(0,len(r),240) if not os.path.exists(f"match{i}.csv")]))
