from lco_dl import *
import pandas as pd
def fetch(i):
 if os.path.isfile(str(i)+'.fz'):return
 for k in range(3):
  try:
   r=requests.get('https://archive-api.lco.global/frames/%d/'%i,timeout=45).json();grab(r)
   if os.path.isfile(str(i)+'.fz'):break
  except Exception:pass
if __name__=='__main__':
 with cf.ThreadPoolExecutor(5) as ex:list(ex.map(fetch,pd.read_csv('phot.csv').id))
