"""Fetch JPL's ICRF astrometric Gaia-centric ephemerides. Coarse search only."""
from pathlib import Path
import numpy as np, requests, time,sys
import io
def fetch(n):
 file=Path(f'b{n}.txt')
 if not file.exists():
  q=dict(format='json',COMMAND=f"'{n};'",CENTER="'500@-139479'",EPHEM_TYPE="'OBSERVER'",TIME_TYPE="'TT'",CAL_FORMAT="'JD'",START_TIME="'2014-07-23'",STOP_TIME="'2020-01-23'",STEP_SIZE="'12h'",QUANTITIES="'1,20,9'",ANG_FORMAT="'DEG'",EXTRA_PREC="'YES'",CSV_FORMAT="'YES'",TIME_DIGITS="'FRACSEC'")
  r=requests.get("https://ssd.jpl.nasa.gov/api/horizons.api",params=q,timeout=70)
  r.raise_for_status()
  txt=r.json()['result']
  if '$$SOE' not in txt or 'Gaia (spacecraft) (-139479)' not in txt: raise ValueError(txt[-350:])
  file.write_text(txt)
  time.sleep(0.6)
 return file
if __name__=='__main__':
 for n in map(int,sys.argv[1:]):
  try:print(fetch(n),flush=True)
  except Exception as e:print(n,e,flush=True)
