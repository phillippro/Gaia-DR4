"""Re-fetch GaiaSource + EpochAstrometry + ApXp in bounded batches, using only public DR4 mirror pages."""
from gather import PARTS,draw,data,process,merge,sys,local
from grab import grab
from areas import drawcheck
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import argparse
def main():
 ap=argparse.ArgumentParser()
 ap.add_argument('--release',action='store_true',help='Delete verified scratch copies after reducing each region.')
 ap.add_argument('--jobs',type=int,default=3)
 args=ap.parse_args()
 drawcheck()
 PARTS.mkdir(exist_ok=True)
 for zone in draw():
  if (PARTS/(zone+'.done')).exists():continue
  group=data(zone)
  for r in group:local(r).parent.mkdir(parents=True,exist_ok=True)
  with ThreadPoolExecutor(args.jobs) as pool:list(pool.map(grab,group))
  process(zone)
 merge()
if __name__=='__main__':main()
