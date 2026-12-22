import concurrent.futures as cf,sys,time,csv,hashlib
from pathlib import Path
D=Path(__file__).resolve().parent
sys.path[:0]=[str(D/'field'),str(D/'host')]
from areas import drawcheck
from roster import regions,local,data,roster,dump,write
from fill import job
from fetch import collect,snapshot
from reduce import reduce
def main():
 rows=[];stars={};zones={}
 (D/'host'/'tap').mkdir(exist_ok=True)
 tasks=[];fingerprints=[]
 drawcheck()
 with cf.ThreadPoolExecutor(2) as pool:
  for zone in regions:
   while not all(local(r).exists() for r in data(zone)):
    time.sleep(3)
   for item in data(zone):
    file=local(item)
    with file.open("rb") as h: md=hashlib.file_digest(h,"md5").hexdigest()
    assert md==item["expected_md5"]
    fingerprints.append(dict(**item,actual_md5=md,nbytes=file.stat().st_size))
   write(D/'field'/'verified.csv',fingerprints)
   meta,l=roster(zone); zones[zone]=meta;rows+=l
   complete=collect()[1]
   ids=[str(r['source_id']) for r in l if str(r['source_id']) not in complete]
   for n in range(0,len(ids),800):
    tasks.append(pool.submit(job,ids[n:n+800]))
   sub={str(r['source_id']):r for r in l}
   reduced=reduce(zone,sub)
   print('reduced',zone,len(reduced),flush=True)
   stars.update(reduced)
   assert list(stars)==[str(r['source_id']) for r in rows]
   write(D/'field'/'selection.csv',rows);write(D/'field'/'status.csv',[r['summary'] for r in stars.values()])
   dump(D/'field'/'regions.json',zones);dump(D/'field'/'SB.json',stars)
   if '--release' in sys.argv:
    for item in data(zone):local(item).unlink()
  for t in tasks:t.result()
 snapshot(list(stars))
if __name__=='__main__':main()
