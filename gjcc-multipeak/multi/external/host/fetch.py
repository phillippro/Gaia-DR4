"""Snapshot DR4 ap_xp FLAME estimates by exact integer DR4 source_id. No join to classifications or NSS."""
from pathlib import Path
from urllib import request,parse,error
from concurrent.futures import ThreadPoolExecutor
import time,hashlib,csv,io,argparse,json
D=Path(__file__).resolve().parent
URL='https://gea.esac.esa.int/tap-server/tap/sync'
KEYS='source_id,mass_flame,mass_flame_lower,mass_flame_upper,flags_flame,evolstage_flame'
def shard(sids):
    tag=hashlib.sha256(','.join(sids).encode()).hexdigest()[:16]
    f=D/'tap'/f'{tag}.csv'
    if not f.exists():
        adql=f"SELECT {KEYS} FROM gaiadr4.ap_xp WHERE source_id IN ({','.join(sids)})"
        url=URL+'?'+parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=adql))
        f.with_suffix('.adql').write_text(adql+'\n')
        for k in range(12):
            try:
                t=time.time()
                content=request.urlopen(url,timeout=165).read()
                lines=content.decode('utf-8-sig').splitlines()
                assert lines[0].strip()==KEYS,lines[0][:150]
                records=list(csv.DictReader(lines))
                assert len(records)==len({r['source_id'] for r in records})
                assert not set(r['source_id'] for r in records)-set(sids)
                f.with_suffix('.tmp').write_bytes(content)
                f.with_suffix('.tmp').replace(f)
                print(tag,len(sids),len(records),round(time.time()-t,2),'s',flush=True)
                break
            except Exception as exc:
                print(tag,k,type(exc).__name__,str(exc)[:160],flush=True)
                time.sleep(min(30,3+2*k))
    if not f.exists():return None
    return list(csv.DictReader(f.open()))
def collect():
    tags=sorted((D/'tap').glob('*.csv'))
    result={};complete=set()
    for f in tags:
        ids=f.with_suffix('.adql').read_text().split(' IN (')[-1].split(')')[0].split(',')
        complete.update(ids)
        for row in csv.DictReader(f.open()):result[row['source_id']]=row
    return result,complete
def snapshot(ids):
    result,complete=collect()
    tmp=D/'flame.tmp'
    with tmp.open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=KEYS.split(',')+['tap_status']);w.writeheader()
        for sid in ids:
            r=result.get(sid,{k:'' for k in KEYS.split(',')})
            w.writerow(dict(r,source_id=sid,tap_status='ap_xp' if sid in result else ('no_ap_xp' if sid in complete else 'request_pending')))
    tmp.replace(D/'flame.csv')
if __name__=='__main__':
    p=argparse.ArgumentParser()
    p.add_argument('selection',type=Path)
    p.add_argument('--size',type=int,default=80)
    p.add_argument('--jobs',type=int,default=2)
    p.add_argument('--poll',type=int,default=0)
    p.add_argument('--total',type=int,default=0)
    a=p.parse_args();(D/'tap').mkdir(exist_ok=True)
    while True:
        if not a.selection.exists():
            if a.poll:time.sleep(a.poll);continue
            raise FileNotFoundError(a.selection)
        ids=[r['source_id'] for r in csv.DictReader(a.selection.open())]
        assert all(s.isdigit() for s in ids)
        assert len(ids)==len(set(ids))
        _,complete=collect()
        todo=[i for i in ids if i not in complete]
        if todo:
            with ThreadPoolExecutor(a.jobs) as pool:list(pool.map(shard,[todo[j:j+a.size] for j in range(0,len(todo),a.size)]))
        snapshot(ids)
        if not a.poll or (a.total and len(ids)>=a.total):break
        time.sleep(a.poll)
