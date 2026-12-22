"""ESA Gaia DR4 query of ap_xp FLAME measurements by signed 64-bit source ID.
The public UWS endpoint permits asynchronous ADQL jobs even when sync is overloaded.
Store only the ADQL text and CSV response, not anonymous UWS job links.
"""
from pathlib import Path
from urllib import request as r,parse as p,error as e
import time,csv,sys,math,hashlib,io,argparse
from concurrent.futures import ThreadPoolExecutor
from fetch import KEYS,D,collect
BASE='https://gea.esac.esa.int/tap-server/tap/async'
class NoRedirect(r.HTTPRedirectHandler):
    def redirect_request(self,req,fp,code,msg,headers,newurl):return None
def job(ids):
    q=f"SELECT {KEYS} FROM gaiadr4.ap_xp WHERE source_id IN ({','.join(ids)})"
    dst=D/'tap'/('async_'+hashlib.sha256(q.encode()).hexdigest()[:16]+'.csv')
    if dst.exists():return
    dst.with_suffix('.adql').write_text(q+'\n')
    op=r.build_opener(NoRedirect);start=time.monotonic()
    for i in range(5):
        try:
            v=op.open(BASE,data=p.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q,PHASE='RUN',MAXREC=len(ids)+1)).encode(),timeout=140)
            raise RuntimeError((v.status,v.read()[:100]))
        except e.HTTPError as exc:
            if exc.code in (302,303):
                url=p.urljoin(BASE,exc.headers['location']);break
            print('submit_error',dst.name,i,exc.code,exc.read()[-100:],flush=True)
            time.sleep(5+3*i)
    else:raise RuntimeError('Unable to submit '+dst.name)
    assert url.startswith(BASE+'/')
    for i in range(30):
        time.sleep(5)
        try:
            s=r.urlopen(url+'/phase',timeout=90).read()
            if b'COMPLETED' in s:
                b=r.urlopen(url+'/results/result',timeout=180).read()
                rows=list(csv.DictReader(io.StringIO(b.decode('utf-8-sig'))))
                assert rows and set(rows[0])==set(KEYS.split(','))
                assert len(set(o['source_id'] for o in rows))==len(rows)
                assert not set(o['source_id'] for o in rows)-set(ids)
                dst.with_suffix('.tmp').write_bytes(b)
                dst.with_suffix('.tmp').replace(dst)
                print('success',dst.name,len(ids),len(rows),round(time.monotonic()-start,2),flush=True)
                return
            if b'ERROR' in s or b'ABORTED' in s:
                print(r.urlopen(url+'/error',timeout=80).read()[:500],flush=True);break
        except (e.HTTPError,e.URLError,TimeoutError) as exc:
            print('poll_error',dst.name,i,str(exc),flush=True)
    raise RuntimeError('Unable to fetch '+str(dst))
if __name__=='__main__':
    import bisect,collections
    pa=argparse.ArgumentParser()
    pa.add_argument('folder',type=Path)
    pa.add_argument('--jobs',type=int,default=2)
    pa.add_argument('--batch',type=int,default=820)
    ar=pa.parse_args()
    (D/'tap').mkdir(exist_ok=True)
    rr=list(csv.DictReader((ar.folder/'selection.csv').open()))
    st={r['source_id']:r for r in csv.DictReader((ar.folder/'status.csv').open())}
    assert len(st)==len(rr)
    ready=collect()[1]
    targets=collections.defaultdict(list)
    for r0 in rr:
        sid=r0['source_id'];s=st.get(sid,{})
        b=bisect.bisect_right([12.,14.,15.],float(r0['phot_g_mean_mag']))
        if int(s.get('n_usable') or '0')>=30 and float(s.get('span_yr') or '0')>=1:
            targets[r0['region'],b].append((int(r0['random_index']),sid))
    priority=[sid for group in targets.values() for _,sid in sorted(group)[:50] if sid not in ready]
    ids=[r0['source_id'] for r0 in rr if r0['source_id'] not in ready and r0['source_id'] not in set(priority)]
    allids=priority+ids
    print('prioritized',len(priority),'all',len(allids),flush=True)
    with ThreadPoolExecutor(ar.jobs) as t:
        list(t.map(job,[allids[j:j+ar.batch] for j in range(0,len(allids),ar.batch)]))
