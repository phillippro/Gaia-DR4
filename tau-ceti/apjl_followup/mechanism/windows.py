"""Plan, retrieve and check the public Gaia DR4 image sample. Keep identifiers exact."""
import csv, gzip, hashlib, io, json, os, subprocess, sys, tempfile
from urllib.parse import urlencode
from pathlib import Path
from collections import Counter

M=Path(__file__).resolve().parent
ROOT=M.parent
DATA=M/'data'
CACHE=ROOT/'tmp/cause/images'
CACHE.mkdir(parents=True,exist_ok=True)
DATA.mkdir(exist_ok=True)
BASE='https://gea.esac.esa.int/data-server/data?'
def records(f):
    with f.open(newline='') as s: return list(csv.DictReader(s,delimiter='\t'))
def digest(b):return hashlib.sha256(b).hexdigest()
def rank(s):return digest(('tau-image-28dec26-'+s).encode('ascii'))
def url(ids):
    return BASE+urlencode(dict(ID=','.join(ids),RELEASE='Gaia DR4',RETRIEVAL_TYPE='EPOCH_IMAGE',
                                FORMAT='csv',DATA_STRUCTURE='DATAMODEL_GAIA'))

def sample():
    a=records(ROOT/'out/field_coverage.tsv')
    b=records(ROOT/'magnitude_extension/data/field_stars.tsv')
    g=[0.,2.81,3.31,3.81,4.,5.,6.]
    near=[[d['source_id'] for d in a if d['status']=='ok' and lo<=float(d['G'])<hi]
            for lo,hi in zip(g[:-1],g[1:])]
    control=[d['source_id'] for d in b if d['status']=='ok' and d['band']=='6' and float(d['f_gate4'])>=.2]
    assert len(control)==64
    pilot=['1132849614900463104','123818512665200896'] # test packet for the transport service
    assert set(pilot)<=set(control)
    b0=sorted(set(control)-set(pilot),key=rank)
    mixed=[s for v in zip(*(sorted(n,key=rank)[:24] for n in near)) for s in v]
    assert len(mixed)==144 and len(set(mixed))==144
    jobs={'dim_00':pilot}
    for j in range(0,len(b0),6):jobs['dim_%02d'%(1+j//6)]=b0[j:j+6]
    for j in range(0,len(mixed),6):jobs['bright_%02d'%(j//6)]=mixed[j:j+6]
    ids=[s for v in jobs.values() for s in v]
    assert len(ids)==len(set(ids))==208
    return jobs
def check(data,ids):
    if not data.endswith(b'\n'):raise ValueError('incomplete download')
    f=csv.DictReader(io.TextIOWrapper(io.BytesIO(data),encoding='utf-8',newline=''))
    assert 'af19_samples' in f.fieldnames and 'sub_pixel_coord' not in f.fieldnames
    h={}; solutions=set()
    for r in f:
        assert None not in r and None not in r.values() and r['source_id'] in ids
        key=(r['source_id'],r['transit_id'])
        assert key not in h and all(n.isdecimal() for n in key)
        h[key]=digest(json.dumps(list(r.values()),ensure_ascii=True,separators=(',',':')).encode())
        solutions.add(r['solution_id'])
    assert len(solutions)==1 and set(k[0] for k in h)==set(ids)
    val=digest(('\t'.join(f.fieldnames)+'\n'+'\n'.join(h[k] for k in sorted(h))).encode())
    return dict(sha256=digest(data),content_sha256=val,rows=len(h),bytes=len(data),
                counts=Counter(k[0] for k in h),solution=next(iter(solutions)))
def register(k):
    ids=sample()[k]
    path=CACHE/(k+'.csv')
    p=CACHE/(k+'.csv.gz')
    tmp=path.read_bytes() if path.exists() else gzip.decompress(p.read_bytes())
    entry=dict(url=url(ids),ids=ids,**check(tmp,ids))
    if path.exists():
        if not p.exists():
            packed=gzip.compress(tmp,compresslevel=4,mtime=0)
            t=CACHE/(k+'.partial')
            t.write_bytes(packed)
            assert gzip.decompress(t.read_bytes())==tmp
            t.replace(p)
        assert gzip.decompress(p.read_bytes())==tmp
        path.unlink()
    print(k,len(ids),entry['rows'],entry['bytes'])
    return entry

def verify(get=False):
    expected=json.loads((M/'images.json').read_text())
    assert list(sorted(expected))==list(sorted(sample()))
    for k,ids in sample().items():
        p=CACHE/(k+'.csv.gz')
        if not p.exists() and get:
            with tempfile.TemporaryDirectory(dir=CACHE) as td:
                tmp=Path(td)/'sample.csv'
                subprocess.run(['curl','-fsSL','--compressed','--http1.1','--retry','2','--retry-all-errors','--connect-timeout','30','--max-time','750','-o',str(tmp),url(ids)],check=True)
                assert check(tmp.read_bytes(),ids)['content_sha256']==expected[k]['content_sha256']
                tmp.replace(CACHE/(k+'.csv'))
        item=register(k)
        assert all(item[name]==expected[k][name] for name in ['url','ids','content_sha256','solution','counts'])
    print('All windows verified.')

if __name__=='__main__':
    args=sys.argv[1:]
    if args==['--plan']:
        assert digest((M/'Plan.md').read_bytes())==(M/'Plan.sha256').read_text().split()[0]
        print(json.dumps({k:url(v) for k,v in sample().items()}))
    elif args and args[0]=='--pack':
        for k in args[1:]:register(k)
    elif args==['--freeze']:
        manifest={k:register(k) for k in sample()}
        (M/'images.json').write_text(json.dumps(manifest,indent=2,sort_keys=True)+'\n')
    else:verify('--get' in args)
