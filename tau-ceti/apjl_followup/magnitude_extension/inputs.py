"""Audit the extension's ESA snapshots. Only --get requests missing public files."""
from pathlib import Path
import argparse,csv,hashlib,json,os,subprocess,sys,tempfile
from urllib.parse import urlsplit,parse_qs
HERE=Path(__file__).resolve().parent
INPUT=HERE/'sources.json'

def digest(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda:f.read(1<<19),b''):h.update(block)
    return h.hexdigest()

def check_path(name,url):
    u=urlsplit(url)
    p=HERE/name
    if (u.scheme!='https' or u.netloc!='gea.esac.esa.int' or
        u.path not in ['/tap-server/tap/sync','/data-server/data'] or
        p.suffix not in ['.csv','.raw'] or p.resolve().parent!=HERE/'raw' or p.is_symlink()):
        raise ValueError('Unexpected record '+name)
    return p

def info(p,url):
    u=parse_qs(urlsplit(url).query)
    with p.open(newline='',encoding='utf-8') as f:
        z=csv.DictReader(f)
        assert 'source_id' in z.fieldnames and len(z.fieldnames)==len(set(z.fieldnames))
        header='\t'.join(z.fieldnames)
        ids=set()
        rows={}
        for r in z:
            assert None not in r and None not in r.values()
            sid=r['source_id']
            assert sid.isdecimal()
            ids.add(sid)
            key=sid,r.get('transit_id','')
            assert key not in rows
            rows[key]=json.dumps(list(r.values()),ensure_ascii=True,separators=(',',':')).encode()
    assert rows
    if 'ID' in u:
        assert ids==set(u['ID'][0].split(',')) and u['RETRIEVAL_TYPE']==['EPOCH_ASTROMETRY']
        assert all(k[1].isdecimal() for k in rows)
    else:
        assert 'QUERY' in u and len(rows)==len(ids)
    h=hashlib.sha256(header.encode())
    for key in sorted(rows):h.update(b'\n'+rows[key])
    return dict(sha256=digest(p),bytes=p.stat().st_size,sources=len(ids),rows=len(rows),
                sorted_records_sha256=h.hexdigest())

def plan():
    from select_sample import tapurl,epochs,DATA
    def read(k):return json.loads((DATA/(k+'.json')).read_text())
    tap=read('queries')
    del tap['group_6.csv']  # Equivalent split in split_first.py, explicitly retained.
    for k in ('extra_queries','split_queries','join_queries'):
        others=read(k)
        assert not tap.keys() & others.keys()
        tap.update(others)
    urls={f:tapurl(q) for f,q in tap.items()}
    with (DATA/'sample.tsv').open() as f:
        ids=sorted(t['source_id'] for t in csv.DictReader(f,delimiter='\t'))
    urls.update({f'orbit_{j//12:02d}.raw':epochs(ids[j:j+12]) for j in range(0,len(ids),12)})
    urls.update(read('field_jobs'))
    assert len(tap)==30 and len(urls)==118
    return {'raw/'+n:u for n,u in sorted(urls.items())}

def audit(get=False):
    docs=json.loads(INPUT.read_text())['files']
    assert len(docs)==118
    if get:(HERE/'raw').mkdir(exist_ok=True)
    missing=[]; exact=0; reordered=0
    for name,d in docs.items():
        url=d['url']
        p=check_path(name,url)
        if get and not p.is_file():
            with tempfile.TemporaryDirectory(dir=p.parent) as temp:
                stage=Path(temp)/p.name
                cmd=['curl','-fsSL','--compressed','--http1.1','--retry','3','--retry-delay','25',
                     '--retry-all-errors','--connect-timeout','30','--max-time','1000','--output',str(stage),url]
                print('Obtaining',name,flush=True)
                subprocess.run(cmd,check=True)
                assert info(stage,url)['sorted_records_sha256']==d['sorted_records_sha256'],name
                if p.exists():raise FileExistsError(p)
                stage.replace(p)
        if not p.is_file():
            missing.append(name)
        elif digest(p)==d['sha256']:exact+=1
        elif info(p,url)['sorted_records_sha256']==d['sorted_records_sha256']:
            print(name,'has identical CSV values with different serialization')
            reordered+=1
        else:raise ValueError('Content has changed for '+name)
    print('Extension inputs:',exact,'exact,',reordered,'equivalent CSV,',len(missing),'missing')
    if missing:raise SystemExit('First missing input '+missing[0]+'. Supply the offline cache or use --get.')

if __name__=='__main__':
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument('--get',action='store_true',help='Request missing public data from ESA and validate all records')
    if sys.flags.optimize:raise SystemExit('Use standard Python without -O')
    audit(a.parse_args().get)
