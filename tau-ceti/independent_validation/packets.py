"""Check packet and per-source digests. Optionally rebuild derived CSV files."""
from study import ROOT,meta,digest
from bright_archive import table_map
import hashlib,sys
from urllib.parse import urlparse,parse_qs

def validate(expand=False,decode=True):
    assert __debug__,'Use regular Python without -O'
    count=0
    sources=set()
    for name in ('observation','outer','brightness','captest'):
        d=ROOT/name
        r=meta('manifest',d)
        ids=set()
        for file,item in r.items():
            p=d/'cache'/file
            if p.stem.isdecimal():
                if p.exists():assert digest(p)==item['sha256'],p
                continue
            assert digest(p)==item['sha256'],p
            if p.suffix=='.raw':
                count+=1
                batch=parse_qs(urlparse(item['url']).query)['ID'][0].split(',')
                assert len(batch)==len(set(batch)) and ids.isdisjoint(batch)
                ids.update(batch)
                if decode or expand:
                    for sid,data in table_map(p.read_bytes(),batch).items():
                        key=sid+'.csv'
                        assert hashlib.sha256(data).hexdigest()==r[key]['sha256'],(name,key)
                        q=p.parent/key
                        if expand and not q.exists():q.write_bytes(data)
        assert {sid+'.csv' for sid in ids}=={k for k in r if k.split('.')[0].isdecimal()}
        assert sources.isdisjoint(ids)
        sources.update(ids)
    print('Verified',count,'epoch packets,',len(sources),'unique source IDs and four Gaia source tables.')
    return count,len(sources)
if __name__=='__main__':validate('--expand' in sys.argv)
