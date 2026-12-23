"""Join the two velocity tables, optionally verify selected astrometry against GJCC06."""
import csv, gzip, json, argparse, hashlib, zipfile
from pathlib import Path
def main():
    p=argparse.ArgumentParser()
    p.add_argument('--benchmark',type=Path,help='GJCC06_benchmark.zip or its observed SB.json.gz')
    a=p.parse_args()
    targets=list(csv.DictReader(open(Path(__file__).resolve().parent.parent/'results/refit_34.csv' if not Path('refit_34.csv').exists() else 'refit_34.csv')))
    ids=[x['source_id'] for x in targets]
    assert len(ids)==len(set(ids))==34
    data=json.load(gzip.open('epoch.json.gz','rt'))
    assert list(data)==ids
    for r in targets:
        d=data[r['source_id']]
        assert d['metadata']['source_id']==int(r['source_id'])
        assert len(set(d['epochs']['transit_id']))==int(r['n'])==len(d['epochs']['ast_obs'])
    if a.benchmark:
        if a.benchmark.suffix=='.gz':b=a.benchmark.read_bytes()
        else:
            with zipfile.ZipFile(a.benchmark) as z:b=z.read('gjcc06/v06/external/field/SB.json.gz')
        assert hashlib.sha256(b).hexdigest()=='0ff70c180395f23b5321ddc82d517308e14b3352edeb9e9c0179e103b4effc8d'
        sb=json.loads(gzip.decompress(b));assert data=={s:sb[s] for s in ids}
    v=Path('spectroscopy/rv_epochs.csv').read_bytes()
    extra=Path('spectroscopy/rv_rave.csv').read_bytes()
    assert v.splitlines()[0]==extra.splitlines()[0]
    combined=v+extra.split(b'\n',1)[1]
    records=list(csv.DictReader(combined.decode().splitlines()))
    keys={(x['source_id'],x['instrument'],x['tcb_jd']) for x in records}
    assert len(records)==len(keys)==704 and all(t[0] in ids for t in keys)
    Path('rv_epochs.csv').write_bytes(combined)
    print('34 stars,',sum(int(x['n']) for x in targets),'transits,',len(records),'velocities.')
if __name__=='__main__':main()
