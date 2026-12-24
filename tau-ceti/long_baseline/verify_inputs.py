"""Retrieve or verify public catalogues. Validate the numeric rows independently of metadata."""
import argparse
import csv
from datetime import datetime,timezone
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import time
from urllib.request import urlopen
from http.client import HTTPException

ROOT=Path(__file__).resolve().parent
MANIFEST=ROOT/'inputs.json'


def digest(raw):
    return sha256(raw).hexdigest()


def summarize(name,raw):
    text=raw.decode('utf-8-sig')
    lines=text.splitlines()
    if name=='hip1_iad.txt':
        header=['Hipparcos 1, HIP 8102']
        if 'HIP 8102' not in text: raise ValueError('Wrong star in Hipparcos data')
        body=[line.split('|') for line in lines if re.match(r'^\s*\d+\|[FN]\|',line)]
        if len(body)!=41: raise ValueError('Check original Hipparcos IAD')
    elif name.endswith('.tsv'):
        data=[line for line in lines if line.strip() and not line.startswith('#')]
        header=data[0].split('\t')
        body=[line.split('\t') for line in data[3:]]
        if len(body)!=1: raise ValueError('Expected one VizieR match')
    else:
        reader=csv.reader(io.StringIO(text))
        header=next(reader)
        if 'source_id' not in header and 'hip' not in header:
            raise ValueError('Unexpected archive columns')
        body=list(reader)
        if any(len(row)!=len(header) for row in body): raise ValueError('Incomplete table')
    normalized=json.dumps([header,sorted(body)],separators=(',',':')).encode()
    return dict(rows=len(body),values_sha256=digest(normalized))


def check(data,folder):
    results={}
    for name,entry in data['files'].items():
        summary=summarize(name,(folder/name).read_bytes())
        if any(summary[k]!=entry[k] for k in summary):
            raise ValueError('Changed archive values in '+name)
        results[name]=summary['rows']
    if data['field_sha256']!=digest((ROOT/'field.tsv').read_bytes()):
        raise ValueError('Reference field changed')
    return results


def freeze():
    meta={'files':{},'field_sha256':digest((ROOT/'field.tsv').read_bytes())}
    urls=json.loads((ROOT/'work/sources.json').read_text())
    for name,url in urls.items():
        p=ROOT/'work'/name
        raw=p.read_bytes()
        stamp=datetime.fromtimestamp(p.stat().st_mtime,timezone.utc).isoformat()
        meta['files'][name]=dict(url=url,cached_utc=stamp,sha256=digest(raw),**summarize(name,raw))
    with MANIFEST.open('x') as f: json.dump(meta,f,indent=2)
    return meta


def fetch(offline=True):
    meta=json.loads(MANIFEST.read_text())
    folder=ROOT/'work'
    folder.mkdir(exist_ok=True)
    for name,entry in meta['files'].items():
        p=folder/name
        if p.exists(): continue
        if offline: raise FileNotFoundError(f'Missing {p}. Run verify_inputs.py first.')
        for i in range(4):
            try:
                with urlopen(entry['url'],timeout=240) as response:
                    raw=response.read()
                if summarize(name,raw)['values_sha256']!=entry['values_sha256']:
                    raise ValueError(f'Archive has changed for {name}')
                tmp=p.with_suffix('.part')
                tmp.write_bytes(raw)
                tmp.replace(p)
                break
            except (HTTPException,OSError,ValueError):
                if i==3: raise
                time.sleep(2**i)
    return check(meta,folder)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--offline',action='store_true')
    args=p.parse_args()
    print(len(fetch(args.offline)),'verified public tables')
