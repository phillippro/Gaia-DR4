"""Query Gaia DR4 via GAVO, using sky-sorted batches of SSO short arcs.

Run: python pair_stars.py --tracks tracks --workers 2
idx is zero-based within the matching tracks_{bin}_{part}.parquet file.
Photometry is a catalogue mean only. The static cone may lose fast stars.
"""
import argparse
import concurrent.futures as cf
import csv
import io
from pathlib import Path
import time

import numpy as np
import pyarrow.parquet as pq
import requests

URL = "https://dc.g-vo.org/tap/sync"
ADQL = """SELECT t.idx,g.source_id AS star,g.ra,g.dec,g.pmra,g.pmdec,g.parallax,
g.phot_g_mean_mag,g.ra_error,g.dec_error,g.pmra_error,g.pmdec_error,g.parallax_error,g.ruwe
FROM TAP_UPLOAD.t AS t JOIN gaia.dr4lite AS g ON
1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',t.x,t.y,0.0013888888889))"""
HEAD = """<?xml version="1.0" encoding="UTF-8"?>
<VOTABLE version="1.3" xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE><TABLE>
<FIELD name="idx" datatype="int"/><FIELD name="x" datatype="double"/>
<FIELD name="y" datatype="double"/><DATA><TABLEDATA>"""
TAIL = '</TABLEDATA></DATA></TABLE></RESOURCE></VOTABLE>'
MAXREC = 200000


def query(idx, ra, dec):
    rows = ''.join(f'<TR><TD>{i}</TD><TD>{ra[i]:.11f}</TD><TD>{dec[i]:.11f}</TD></TR>\n'
                   for i in idx)
    body = (HEAD + rows + TAIL).encode()
    assert len(body) < 20000000
    data = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=ADQL,
                MAXREC=MAXREC, UPLOAD='t,param:field')
    files = {'field': ('track.xml', body, 'application/x-votable+xml')}
    r = requests.post(URL, data=data, files=files, timeout=(30, 170))
    if not r.ok or not r.content.lower().startswith(b'idx,star,') or not r.content.endswith(b'\n'):
        raise RuntimeError((r.status_code, r.text[:500]))
    table = list(csv.reader(io.StringIO(r.text)))
    if len(table) - 1 >= MAXREC or any(len(row) != 14 for row in table):
        raise ValueError('truncated or malformed response')
    indices = set(idx)
    if any(int(row[0]) not in indices for row in table[1:]):
        raise ValueError('unexpected index')
    return r.content, len(table)-1


def process(job):
    track, part, parts = job
    start = time.monotonic()
    tbl = pq.ParquetFile(track).read(columns=['ra', 'dec'])
    ra, dec = (tbl[k].to_numpy() for k in ('ra','dec'))
    idx = np.array_split(np.arange(len(ra)), parts)[part]
    idx = idx[np.lexsort((dec[idx], np.floor(ra[idx]*4)))]
    name = track.stem.replace('tracks_', 'pairs_')
    out = track.with_name(f'{name}_{part:02d}of{parts:02d}.csv')
    if out.exists():
        return
    print('start', out, len(idx), flush=True)
    for attempt in range(3):
        try:
            content, n = query(idx, ra, dec)
            temp = out.with_suffix('.tmp')
            temp.write_bytes(content)
            temp.replace(out)
            print('ready', out, len(idx), n, round(time.monotonic()-start,1), flush=True)
            return
        except (RuntimeError,ValueError,requests.RequestException) as e:
            print('error', out, repr(e), flush=True)
            if attempt == 2:
                raise
            time.sleep(3 * (attempt+1))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tracks', type=Path, default=Path('tracks'))
    parser.add_argument('--parts', type=int, default=3)
    parser.add_argument('--workers', type=int, default=2)
    parser.add_argument('--pattern', default='tracks_*.parquet')
    args = parser.parse_args()
    jobs = [(p,j,args.parts) for p in sorted(args.tracks.glob(args.pattern)) for j in range(args.parts)]
    with cf.ThreadPoolExecutor(max_workers=args.workers) as pool:
        list(pool.map(process,jobs))
