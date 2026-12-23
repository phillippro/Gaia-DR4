"""Check 34 Gaia DR4 IDs against sorted, source-bracketing blocks of OpenOrbit v2.4."""
from pathlib import Path
import argparse
import concurrent.futures
import csv
import hashlib
import io
import time
import warnings

from astropy.io import fits
import numpy as np
import requests

URL = ('https://caltech.app.box.com/index.php?rm=box_download_shared_file&'
       'shared_name=m90be6hpsjypknrwswkfvw2npiqfotc3&file_id=f_2663043674393')
SIZE, OFFSET, WIDTH = 5214430080, 40320, 1259
HEADER_SHA = '0f5b16ff8f4969730b78f63508da082b77ffbd1d39e1449a2231a5c1a90a6b31'
COLUMNS = ('period_days sigma_period_days eccentricity a0_mas flag_bits '
           'lp_P_16 lp_P_50 lp_P_84 lp_a0_over_error lp_ess '
           'n_epochs reduced_chi2_orbit').split()

def fetch(url, start, stop, digest):
    if isinstance(url, Path):
        with url.open('rb') as stream:
            stream.seek(start)
            data = stream.read(stop-start)
    else:
        for retry in range(3):
            try:
                hdr = {'Range': f'bytes={start}-{stop-1}', 'Accept-Encoding':'identity'}
                with requests.get(url, headers=hdr, stream=True, timeout=90) as r:
                    r.raise_for_status()
                    if r.headers.get('Content-Range') != f'bytes {start}-{stop-1}/{SIZE}':
                        raise RuntimeError('Unexpected Content-Range')
                    data, url = r.content, r.url
                break
            except (requests.RequestException, RuntimeError):
                if retry == 2:
                    raise RuntimeError(f'Cannot read bytes {start}..{stop-1}') from None
                time.sleep(3)
    if len(data) != stop-start or hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f'Unverified OpenOrbit block {start}..{stop-1}')
    return data, url

def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('targets',type=Path)
    ap.add_argument('out',type=Path)
    ap.add_argument('--fits',type=Path, help='Local release FITS file. Default reads byte ranges online.')
    args = ap.parse_args()
    targets = [int(r['source_id']) for r in csv.DictReader(args.targets.open())]
    head, url = fetch(args.fits or URL, 0, OFFSET, HEADER_SHA)
    with warnings.catch_warnings():
        warnings.filterwarnings('ignore',message='File may have been truncated.*')
        with fits.open(io.BytesIO(head),memmap=False) as f:
            dtype = f[1].columns.dtype.newbyteorder('>')
            assert dtype.itemsize == WIDTH and f[1].fileinfo()['datLoc'] == OFFSET
    def inspect(line):
        i,j,digest = line.split()
        data,_ = fetch(url, OFFSET+int(i)*WIDTH, OFFSET+int(j)*WIDTH,digest)
        table = np.frombuffer(data,dtype=dtype)
        ids = table['source_id']
        assert np.all(np.diff(ids)>0)
        out = {}
        for k in targets:
            if not ids[0] <= k <= ids[-1]:
                continue
            m = ids.searchsorted(k)
            found = ids[m] == k
            row = dict(source_id=k, matched=int(found), lower_id=ids[m] if found else ids[m-1],
                       upper_id=ids[m], row_index=int(i)+int(m))
            if found:
                row.update({c:table[c][m] for c in COLUMNS})
            out[k] = row
        return out
    lines = Path(__file__).with_name('openorbit_blocks.txt').read_text().splitlines()
    result = {}
    with concurrent.futures.ThreadPoolExecutor(3) as pool:
        for matches in pool.map(inspect,lines):
            assert not result.keys() & matches.keys()
            result.update(matches)
    if set(result)!=set(targets):
        raise ValueError('Uncovered IDs '+str(set(targets)-set(result)))
    with args.out.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=['source_id','matched','lower_id','upper_id','row_index',*COLUMNS])
        writer.writeheader()
        writer.writerows(result[k] for k in targets)
    print(len(result), 'covered;', sum(r['matched'] for r in result.values()),'matched')

if __name__=='__main__':
    main()
