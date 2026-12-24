"""Verify the independent sample and cache Gaia DR4 DataLink batches."""
import argparse
from datetime import datetime, timezone
from io import BytesIO
import json
from pathlib import Path
import time
from urllib.parse import urlencode
from urllib.request import urlopen
from zipfile import ZipFile, BadZipFile
from http.client import HTTPException

import pandas as pd
import numpy as np
from fetch import ROOT, digest, fingerprint
from select_controls import G0, C0

WORK = ROOT/'work/bright'
OUT = ROOT/'results/bright'
META = ROOT/'bright_inputs.json'
BASE = 'https://gea.esac.esa.int/'
PRE = {'candidates.tsv':'2abb277a81d0f0848f35dc197559ce6e113fbc63d3b0f539cdbae2a1b09a1d00',
       'PROTOCOL.md':'093f69240f1bd59dc20a5621d6ae59a7679b714a74ce3fd83b98593c4895d32c'}


def candidates():
    for name, checksum in PRE.items():
        if digest((ROOT/name).read_bytes()) != checksum:
            raise ValueError(f'Plan or cohort differs from original: {name}')
    d = pd.read_csv(ROOT/'candidates.tsv', sep='\t', dtype={'dr3_source_id':str})
    old = pd.read_csv(ROOT/'results/controls.tsv', sep='\t', dtype=str)
    if d.dr3_source_id.duplicated().any() or set(d.dr3_source_id) & set(old.source_id):
        raise ValueError('Duplicate star or overlap with the pilot')
    return d.rename(columns={'dr3_source_id':'source_id'})


def catalog(folder=WORK):
    d = pd.read_csv(folder/'sources.csv', dtype={'source_id':str})
    a = candidates().merge(d, on='source_id', how='left', validate='one_to_one', indicator=True)
    t = (a.ref_epoch-2016.)*.001
    a['separation_arcsec'] = np.hypot(3600*np.cos(np.deg2rad(a.dr3_dec))*(a.ra-a.dr3_ra)-t*a.dr3_pmra,
                                     3600*(a.dec-a.dr3_dec)-t*a.dr3_pmdec)
    a['status'] = np.select([a._merge != 'both', ~np.isfinite(a.separation_arcsec),
                             a.separation_arcsec > 1, ~(abs(a.phot_g_mean_mag-G0)<=.5),
                             ~(abs(a.bp_rp-C0)<=.5)],
                            ['no_id','no_motion','position','G','color'], default='candidate')
    return a.drop(columns='_merge')


def table_map(data, expected):
    """Support CSV files in archives and one multi-source CSV, without extracting paths."""
    if data.startswith(b'PK'):
        with ZipFile(BytesIO(data)) as z:
            parts = [z.read(n) for n in z.namelist() if n.lower().endswith('.csv')]
    else:
        parts = [data]
    if not parts:
        raise ValueError('No CSV in response')
    if any(not part.endswith((b"\n",b"\r")) for part in parts):
        raise ValueError("Truncated CSV response")
    frames = [pd.read_csv(BytesIO(part), dtype=str, keep_default_na=False) for part in parts]
    d = pd.concat(frames,ignore_index=True)
    if set(d.source_id) != set(expected) or d.duplicated(['source_id','transit_id']).any():
        raise ValueError(f'Unexpected or incomplete batch. Missing {set(expected)-set(d.source_id)}')
    return {sid:f.sort_values('transit_id').to_csv(index=False, lineterminator='\n').encode()
            for sid, f in d.groupby('source_id')}


def request(path, url, offline, check):
    if not path.exists():
        if offline:
            raise FileNotFoundError(path)
        for i in range(3):
            try:
                with urlopen(url, timeout=550) as response:
                    data = response.read()
                if not data or data.lstrip().startswith(b'<'):
                    raise ValueError('Empty or non-tabular response')
                check(data)
                break
            except (OSError, ValueError, BadZipFile, HTTPException):
                if i==2:
                    raise
                time.sleep(2**(i+1))
        temp = path.with_suffix('.part')
        temp.write_bytes(data)
        temp.replace(path)
    return path.read_bytes()


def cache(folder=WORK, offline=True, freeze=False):
    folder.mkdir(exist_ok=True, parents=True)
    expected = None if freeze else json.loads(META.read_text())
    ids = candidates().source_id.tolist()
    q = ('SELECT source_id,ra,dec,ref_epoch,phot_g_mean_mag,bp_rp,parallax,pmra,pmdec,radial_velocity,ruwe '
         f'FROM gaiadr4.gaia_source WHERE source_id IN ({",".join(ids)})')
    url = BASE+'tap-server/tap/sync?'+urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q))
    src = request(folder/'sources.csv',url,offline,fingerprint)
    info = dict(plan=PRE, tap=url, catalog_sha256=fingerprint(src),
                catalog_cached_utc=datetime.fromtimestamp((folder/'sources.csv').stat().st_mtime,timezone.utc).isoformat(),
                batches={}, tables={})
    if expected and info['catalog_sha256'] != expected['catalog_sha256']:
        raise ValueError('DR4 catalogue values changed')
    a = catalog(folder)
    eligible = a.loc[a.status=='candidate','source_id'].tolist()
    for i in range(0,len(eligible),8):
        batch = eligible[i:i+8]
        url = BASE+'data-server/data?'+urlencode(dict(ID=','.join(batch), RELEASE='Gaia DR4',
                    RETRIEVAL_TYPE='EPOCH_ASTROMETRY', FORMAT='csv', DATA_STRUCTURE='DATAMODEL_GAIA'))
        path = folder/f'b{i//8:02d}.raw'
        if expected:
            url = expected['batches'][path.name]['url']
        elif path.exists():
            if path.read_bytes().startswith(b'PK'):
                url += '&USE_ZIP_ALWAYS=true'
            if i==80:
                url = url.replace('%2C',',')
        data = request(path,url,offline,lambda raw:table_map(raw,batch))
        info['batches'][path.name] = dict(url=url, sha256=digest(data),
            cached_utc=datetime.fromtimestamp(path.stat().st_mtime,timezone.utc).isoformat())
        for sid, content in table_map(data,batch).items():
            h = digest(content)
            if expected and h != expected['tables'][sid]:
                raise ValueError(f'Changed Gaia epoch data for {sid}')
            info['tables'][sid] = h
            dest = folder/f'{sid}.csv'
            if not dest.exists():
                dest.write_bytes(content)
            elif digest(dest.read_bytes()) != h:
                raise ValueError(f'Changed cached file {dest}')
    if freeze:
        with META.open('x') as handle:
            json.dump(info,handle,indent=2)
            handle.write('\n')
    elif expected['tables']!=info['tables']:
        raise ValueError('Unexpected Gaia roster')
    return a


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--offline',action='store_true')
    parser.add_argument('--freeze',action='store_true',help='Create a new manifest once')
    args = parser.parse_args()
    print(cache(offline=args.offline,freeze=args.freeze).status.value_counts())
