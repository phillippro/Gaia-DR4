"""Gaia DR4 asteroid short arcs, from exact ESA CDN files.

Run python build_tracks.py --bins 0 1 2 --out tracks. Python 3.10+, numpy, pyarrow,
requests. Use an empty working directory. Freshly downloaded raw parquet files are removed after
verification and reduction unless --keep is set. To resume, rerun with the same
arguments. Output positions are degrees ICRS in the SSO observation convention,
time is TCB Gaia (days after 2455197.5), offsets are seconds and slopes mas/s.
ra,dec,vx,vy are *Gaia-fitted orbit* estimates derived from observed minus O-C,
NOT an independent orbit prediction. raw_* use the actual observed positions.
"""
import argparse
import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import requests

ROOT = 'https://cdn.gea.esac.esa.int/Gaia/gdr4/Solar_system/'
COLUMNS = ('source_id transit_id observation_id epoch ra dec ra_orbit_residual '
           'dec_orbit_residual g_mag fov x_gaia y_gaia z_gaia obs_rejected_by_fit '
           'position_angle_scan al_orbit_residual ac_orbit_residual').split()


def get(path, url, checksum=None):
    for attempt in range(4):
        try:
            if path.exists():
                if checksum is None:
                    return path
                with path.open('rb') as f:
                    h = hashlib.md5()
                    for chunk in iter(lambda: f.read(1048576), b''):
                        h.update(chunk)
                if h.hexdigest() == checksum:
                    return path
                raise ValueError('Mismatched local file: ' + str(path))
            temp = path.with_suffix(path.suffix + '.downloading')
            h = hashlib.md5()
            with requests.get(url, stream=True, timeout=(15, 90)) as r:
                r.raise_for_status()
                with temp.open('wb') as f:
                    for chunk in r.iter_content(1048576):
                        f.write(chunk)
                        h.update(chunk)
            if checksum and h.hexdigest() != checksum:
                raise ValueError('Bad checksum: ' + url)
            temp.replace(path)
            return path
        except (ValueError, requests.RequestException):
            if attempt == 3:
                raise
            time.sleep(2**attempt)


def manifest(out, name):
    url = ROOT + name + '/'
    path = get(out / (name + '.md5'), url + '_MD5SUM.txt')
    return [(out / Path(p).name, url + p.removeprefix('./'), md5)
            for md5, p in map(str.split, path.read_text().splitlines())]


def read(path, columns):
    table = pq.ParquetFile(path).read(columns=columns, use_threads=False)
    return {k: table[k].to_numpy() for k in columns}


def starts(d):
    s, t = d['source_id'], d['transit_id']
    ds, dt = np.diff(s), np.diff(t)
    if np.any(ds < 0) or np.any((ds == 0) & (dt < 0)):
        raise ValueError('unexpected input order')
    same = (ds == 0) & (dt == 0)
    if np.any(same & (np.diff(d['epoch']) <= 0)):
        raise ValueError('duplicate or unordered CCD epoch')
    return np.r_[0, np.where(~same)[0]+1]


def fit(d, sources):
    stat = {'ccd_rows': len(d['epoch'])}
    ii = np.searchsorted(sources['source_id'], d['source_id'])
    assert np.all(sources['source_id'][ii] == d['source_id'])
    asteroid = sources['type'][ii] == 3
    stat['asteroid_ccds'] = int(asteroid.sum())
    stat['asteroid_transits'] = int(asteroid[starts(d)].sum())
    use = asteroid & (d['obs_rejected_by_fit'] == False)  # noqa: E712
    for k in ('ra', 'dec', 'epoch', 'ra_orbit_residual', 'dec_orbit_residual',
              'x_gaia', 'y_gaia', 'z_gaia'):
        use &= np.isfinite(d[k])
    stat['valid_ccds'] = int(use.sum())
    d = {k: a[use] for k, a in d.items()}
    d['number_mp'] = sources['number_mp'][ii[use]]
    # O-C is in tangent-plane mas; compare its norm to AL,AC before using.
    assert np.allclose(np.hypot(d['ra_orbit_residual'], d['dec_orbit_residual']),
                       np.hypot(d['al_orbit_residual'], d['ac_orbit_residual']),
                       rtol=1e-7, atol=1e-6)
    start = starts(d)
    n = np.diff(np.r_[start, len(d['epoch'])])
    total = lambda x: np.add.reduceat(x, start)
    mean = lambda x: total(x) / n
    broadcast = lambda x: np.repeat(x, n)
    epoch = mean(d['epoch'])
    t = (d['epoch'] - broadcast(epoch)) * 86400
    tlo, thi = t[start], t[start + n - 1]
    span = thi - tlo
    ok = (n >= 5) & (span >= 15.) & (span <= 60.)
    den = np.maximum(total(t*t), 1.e-16)
    rx = d['ra'][start]
    ry = d['dec'][start]
    scalex = 3.6e6 * np.cos(np.radians(ry))
    x = ((d['ra'] - broadcast(rx) + 180.) % 360. - 180.) * broadcast(scalex)
    y = (d['dec'] - broadcast(ry))*3.6e6
    out = {k: d[k][start] for k in ('source_id', 'transit_id', 'number_mp',
                                    'fov', 'g_mag', 'position_angle_scan')}
    out.update(epoch=epoch, tmin=tlo, tmax=thi, nccd=n.astype('int16'))
    out.update({k: mean(d[k]) for k in ('x_gaia', 'y_gaia', 'z_gaia')})
    for pref, u, v in [('raw_', x, y), ('', x - d['ra_orbit_residual'],
                                       y - d['dec_orbit_residual'])]:
        mx, my = mean(u), mean(v)
        ax = total(t * (u - broadcast(mx))) / den
        ay = total(t * (v - broadcast(my))) / den
        out[pref+'ra'] = (rx + mx/scalex) % 360.
        out[pref+'dec'] = ry + my/3.6e6
        out[pref+'vx'], out[pref+'vy'] = ax, ay
        res = ((u - broadcast(mx) - t*broadcast(ax))**2 +
               (v - broadcast(my) - t*broadcast(ay))**2)
        out[pref+'rms_mas'] = np.sqrt(mean(res))
    stat.update(usable=int(ok.sum()), usable_ccds=int(n[ok].sum()))
    return {k: a[ok] for k, a in out.items()}, stat


def run(out, b, keep):
    tag = f'_{b:02d}_'
    src, = [i for i in manifest(out, 'SsoSource') if tag in i[0].name]
    chunks = [i for i in manifest(out, 'SsoObservation') if tag in i[0].name]
    src_exists = src[0].exists()
    src_file = get(*src)
    s = read(src_file, ['source_id', 'number_mp', 'type', 'n_observations'])
    assert np.all(np.diff(s['source_id']) > 0)
    carry = None
    stats = []
    for j, record in enumerate(chunks):
        already_present = record[0].exists()
        path = get(*record)
        d = read(path, COLUMNS)
        if carry is not None:
            d = {k: np.concatenate([carry[k], a]) for k, a in d.items()}
        if j + 1 < len(chunks):
            cut = starts(d)[-1]
            carry = {k: a[cut:].copy() for k, a in d.items()}
            d = {k: a[:cut] for k, a in d.items()}
        tracks, st = fit(d, s)
        dest = out / path.name.replace('SsoObservation', 'tracks')
        tmp = dest.with_suffix('.tmp')
        pq.write_table(pa.table(tracks), tmp, compression='zstd')
        tmp.replace(dest)
        st.update(file=dest.name, url=record[1], md5=record[2],
                  source_url=src[1], source_md5=src[2])
        dest.with_suffix('.json').write_text(json.dumps(st, indent=2))
        print(st, flush=True)
        stats.append(st)
        del d, tracks
        if not keep and not already_present:
            path.unlink()
    assert sum(i['ccd_rows'] for i in stats) == s['n_observations'].sum()
    assert sum(i['asteroid_ccds'] for i in stats) == s['n_observations'][s['type']==3].sum()
    if not keep and not src_exists:
        src_file.unlink()
    return stats


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--out', type=Path, default=Path('tracks'))
    p.add_argument('--bins', type=int, nargs='+', default=[0, 1, 2])
    p.add_argument('--keep', action='store_true')
    args = p.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    stats = [st for b in args.bins for st in run(args.out, b, args.keep)]
    print('Total short arcs', sum(st['usable'] for st in stats))
