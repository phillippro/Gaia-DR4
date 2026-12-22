"""Audit all finite query centers and static 5 arcsecond cone matches.
Run after build_tracks.py and pair_stars.py, using identical --tracks/--parts.
Abort if any batch is missing unless --partial is specified.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pyarrow.csv as csv
import pyarrow.parquet as pq


def arc_diagnostics(tags):
    """Raw vs orbit estimates at mean TCB, first-CCD scan PA approximation."""
    results = []
    columns = 'ra dec raw_ra raw_dec vx vy raw_vx raw_vy position_angle_scan'.split()
    for p in tags:
        t = pq.ParquetFile(p).read(columns=columns)
        d = {k:t[k].to_numpy() for k in columns}
        x = ((d['raw_ra']-d['ra']+180)%360-180)*np.cos(np.radians(d['dec']))*3.6e6
        y = (d['raw_dec']-d['dec'])*3.6e6
        ang = np.radians(d['position_angle_scan'])
        al = x*np.sin(ang)+y*np.cos(ang)
        ac = x*np.cos(ang)-y*np.sin(ang)
        v = np.hypot(d['vx']-d['raw_vx'], d['vy']-d['raw_vy'])
        results.append(np.column_stack([np.hypot(x,y),abs(al),abs(ac),v]))
    u = np.concatenate(results)
    return dict(columns=['offset_mas','abs_al_mas','abs_ac_mas','velocity_diff_mas_s'],
                n=len(u), median=np.median(u,axis=0).tolist(),
                p95=np.quantile(u,.95,axis=0).tolist(),
                gt100mas=int((u[:,0]>100).sum()))


def density_ratios(blocks, seed=20261222, repeats=2000):
    """Static center densities relative to 4–5 arcsec. Resample asteroid IDs."""
    ids, inner1, inner2, outer = np.concatenate(blocks, axis=1)
    unique, index = np.unique(ids, return_inverse=True)
    n = len(unique)
    count = np.array([np.bincount(index,weights=w) for w in (inner1,inner2,outer)])
    def ratios(k):
        return np.vstack([36.*k[0]/k[2],9.*k[1]/k[2]])
    rng = np.random.default_rng(seed)
    draws = []
    for i in range(0,repeats,16):
        ids = rng.integers(0,n,size=(min(16,repeats-i),n))
        draws.append(ratios(count[:,ids].sum(axis=2)))
    interval = np.quantile(np.hstack(draws),[.025,.975],axis=1)
    return dict(radii_arcsec=[.5,1.],reference_annulus_arcsec=[4.,5.],
                ratio=ratios(count.sum(axis=1)).ravel().tolist(),
                lower95=interval[0].tolist(), upper95=interval[1].tolist(),
                asteroid_count=n, repeats=repeats, seed=seed)


def audit(folder, parts=3, partial=False):
    seen = []
    counts = []
    edges = np.array([0.,.1,.25,.5,1.,1.5,2.,3.,4.,5.0001])
    radial = np.zeros(len(edges)-1,dtype=np.int64)
    stars = []
    blocks = []
    closest = []
    farthest = []
    tags = sorted(folder.glob('tracks_*.parquet'))
    if not tags:
        raise ValueError('No tracks')
    for path in tags:
        meta = json.loads(path.with_suffix('.json').read_text())
        track = pq.ParquetFile(path).read(columns=['ra', 'dec', 'source_id', 'transit_id'])
        n = track.num_rows
        assert n == meta['usable']
        pos = np.radians(np.column_stack([track['ra'].to_numpy(),track['dec'].to_numpy()]))
        assert np.isfinite(pos).all()
        for part, group in enumerate(np.array_split(np.arange(n), parts)):
            file = path.with_name(path.stem.replace('tracks_', 'pairs_')+f'_{part:02d}of{parts:02d}.csv')
            if partial and not file.is_file():
                continue
            tab = csv.read_csv(file)
            k, star = tab['idx'].to_numpy(), tab['star'].to_numpy()
            assert len(k) and np.issubdtype(star.dtype,np.integer)
            assert np.all((k >= group[0]) & (k <= group[-1]))
            assert len(np.unique(np.rec.fromarrays([k,star]))) == len(k)
            assert np.all(star > 0)
            ra, dec = np.radians(tab['ra'].to_numpy()), np.radians(tab['dec'].to_numpy())
            h = (np.sin((pos[k,1]-dec)/2)**2 +
                 np.cos(pos[k,1])*np.cos(dec)*np.sin((pos[k,0]-ra)/2)**2)
            sep = 7200*np.degrees(np.arcsin(np.sqrt(h)))
            assert np.all(sep <= 5.0001)
            radial += np.histogram(sep,bins=edges)[0]
            blocks.append(np.vstack([track['source_id'].to_numpy()[group],
                                   *(np.bincount(k[mask],minlength=n)[group]
                                     for mask in (sep < .5,sep < 1.,sep >= 4.))]))
            closest.append(np.min(sep))
            farthest.append(np.max(sep))
            stars.append(star)
            seen.append(np.rec.fromarrays([track[c].to_numpy()[group]
                                           for c in ('source_id','transit_id')]))
            counts.append(dict(file=file.name, start=int(group[0]), end=int(group[-1]),
                               queries=len(group), matched_transits=len(np.unique(k)),
                               pairs=len(k), with_pm=int(np.isfinite(tab['pmra'].to_numpy()).sum()),
                               sha256=hashlib.sha256(file.read_bytes()).hexdigest()))
    if not counts:
        raise ValueError('No successful queries')
    totals = {key:sum(i[key] for i in counts) for key in ('queries','matched_transits','pairs','with_pm')}
    assert len(np.unique(np.concatenate(seen))) == totals['queries']
    totals.update(unique_stars=len(np.unique(np.concatenate(stars))), files=len(counts),
                  expected_files=len(tags)*parts,
                  min_static_arcsec=float(min(closest)),max_static_arcsec=float(max(farthest)))
    assert int(radial.sum()) == totals['pairs']
    static = dict(edges_arcsec=edges.tolist(),pairs=radial.tolist())
    static.update(density_ratios(blocks))
    return {'totals':totals,'batches':counts,'arc_diagnostics':arc_diagnostics(tags),
            'static_center_histogram':static}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tracks', type=Path, default=Path('tracks'))
    parser.add_argument('--parts', type=int, default=3)
    parser.add_argument('--partial', action='store_true')
    args = parser.parse_args()
    report = audit(args.tracks,args.parts,args.partial)
    print(json.dumps(report['totals'],indent=2))
    name = 'audit_partial.json' if args.partial else 'audit.json'
    (args.tracks/name).write_text(json.dumps(report, indent=2))
