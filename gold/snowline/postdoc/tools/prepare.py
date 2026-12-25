"""Build offline observing-window and identity checks for the 24 Dec 2026 study.

Python 3.9+, standard library. No orbit is fitted. No measurement is removed.
Run with no arguments to verify the distributed tables, or --out NEW_DIRECTORY.
Optionally --cls-csv checks raw CLSI observation IDs and counts at the pinned commit.
"""
import argparse
import csv
import gzip
import hashlib
import math
import statistics
from collections import Counter, defaultdict
from pathlib import Path
from tempfile import TemporaryDirectory

ROOT = Path(__file__).resolve().parents[1]
RV = ROOT / 'rv_feasibility'
if not RV.exists():
    RV = ROOT.parent / 'rv_feasibility'
CHECK = ROOT / 'worklists'
AUX = ROOT / 'background'
GROUPS = ('low', 'mid', 'high')
SCALES = ('fixed_1400d', 'nominal', 'outer_midpoint', '10au', '20au')
TRACER_MJ = 10.0
MJ_PER_MSUN = 1047.35
YEAR_D = 365.25
BENCH = {
    '168443': 'Simultaneous short and intermediate orbits',
    '145675': 'Companion identity and long-period alternatives',
    '13931': 'A cold RV orbit without an OpenOrbit entry',
    '100623': 'A stellar companion as a contamination check',
    '151995': 'Check a possible co-moving neighbour before assigning a trend',
}
RV_KEYS = ('name', 'jd', 'mnvel', 'errvel', 'sval', 'tel')
OBS_KEYS = ('obs', 'cts')


def require(test, msg):
    if not test:
        raise ValueError(msg)


def read(path, sep='\t'):
    op = gzip.open if path.suffix == '.gz' else open
    with op(path, 'rt', encoding='utf-8', newline='') as f:
        yield from csv.DictReader(f, delimiter=sep)


def save(path, rows):
    require(len(rows) > 0, 'empty table ' + str(path))
    with path.open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter='\t', lineterminator='\n')
        w.writeheader()
        w.writerows(rows)


def scale_period(mstar, scale):
    """Idealized period in days, using au, solar masses and Julian years."""
    if scale == 'fixed_1400d':
        return 1400.0
    a = {'nominal': 2.7*mstar, 'outer_midpoint': 2.7*mstar*10**0.15,
         '10au': 10.0, '20au': 20.0}[scale]
    return YEAR_D * math.sqrt(a**3 / (mstar + TRACER_MJ/MJ_PER_MSUN))


def window(days, period):
    """Span in periods and largest circular phase gap in cycles."""
    if not days:
        return None, None
    start = min(days)
    ph = sorted({((t - start) / period) % 1.0 for t in days})
    gap = max(b-a for a, b in zip(ph, ph[1:] + [1.0 + ph[0]]))
    return (max(days) - start)/period, gap


def raw_observations(path, names, groups):
    key = 'legacy_tables/legacy_data.csv'
    pin = next(r for r in read(RV/'inputs/sources.tsv') if r['path'] == key)
    raw = path.read_bytes()
    digest = hashlib.sha1(b'blob ' + str(len(raw)).encode() + bytes(1) + raw).hexdigest()
    require(digest == pin['sha1'], 'CLSI Git blob mismatch')
    counts, repeated = Counter(), []
    for r in read(path, ','):
        if r['name'] not in names:
            continue
        counts[tuple(r[k] for k in RV_KEYS)] += 1
        if (r['name'], r['jd'], r['tel']) in groups:
            repeated.append(dict(source_index=r[''], **{k:r[k] for k in RV_KEYS + OBS_KEYS}))
    return counts, repeated


def rv_input(targets, csv_path, out):
    visits, by_time, counts, tel = defaultdict(list), defaultdict(list), Counter(), defaultdict(Counter)
    for line, r in enumerate(read(RV/'inputs/velocities.tsv.gz'), 2):
        require(r['name'] in targets, 'unknown name')
        require(float(r['errvel']) > 0 and math.isfinite(float(r['mnvel'])), 'RV value')
        visits[r['name']].append(float(r['jd']))
        tel[r['name']][r['tel']] += 1
        counts[tuple(r[k] for k in RV_KEYS)] += 1
        by_time[(r['name'], r['jd'], r['tel'])].append((line, r))
    groups = {k:v for k,v in by_time.items() if len(v) > 1}
    pinned = list(read(AUX/'cls_repeated_rows.tsv'))
    if csv_path is not None:
        read_counts, repeats = raw_observations(csv_path, set(targets), groups)
        require(counts == read_counts, 'full observations differ from CLSI')
        require(pinned == repeats, 'CLSI repeated records differ')
    source = defaultdict(list)
    for r in pinned:
        source[tuple(r[k] for k in RV_KEYS)].append(r)
    audit = []
    for k, items in sorted(groups.items()):
        seen = set()
        for line, r in items:
            obs = source[tuple(r[f] for f in RV_KEYS)].pop(0)
            sig = tuple(obs[f] for f in RV_KEYS + OBS_KEYS)
            state = 'repeat_of_identical_row' if sig in seen else 'first_or_distinct'
            seen.add(sig)
            audit.append(dict(rv_file_line=line, **obs, group_size=len(items), review=state))
    require(all(not v for v in source.values()), 'unassigned CLSI records')
    extra = sum(r['review'] == 'repeat_of_identical_row' for r in audit)
    varied = sum(len({tuple(r[x] for x in RV_KEYS) for _, r in v}) > 1 for v in groups.values())
    n = (len(groups), len({k[0] for k in groups}), len(audit), extra, varied)
    require(n == (255, 37, 511, 251, 5), 'same-time groups changed')
    save(out/'same_time_rv.tsv', audit)
    print('RV groups / hosts / rows / extra identical / mixed groups:', *n)
    return visits, tel


def pilot_index(joint):
    """Select three names in each stellar group and RV count tercile.

    Ties in raw RV count are broken by survey name. A literal, reproducible
    hash orders each cell. Benchmarks are kept separate from this exercise.
    """
    picked = []
    for g in GROUPS:
        subset = sorted((v for v in joint if v['group'] == g and v['name'] not in BENCH),
                        key=lambda v:(int(v['n_rv']), v['name']))
        for j in range(3):
            cell = subset[j*len(subset)//3:(j+1)*len(subset)//3]
            def rank(v):
                return hashlib.sha256(('snowline-v1/' + v['name']).encode()).hexdigest()
            for star in sorted(cell, key=rank)[:3]:
                picked.append(dict(rv_count_tercile=j+1, cell_size=len(cell), **star))
    require(len({r['name'] for r in picked}) == 27, 'pilot sample repeated')
    return picked


def build(out, raw=None):
    targets = {v['name']: v for v in read(RV/'results/targets.tsv')}
    visits, inst = rv_input(targets, raw, out)
    stars = {v['name']: v for v in read(RV/'inputs/stars.tsv') if v['dwarf'] == 'True'}
    require(len(stars) == len(targets) == len(visits) == 546 and set(targets)==set(stars), 'targets')
    scans, unique = defaultdict(list), set()
    for r in read(RV/'inputs/transits.tsv'):
        k = (r['source_id'], r['transit_id'])
        require(k not in unique and float(r['ast_err']) > 0, 'Gaia transit')
        unique.add(k)
        scans[k[0]].append(float(r['t_ast_yr'])*YEAR_D)
    motion = {(r['hip_id'],r['gaia_source_id']) for r in read(RV/'inputs/motion.tsv')}
    joint, review, sampling = [], [], []
    for name,r in sorted(targets.items()):
        star = stars[name]
        mstar = float(star['mass_c'])
        g = GROUPS[int(mstar >= 0.8) + int(mstar >= 1.0)]
        require(0.6 <= mstar <= 1.4 and float(star['logg_c']) > 3.9 and g==r['group'], 'stellar cut')
        require(int(r['rv_epochs']) == len(visits[name]), 'RV count')
        ids = (r['hip'],r['edr3_source_id'])
        gaia = r['dr4_source_id']
        nr = len(visits[name])
        linked = r['match']=='pass'
        if linked:
            require(ids in motion and len(scans[gaia]) == int(r['kept_visits']), 'motion or transits')
        common = dict(name=name, group=g, msun=star['mass_c'], msun_err=star['mass_err_c'],
                      n_rv=nr, rv_span_y=r['rv_years'],
                      instrument_counts=','.join(f'{k}={v}' for k,v in sorted(inst[name].items())))
        if not linked or len(scans[gaia]) < 13:
            review.append(dict(**common, reason=('few_transits' if linked else r['match']),
                               hip_to_check=ids[0], dr4_to_check=gaia,
                               n_gaia_if_linked=(len(scans[gaia]) if linked else '')))
            continue
        joint.append(dict(**common, hip=ids[0], edr3_id=ids[1], dr4_id=gaia,
                          n_gaia=len(scans[gaia]), gaia_span_d=r['span_d'], id_changed=int(ids[1]!=gaia)))
        for scale in SCALES:
            p = scale_period(mstar, scale)
            rcycles, rgap = window(visits[name], p)
            gcycles, ggap = window(scans[gaia], p)
            sampling.append(dict(name=name, group=g, scale=scale, p_days=f'{p:.4f}',
                                 rv_cycles=f'{rcycles:.5f}', gaia_cycles=f'{gcycles:.5f}',
                                 rv_gap=f'{rgap:.5f}', gaia_gap=f'{ggap:.5f}',
                                 rv_span_ok=int(rcycles>=1), gaia_span_ok=int(gcycles>=1),
                                 rv_phase_ok=int(rcycles>=1 and rgap<=0.25),
                                 gaia_phase_ok=int(gcycles>=1 and ggap<=0.25)))
    n = (len(joint), len(review), sum(r['n_rv'] for r in joint+review), sum(r['n_rv'] for r in joint),
         sum(r['n_gaia'] for r in joint), sum(r['id_changed'] for r in joint))
    require(n == (490,56,87771,84612,36502,5), 'joint counts')
    for key in ('name','dr4_id','edr3_id','hip'):
        require(len({r[key] for r in joint}) == 490, 'ambiguous match ' + key)
    require(Counter(r['reason'] for r in review) == Counter(name_review=34,parallax_review=16,
            no_hgca=1,nonunique_hip=2,few_transits=3), 'review counts')
    print('Joint / review / RV all / RV paired / Gaia paired / changed IDs:', *n)
    anchors = [dict(task=BENCH[r['name']], **r) for r in joint if r['name'] in BENCH]
    require(len(anchors)==len(BENCH), 'benchmarks')
    totals = []
    for scale in SCALES:
        for g in (*GROUPS,'all'):
            rows = [r for r in sampling if r['scale']==scale and (g=='all' or r['group']==g)]
            stats = {k:sum(r[k] for r in rows) for k in ('rv_span_ok','gaia_span_ok','rv_phase_ok','gaia_phase_ok')}
            totals.append(dict(scale=scale, group=g, n=len(rows),
                               median_p_days=f"{statistics.median(float(r['p_days']) for r in rows):.2f}", **stats))
    for title, rows in [('joint',joint),('review',review),('benchmarks',anchors),('pilot27',pilot_index(joint)),
                        ('sampling',sampling),('windows',totals)]:
        save(out/(title + '.tsv'), rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, help='new output directory, otherwise verify against worklists')
    parser.add_argument('--cls-csv', type=Path, help='optional original legacy_data.csv, pinned CLSI release')
    opts = parser.parse_args()
    if opts.out:
        opts.out.mkdir(parents=True, exist_ok=False)
        build(opts.out, opts.cls_csv)
        return
    with TemporaryDirectory() as tmp:
        out = Path(tmp)
        build(out, opts.cls_csv)
        products = sorted(p.name for p in out.glob('*.tsv'))
        require(products == sorted(p.name for p in CHECK.glob('*.tsv')), 'table set')
        for f in products:
            require((out/f).read_bytes() == (CHECK/f).read_bytes(), 'table differs: '+f)
        print('Verified', len(products), 'worklists. No detection or completeness claim.')


if __name__ == '__main__':
    main()
