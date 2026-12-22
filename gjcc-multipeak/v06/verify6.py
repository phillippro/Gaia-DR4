"""Read-only, post-commit audit of the GJCC 0.6 trial archive (Python 3.11+).

Does not import the ranking, scoring, native adapter or evaluation scripts.
Inputs are joined by the exact integer (source_id, trial), in arbitrary order.
See verify6_CN.md for the scope and optional direct OpenOrbit replay.
"""
from pathlib import Path
import argparse
import csv
import gc
import hashlib
import json
import os
import random
import sys

for name in ('OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'NUMEXPR_NUM_THREADS'):
    os.environ[name] = '1'

import numpy as np
import pyarrow.parquet as pq

D = Path(__file__).resolve().parent
R = D.parent
E = D / 'external'
M = R / 'multi'
OUT = D / 'results'
N = 2_000_000
KEYS = ['source_id', 'trial']
METHODS = ('oo', 'v5', 'v6')
NOISE = ('synthetic', 'empirical')
BRANCH = ('old_raw old_clean openorbit refit_raw refit_clean independent_2 '
          'independent_3 half double annual_plus annual_minus long_1 long_2 long_3 long_4').split()
PARAMS = 'P m2_mj e cos_i phase omega node'.split()
P_EDGES = [10., 100., 365.25, 1000., 2000., 4000.]
M_EDGES = [1., 13., 80., 200., 500., 1000.]


def load(path):
    return json.loads(path.read_text(encoding='utf-8'))


def table(path):
    with path.open(encoding='utf-8', newline='') as f:
        return list(csv.DictReader(f))


def sha(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def hashes(root, receipt, required):
    assert set(required) <= set(receipt), ('incomplete receipt', root, set(required)-set(receipt))
    for path, value in receipt.items():
        assert sha(root / path) == value, ('SHA256 mismatch', root / path)


def yes(a):
    assert np.all((a == 0) | (a == 1)), 'non-binary decision'
    return a.astype(bool, copy=False)


def same(a, b, field):
    assert np.array_equal(a, b), ('mismatch', field)


def close(a, b, field):
    np.testing.assert_allclose(a, b, rtol=2e-12, atol=2e-14, equal_nan=True, err_msg=field)


def check_region(sid, region):
    assert region and 1 <= len(region) <= 13
    cell = int(region[0], 16)
    assert cell < 12
    for digit in region[1:]:
        cell = 4*cell + int(digit, 4)
    assert sid >> (35 + 2*(13-len(region))) == cell, ('HEALPix', sid, region)


def layout():
    """Verify footprints against old cohorts and replay the random cell assignment."""
    plan = load(D / 'protocol.json')
    fields = set(plan['fields'])
    assert len(fields) == len(plan['fields']) and plan['per_cell'] == 5000
    assert all(not x.startswith(y) for x in fields for y in fields if x != y)
    old_ids, old_regions = set(), set()
    for name in ('field/selection.csv', 'hybrid/external/field/selection.csv',
                 'multi/external/field/selection.csv', 'epoch/split.csv', 'newtest/selection.csv'):
        for row in table(R / name):
            old_ids.add(int(row['source_id']))
            if 'field/' in name:
                old_regions.add(row['region'])
    assert len(old_regions) == 23
    assert {r[:2] for r in old_regions}.isdisjoint(r[:2] for r in fields)
    rows = table(E / 'layout.csv')
    ids = {int(r['source_id']) for r in rows}
    assert len(rows) == len(ids) and ids.isdisjoint(old_ids)
    assert {r['region'] for r in rows} == fields
    for r in rows:
        check_region(int(r['source_id']), r['region'])
        assert r['usable'] == r['valid'] == 'True' and r['method'] == 'FLAME'
        mag = float(r['G'])
        assert np.isfinite(mag) and mag < 16 and np.searchsorted([12.,14.,15.], mag, 'right') == int(r['g_bin'])
        for key in ('distance_pc', 'parallax_mas', 'm1_msun'):
            assert 0 < float(r[key]) < np.inf
    # Some stripped archives may lack ancillary parent tables. Never silently
    # claim to have verified completeness of the FLAME screen in this case.
    for file in ('field/selection.csv', 'host/hosts.csv'):
        path = E / file
        if not path.exists():
            print('Optional parent table absent, checked layout only:', path)
            continue
        parents = table(path)
        by_id = {int(p['source_id']): p for p in parents}
        assert len(by_id) == len(parents) and old_ids.isdisjoint(by_id)
        assert ids <= set(by_id)
        for sid, r in by_id.items():
            check_region(sid, r['region'])
            assert r['region'] in fields and float(r.get('G', r.get('phot_g_mean_mag'))) < 16
        for r in rows:
            source = by_id[int(r['source_id'])]
            assert source['region'] == r['region']
            if 'G' in source:
                assert all(r[k] == value for k, value in source.items())
            else:
                assert float(source['phot_g_mean_mag']) == float(r['G'])
        if file == 'host/hosts.csv':
            assert ids == {sid for sid,p in by_id.items() if p['usable'] == p['valid'] == 'True'
                           and p['method'] == 'FLAME'}
    for g in range(4):
        sub = sorted((s for s in rows if int(s['g_bin']) == g), key=lambda s:int(s['random_index']))
        cells = list(range(25))*plan['per_cell']
        random.Random(plan['layout_seed']+g).shuffle(cells)
        assert 0 < len(sub) <= len(cells)
        for i, r in enumerate(sub):
            x = list(map(int, r['cells'].split()))
            assert x == cells[i::len(sub)] and len(x) == int(r['n_geom'])
    assert sum(int(r['n_geom']) for r in rows) == N//4
    print('Disjoint host IDs, HEALPix, G, allocation OK. Regions, hosts:', len(fields), len(ids), flush=True)
    return sorted(rows, key=lambda r:int(r['source_id']))


class Index:
    """Map valid integer IDs to a dense grid, without a multi-million-row pandas merge."""
    def __init__(self, rows):
        self.rows = rows
        self.sid = np.array([int(r['source_id']) for r in rows], dtype=np.int64)
        assert np.all(np.diff(self.sid) > 0)
        self.ng = np.array([int(r['n_geom']) for r in rows], dtype=np.int32)
        self.start = np.r_[np.int32(0), np.cumsum(4*self.ng, dtype=np.int32)]
        assert self.start[-1] == N and np.all(self.ng > 0)
        self.host = np.repeat(np.arange(len(rows), dtype=np.int32), 4*self.ng)
        self.trial = np.arange(N, dtype=np.int32) - self.start[self.host]
        n = self.ng[self.host]
        self.pos = self.trial >= 2*n
        self.pair = self.trial % (2*n)
        self.emp = self.pair >= n
        self.geom = self.start[self.host]//4 + self.trial % n
        self.cell = np.fromiter((int(c) for s in rows for c in s['cells'].split()), dtype=np.int8)[self.geom]
        self.regions, self.region = np.unique([r['region'] for r in rows], return_inverse=True)
        self.region = self.region.ravel().astype(np.int32)
        self.g = np.array([int(s['g_bin']) for s in rows], np.int8)
        self.phys = {k: np.array([float(s[k]) for s in rows])
                     for k in ['G','m1_msun','distance_pc','parallax_mas']}
        block = self.pos.astype(np.int16)*2 + self.emp
        counts = np.bincount(100*block + 25*self.g[self.host] + self.cell, minlength=400)
        assert len(counts) == 400 and np.all(counts == N//400)

    def locate(self, a):
        for key in KEYS:
            assert a[key].dtype.kind in 'iu', ('not exact integers', key, a[key].dtype)
        s, t = a['source_id'], a['trial']
        h = np.searchsorted(self.sid, s)
        assert np.all(h < len(self.sid)) and np.all(self.sid[h] == s)
        assert np.all((0 <= t) & (t < 4*self.ng[h]))
        return self.start[h] + t.astype(np.int32)

    def batches(self, path, fields):
        seen = np.zeros(N, bool)
        f = pq.ParquetFile(path)
        assert f.metadata.num_rows == N
        names = KEYS + list(fields)
        assert set(names) <= set(f.schema_arrow.names), (path, set(names)-set(f.schema_arrow.names))
        for b in f.iter_batches(batch_size=32768, columns=names, use_threads=False):
            a = {k: v.to_numpy(zero_copy_only=False) for k,v in zip(b.schema.names, b.columns)}
            ii = self.locate(a)
            assert not seen[ii].any() and np.unique(ii).size == len(ii), ('duplicate key',path)
            seen[ii] = True
            yield ii, a
        assert seen.all(), ('missing keys', path)

    def match_info(self, ii, a):
        same(self.pos[ii], yes(a['positive']), 'positive')
        assert a['pair'].dtype.kind in 'iu'
        same(self.pair[ii], a['pair'], 'pair')
        same(self.regions[self.region[self.host[ii]]], a['region'], 'region')
        same(np.asarray(NOISE)[self.emp[ii].astype(int)], a['noise'], 'noise')


def calibration(index):
    """Recompute cuts and the conditional isotonic lookup using development rows only."""
    from scipy.optimize import isotonic_regression
    cuts = {}
    cal_ids = None
    for m, root in [('v5', M), ('v6', D)]:
        receipt = load(root / 'lock.json')
        digests = receipt['sha' if m == 'v5' else 'sha256']
        hashes(root, digests, ['calibration.parquet', 'frozen.joblib', 'learn.py' if m == 'v5' else 'rank.py'])
        cols = KEYS + ['region','positive','oo',m,m+'_deploy']
        if m == 'v6':
            cols += ['P','v6_period','v6_raw','reliability']
        t = pq.read_table(root / 'calibration.parquet', columns=cols, use_threads=False)
        a = {key: t[key].to_numpy() for key in cols}
        assert len(t) == 64276 and all(a[k].dtype.kind in 'iu' for k in KEYS)
        pairs = set(zip(a['source_id'],a['trial']))
        assert len(pairs) == len(t) and (cal_ids is None or pairs == cal_ids)
        cal_ids = pairs
        assert set(a['source_id']).isdisjoint(index.sid)
        assert set(a['region']).isdisjoint(index.regions)
        assert set(a['region']) == set(load(M/'design.json')['cal_regions'])
        ctrl = ~yes(a['positive'])
        k = int(yes(a['oo'])[ctrl].sum())
        assert k == 5 == receipt['cal_fp' if m == 'v5' else 'calibration_fp']
        assert np.isfinite(a[m]).all()
        cuts[m] = float(np.sort(a[m][ctrl])[-k-1])
        assert cuts[m] == float(receipt['cut'])
        keep = a[m] > cuts[m]
        same(keep, yes(a[m+'_deploy']), m+' calibration')
        assert int(keep[ctrl].sum()) == k
    raw = a['v6_raw']
    right = (~ctrl & (np.abs(a['v6_period']/a['P']-1) < .05))[keep]
    x, inv, count = np.unique(raw[keep], return_inverse=True, return_counts=True)
    fraction = np.bincount(inv.ravel(), weights=right)/count
    lookup = isotonic_regression(fraction, weights=count).x
    np.testing.assert_allclose(np.interp(raw, x, lookup), a['reliability'], atol=1e-9, rtol=0)
    print('Frozen calibration cuts and reliability OK:', cuts, flush=True)
    return cuts, (x,lookup)


def predictions(index, receipt, cuts, curve):
    """Only consume frozen scores and candidate periods here. No external truth columns."""
    file = D / 'predictions.parquet'
    assert receipt['n'] == N and receipt['hosts'] == len(index.rows)
    assert receipt['sha'] == sha(file) and receipt['model'] == sha(D / 'lock.json')
    hashes(R, receipt['inputs'], ['v06/lock.json', 'v06/stream.py', 'v06/external/layout.csv',
                                  'v06/external/field/SB.json.gz', 'multi/base.py'])
    names = ['p_'+v for v in BRANCH]
    fields = ['multi','primary_origin','grade','reliability','v6_raw','margin'] + names
    for m in METHODS[1:]:
        fields.extend([m, m+'_period', m+'_peak', m+'_deploy'] + [m+'_p'+str(j) for j in range(2,6)])
    allowed = set(KEYS+fields+'v4 v4_period v4_deploy v4_peak v4_rel v5_rel second_model'.split())
    extras = set(pq.read_schema(file).names) - allowed
    assert not extras, ('unexpected prediction columns', extras)
    val = {field:np.empty(N) for field in ('v5','v5_period','v6','v6_period','p_openorbit')}
    routed = np.zeros(N, bool)
    for ii, a in index.batches(file, fields):
        routed[ii] = use = yes(a['multi'])
        cand = np.column_stack([a[key] for key in names])
        assert np.isnan(cand[~use,3:]).all()
        for m in METHODS[1:]:
            peak = a[m+'_peak']
            assert peak.dtype.kind in 'iu' and np.all((peak >= 0) & (peak < len(names)))
            assert np.isfinite(a[m]).all()
            same(yes(a[m+'_deploy']), a[m] > cuts[m], m+' frozen threshold')
            p = a[m+'_period']
            assert np.isfinite(p).all() and (p > 0).all()
            same(cand[np.arange(len(ii)), peak], p, m+' winner')
            reported = [p]
            for j in range(2,6):
                q = a[m+'_p'+str(j)]
                exists = ~np.isnan(q)
                assert np.all(~exists | np.isfinite(reported[-1]))
                assert np.all(~exists | ((cand == q[:,None]).any(1) & np.isfinite(q) & (q > 0)))
                assert not (np.abs(q[:,None]/np.column_stack(reported)-1)<.02).any()
                reported.append(q)
        same(np.asarray(BRANCH)[a['v5_peak']], a['primary_origin'], 'v5 branch')
        same(a['v5_peak'][~use], a['v6_peak'][~use], 'unrouted branch')
        prob = a['reliability']
        assert np.isfinite(a['v6_raw']).all() and ((prob >= 0) & (prob <= 1)).all()
        assert np.isfinite(a['margin']).all() and np.all(a['margin'] >= -1e-12)
        np.testing.assert_allclose(np.interp(a['v6_raw'],*curve), prob, atol=1e-9, rtol=0)
        expected = np.full(len(ii), 'C')
        expected[prob >= .70] = 'B'
        expected[prob >= .95] = 'A'
        expected[a['v6'] <= cuts['v6']] = 'N'
        same(expected, a['grade'], 'grade')
        for field in val:
            val[field][ii] = a[field]
    hosts = {int(s):j for j,s in enumerate(index.sid)}
    used = set()
    count = np.bincount(index.host[routed], minlength=len(index.rows))
    for block in receipt['blocks']:
        h = [hosts[int(s)] for s in block['sids']]
        assert len(set(h)) == len(h) and used.isdisjoint(h)
        used.update(h)
        assert 4*index.ng[h].sum() == block['n'] and count[h].sum() == block['multi']
    assert len(used) == len(hosts) and routed.sum() == receipt['routed']
    print('Committed scores, candidate membership, frozen grades, coverage OK:', N, flush=True)
    return val


def native(index, val):
    receipt = load(E / 'native_check.json')
    path = E / 'native.parquet'
    assert receipt['rows'] == N and receipt['stars'] == len(index.rows)
    assert receipt['version'] == '1.1.0' and receipt['native_sha256'] == sha(path)
    hashes(R, receipt['input_sha256'], ['v06/protocol.json','v06/external/layout.csv',
        'v06/external/field/SB.json.gz','science/run_field.py','science/inject.py',
        'openorbit/run.py','mixed/mixed.joblib','v06/native6.py'])
    val['oo'] = np.empty(N, bool)
    val['oo_period'] = np.empty(N)
    failed = np.empty(N, bool)
    digest = np.empty(N, dtype='V32')
    truth = {key:np.empty((2,N//4)) for key in PARAMS}
    cols = ('region G g_bin pair kind positive noise cell p_bin m_bin m1_msun distance_pc q flux '
            'a0 snr n_obs visits scan_z median_sigma hash status reason error triage_pass first_pass '
            'rule_A oo oo_period').split() + PARAMS
    for ii, a in index.batches(path, cols):
        index.match_info(ii, a)
        h = index.host[ii]
        pos = index.pos[ii]
        same(a['kind'], pos, 'kind')
        same(a['g_bin'], index.g[h], 'G bin')
        same(a['cell'], index.cell[ii], 'cell')
        same(a['p_bin'], index.cell[ii]//5, 'P bin')
        same(a['m_bin'], index.cell[ii]%5, 'mass bin')
        for field in ('G','m1_msun','distance_pc'):
            same(a[field], index.phys[field][h], field)
        for k in PARAMS + ['q']:
            assert np.isnan(a[k][~pos]).all() and np.isfinite(a[k][pos]).all(), k
            if k in PARAMS:
                truth[k][index.emp[ii[pos]].astype(int), index.geom[ii[pos]]] = a[k][pos]
        for k, edges, key in [('P', P_EDGES, 'p_bin'), ('m2_mj', M_EDGES, 'm_bin')]:
            same(np.searchsorted(edges, a[k][pos], 'right')-1, a[key][pos], k+' domain')
        assert ((a['e'][pos] >= 0) & (a['e'][pos] < .9) & (np.abs(a['cos_i'][pos]) <= 1)).all()
        for k in ('phase','omega','node'):
            assert ((a[k][pos] >= 0) & (a[k][pos] < 2*np.pi)).all()
        assert (a['flux'] == 0).all() and (a['n_obs'] >= 30).all()
        assert (a['visits'] > 0).all() and np.isfinite(a['scan_z']).all()
        assert np.all((a['median_sigma'] > 0) & np.isfinite(a['median_sigma']))
        assert (a['a0'][~pos] == 0).all() and (a['a0'][pos] > 0).all()
        mass = a['m2_mj'][pos]*.00095459423
        total = mass+a['m1_msun'][pos]
        close(a['q'][pos], mass/a['m1_msun'][pos], 'mass ratio')
        alpha = mass/total*np.cbrt(total*(a['P'][pos]/365.25)**2)*index.phys['parallax_mas'][h[pos]]
        close(a['a0'][pos], alpha, 'dark photocentre')
        close(a['snr'], a['a0']/a['median_sigma'], 'S/N')
        val['oo'][ii] = oo = yes(a['oo'])
        val['oo_period'][ii] = a['oo_period']
        same(oo, a['reason'] == 'passed', 'OpenOrbit reason')
        for key in ('triage_pass','first_pass','rule_A'):
            assert yes(a[key])[oo].all(), key
        assert all(x is not None for x in a['error']) and all(a['status'])
        failed[ii] = bad = a['status'] == 'failed'
        same(bad, a['error'] != '', 'native failure')
        assert not oo[bad].any()
        assert np.all(np.isfinite(a['oo_period'][oo]) & (a['oo_period'][oo] > 0))
        assert all(isinstance(v,str) and len(v) == 64 for v in a['hash'])
        text = ''.join(a['hash'])
        packed = bytes.fromhex(text)
        assert packed.hex() == text
        digest[ii] = np.frombuffer(packed, dtype='V32')
    for k,v in truth.items():
        same(v[0], v[1], k+' across backgrounds')
        truth[k] = v[0].copy()
    # Identical periods under two backgrounds count as only one geometry.
    assert np.unique(np.rec.fromarrays([index.host[index.pos & ~index.emp],truth['P'],
                                        truth['e'],truth['m2_mj']])).size == N//4
    # A finite sign-resampling space can repeat the same empirical control
    # within one host. Verify all repeats explicitly and reject any others.
    order=np.argsort(digest)
    dup=np.flatnonzero(digest[order[1:]]==digest[order[:-1]])
    a,b=order[dup],order[dup+1]
    assert len(a)==4 and len(set(index.host[a]))==4
    for ix in [a,b]:
        assert not index.pos[ix].any() and index.emp[ix].all()
    same(index.host[a],index.host[b],'repeated control host')
    for field in ('oo','v5','v6','oo_period','v5_period','v6_period'):
        np.testing.assert_allclose(val[field][a],val[field][b],rtol=0,atol=0,equal_nan=True)
    print('Four repeated control draws, all within host. No repeated injections.',flush=True)
    del order
    close(val.pop('p_openorbit'), np.where(np.isfinite(val['oo_period']), val['oo_period'], np.nan),
          'OpenOrbit candidates')
    print('Native inputs, domains, paired geometry, hashes OK. Explicit failures:', int(failed.sum()), flush=True)
    return truth, digest, failed


def match(index, score, oo, scope):
    """Cut via control order statistics. Hash only rows involved in splitting a tie."""
    controls = scope & ~index.pos
    k = int((oo & controls).sum())
    negative = score[controls]
    if k == len(negative):
        return scope.copy(), dict(cut=-np.inf,n_neg_tied=0,n_neg_ties_kept=0,tie_hash='')
    # k+1-th largest control gives the strict threshold, including k=0.
    edge = len(negative)-1-k
    cut = np.partition(negative, edge)[edge]
    keep = scope & (score > cut)
    left = k - int((controls & keep).sum())
    boundary = scope & (score == cut)
    rule = dict(cut=float(cut), n_neg_tied=int((boundary & controls).sum()),
                n_neg_ties_kept=left, tie_hash='')
    if left:
        def digest(j):
            sid = index.sid[index.host[j]]
            tag = f'{sid}/{index.trial[j]}'.encode('ascii')
            return hashlib.blake2b(tag, digest_size=16, person=b'blind-eval-v1').hexdigest()
        for i in sorted(np.flatnonzero(boundary), key=digest):
            if controls[i] and left == 0:
                rule['tie_hash'] = digest(i)
                break
            keep[i] = True
            left -= int(controls[i])
        assert rule['tie_hash']
    assert int((controls & keep).sum()) == k
    return keep, rule


def decisions(index, val, truth, cuts):
    masks, rules, period_ok = {}, {}, {}
    all_rows = np.ones(N, bool)
    for m in METHODS:
        p = val[m+'_period']
        good = index.pos & np.isfinite(p) & (p > 0)
        err = np.full(N, np.inf)
        err[good] = np.abs(p[good]/truth['P'][index.geom[good]] - 1.)
        period_ok[m] = (err < .05, err < .01)
        if m == 'oo':
            matched = deploy = within = val['oo']
        else:
            deploy = val[m] > cuts[m]
            matched, rules['matched',m] = match(index, val[m], val['oo'], all_rows)
            within = np.zeros(N,bool)
            for name, mask in zip(NOISE, (~index.emp, index.emp)):
                take, rules['noise_'+name,m] = match(index, val[m], val['oo'], mask)
                within |= take
        for mode, take in [('matched',matched), ('deploy',deploy), ('within',within)]:
            col = mode+'_'+m
            masks[col] = take
            if mode != 'within':
                masks[col+'_correct'] = take & period_ok[m][0]
                masks[col+'_correct1'] = take & period_ok[m][1]
                print(col, 'FP TP P5 P1', int((take & ~index.pos).sum()), int((take & index.pos).sum()),
                      int(masks[col+'_correct'].sum()), int(masks[col+'_correct1'].sum()))
    fields = ['positive','pair','region','noise'] + list(masks)
    for ii, a in index.batches(OUT/'decisions.parquet', fields):
        index.match_info(ii, a)
        for col,v in masks.items():
            same(v[ii], yes(a[col]), col)
    print('Per-row flags OK:',len(masks),'x',N,flush=True)
    return masks, rules, period_ok


def groups(index, truth):
    """Generate one low-cardinality bin code at a time, including the paired e-bin."""
    g = index.g[index.host]
    c = index.cell
    yield ['all'], np.zeros(N, np.int8)
    yield ['noise_'+v for v in NOISE], index.emp.astype(np.int8)
    yield ['region_'+v for v in index.regions], index.region[index.host]
    yield ['g_bin_'+str(v) for v in range(4)], g
    yield ['p_bin_'+str(v) for v in range(5)], c//5
    yield ['m_bin_'+str(v) for v in range(5)], c%5
    e = np.searchsorted([.3,.6,.8],truth['e'],'right').astype(np.int8)
    yield ['e_bin_'+str(v) for v in range(4)], e[index.geom]
    pm = [f'{v//5}_{v%5}' for v in range(25)]
    yield ['pm_'+v for v in pm], c
    yield [f'gpm_{b}_{v}' for b in range(4) for v in pm], g*25+c


def summary(index, truth, masks, rules, ok):
    rows = table(OUT/'summary.csv')
    check = {(r['protocol'],r['method'],r['group']):r for r in rows}
    assert len(check) == len(rows), 'duplicate summary group'
    overlap = {}
    if (OUT/'overlap.csv').exists():
        cells = table(OUT/'overlap.csv')
        for r in cells:
            code = sum(int(r[m]) << j for j,m in enumerate(METHODS))
            overlap[r['protocol'],r['group'],r['metric'],code] = int(r['n'])
        assert len(overlap) == len(cells)
    verify_cells = bool(overlap)
    y = index.pos
    for labels, g in groups(index, truth):
        size = len(labels)
        def count(mask):
            return np.bincount(g[mask], minlength=size)
        counts = np.bincount(size*index.host+g, minlength=size*len(index.rows))
        hosts = (counts.reshape(-1,size) > 0).sum(0)
        npos, nneg = count(y), count(~y)
        for mode in ['deploy','matched','within']:
            if mode == 'within' and not labels[0].startswith('noise_'):
                continue
            for m in METHODS:
                take = masks[mode+'_'+m]
                p5, p1 = ok[m]
                stats = dict(hosts=hosts, n_neg=nneg, n_pos=npos, tp=count(take & y),
                             fp=count(take & ~y), correct=count(take & p5),
                             correct1=count(take & p1), unfiltered_match=count(p5))
                for j, name in enumerate(labels):
                    if npos[j]+nneg[j] == 0:
                        continue
                    key = (mode,m,name)
                    row = check.pop(key)
                    for field, array in stats.items():
                        assert int(row[field]) == array[j], (key, field, row[field], array[j])
                    a = {k:int(v[j]) for k,v in stats.items()}
                    fractions = dict(fpr=a['fp']/a['n_neg'], detection=a['tp']/a['n_pos'],
                                     recovery=a['correct']/a['n_pos'], recovery1=a['correct1']/a['n_pos'],
                                     purity_P=a['correct']/a['tp'] if a['tp'] else np.nan)
                    for field,value in fractions.items():
                        ref = float(row[field] or 'nan')
                        assert (np.isnan(ref) and np.isnan(value)) or abs(ref-value) <= 5e-15, (key,field)
                    rule = rules.get((name if mode=='within' else mode,m), {})
                    for field in ['cut','n_neg_tied','n_neg_ties_kept','tie_hash']:
                        saved = row[field]
                        if field not in rule or field == 'tie_hash':
                            assert saved == rule.get(field,''), (key,field)
                        else:
                            assert float(saved) == rule[field], (key,field)
            if verify_cells:
                for metric in ['fpr','detection','recovery','recovery1']:
                    code = np.zeros(N,np.uint8)
                    for bit,m in enumerate(METHODS):
                        mask = masks[mode+'_'+m]
                        if metric.startswith('recovery'):
                            mask = mask & ok[m][int(metric.endswith('1'))]
                        code |= mask.astype(np.uint8) << bit
                    valid = ~y if metric == 'fpr' else y
                    bins = 8*g[valid].astype(np.int32) + code[valid]
                    count_by_code = np.bincount(bins, minlength=8*size).reshape(size,8)
                    for j,name in enumerate(labels):
                        if npos[j]+nneg[j]:
                            for bits,num in enumerate(count_by_code[j]):
                                assert overlap.pop((mode,name,metric,bits)) == num, (mode,name,metric,bits)
    assert not check and not overlap
    print('All summary rows OK:', len(rows), 'Venn counts checked:', verify_cells, flush=True)


def observations(path):
    """Iterate over the top-level JSON dictionary without expanding the whole gzip."""
    import gzip
    reader = json.JSONDecoder()
    with gzip.open(path, mode='rt', encoding='utf-8') as f:
        text = ''
        start = 0
        def fill():
            nonlocal text, start
            chunk = f.read(1 << 20)
            assert chunk, 'Unexpected end of SB.json.gz'
            text = text[start:] + chunk
            start = 0
        def token():
            nonlocal start
            while True:
                if start >= len(text):
                    fill()
                if not text[start].isspace():
                    return text[start]
                start += 1
        def parse():
            nonlocal start
            token()
            while True:
                try:
                    value, start = reader.raw_decode(text, start)
                    return value
                except json.JSONDecodeError:
                    fill()
        assert token() == '{'
        start += 1
        while token() != '}':
            sid = parse()
            assert token() == ':'
            start += 1
            yield sid, parse()
            if token() == '}':
                break
            assert token() == ','
            start += 1
        assert not text[start+1:].strip() and not f.read().strip()


CHECK_FLAGS = ['triage_pass','first_pass','rule_A','oo']
CHECK_FLOATS = ['oo_period','sigma_period_days','eccentricity','a0_mas','a0_over_error',
                'parallax_over_error','reduced_chi2_orbit','scan_angle_delta_bic','n_clipped','gap','k']


def unwrapped(dr4, d, y):
    """Call the public routine with observables only, no archive adapter, labels or seeds."""
    ep, meta = d['epochs'], d['metadata']
    def value(key):
        return float(meta[key]) if meta.get(key) is not None else np.nan
    return dr4.fit_catalog_solution(
        ep['t_ast_yr'], ep['psi'], ep['plx_factor'], y.copy(), ep['ast_err'],
        value('phot_g_mean_mag'), value('bp_rp'), value('tentative_parallax_bias'),
        source_id=int(meta['source_id']), transit_id=ep['transit_id'],
        ipd_frac_multi_peak=value('ipd_frac_multi_peak'), run_jackknife=False)


def compare_fit(fit, saved, label):
    for field in ('status','error'):
        assert str(fit.get(field) or '') == saved[field], (label,field)
    for field in CHECK_FLAGS:
        source = 'in_catalog' if field == 'oo' else field
        assert int(fit.get(source) or 0) == int(saved[field]), (label,field)
    for field in CHECK_FLOATS:
        key = 'period_days' if field == 'oo_period' else field
        x = fit.get(key)
        np.testing.assert_allclose(np.nan if x is None else float(x), saved[field],
                                   rtol=1e-8, atol=1e-9, equal_nan=True, err_msg=f'{label} {field}')


def replay(index, truth, digests, failed, regenerate, sample, seed):
    """Replay at most one host at once. Sample uniformly over canonical integer keys."""
    sys.path.insert(0, str(R/'science'))
    from inject import make
    pick = np.zeros(N, bool)
    choose = np.random.default_rng(seed).choice(N, size=sample, replace=False)
    pick[choose] = True
    if regenerate:
        pick |= failed
    # Retain scalar diagnostics only for fits to be replayed, never the AL series.
    selected = np.flatnonzero(pick)
    if len(selected):
        import gaiamock
        import gaiamock.dr4 as dr4
        assert gaiamock.__version__ == '1.1.0'
        cols = ['status','error'] + CHECK_FLAGS + CHECK_FLOATS
        # Projected columns keep memory bounded even with --sample 2000000.
        fits = {k:np.empty(len(selected), object if k in ('status','error') else
                           np.int8 if k in CHECK_FLAGS else np.float64) for k in cols}
        for ii,a in index.batches(E/'native.parquet', cols):
            wanted_now = pick[ii]
            if not wanted_now.any():
                continue
            offsets = np.searchsorted(selected, ii[wanted_now])
            for k in cols:
                fits[k][offsets] = a[k][wanted_now]
    needed = np.ones(N,bool) if regenerate else pick
    wanted = {str(index.sid[h]):h for h in np.unique(index.host[needed])}
    done, checked = 0, 0
    for sid,d in observations(E/'field/SB.json.gz'):
        if sid not in wanted:
            continue
        h = wanted.pop(sid)
        assert int(d['metadata']['source_id']) == int(sid)
        row = index.rows[h]
        close(float(d['metadata']['phot_g_mean_mag']), float(row['G']), 'host G')
        y,meta = make(row,d)
        start,end = map(int, index.start[h:h+2])
        at = np.flatnonzero(needed[start:end])
        good = at[index.pos[start+at]]
        for k in PARAMS:
            close(meta[k][good], truth[k][index.geom[start+good]], k)
        for j in at:
            i = start + int(j)
            packed = np.ascontiguousarray(y[j], dtype='<f8').tobytes()
            assert hashlib.sha256(packed).digest() == digests[i].tobytes(), ('AL',sid,j)
            done += 1
            if pick[i]:
                result = unwrapped(dr4, d, y[j])
                slot = np.searchsorted(selected,i)
                assert selected[slot] == i
                compare_fit(result, {k:v[slot] for k,v in fits.items()}, (sid,int(j)))
                checked += 1
    assert not wanted and done == int(needed.sum()) and checked == len(selected)
    print('AL hashes regenerated:', done, 'direct OpenOrbit replays:',checked,
          'random sample:',sample,'seed:',seed,'failed rows included:',int((failed & pick).sum()), flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Assertions must be enabled. Run Python without -O.')
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--regenerate',action='store_true',help='regenerate all AL vectors and retry all numerical failures')
    ap.add_argument('--sample',type=int,default=0,help='directly replay N random native fits, without replacement')
    ap.add_argument('--seed',type=int,default=281231,help='random audit seed')
    ap.add_argument('--sky-only',action='store_true',help='inspect only field allocations and old host exclusions')
    opt = ap.parse_args()
    if opt.seed < 0 or not 0 <= opt.sample <= N or (opt.sky_only and (opt.regenerate or opt.sample)):
        ap.error('invalid seed, sample size or sky-only combination')
    if opt.sky_only:
        layout()
        return
    receipt = load(D/'committed.json')
    index = Index(layout())
    cuts, curve = calibration(index)
    val = predictions(index, receipt, cuts, curve)
    truth,digests,failed = native(index,val)
    masks,rules,ok = decisions(index,val,truth,cuts)
    summary(index,truth,masks,rules,ok)
    del masks,rules,ok,val
    gc.collect()
    if opt.regenerate or opt.sample:
        replay(index,truth,digests,failed,opt.regenerate,opt.sample,opt.seed)
    if sys.platform.startswith('linux'):
        import resource
        print('Peak RSS (MiB):', round(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1024,1))
    print('All requested checks passed')


if __name__ == '__main__':
    main()
