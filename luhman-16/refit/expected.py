"""Invert the complete curves for held-out nulls and independent injections."""
import argparse
import json
from pathlib import Path
import numpy as np

from campaign import CHUNK, DIR, TARGET, summarise
from confirm import CHECKS, STAGE, read_rows
from reduce import (MIN_POWER, as_columns, get_null, load_record, tsv, wilson,
                    crossing)

BENCH = .179275
PERCENTILES = ('025', '16', '50', '84', '975')


def invert(mass, sorted_peaks, observed, floor):
    """Apply the original strict exceedance and last-crossing rule to many maxima."""
    cut = np.maximum(floor, np.atleast_1d(observed))
    n = sorted_peaks.shape[1]
    over = np.column_stack([n-np.searchsorted(row, cut, side='right') for row in sorted_peaks])
    return crossing(mass, over/n, .95)


def distribution(values):
    q = np.quantile(values, [.025, .16, .50, .84, .975], method='nearest')
    info = {f'pc95_{key}': x if np.isfinite(x) else None for key, x in zip(PERCENTILES, q)}
    return dict(below_grid=int(np.isneginf(values).sum()),
                above_grid=int(np.isposinf(values).sum()), **info)


def count_below(values, mass):
    # Strict comparison. Respect a mass exactly on a tabulated crossing.
    return int((values < mass-1e-12).sum())


def validation_peaks(folder, cfg, law, host):
    parts = []
    n = cfg['trials']
    if n % (2*CHUNK):
        raise ValueError('Confirmation size')
    for start in range(0, n//CHUNK, 2):
        with np.load(folder/f'{law}_{host}_{start:04d}.npz') as pack:
            record = summarise(dict(pack), cfg['config']['keep'])
        scores = as_columns(record)['peak'].reshape(2, len(CHECKS), CHUNK)
        parts.append(scores.transpose(1,0,2).reshape(len(CHECKS), -1))
    return np.concatenate(parts, axis=1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--records', type=Path, default=DIR/'work'/'primary'/'records')
    parser.add_argument('--confirm', type=Path, default=DIR/'work'/'confirm')
    parser.add_argument('--results', type=Path, default=DIR/'results')
    args = parser.parse_args()
    doc = json.loads((args.results/'summary.json').read_text())
    manifest = json.loads((args.records/'manifest.json').read_text())
    cfg = json.loads((args.confirm/'input.json').read_text())
    if (cfg['stage']!=STAGE or cfg['seed']!=manifest['seed'] or
            cfg['source']!=doc['code_sha256'] or cfg['config']!=manifest['config'] or
            manifest['input_sha256']!=doc['setup']['primary']['input_sha256'] or
            any(cfg['source'][k]!=v for k,v in manifest['sha256'].items())):
        raise ValueError('Incompatible data, seeds or fitting manifests')
    limits = {(r['law'],r['host'],float(r['period_d'])): r
              for r in read_rows(args.results/'limits.tsv')}
    confirmations = {(r['law'],r['host'],r['check']): r
                     for r in read_rows(args.results/'confirmation.tsv')}
    expected, coverage = [], []
    measured = doc['observed']['primary']['peak_score']
    for law in manifest['config']['laws']:
        calib = get_null(args.records, law)['peak']
        floor = np.quantile(calib, MIN_POWER, method='higher')
        test = get_null(args.records, law, True)['peak']
        for spec in manifest['specs']:
            if spec['law']!=law or spec['stage']!=1:
                continue
            h, p = 'AB'[spec['host']], spec['period']
            key = dict(law=law, host=h, period_d=p)
            mass = np.array(spec['masses'])
            sample = np.sort(as_columns(load_record(args.records, spec))['peak'], axis=1)
            ref = limits[law,h,p]
            actual, = invert(mass, sample, measured, floor)
            np.testing.assert_allclose(actual, float(ref['pc95']), atol=1e-9, rtol=1e-9)
            values = invert(mass, sample, test, floor)
            count = count_below(values, BENCH)
            expected.append(dict(key, null_trials=len(test), measured_pc95=actual,
                                 **distribution(values), below_benchmark=count,
                                 fraction_below_benchmark=count/len(test)))
            if p!=TARGET:
                continue
            peaks = validation_peaks(args.confirm, cfg, law, h)
            for scores, name in zip(peaks, CHECKS):
                c = confirmations[law,h,name]
                m = float(c['mass_mj'])
                if not mass[0]<m<mass[-1] or len(scores)!=int(c['trials']):
                    raise ValueError('Injection outside the grid or missing scores')
                if np.sum(scores>max(floor,measured))!=int(c['above_constrained']):
                    raise ValueError('Confirmation order')
                values = invert(mass, sample, scores, floor)
                n = len(values)
                misses = count_below(values, m)
                lo, hi = wilson(n-misses, n)
                coverage.append(dict(key, check=name, true_mass_mj=m, trials=n,
                                     excluded=misses, coverage=1-misses/n,
                                     low95=lo, high95=hi, **distribution(values)))
    if len(expected)!=len(limits) or len(coverage)!=len(confirmations):
        raise ValueError('Missing cells')
    tsv(args.results/'expected_limits.tsv', expected)
    tsv(args.results/'coverage.tsv', coverage)
    print('Inverted all', len(expected), 'primary curves on the held-out nulls')
    print('Reconstructed upper limits on', sum(r['trials'] for r in coverage), 'confirmations')


if __name__=='__main__':
    main()
