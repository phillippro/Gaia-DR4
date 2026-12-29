"""Cross-check the principal numerical results using only the Python standard library.

Run on the distributed tables or after reproduce.py. This check starts from
per-transit line fits and the NEOWISE scan weights. It uses the saved components
and recomputes their residuals. It does not repeat the linear programs.
"""
import csv
from math import log, sqrt
from pathlib import Path
from statistics import mean, median

ROOT = Path(__file__).resolve().parent
DA = 'SN2015da'


def rows(name, folder='results'):
    with (ROOT / folder / (name + '.csv')).open(encoding='utf-8') as fp:
        return list(csv.DictReader(fp))


def check_value(x, y, tol=1e-7):
    assert abs(x - y) < tol, (x, y, tol)


def line_tests():
    transits = [r for r in rows('rp_spectra', 'data') if r['model'] == 'reference']
    assert len(transits) == 112
    windows = rows('window_fluxes')
    shares = rows('G_share')
    assert len(shares) == len(windows) == 6
    conversion = set()
    for record in shares:
        start = int(record['start'])
        end = {420: 480, 550: 630, 740: 800}[start]
        group = [x for x in transits if x['name'] == record['name'] and start <= float(x['t']) <= end]
        rate = float(record['G_rate'])
        measured = median(float(x['line']) / (1000 * float(x['g'])) for x in group)
        check_value(rate * measured, float(record['share']))
        expected, = [w for w in windows if w['start'] == record['start'] and w['name'] == record['name']]
        check_value(median(float(x['line']) for x in group), float(expected['F14']))
        if record['name'] == DA:
            conversion.add(rate)
    rate, = conversion
    groups = []
    for obs in sorted((x for x in transits if x['name'] == DA), key=lambda r: float(r['t'])):
        if not groups or float(obs['t']) - float(groups[-1][-1]['t']) > 1:
            groups.append([])
        groups[-1].append(obs)
    visits = [(mean(float(x['t']) for x in g),
               mean(float(x['g']) for x in g) * 1000,
               mean(float(x['line']) for x in g) * rate) for g in groups]

    def at(t):
        lo = max(v for v in visits if v[0] <= t)
        hi = min(v for v in visits if v[0] > t)
        return [(a * (hi[0] - t) + b * (t - lo[0])) / (hi[0] - lo[0]) for a, b in zip(lo[1:], hi[1:])]

    ga, la = at(245)
    gb, lb = at(610)
    fraction = (la - lb) / (ga - gb)
    remainder = (gb - lb) / (ga - la)
    check_value(fraction, .117, .0005)
    check_value(remainder, .140, .0005)
    assert len(rows('ground_pairs')) == 29 and len(rows('ground_epoch_check')) == 12
    print(f'Recovered all six RP windows. Line share of the decline {fraction:.4%}, '
          f'remaining fraction after subtraction {remainder:.4f}.')


def observed(band):
    """Restore calibrated fluxes, template correlations and the 0.05 mag visit term."""
    visits = sorted((x for x in rows('forced_visits', 'data') if x['name'] == DA and x['band'] == band),
                    key=lambda x: float(x['phase']))
    scale = median(float(r['ratio']) for r in rows('ir_dates', 'data')
                   if r['name'] == DA and r['band'] == band and r['matched'].lower() == 'true')
    columns = [c for c in visits[0] if c.startswith('err_')]

    def cross(i, j):
        v = sum(float(visits[i][c] or 0.) * float(visits[j][c] or 0.) for c in columns)
        if i == j:
            v = max(v, float(visits[i]['ctrlMAD']) ** 2) + (.02 * log(10) * float(visits[i]['f'])) ** 2
        return v * scale ** 2

    n = len(visits)
    return [scale * float(x['f']) for x in visits], [[cross(i, j) for j in range(n)] for i in range(n)]


def whiten(cov, residual):
    """Cholesky factorization and forward substitution for a small dense matrix."""
    lower = [[0.] * len(residual) for _ in residual]
    z = []
    for i, r in enumerate(residual):
        for j in range(i + 1):
            v = cov[i][j] - sum(lower[i][k] * lower[j][k] for k in range(j))
            lower[i][j] = sqrt(v) if i == j else v / lower[j][j]
        z.append((r - sum(x * y for x, y in zip(lower[i], z))) / lower[i][i])
    return z


def echo_tests():
    curves = rows('example_curves')
    for run in ('36', '40'):
        residuals, z = [], []
        for band in ('W1', 'W2'):
            values, cov = observed(band)
            selected = [r for r in curves if r['run'] == run and r['band'] == band]
            assert len(selected) == len(values) == 19
            differences = []
            for i, obs in enumerate(selected):
                check_value(values[i], float(obs['flux']))
                check_value(sqrt(cov[i][i]), float(obs['sigma']))
                model = float(obs['echo']) + float(obs['compact'])
                check_value(model, float(obs['model']))
                delta = model - values[i]
                differences.append(delta)
                residuals.append(delta / sqrt(cov[i][i]))
            z.extend(whiten(cov, differences))
        assert max(map(abs, residuals)) < .98001
        print(f'Run {run}, 38 fluxes. Squared residual norm with correlations {sum(x*x for x in z):.2f}, '
              f'diagonal only {sum(x*x for x in residuals):.2f}.')
    checks = rows('example_reintegration')
    assert len(checks) == 36
    err = max(float(r['max_nsigma_change']) for r in checks)
    assert err < .015
    print(f'Largest independent integration change {err:.6f} marginal errors.')
    models = rows('example_models')
    assert len(models) == 60
    for test in models:
        series = [r for r in curves if r['run'] == test['run']]
        epoch = [r for r in series if r['band'] == 'W1'][2]
        check_value(float(test['W1_target']), float(epoch['compact']) / float(epoch['flux']))
        check_value(max(abs(float(r['resid'])) for r in series), float(test['maxdev']))
        assert float(test['maxdev']) + 1.e-6 >= float(test['minimax'])
        assert float(test['compact_energy']) + float(test['echo_energy']) < 1.
    print('Verified the prescribed targets, worst residuals and intercepted energy of all 60 models.')


def mass_tests():
    table = rows('echo_mass_grid')
    cells = rows('echo_mass_components')
    assert len(table) == 14
    for summary in table:
        selected = [r for r in cells if r['case'] == summary['case']]
        assert len(selected) == int(summary['cells'])
        assert all(r['material'] == 'Gra' for r in selected)
        check_value(sum(float(r['mass_Msun']) for r in selected), float(summary['mass_Msun']))
        check_value(sum(float(r['fraction']) for r in selected), float(summary['echo_interception']))
        assert float(summary['max_residual']) <= float(summary['tolerance']) + 1.e-5
        assert float(summary['check_change']) < .015
    for i, m in enumerate((1.1054, 1.1039, .0133, .0120, .0490, .0475, .0733, .0718, .0556, .0543)):
        check_value(float(table[i]['mass_Msun']), m, .000051)
    print('Verified all 14 graphite mass summaries against the contributing cells.')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O to enable validation.')
    line_tests()
    echo_tests()
    mass_tests()
