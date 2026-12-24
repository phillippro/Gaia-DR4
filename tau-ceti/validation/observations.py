"""Visit-level comparisons, held-out groups and bright-star transfer tests."""
import numpy as np
import pandas as pd
from data import Epochs, FLAGS, PERIODS, TAU, SEC, YEAR, orbit, solve
from recovery import Search, SEED

# Exploratory check from the first inverse-variance scan. Never an independent test.
FOLLOWUP = 128.
BOOT = 10000


def save(out, name, rows):
    pd.DataFrame(rows).to_csv(out/f'{name}.tsv', sep='\t', index=False, float_format='%.10g')


def fields(s):
    return dict(transit_id=s.ids, group=s.groups, gaia_yr=s.gaia, bary_yr=s.time,
                fov=s.fov, row=s.row, angle_rad=s.angle, pf=s.p)


def read_refs(folder):
    # Literal plane selection reproduces the original pilot. Also retain cos(dec)
    # ranking and a wider cone as sensitivities, reusing overlapping stars once.
    d = pd.read_csv(folder/'neighbors.csv', dtype={'source_id':str})
    def near(scale):
        return set(d.source_id[np.hypot((d.ra-26.008309)*scale, d.dec+15.933324).nsmallest(6).index])
    narrow = near(1.)
    metric = near(np.cos(np.deg2rad(-15.933324)))
    wide = narrow | set(pd.read_csv(folder/'wide.csv', dtype={'source_id':str}).source_id)
    refs = {}
    for sid in sorted(wide | metric):
        path = folder/'refs'/f'{sid}.csv'
        refs[sid] = Epochs(path if path.exists() else folder/'outer'/path.name, sid)
    return refs, dict(pilot=narrow, tangent=metric, expanded=wide)


class Templates:
    def __init__(self, s, folder, out):
        self.s = s
        self.refs, pools = read_refs(folder)
        dt, row = [], []
        for r in self.refs.values():
            delta = np.abs(s.gaia[:, None]-r.gaia)*SEC
            dt.append(np.where(s.fov[:, None] == r.fov, delta, np.inf))
            row.append(s.row[:, None] == r.row)
        dt, row = np.hstack(dt), np.hstack(row)
        self.matches = {}
        coverage = []
        for pool, ids in pools.items():
            member = np.concatenate([np.repeat(k in ids, len(r.ids)) for k, r in self.refs.items()])
            for seconds in (5, 10, 20):
                m = (dt < seconds) & member
                same = m & row
                count = m.sum(1)
                name = f'{pool}_{seconds}s'
                self.matches[name] = m
                if pool == 'expanded':
                    self.matches[name+'_row'] = same
                coverage.append(dict(pool=pool, seconds=seconds, stars=len(ids), pairs=int(m.sum()),
                                     matched=int(sum(count>0)), ge3=int(sum(count>=3)),
                                     same_row=int(sum(same.any(1))), same_row_pairs=int(same.sum())))
        save(out, 'coverage', coverage)
        save(out, 'references', [dict(source_id=k, visits=len(r.ids),
                                      **{key:k in ids for key, ids in pools.items()})
                                 for k, r in self.refs.items()])

    def fold(self, train):
        residuals = []
        for r in self.refs.values():
            keep = (np.abs(r.gaia[:, None]-self.s.gaia[~train])*YEAR > 7).all(1)
            _, _, _, y = r.reduce(keep)
            # Only contemporaneous reference observations are available at test time.
            residuals.extend(y['median'])
        result = {}
        for key, m in self.matches.items():
            available = m.any(1)
            values = np.full(len(train), np.nan)
            values[available] = np.nanmedian(np.where(m[available], residuals, np.nan), axis=1)
            result[key] = values
        return result


def centered(values, train):
    """Mean-impute unavailable reference matches from this fold only."""
    x = values - np.nanmean(values[train])
    return np.where(np.isfinite(x), x, 0.)


def fits(s, train, covariates):
    h = s.h
    designs = dict(base=h, offset=np.c_[h, np.ones(len(h))])
    for name, v in covariates.items():
        z = centered(v, train)
        designs[name] = np.c_[h, z]
    for key in ['base', 'offset']:
        for p in PERIODS + (FOLLOWUP,):
            designs[f'{key}_{p:.2f}d'] = np.c_[designs[key], orbit(s.time, h, p)]
    _, _, _, ys = s.reduce(train)
    for method, y in ys.items():
        for name, x in designs.items():
            yield method, name, y[~train]-x[~train] @ solve(x[train], y[train])
        for name in ('pilot_20s', 'expanded_20s'):
            if name in covariates:
                z = y-np.nan_to_num(covariates[name])
                yield method, 'subtract_'+name, z[~train]-h[~train] @ solve(h[train], z[train])


def rms(y):
    return np.sqrt(np.mean(y**2))


def nested(s, train):
    """Repeat period selection using training groups only, then predict withheld AL."""
    from types import SimpleNamespace
    sub = SimpleNamespace(h=s.h[train], time=s.time[train], ids=s.ids[train])
    ys = s.reduce(train)[-1]
    for offset in (False, True):
        scan = Search(sub, offset)
        base = np.c_[s.h, np.ones(len(train))] if offset else s.h
        for method, y in ys.items():
            power, p = scan.peak(y[train][None])
            x = np.c_[base, orbit(s.time, s.h, p[0])]
            yield method, offset, p[0], power[0], y[~train]-x[~train] @ solve(x[train], y[train])


def cv(s, covariates, templates, out):
    errors, selection = {}, []
    for g in np.unique(s.groups):
        train = s.groups != g
        cov = {**covariates, **templates.fold(train)}
        for method, name, error in fits(s, train, cov):
            errors.setdefault((method, name), np.full(len(train), np.nan))[~train] = 1000*error
        for method, offset, period, power, error in nested(s, train):
            name = 'offset_search' if offset else 'base_search'
            errors.setdefault((method, name), np.full(len(train), np.nan))[~train] = 1000*error
            selection.append(dict(omit_group=g, method=method, offset=offset, peak_d=period, power=power))
    save(out, 'nested', selection)
    ng = s.groups.max()
    boot = np.random.default_rng(SEED).integers(ng, size=(BOOT, ng))
    counts = np.bincount(s.groups)[1:]
    def bootstrap(e):
        sums = np.bincount(s.groups, weights=e**2)[1:]
        return np.sqrt(sums[boot].sum(1)/counts[boot].sum(1))
    rows = []
    for (method, key), e in errors.items():
        if not np.isfinite(e).all():
            raise ValueError("Incomplete CV predictions")
        parent = 'offset' if key.startswith('offset_') else 'base'
        ref = errors[method, parent]
        diff = bootstrap(e)-bootstrap(ref)
        lo, hi = np.quantile(diff, [.025,.975])
        rows.append(dict(method=method, model=key, against=parent, rms_uas=rms(e),
                         delta_uas=rms(e)-rms(ref), low=lo, high=hi,
                         groups_improved=int(sum(np.bincount(s.groups, weights=e**2-ref**2)[1:]<0))))
    save(out, 'cv', rows)
    save(out, 'errors', {**fields(s), **{'_'.join(k):v for k,v in errors.items()}})


def fixed(s, b, y, period, offset=False, train=None):
    h = s.h if not offset else np.c_[s.h, np.ones(len(y))]
    if train is None:
        train = np.ones(len(y), bool)
    h, y = h[train], y[train]
    v = orbit(s.time, s.h, period)[train]
    x = np.c_[h, v]
    beta = solve(x, y)
    power = 1 - np.sum((y-x @ beta)**2)/np.sum((y-h @ solve(h, y))**2)
    # R for the parallax column vs orbit after residualizing all other nuisance terms.
    a = np.delete(h, 4, axis=1)
    z = np.c_[a, v]
    p = h[:, 4]
    corr = np.sqrt(max(0., 1-np.sum((p-z @ solve(z,p))**2)/np.sum((p-a @ solve(a,p))**2)))
    return dict(amp_uas=1000*np.linalg.norm(beta[-4:].reshape(2,2), 2), plx=b[4]+beta[4],
                power=power, plx_corr=corr)


def sensitivities(s, folder, out):
    rows, deletions, comparison = [], [], []
    original = Epochs(folder/'astro.csv', pilot=True)
    # check.py uses pack()'s perspective correction in the median branch,
    # but computes the weighted residuals from w-X@b on the original coordinates.
    pilot_y = original.reduce()[-1]
    shift = .5*original.t**2 * (original.x[..., :2] @ [-.01687, .00837])
    pilot_y['weighted'] += (shift*original.reduce()[2]).sum(1)
    for model, star in [('as_published', original), ('consistent_pilot', original),
                        ('barycentric', s)]:
        b, _, _, ys = star.reduce()
        if model == "as_published":
            ys = pilot_y
        for method, y in ys.items():
            for offset in (False, True):
                for p in PERIODS + (FOLLOWUP,):
                    rows.append(dict(timing=model, method=method, offset=offset, period_d=p,
                                     **fixed(star,b,y,p,offset)))
    for g in np.unique(s.groups):
        train = s.groups != g
        b, _, _, ys = s.reduce(train)
        for method, y in ys.items():
            for p in (385.2, FOLLOWUP):
                deletions.append(dict(method=method, period_d=p, omit_group=g,
                                      **fixed(s,b,y,p,train=train)))
        # Reproduce the original guide's deletion of already-collapsed transits.
        b = original.reduce()[0]
        for method, y in pilot_y.items():
            comparison.append(dict(method=method, omit_group=g,
                                   **fixed(original,b,y,385.2,train=train)))
    save(out, 'fixed', rows)
    save(out, 'omit_group', deletions)
    save(out, 'pilot_group', comparison)
    sensitivity = []
    scan = Search(s, False)
    for omit in range(10):
        b, _, _, ys = s.reduce(omit=omit or None)
        for method, y in ys.items():
            peak, days = scan.peak(y[None])
            for p in (385.2, FOLLOWUP):
                sensitivity.append(dict(method=method, omit_af=omit, period_d=p, peak_d=days[0],
                                        peak_power=peak[0], **fixed(s,b,y,p)))
    save(out, 'omit_af', sensitivity)


def record(s, cov, im, out):
    b, r, w, ys = s.reduce()
    save(out, 'visits', {**fields(s), **cov, **{k+'_mas':v for k,v in ys.items()}})
    i, j = np.where(s.mask)
    save(out, 'ccd', {**{k:v[i] for k,v in fields(s).items()}, 'af':j+1,
                      'gate':s.gate[i,j], 'weight':w[i,j], 'resid_mas':r[i,j],
                      'err_mas':s.err[i,j], **{k:v[i,j] for k,v in im.items()}})
    return dict(raw=s.raw, retained=len(s.ids), groups=int(s.groups.max()), ccd=len(i),
                paired=int(np.isfinite(im['mag'][i,j]).sum()), gate4=int(sum(s.gate[i,j]==4)),
                sat_ge7=int(sum(im['sat_code'][i,j]==7)), ccd_fit=b.tolist())


def controls(folder, s, out):
    cats = pd.concat([pd.read_csv(folder/f, dtype={'source_id':str}) for f in
                      ['bright.csv','matched.csv']]).set_index('source_id')
    stars = {TAU:s}
    for sid, c in cats.iterrows():
        if sid != TAU:
            stars[sid] = Epochs(folder/(sid+'.csv'), sid, plx=c.parallax, rv=0.)
    # Hold each star out of a simple calibration: average other stars' AL constants.
    offsets = {}
    for sid, z in stars.items():
        h = np.c_[z.h, np.ones(len(z.ids))]
        offsets[sid] = solve(h, z.reduce()[-1]['median'])[-1]
    rows = []
    for sid, z in stars.items():
        c = cats.loc[sid]
        other = np.mean([v for k,v in offsets.items() if k != sid])
        matched = np.mean([v for k,v in offsets.items() if k != sid and k not in FLAGS])
        b, _, _, ys = z.reduce()
        name, p = FLAGS.get(sid, ('comparison',385.2))
        e = {k:[] for k in ['base','transfer','matched','offset','orbit']}
        for g in np.unique(z.groups):
            m = z.groups != g
            y = z.reduce(m)[-1]['median']
            for k in e:
                x, v = z.h, y
                if k == 'transfer':
                    v = y - other
                elif k == 'matched':
                    v = y - matched
                elif k == 'offset':
                    x = np.c_[x, np.ones(len(x))]
                elif k == 'orbit':
                    x = np.c_[x, orbit(z.time,x,p)]
                e[k].extend(v[~m]-x[~m] @ solve(x[m],v[m]))
        # Paired group resampling of the held-out predictions, conditional on
        # the other stars and on the fitted folds (no training-set resampling).
        draws = np.random.default_rng(SEED).integers(z.groups.max(), size=(BOOT,z.groups.max()))
        sizes = np.bincount(z.groups)[1:][draws].sum(1)
        def resample(key):
            ss = np.bincount(z.groups, weights=np.square(e[key]))[1:]
            return 1000*np.sqrt(ss[draws].sum(1)/sizes)
        lo, hi = np.quantile(resample('matched')-resample('base'), [.025,.975])
        gates, counts = np.unique(z.gate[z.mask],return_counts=True)
        y = ys['median']
        rows.append(dict(source_id=sid, label=name, G=c.phot_g_mean_mag, bp_rp=c.bp_rp, ruwe=c.ruwe,
                         visits=len(z.ids), groups=int(z.groups.max()),
                         gate_counts=','.join(f'{int(k)}={n}' for k,n in zip(gates,counts)),
                         sat_fraction=z.sat[z.mask].mean(), offset_uas=1000*offsets[sid],
                         transferred_uas=1000*other, matched_uas=1000*matched,
                         matched_lo=lo, matched_hi=hi, period_d=p, **fixed(z,b,y,p),
                         **{'cv_'+k:1000*rms(np.array(v)) for k,v in e.items()}))
    save(out, 'controls', rows)


def transfer(s, out):
    """Test the AL zero point learned without using any Tau Ceti data."""
    d = pd.read_csv(out/'controls.tsv', sep='\t', dtype={'source_id':str})
    other = d[d.source_id != TAU]
    mean_offset = other.offset_uas.mean()/1000
    matched = other.loc[other.label=='comparison', 'offset_uas'].mean()/1000
    b, _, _, ys = s.reduce()
    h, y = s.h, ys['median']
    rows = []
    for label, off in [('none', 0.), ('all_others', mean_offset), ('comparison_only', matched)]:
        for p in (385.2, FOLLOWUP):
            v = orbit(s.time, h, p)
            x = np.c_[h, v]
            baseline, test = np.zeros(len(y)), np.zeros(len(y))
            for g in np.unique(s.groups):
                m = s.groups != g
                z = s.reduce(m)[-1]['median'] - off
                baseline[~m] = z[~m] - h[~m] @ solve(h[m], z[m])
                test[~m] = z[~m] - x[~m] @ solve(x[m], z[m])
            # Same geometry, only a constant bias in AL. This is a projection,
            # not a simulation of image formation or a correction to the amplitude.
            bias = solve(x, np.full(len(y), off))
            rows.append(dict(calibration=label, offset_uas=1000*off, period_d=p,
                             offset_only_uas=1000*np.linalg.norm(bias[-4:].reshape(2, 2), 2),
                             baseline_cv=1000*rms(baseline), orbit_cv=1000*rms(test),
                             **fixed(s,b,y-off,p)))
    save(out, 'transfer', rows)
