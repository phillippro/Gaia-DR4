"""Stress-test the 2027 clock by leaving out entire past periastron passages.

Integrate every RV zero point independently with the same flat prior before
and after deletion. Verify log ratios against the complete joint likelihood.
These diagnostics are deliberately kept separate from any new observations.
"""
import json
import numpy as np
from scipy.stats import spearmanr
from scipy.special import logsumexp
from dataset import PASSAGES, RV_KEYS, OUTPUT, velocity_groups, assemble, records, orbit, read, Time
from predictions import q, take, table, FITS
from stress import describe, show


def score(d, y, key):
    t = y[:, 0]
    rv = orbit(d, 'b', t)[1] + orbit(d, 'C', t)[1]
    residual = y[:, 1] - rv
    variance = y[:, 2]**2 + d['J_' + RV_KEYS[key]][:, None]**2
    def integrated(keep):
        noise = variance[:, keep]
        w = 1. / noise
        weight = w.sum(1)
        r = residual[:, keep]
        centered = r - ((w * r).sum(1) / weight)[:, None]
        return -.5 * ((centered**2 * w + np.log(noise)).sum(1) + np.log(weight))
    return integrated, residual - d['offset_' + key][:, None]


def ccf_checks(key, t, res):
    # Nightly medians. Describe the data, without using i.i.d. p-values.
    entries = sorted((a for a in records() if a['ok'] and a['era'] == key),
                     key=lambda a: a['values'][0])
    np.testing.assert_array_equal(t, [a['values'][0] for a in entries])
    nights = t.astype(int)
    def nightly(v):
        return np.array([np.median(v[nights == u]) for u in np.unique(nights)])
    rv = nightly(res)
    output = []
    for k in ['bis_kms', 'contrast', 'fwhm_kms', 'berv_kms']:
        v = np.array([float(a[k]) for a in entries])
        assert np.isfinite(v).all() and (abs(v) < 150.).all()
        x = nightly(v)
        rho = float(spearmanr(rv, x)[0])
        output.append(dict(era=key, field=k, n_nights=len(rv), rho=rho))
    return output


def run():
    d = read('extended')
    groups = velocity_groups('extended')[0]
    tp = d['Tp_b'] + 20*d['P_b']
    n = len(tp)
    ratios = {k: np.zeros(n) for k in PASSAGES}
    indicators = []
    counts = {k: {} for k in PASSAGES}
    nights = {k: set() for k in PASSAGES}
    for key, data in groups.items():
        t = data[:, 0]
        masks = {k: abs(t-v) >= 12. for k,v in PASSAGES.items()}
        for k,mask in masks.items():
            if (~mask).any():
                counts[k][key] = int((~mask).sum())
                nights[k].update(t[~mask].astype(int))
        residuals = []
        for start in range(0, n, 256):
            s = slice(start, start+256)
            evaluate, res = score(take(d,s), data, key)
            residuals.append(res)
            full = evaluate(slice(None))
            for k,mask in masks.items():
                if (~mask).any():
                    ratios[k][s] += evaluate(mask) - full
        if key.startswith('CORALIE'):
            indicators.extend(ccf_checks(key, t, np.median(np.vstack(residuals), axis=0)))
    table(OUTPUT/'extended_ccf.csv',indicators)
    print('CCF',[(r['era'],r['field'],round(r['rho'],3)) for r in indicators],flush=True)
    results = dict(center_bjd=q(tp), tests={})
    with np.load(FITS/'extended'/'param_draws.npz') as f:
        p=f['p'].reshape(n,-1)[::601]
        lp=f['lp'].ravel()[::601]
    np.testing.assert_array_equal(p[:,0], d['P_b'][::601])
    for k,lw in ratios.items():
        alt = assemble('omitpass_'+str(k))
        diff = alt(p) - lp
        check = float(abs(diff - lw[::601]).max())
        assert check < 2.e-5, check
        a = describe(d,lw)
        show('omitpass_'+str(k),a)
        w = np.exp(lw-logsumexp(lw))
        i = np.argsort(tp)
        qa = np.interp([.025,.16,.5,.84,.975], np.cumsum(w[i])-.5*w[i], tp[i])
        a.update(cycle=k, window_center_jd=PASSAGES[k], center_date=Time(PASSAGES[k],format='jd',scale='tdb').isot[:10],
                 n_dropped=sum(counts[k].values()), n_calendar_nights=len(nights[k]), n_by_era=counts[k],
                 max_score_check=check, T2027_BJD_TDB=qa.tolist(), shift_hr=(qa[2]-np.median(tp))*24,
                 sd_hr=np.sqrt(w@((tp-w@tp)**2))*24.)
        results['tests'][k]=a
        print(k,counts[k],round(a['shift_hr'],3),round(a['sd_hr'],3),flush=True)
    (OUTPUT/'extended_passages.json').write_text(json.dumps(results,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    run()
