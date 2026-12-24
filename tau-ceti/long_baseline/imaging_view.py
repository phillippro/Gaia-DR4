"""Build a standalone, offline imaging explorer using local derived orbital samples."""
import base64
import json
from pathlib import Path
import numpy as np
import pandas as pd
from imaging import DEST, OUT, sample, EPOCH, RE, AU_M, SCENARIOS, FLOOR, IWA, TAU, lambert

SRC = Path(__file__).resolve().parent
CACHE = DEST/'refs'/'view_orbits.json'


def product(name):
    path = DEST/name
    if not path.exists():
        path = OUT/'imaging'/name
    return pd.read_csv(path, sep='\t')


def instrument_data():
    limits = product('roman/curves.tsv')
    phot = product('roman/bands.tsv').set_index('wavelength')
    summary = product('roman/summary.tsv').set_index('mode')
    modes = {'narrow575': 'NFB1_HLC', 'wide575': 'WFB1_SPC', 'wide825': 'WFB4_SPC'}
    data = {}
    for mode, label in modes.items():
        b = limits[limits['mode'] == label]
        assert (b.limit25 > b.limit100).all() and (b.limit100 > b.limit_floor).all()
        np.testing.assert_allclose(b.hi.to_numpy()[:-1], b.lo.to_numpy()[1:], atol=2.e-10)
        s = summary.loc[label]
        data[mode] = dict(albedo=phot.loc[s.wavelength,'Ag'],
                          snr=[s.max_snr25,s.max_snr100,s.max_snr_ceiling],
                          limits=b[['lo','hi','limit25','limit100','limit_floor']].to_numpy().tolist())
    return data


def summarize_draws(n=32768):
    """Systematic resampling of the field-calibrated circular model for quick display."""
    s = sample(power=20)
    cdf = np.cumsum(s['w'])
    j = np.searchsorted(cdf, (np.arange(n)+.5)/n)
    return np.round(np.stack([s['p'][j], np.sqrt(1.-s['u'][j]**2), s['phi'][j], s['a'][j]],
                             axis=1), 7)


def check_approximation(z, ref):
    """Compare all pre-defined contrasts and angles against the full integration."""
    fc = product('forecast.tsv')
    p, h, phi, a = z.T
    errors = []
    for _, row in fc.iterrows():
        mu = -h*np.sin(TAU*(row.year-EPOCH)/p + phi)
        rho = a*np.sqrt(1.-mu*mu)*ref['plx_mas']/1000.
        unit = lambert(mu)*(RE/(AU_M*a))**2
        for key in ['neptune', 'sub_neptune']:
            radius, ag = SCENARIOS[key]
            light = (unit*ag*radius**2 >= FLOOR)
            for end in [100, 144, 200]:
                frac = np.mean(light & (rho >= IWA) & (rho <= end/100.))
                errors.append(abs(frac-row[key+'_'+str(end)]))
    print('Max absolute fraction error at controls', max(errors))
    if max(errors) > .012:
        raise ValueError('Check browser resampling')
    return max(errors)


def build(use_cache=False):
    ref = product('nominal.tsv').iloc[0].to_dict()
    CACHE.parent.mkdir(exist_ok=True, parents=True)
    if use_cache and CACHE.exists():
        z = np.asarray(json.loads(CACHE.read_text()))
    else:
        z = summarize_draws()
        CACHE.write_text(json.dumps(z.tolist(), separators=(',', ':')))
    # Portable little-endian Float32 in a single page, decoded with JS DataView.
    packed = np.asarray(z,dtype='<f4').tobytes()
    err = check_approximation(np.frombuffer(packed,dtype='<f4').reshape(-1,4).astype(float), ref)
    t = (SRC/'imaging_template.html').read_text()
    for old, replacement in [('__REFERENCE__', json.dumps(ref)), ('__ERROR__', f'{np.ceil(err*10000)/100:.2f}'),
                             ('__DRAWS__', base64.b64encode(packed).decode('ascii')),
                             ('__MODES__', json.dumps(instrument_data(),separators=(',',':')))]:
        if t.count(old) != 1:
            raise ValueError(old)
        t = t.replace(old, replacement)
    (DEST/'explore.html').write_text(t)


if __name__ == '__main__':
    build()
