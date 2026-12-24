"""HD 4113 long-term orbital experiments from correlated posterior draws."""
import argparse
import ctypes as ct
from concurrent.futures import ThreadPoolExecutor
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import time

import numpy as np

HERE = Path(__file__).resolve().parent
WORK = HERE.parent / 'work'
OUT = WORK / 'dynamics'
BASE = WORK / 'posterior' / 'gravity'
GM = 39.476926408897626
MJ = 1047.5655146604772
SPEED = 4740.470463533348
C = 299792458. / SPEED
JD = 2460627.661
NAMES = ('duration emin emax tmin tmax t05 t10 t20 t30 t50 t90 tq05 peak1 peaks '
         'peak_gap duty90 max_dH max_constraint max_dL steps trials samples').split()


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load(case):
    with np.load(BASE / case / 'joint_draws.npz') as z:
        draws = {k: z[k] for k in z.files}
    assert np.array_equal(np.unique(draws['chain'], return_counts=True)[1], np.full(24, 700))
    return draws


def take(draws, idx):
    return {k: np.atleast_1d(v[idx]) for k, v in draws.items()}


def subset(d, n, seed=4113):
    """Simple random sample within every production chain, without replacement."""
    if n % 24 or n > len(d['star']):
        raise ValueError('Need an equal number from each of the 24 chains')
    rng = np.random.default_rng(seed)
    return np.concatenate([rng.choice(np.flatnonzero(d['chain'] == i), n // 24, replace=False)
                           for i in range(24)])


def axes(d, name):
    # The argument for b is stellar. Relative planet vector is the negative of
    # the stellar reflex with the same orbital normal and mean anomaly.
    i, o, w = np.deg2rad([d[x + '_' + name] for x in ('i', 'node', 'omega')])
    if name == 'b':
        w += np.pi
    p = np.stack([np.cos(o), np.sin(o), np.zeros_like(o)], axis=-1)
    q = np.stack([-np.sin(o)*np.cos(i), np.cos(o)*np.cos(i), np.sin(i)], axis=-1)
    return (p*np.cos(w[:, None]) + q*np.sin(w[:, None]),
            q*np.cos(w[:, None]) - p*np.sin(w[:, None]), np.cross(p, q))


def parameters(d, octupole=True, gr=True):
    m0, m1, m2 = d['star'], d['m_b']/MJ, d['m_C']/MJ
    m = m0 + m1
    a, A = d['a_b'], d['a_C']
    e, E = d['e_b'], d['e_C']
    p, _, h = axes(d, 'b')
    P, _, H = axes(d, 'C')
    np.testing.assert_allclose(np.einsum('ij,ij->i', h, H),
                               np.cos(np.deg2rad(d['mutual'])), atol=2e-13)
    amp = GM*m2*a**2/A**3
    unit = np.sqrt(GM*m*a)/amp
    eta = (m0*m1/m)/(m*m2/(m+m2)) * np.sqrt(m*a/((m+m2)*A))
    oct_coeff = (m0-m1)/m*a/A if octupole else np.zeros_like(m)
    pn = 3*(GM*m)**2/(a*a*C*C*amp) if gr else np.zeros_like(m)
    data = np.column_stack([h*np.sqrt(1-e**2)[:, None], p*e[:, None],
                            H*np.sqrt(1-E**2)[:, None], P*E[:, None],
                            oct_coeff, pn, eta, unit, a])
    assert np.all(np.isfinite(data))
    return data


def scales(p):
    k = np.linalg.norm(p[:, 6:9], axis=1)
    f = np.linalg.norm(p[:, 9:12], axis=1)
    tlk = p[:, 15] * k**3
    octupole = p[:, 12]*f/k**2
    return dict(t_lk=tlk, eps_oct=octupole, eps_gr=p[:, 13]*k**3,
                t_oct=tlk/octupole, angular_ratio=p[:, 14])


@lru_cache(None)
def lib():
    so = ct.CDLL(str(OUT / 'secular.so'))
    so.batch.argtypes = [ct.c_int, ct.c_void_p, ct.c_double, ct.c_double, ct.c_double,
                         ct.c_void_p, ct.c_int, ct.c_void_p]
    so.batch.restype = ct.c_int
    so.field.argtypes = [ct.c_void_p, ct.c_void_p, ct.c_void_p]
    so.field.restype = ct.c_double
    return so


def field(v):
    v = np.ascontiguousarray(v, dtype='d')
    assert v.shape == (17,)
    dy, grad = np.empty(12), np.empty(12)
    H = lib().field(v.ctypes.data, dy.ctypes.data, grad.ctypes.data)
    return H, dy, grad


def integrate(p, years=-1.e7, qstop=.03, tol=2.e-10, samples=0, workers=1):
    data = np.ascontiguousarray(p, dtype='d')
    if data.ndim != 2 or data.shape[1] != 17 or samples < 0 or samples == 1:
        raise ValueError('Check the secular inputs')
    res = np.empty((len(data), len(NAMES)+12))
    tracks = np.full((len(data), samples, 12), np.nan)
    so = lib()

    def chunk(start):
        n = min(24, len(data) - start)
        rc = so.batch(n, data[start:].ctypes.data, years, qstop, tol, res[start:].ctypes.data,
                      samples, tracks[start:].ctypes.data if samples else None)
        if rc:
            raise ArithmeticError(f'Secular integration failed at block {start}, status {rc}')
    with ThreadPoolExecutor(max_workers=workers) as pool:
        list(pool.map(chunk, range(0, len(data), 24)))
    assert np.isfinite(res).all()
    return dict(**dict(zip(NAMES, res.T)), final=res[:, -12:], track=tracks)


def experiment(case, mode, count=16800, workers=4, years=1.e7, qstop=.03, tol=2.e-10,
               seed=4113, output=None):
    d = load(case)
    idx = subset(d, count, seed)
    part = take(d, idx)
    if mode == 'cold':
        # A deliberately hypothetical forward experiment at *today's*
        # orientations. This is not inferred natal geometry.
        part['e_b'] = np.full(count, .01)
    p = parameters(part, octupole=mode != 'quad', gr=mode != 'newton')
    signed = years if mode in ['cold', 'future'] else -years
    key = output or f'{case}_{mode}'
    path = OUT / (key + '.npz')
    if path.exists():
        raise FileExistsError(path)
    start = time.monotonic()
    results = integrate(p, signed, qstop, tol, workers=workers)
    elapsed = time.monotonic()-start
    meta = dict(case=case, mode=mode, count=count, years=signed, qstop_au=qstop, tol=tol,
                seed=seed, workers=workers, seconds=elapsed, source_sha256=sha(BASE/case/'joint_draws.npz'),
                cpp=sha(HERE/'secular.cpp'), python=sha(__file__))
    np.savez_compressed(path, idx=idx, **results, meta=json.dumps(meta))
    print(key, count, 'seconds', round(elapsed, 1), 'e<0.1', np.mean(results['t10'] >= 0),
          'e<0.5', np.mean(results['t50'] >= 0), 'close', np.mean(results['duration'] < years-.001),
          'e>=.9 upcross', np.mean(results['t90'] >= 0), 'invariants',
          [np.max(results[k]) for k in ('max_constraint', 'max_dH', 'max_dL')], flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('case', choices=['global', 'nohip', 'local'])
    ap.add_argument('mode', choices=['past', 'newton', 'quad', 'cold', 'future'])
    ap.add_argument('--count', type=int, default=16800)
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--years', type=float, default=1.e7)
    ap.add_argument('--qstop', type=float, default=.03)
    ap.add_argument('--tol', type=float, default=2.e-10)
    ap.add_argument('--seed', type=int, default=4113)
    ap.add_argument('--output')
    experiment(**vars(ap.parse_args()))
