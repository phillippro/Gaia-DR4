"""Generate noise once per trial and inject at the individual measurement times."""
import numpy as np
from fitter import YEAR, scale

SEED = 1620261223
CHUNK = 50
LAWS = ('cluster', 'mixture', 'visit', 'observed')


def groups(d, clustered):
    """One sign per Gaia visit pair or observing sequence, and per HST vector."""
    if not clustered:
        return d['block']
    key = np.empty_like(d['block'])
    time = d['rows'][:, 2]*YEAR
    g = np.flatnonzero(d['rows'][:, 0] != 2)
    g = g[np.argsort(time[g])]
    key[g] = np.r_[0, np.cumsum(np.diff(time[g]) > 1.)]
    h = np.flatnonzero(d['rows'][:, 0] == 2)
    key[h] = key[g].max()+1+np.unique(d['block'][h], return_inverse=True)[1].ravel()
    return key


def random_stream(stage, part, stream, seed=SEED):
    # Common random numbers across mass, host and period. No draw is reused
    # between calibration, injection or independent validation stages.
    return np.random.default_rng([seed, stage, part, stream])


def noise(d, law, stage, part, count=CHUNK):
    """Generate a visit-level null and signs of the within-visit CCD shapes."""
    if law not in LAWS:
        raise ValueError(law)
    blocks = d['block']
    nblock = int(blocks.max()+1)
    idx = groups(d, law == 'cluster')
    rng = random_stream(stage, part, 1+LAWS.index(law))
    signs = rng.choice([-1., 1.], (count, idx.max()+1))[:, idx]
    if law == 'observed':
        return np.tile(d['y'], (count, 1)), np.ones_like(signs)
    if law == 'mixture':
        h = d['rows'][:, 0].astype(int)
        var = d['solution'][21:25]
        # One common draw per simultaneous Gaia pair, two independent
        # contamination labels. HST shares its label, not its axis error.
        bad = rng.random((count, len(h))) < .05
        bad[:, h == 2] = (rng.random((count, nblock)) < .05)[:, blocks[h == 2]]
        v = d['rows'][:, 5]**2 + var[h] + bad*np.where(h == 2, 9., 900.)
        r = rng.normal(size=v.shape)*np.sqrt(v)
        common = rng.normal(size=(count, nblock)) * np.sqrt(var[3])
        r[:, h != 2] += common[:, blocks[h != 2]]
    else:
        r = signs*d['hc2']
    return d['y'] - d['diag'][:, 0] + r, signs


def geometry(part, count=CHUNK, stage=1):
    rng = random_stream(stage, part, 0)
    phase, node, peri = rng.uniform(0, 2*np.pi, (3, count))
    ci = rng.uniform(-1, 1, count)
    return np.column_stack((phase, node, ci, peri))


def displacement(raw, geom, period, ecc=0.):
    """East/north projection of unit reflex motion on each CCD or HST axis."""
    phase, node, ci, peri = geom.T[:, :, None]
    M = phase+2*np.pi*YEAR/period*raw[None, :, 1]
    if ecc == 0:
        X, Y = np.cos(M), np.sin(M)
    else:
        if not (0 < ecc < .9):
            raise ValueError('Eccentricity out of range')
        E = M.copy()
        for _ in range(20):
            change = (E-ecc*np.sin(E)-M)/(1-ecc*np.cos(E))
            E -= change
            if np.max(abs(change)) < 1e-12:
                break
        else:
            raise ValueError('Kepler equation did not converge')
        a, b = np.cos(E)-ecc, np.sqrt(1-ecc**2)*np.sin(E)
        X = a*np.cos(peri) - b*np.sin(peri)
        Y = a*np.sin(peri) + b*np.cos(peri)
    east = X*np.cos(node) - Y*ci*np.sin(node)
    north = X*np.sin(node) + Y*ci*np.cos(node)
    return east*raw[None, :, 2]+north*raw[None, :, 3]


class Injection:
    def __init__(self, d, geom, signs, host, period, ecc=0.):
        raw = d['raw']
        row = raw[:, 0].astype(int)
        h = d['rows'][:, 0].astype(int)
        which = np.where(h == 2, 2*host-1, h == host)
        self.unit = displacement(raw, geom, period, ecc)*which[row]
        self.alpha = scale(d['solution'], period)[host]
        self.shape = signs[:, row]*raw[:, 4]
        self.parts = []
        counts = np.bincount(row, minlength=len(h))
        if counts.min() <= 0 or (np.diff(row) < 0).any():
            raise ValueError('Missing or misordered raw samples')
        start = np.cumsum(counts) - counts
        for k in (host, 2):
            for m in np.unique(counts[h == k]):
                ix = np.flatnonzero((h == k) & (counts == m))
                raw_ix = start[ix, None] + np.arange(m)
                self.parts.append((ix, raw_ix, k == 2))

    def add(self, y, mass):
        # y is the simulated visit centre. Add the signal to each *original
        # time and direction* before the median (Gaia) or mean (HST).
        values = self.shape + (self.alpha*mass)*self.unit
        out = y.copy()
        for ix, raw_ix, mean in self.parts:
            subset = values[:, raw_ix]
            delta = subset.mean(axis=-1) if mean else np.median(subset, axis=-1)
            out[:, ix] += delta
        return out
