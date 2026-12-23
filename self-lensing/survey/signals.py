"""Linear, exposure-integrated self-lensing filter with one weight per AF transit."""

import numpy as np
from scipy import sparse

from orbit import base, dtime, duration


def mad(x):
    return np.median(np.abs(x - np.median(x))) * 1.4826022185


def meantrend(t, width, y):
    # Fit a local line at each time using prefix sums; irregular spacing is retained.
    l, h = np.searchsorted(t, [t - width, t + width])
    x = t - t[0]

    def add(f):
        a = np.cumsum(f, axis=-1)
        return a[..., h - 1] - np.where(l > 0, a[..., l - 1], 0)

    n = h - l
    sx = add(x)
    sxx = add(x * x)
    den = sxx * n - sx * sx
    return y - ((sxx - sx * x) * add(y) + (x * n - sx) * add(x * y)) / np.maximum(
        den, 1.0e-12
    )


def pulse(x, dt, w):
    # Integral of a linear limb-darkened small-lens chord. x is one trajectory.
    b = x[2]
    tau = x[3]
    q = np.sqrt(1 - b * b)
    q2 = q * q
    u = np.clip(3 * (1 - x[5] / x[4]), 0, 1)
    l = np.clip((dt - 0.5 * w) / tau, -q, q)
    r = np.clip((dt + 0.5 * w) / tau, -q, q)

    def ant(v):
        return 0.5 * (
            v * np.sqrt(np.maximum(q2 - v * v, 0))
            + q2 * np.arcsin(np.clip(v / q, -1, 1))
        )

    return x[4] * tau / w * ((1 - u) * (r - l) + u * (ant(r) - ant(l)))


class Series:
    def __init__(self, sid, dh, period):
        self.P = period
        self.sid = sid
        self.ng = 0
        self.nccd = 0
        self.nraw = 0
        self.nvisit_raw = 0
        self.epochs = []
        self.locs = []
        self.width = np.clip(2.0 * dh / 24.0, 0.45, 2.0)
        t = []
        s = []
        y = []
        self.tess = []
        self.g = None
        p = base / "phot" / f"{sid}.npz"
        if p.exists():
            with np.load(p) as z:
                self.nvisit_raw, self.nraw = map(int, z["raw"])
                if len(z["t"]) > 7:
                    good = z["good"]
                    f = z["flux"]
                    e = z["err"]
                    af = z["t"].copy()
                    wt = np.where(good, 1.0 / e**2, 0.0)
                    w = wt / wt.sum(1)[:, None]
                    ff = np.where(good, f, 0.0)
                    av = np.sum(w * ff, 1)
                    m = np.median(av)
                    tg = (af * w).sum(1)
                    j = np.argsort(tg)
                    raw = (av[j] / m - 1) * 1e6
                    es = 1e6 / m / np.sqrt(wt.sum(1)[j])
                    sig = np.hypot(
                        es, np.sqrt(max(0.0, mad(raw) ** 2 - np.median(es) ** 2))
                    )
                    self.g = (
                        af[j],
                        w[j],
                        z["tid"][j],
                        ff[j] / m * 1e6 - 1e6,
                        good[j],
                        z["flags"][j],
                    )
                    self.ng = len(raw)
                    self.nccd = int(good.sum())
                    self.epochs.append(slice(0, self.ng))
                    t.append(tg[j])
                    s.append(sig)
                    y.append((raw - np.average(raw, weights=sig**-2)) / sig)
        p = base / "tess" / f"{sid}.npz"
        self.nc = 0
        self.dmin = 1.0
        self.dmax = 0.0
        if p.exists():
            with np.load(p) as z:
                tt, yy, sec, ww, dil, n = [
                    z[k].astype(float) for k in ["t", "y", "sec", "w", "dil", "n"]
                ]
            for k in np.unique(sec):
                j = sec == k
                if j.sum() < 20:
                    continue
                tm = tt[j]
                val = yy[j]
                wid = ww[j]
                fac = dil[j]
                assert np.min(np.diff(tm)) > 0
                # fixed instrumental weights for data and injections. No clipping of positive events
                resid = self.project(tm, val)
                sig = max(1.0, mad(resid), mad(np.diff(resid)) / np.sqrt(2)) * np.sqrt(
                    np.median(wid) / wid
                )
                i = sum(map(len, t))
                sl = slice(i, i + len(tm))
                self.epochs.append(sl)
                self.tess.append((sl, tm, wid, fac, int(k)))
                t.append(tm)
                s.append(sig)
                y.append(resid / sig)
                self.nc += int(n[j].sum())
                self.dmin = min(self.dmin, fac.min())
                self.dmax = max(self.dmax, fac.max())
        self.t = np.concatenate(t) if t else np.array([])
        self.s = np.concatenate(s) if s else np.array([])
        self.y = np.concatenate(y) if y else np.array([])
        assert np.isfinite(self.y).all() and np.all(self.s > 0)

    def project(self, t, y):
        residual = meantrend(t, self.width, y)
        if self.P < 5:
            phase = 2 * np.pi * t / self.P
            X = np.array(
                [np.sin(phase), np.cos(phase), np.sin(2 * phase), np.cos(2 * phase)]
            )
            Q = np.linalg.qr(meantrend(t, self.width, X).T)[0]
            residual = residual - (residual @ Q) @ Q.T
        return residual

    def hits(self, x):
        # center-time coverage. Trial fluxes themselves are integrated across exposures.
        gh = np.zeros(len(x), bool)
        th = gh.copy()
        half = duration(x) / 2
        self.gprob = np.zeros(self.ng)
        if self.ng:
            for a in range(0, len(x), 2048):
                idx = slice(a, a + 2048)
                m = abs(dtime(x[idx], self.t[: self.ng])) < half[idx, None]
                gh[idx] = m.any(1)
                self.gprob += m.sum(0)
        for sl, tm, *_ in self.tess:
            left = np.ceil((tm[0] - half - x[:, 1]) / x[:, 0])
            right = np.floor((tm[-1] + half - x[:, 1]) / x[:, 0])
            for k in range(int(np.max(right - left, initial=-1)) + 1):
                j = np.flatnonzero((right >= left + k) & (~th))
                a = x[j, 1] + (left[j] + k) * x[j, 0]
                i = np.searchsorted(tm, a - half[j])
                th[j] |= (i < len(tm)) & (tm[i.clip(max=len(tm) - 1)] <= a + half[j])
        return gh, th

    def template(self, x):
        # Build a sparse vector and an orbit-cycle number per affected sample.
        p, tc, b, tau = x[:4]
        h = tau * np.sqrt(1 - b * b)
        ix = []
        cy = []
        vals = []
        if self.ng:
            a, w = self.g[:2]
            n = np.rint((a - tc) / p)
            dt = (a - tc) - n * p
            use = (np.abs(dt) < h + 2.21 / 86400) & (w > 0)
            j = np.where(use.any(1))[0]
            if len(j):
                y = (pulse(x, dt[j], 4.42 / 86400) * w[j]).sum(1)
                ix.append(j)
                cy.append(np.rint((self.t[j] - tc) / p))
                vals.append(y)
        for sl, t, w, d, _ in self.tess:
            k = h + w.max() * 0.5
            first = int(np.ceil((t[0] - k - tc) / p))
            last = int(np.floor((t[-1] + k - tc) / p))
            if last < first:
                continue
            c = np.arange(first, last + 1)
            cent = tc + p * c
            lo = np.searchsorted(t, cent - k)
            hi = np.searchsorted(t, cent + k)
            count = hi - lo
            if not count.sum():
                continue
            r = np.repeat(np.arange(len(c)), count)
            j = np.arange(len(r)) + np.repeat(lo - np.cumsum(count) + count, count)
            v = pulse(x, t[j] - cent[r], w[j]) * d[j]
            ix.append(sl.start + j)
            cy.append(c[r])
            vals.append(v)
        if not ix:
            return np.array([], int), np.array([]), np.array([])
        i, c, v = map(np.concatenate, (ix, cy, vals))
        sel = v > 0
        return i[sel], c[sel], v[sel] / self.s[i[sel]]

    def shifted(self, idx, rng, n):
        # One circular rotation of transit residuals, and independent rotations per sector.
        out = np.zeros((len(idx), n), dtype=np.float64)
        for sl in self.epochs:
            z = np.where((idx >= sl.start) & (idx < sl.stop))[0]
            if len(z):
                count = sl.stop - sl.start
                out[z] = self.y[
                    sl.start
                    + (idx[z, None] - sl.start + rng.integers(0, count, n)) % count
                ]
        return out

    def inject(self, bank, idx):
        # Apply the identical linear projection to injected signals (including leakage into baseline).
        out = np.zeros((len(idx), bank.shape[0]))
        for sl in self.epochs:
            j = np.where((idx >= sl.start) & (idx < sl.stop))[0]
            if not len(j):
                continue
            scale = self.s[sl]
            sig = bank[:, sl].toarray() * scale
            if sl.start == 0 and self.ng:
                sig -= np.average(sig, axis=1, weights=scale**-2)[:, None]
            else:
                sig = self.project(self.t[sl], sig)
            out[j] = (sig[:, idx[j] - sl.start] / self.s[idx[j]]).T
        return out


def matrix(data, bank):
    ix = []
    iy = []
    vv = []
    cy = []
    cut = []
    num = []
    for j, x in enumerate(bank):
        i, n, v = data.template(x)
        ix.append(i)
        iy.append(np.full(len(i), j))
        vv.append(v)
        cy.append(n)
        seq = np.unique(n)
        num.append(len(seq))
        cut.append(seq[len(seq) // 2] if len(seq) > 1 else np.inf)
    i, j, v, n = map(np.concatenate, (ix, iy, vv, cy))
    m = n < np.asarray(cut)[j]

    def csr(w):
        return sparse.csr_matrix((w, (j, i)), shape=(len(bank), len(data.y)))

    return csr(v), csr(v * m), csr(v * ~m), np.asarray(num)


def norm(m):
    g = np.sqrt(m.multiply(m).sum(1).A1)
    return m.multiply(1 / np.maximum(g, 1.0e-9)[:, None]).tocsr(), g
