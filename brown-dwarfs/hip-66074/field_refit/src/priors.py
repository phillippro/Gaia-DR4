"""Normalized coordinates and nonlinear prior transforms for both hierarchies."""
import numpy as np
from scipy.special import ndtri, ndtr, gammaincinv, gammaln
from model import Model, MJ, T, PN
from proposal import limits, F
from measurements import D, col, yr, read, vunit


def expflat(x, lo, hi):
    return lo * np.exp(x * np.log(hi / lo))


def trunc(x, m, sd, l, h):
    a, b = ndtr((np.array([l, h]) - m) / sd)
    return m + sd * ndtri(a + (b - a) * x)


def gaussian(x):
    return ndtri(np.clip(x, 1.0e-14, 1.0 - 1.0e-14))


BAD = -1.0e90
GBANDS = {"gshort": (500.0, 2000.0), "glong": (2000.0, 7000.0)}
BANDS = {
    "short": (100.0, 149.0),
    "center": (149.0, 200.0),
    "middle": (200.0, 275.0),
    "edge": (275.0, 300.0),
}


class Posterior:
    def __init__(
        self,
        s="c",
        sky="base",
        velocity="published",
        inner="AB",
        light="free",
        kpic=500.0,
        threads=4,
        bsearch="wide",
        width=0.7,
        amass="broad",
        bp=".35",
        bridge="none",
        jmax=200.0,
        incl="isotropic",
        bprior="K",
        kpm="contrast",
        common_nights=False,
        masscap=999.0,
        diagnostic=0,
        omit_bjd=0.0,
        bmass="standard",
        phaseA=False,
        early_b=False,
        omit_host="",
        slow_only=False,
        omit_field=False,
    ):
        self.slow_only = slow_only
        if slow_only and (s != "g" or sky != "gpGrid"):
            raise ValueError("The slow-only prior requires the 16-cell Gaia B model")
        self.mod = Model(
            s,
            threads,
            sky=sky,
            velocity=velocity,
            kpic=kpic,
            bp=bp,
            kpm=kpm,
            common_nights=common_nights,
            diagnostic=diagnostic,
            omit_bjd=omit_bjd,
            early_b=early_b,
            omit_host=omit_host,
            omit_field=omit_field,
        )
        self.phaseA = phaseA
        assert not phaseA or (s == "c" and "A" in inner and bridge == "guide")
        self.masscap = masscap
        self.common_nights = common_nights
        self.bmass = bmass
        assert bmass == "standard" or (s == "g" and bmass == "stress")
        self.extra = sky in ("gpGrid", "Acal") or (s == "g" and light == "independent")
        assert not (sky in ("gpGrid", "Acal") and light == "independent")
        self.bprior = bprior
        self.kpm = kpm
        assert bprior in ("K", "qlog", "qflat")
        self.s = s
        self.sky = sky
        self.v = velocity
        self.inner = inner
        self.light = light
        self.bsearch = bsearch
        self.jmax = jmax
        self.incl = incl
        self.width = width
        self.amass = amass
        self.bp = float(bp)
        self.na = "A" in inner
        self.nb = "B" in inner
        self.shape = velocity in ["emp", "bt"]
        self.exactclock = bsearch == "clock"
        self.ndim = 26
        self.groups = [[0, 1, 2, 3, 4], [0, 3, 4], [0, 1], [2, 3], [5]]
        if s == "c":
            self.active = list(range(10))
            self.groups += [[2, 5, 6, 7], [6, 7], [8], [8, 3, 4], [9]]
            if self.shape:
                self.groups += [[10, 11], [9, 10, 11], [10, 11, 25]]
                self.active += [10, 11]
            if self.na:
                self.active += list(range(12, 19))
                self.groups += [
                    list(range(12, 19)),
                    [12, 13, 14, 15],
                    [16, 17, 18],
                    [12, 18],
                    [18],
                    [12, 14],
                ]
            if self.nb:
                self.active += list(range(19, 26))
                self.groups += [
                    [19, 20, 21, 22, 25],
                    [19, 21],
                    [19, 20, 21, 22],
                    [20, 22],
                    [23, 24],
                    [23, 24, 25],
                    [19, 21, 25],
                    [9, 20, 25],
                    [3, 23, 24],
                    [3, 19, 21, 25],
                    [19, 20, 21, 22, 23, 24, 25],
                ]
            if self.mod.k == 1:
                self.active.remove(8)
        else:
            self.active = list(range(18 if self.na else 10))
            self.groups += [
                [16, 17],
                [16, 17, 0],
                [2, 5],
                [6, 7, 8, 9, 10, 11, 12, 13, 14, 15],
                [6, 7, 8],
                [9, 10, 11, 12, 13, 14],
            ]
            if self.nb:
                self.active += list(range(18, 26))
                self.groups += [
                    [18, 19, 20, 21, 22, 23, 24, 25],
                    [18, 19, 20],
                    [21, 22, 23],
                    [24, 25],
                    [18, 20],
                    [19, 21, 22],
                    [18, 19, 24, 25],
                    [21, 23],
                    [1, 24, 25],
                    [3, 4, 18, 20, 22],
                    [19, 22, 24, 25],
                    [19, 21, 23, 25],
                ]
            with np.load(F) as f:
                self.mean = f["mu"]
                self.chol = np.linalg.cholesky(f["cov"])
            self.df = 7.0
        if self.extra:
            self.ndim += 1
            self.active.append(26)
            self.groups.extend([[26], [18, 19, 20, 24, 26], [24, 25, 26]])
        self.groups = [[i for i in g if i in self.active] for g in self.groups]
        self.groups = [g for g in self.groups if g]
        self.periodic = [14, 15, 17, 21, 22, 24] if s == "c" else [17, 20, 21, 23]
        self.bridge = bridge
        assert bridge in ("none", "guide")
        if bridge == "guide":
            from transport import Transport

            self.guide = Transport(self)

    def convert(self, u):
        x = np.clip(u.T, 1.0e-13, 1.0 - 1.0e-13)
        n = len(u)
        p = np.zeros((30, n))
        log = np.zeros(n)
        if self.bridge == "guide":
            x, log = self.guide.apply(x)
        p[5] = p[12] = 100.0
        if self.s == "c":
            p[0] = trunc(x[0], 0.40, 0.05, 0.22, 0.60)
            p[1] = trunc(x[1], 34.0, 7.0, 15.0, 60.0)
            p[2] = 25000.0 + 13000.0 * x[2]
            p[3] = (2 * x[3] - 1) * 4500.0
            p[4] = (2 * x[4] - 1.0) * 264.0
            p[20] = expflat(x[5], 30.0, 8000.0)
            p[21] = expflat(x[6], 3.0, 500.0)
            p[29] = 0.6 * gaussian(x[7])
            p[27] = np.floor(x[8] * self.mod.k)
            p[22] = self.jmax * x[9]
            if self.shape:
                p[25:27] = self.width * gaussian(x[10:12])
            if self.na:
                p[5] = expflat(x[12], 10.0, 2000.0)
                p[6] = 0.8 * x[13]
                p[8] = T * x[15]
                p[7] = T * x[14] - p[8]
                if self.phaseA:
                    from hostguide import EPOCH

                    p[7] = T * ((x[14] + (self.mod.d["ref"] - EPOCH) / p[5]) % 1.0)
                p[9] = 2 * x[16] - 1.0
                p[10] = T * x[17]
                p[11] = expflat(x[18], 0.03, 30.0)
            if self.nb:
                p[12] = expflat(x[19], 100.0, 300.0) if self.bsearch != "local" else 160.0 + 22.0 * x[19]
                if self.bsearch == "broad":
                    p[12] = expflat(x[19], 10.0, 2000.0)
                if self.bsearch in BANDS:
                    p[12] = expflat(x[19], *BANDS[self.bsearch])
                p[13] = 0.8 * x[20]
                p[15] = T * x[22]
                p[14] = T * (x[21] + (self.mod.d["ref"] - 2460600.0) / p[12]) - p[15]
                if self.exactclock:
                    p[12] = 171.11212296020148
                    p[13] = 0.26853164072330615
                    p[14] = 4.706392595221358 + T * (self.mod.d["ref"] - 2460230.86896421) / p[12]
                    p[15] = -2.787998278272822
                p[14] %= T
                p[16] = 2 * x[23] - 1 if self.incl == "isotropic" else np.cos(np.pi * x[23])
                p[17] = T * x[24]
                p[18] = 800.0 * x[25]
                if self.bprior != "K" or self.light == "chromatic":
                    dy = p[12] / yr / (1.0 + (p[2] + p[3]) / 299792458.0)
                    scale = (
                        T
                        * vunit
                        * np.cbrt((p[1] / MJ) / dy)
                        * np.sqrt((1.0 - p[16] ** 2) / (1.0 - p[13] ** 2))
                    )
                    if self.bprior != "K":
                        q = expflat(x[25], 0.001, self.bp) if self.bprior == "qlog" else self.bp * x[25]
                        p[18] = scale * q / (1.0 + q) ** (2.0 / 3.0)
                    else:
                        a = p[18] / np.maximum(1.0e-10, scale)
                        q = a.copy()
                        for _ in range(8):
                            q -= (q - a * (1.0 + q) ** (2.0 / 3.0)) * (1.0 + q) / (1.0 + q / 3.0)
                            q = np.clip(q, 0.0, 2.0)
                    if self.light == "chromatic":
                        p[19] = q ** 4 / (1.0 + q ** 4)
                        p[28] = q ** 2 / (1.0 + q ** 2)
        else:
            p[0] = trunc(x[0], 0.705, 0.025, 0.55, 0.90)
            p[1] = 45.0 + 45.0 * x[1] if self.bmass == "standard" else 13.0 + 87.0 * x[1]
            if self.sky in ("gpGrid", "Acal"):
                # Three equal intervals realize a normalized discrete prior.
                # All 16 likelihoods stay available at the same physical state.
                if self.slow_only:
                    p[27] = np.array([9, 12, 15])[np.floor(x[26] * 3).astype(int)]
                else:
                    p[27] = np.floor(x[26] * self.mod.k)
            p[2] = -36000.0 + 10500.0 * x[2]
            p[3] = (2 * x[3] - 1) * 1300.0
            p[4] = (2 * x[4] - 1.0) * 6216.0
            p[20] = expflat(x[5], 5.0, 3000.0)
            if not self.na:
                p[21:25] = expflat(x[6:10], 0.1, 150.0)
            else:
                # Multivariate-t proposal for four relative RV streams of A.
                # The change of measure includes all 9 dimensions. Intercept
                # likelihoods use the full model, never a prefit RV posterior.
                k = 9
                df = self.df
                z = gaussian(x[6:15]) * np.sqrt(df / (2.0 * gammaincinv(0.5 * df, x[15])))
                a = self.mean[:, None] + self.chol @ z
                lnq = (
                    gammaln((df + k) / 2.0)
                    - gammaln(df * 0.5)
                    - 0.5 * k * np.log(df * np.pi)
                    - np.sum(np.log(np.diag(self.chol)))
                    - 0.5 * (df + k) * np.log1p(np.sum(z * z, axis=0) / df)
                )
                ok = limits(a.T)
                a[:, ~ok] = self.mean[:, None]
                log += -lnq - np.log(25.0 * 0.49 * 10.0 * T * np.log(400.0) * np.log(1500.0) ** 4)
                log[~ok] = BAD
                p[5] = a[0]
                p[6] = a[1]
                p[7] = (T * (self.mod.d["ref"] - 2459962.5 - a[2]) / a[0]) % T
                p[8] = a[3]
                p[9] = 2 * x[16] - 1.0 if self.incl == "isotropic" else np.cos(np.pi * x[16])
                p[10] = x[17] * T
                p[11] = np.exp(a[4])
                p[21:25] = np.exp(a[5:])
            if self.nb:
                p[12] = expflat(x[18], 500.0, 7000.0)
                p[13] = 0.96 * x[19]
                if self.bsearch in GBANDS:
                    p[12] = expflat(x[18], *GBANDS[self.bsearch])
                if self.bsearch == "broad":
                    p[12] = expflat(x[18], 80.0, 50000.0)
                    p[13] = 0.995 * x[19]
                p[14] = T * x[20]
                p[15] = T * x[21]
                p[16] = 2 * x[22] - 1.0
                p[17] = T * x[23]
                q = (
                    0.02
                    + (0.98 if self.masscap >= 90.0 else np.minimum(1.0, self.masscap / p[1]) - 0.02)
                    * x[24]
                )
                p[18] = q * p[1]
                if self.light in ("free", "independent"):
                    p[19] = x[25] * q / (1.0 + q)
                elif self.light == "dark":
                    p[19] = 0.0
                elif self.light == "slope":
                    flux = q ** (3.0 + 5.0 * x[25])
                    p[19] = flux / (1.0 + flux)
                else:
                    raise ValueError(self.light)
                p[28] = x[26] * q / (1.0 + q) if self.light == "independent" else p[19]
        return np.ascontiguousarray(p.T), log

    def log(self, u):
        p, c = self.convert(u)
        v = self.mod.run(p)
        return np.maximum(BAD, v + c)

    def exact(self, u, z):
        p, c = self.convert(u)
        v, aux, _ = self.mod.run(p, z, 1, True)
        return np.maximum(BAD, v + c), p, aux
