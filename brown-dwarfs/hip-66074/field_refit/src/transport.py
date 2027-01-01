"""A full-support change of variables for the sequential sampler.

Reshape proposal coordinates alone. Invert each tabulated CDF as a
piecewise linear map and include its exact derivative. Uniform floors
retain aliases and make all integrals refer to the original priors.
"""
import numpy as np
from scipy.special import ndtri


class Transport:
    def __init__(self, post, res=2048):
        t = (np.arange(res) + 0.5) / res
        self.maps = []
        self.host = None

        def add(i, g, broad=0.25):
            a = broad + (1.0 - broad) * g / g.mean()
            c = np.r_[0.0, np.cumsum(a)]
            c /= c[-1]
            self.maps.append((i, c, 1.0 / np.diff(c) / res))

        def normal(i, x, loc, width, broad=0.25):
            add(i, np.exp(-0.5 * ((x - loc) / width) ** 2), broad)

        if post.s == "c":
            normal(0, ndtri(t), 1.32, 1.0, 0.32)
            normal(2, 25000.0 + 13000.0 * t, 31050.0, 980.0, 0.18)
            normal(3, (2 * t - 1) * 4500.0, 415.0, 720.0, 0.18)
            normal(4, (2 * t - 1.0) * 264.0, 0.0, 30.0, 0.15)
            normal(5, np.log(30.0) + t * np.log(8000.0 / 30.0), np.log(1480.0), 0.36, 0.13)
            normal(6, np.log(3.0) + t * np.log(500.0 / 3.0), np.log(52.0), 0.48, 0.17)
            normal(7, 0.6 * ndtri(t), 0.23, 0.21, 0.19)
            if post.mod.k == 8:
                normal(8, t * 8, 5.5, 1.75, 0.36)
            if post.v != "omit" and post.nb and post.v in ("published", "rigid"):
                normal(9, post.jmax * t, 26.0, 41.0, 0.25)
            if post.na:
                normal(18, np.log10(0.03) + 3.0 * t, -1.0, 0.88, 0.26)
                if post.phaseA:
                    from hostguide import HostGuide, COLS

                    self.host = HostGuide()
                    self.maps = [row for row in self.maps if row[0] not in COLS]
            if post.nb:
                # Cover both nearly face-on caps and the whole sphere.
                add(23, 1.0 / (0.001 + np.minimum(t, 1.0 - t)), 0.60)
            if post.nb and not post.exactclock and post.v != "omit":
                strong = post.v in ("published", "rigid")
                medium = post.v == "bt"
                if post.bsearch in ("short", "center", "middle", "edge"):
                    # Resolve disjoint tight-calibration period strata. No
                    # recycled runs enter these strata or their normalization.
                    if post.bsearch == "center":
                        normal(19, 149.0 * (200.0 / 149.0) ** t, 170.0, 4.0, 0.32)
                        normal(21, t, 0.456, 0.06, 0.45)
                    if post.bsearch == "edge":
                        normal(19, 275.0 * (300.0 / 275.0) ** t, 296.0, 5.0, 0.32)
                    normal(25, t * 800.0, 310.0, 125.0, 0.35)
                    normal(24, t, 0.61, 0.13, 0.38)
                    add(23, np.exp(-0.5 * ((t - 0.0034) / 0.0032) ** 2), 0.45)
                    return
                if post.bsearch != "local":
                    normal(
                        19,
                        10.0 * 200.0 ** t if post.bsearch == "broad" else 100.0 * 3.0 ** t,
                        171.4,
                        2.65 if strong else (5.2 if medium else 8.0),
                        0.16 if strong else (0.36 if medium else 0.70),
                    )
                if strong:
                    normal(20, 0.8 * t, 0.35, 0.16, 0.22)
                    normal(21, t, 0.456, 0.036, 0.18)
                    normal(22, t, 0.558, 0.086, 0.21)
                    if post.bprior == "K":
                        normal(25, 800.0 * t, 337.0, 85.0, 0.20)
                    elif post.bprior == "qlog":
                        normal(
                            25, np.log(0.001) + t * np.log(post.bp / 0.001), np.log(0.033), 0.39, 0.40
                        )
                    else:
                        normal(25, post.bp * t, 0.037, 0.02, 0.35)
                elif medium:
                    normal(20, 0.8 * t, 0.31, 0.2, 0.52)
                    normal(21, t, 0.455, 0.085, 0.42)
                    normal(22, t, 0.558, 0.14, 0.65)
                    normal(25, 800.0 * t, 290.0, 155.0, 0.47)
                else:
                    normal(21, t, 0.456, 0.115, 0.75)
                    normal(25, 800.0 * t, 129.0, 148.0, 0.45)
        else:
            normal(2, -36000.0 + 10500.0 * t, -30850.0, 940.0, 0.17)
            normal(3, (2 * t - 1) * 1300.0, 0.0, 480.0, 0.42)
            normal(4, (2 * t - 1) * 6216.0, 0.0, 2200.0, 0.35)
            if post.nb:
                if post.bsearch == "glong":
                    normal(18, 2000.0 * 3.5 ** t, 2320.0, 210.0, 0.31)
                    normal(19, t * 0.96, 0.86, 0.082, 0.40)
                    normal(20, t, 0.92, 0.041, 0.39)
                    normal(22, 2 * t - 1.0, -0.23, 0.20, 0.32)
                else:
                    normal(
                        18,
                        80.0 * 625.0 ** t
                        if post.bsearch == "broad"
                        else 500.0 * (4.0 if post.bsearch == "gshort" else 14.0) ** t,
                        1530.0,
                        218.0,
                        0.31,
                    )
                    normal(19, t * 0.96, 0.70, 0.18, 0.42)
                    normal(20, t, 0.88, 0.08, 0.38)
                    normal(22, 2 * t - 1.0, -0.20, 0.24, 0.30)
                if post.light == "free":
                    normal(24, t, 0.74, 0.22, 0.38)
                    normal(25, t, 0.2, 0.19, 0.36)

    def apply(self, x):
        z = x.copy()
        log = np.zeros(x.shape[1])
        for i, c, slope in self.maps:
            j = np.searchsorted(c, x[i], side="right") - 1
            z[i] = j / len(slope) + (x[i] - c[j]) * slope[j]
            log += np.log(slope[j])
        if self.host is not None:
            log += self.host.apply(x, z)
        return z, log
