"""Independent prediction test using only the 2D relative positions of SCR J1845.

Orbit proposals come from Gaia or the combined fit. No along-scan observation
enters the objective below. The combined-fit peak is a diagnostic, not a holdout.
"""
import numpy as np
from scipy.optimize import least_squares

from inventory import read, save
from orbits import YR, xy
from scr_analysis import candidates
from scr_orbit import SEEDS, Pair, records
from scr_search import coefficients


class Visual:
    def __init__(self, rows, **kw):
        m = Pair(rows, **kw)
        self.m = m
        self.data = m.y[m.ng :]
        self.t = m.t[m.ng :]
        self.u, self.v = m.u[m.ng :], m.v[m.ng :]
        self.scale = m.scale[m.ng :]
        self.W = m.W

    def matrix(self, h):
        period, e, tp = h
        x, y = xy(self.t, period * YR, e, (2017.5 - tp) / period)
        return self.W @ (
            self.scale[:, None] * np.column_stack([self.u * x, self.u * y, self.v * x, self.v * y])
        )

    def proposal(self, shape):
        offset = self.m.fixed(*shape)[self.m.ng :]
        return self.W @ offset

    def fit(self, h, offset, scale=None):
        y = self.data - offset

        def solve(q, full=False):
            d = self.matrix(q)
            if scale is not None:
                d = np.column_stack([d, scale])
            b = np.linalg.lstsq(d, y, rcond=None)[0]
            z = y - d @ b
            if not full:
                return z
            item = dict(theta=q, b=b, chi=z @ z, success=True)
            if scale is not None:
                cols = [d[:, :4]]
                for j, step in enumerate([1.0e-4, 1.0e-6, 1.0e-5]):
                    v = np.eye(3)[j] * step
                    cols.append((self.matrix(q + v) - self.matrix(q - v)) @ b[:4] / (2.0 * step))
                D = np.column_stack(cols)
                r = scale - D @ np.linalg.lstsq(D, scale, rcond=None)[0]
                item.update(sigma=1.0 / np.linalg.norm(r))
            return item

        obj = least_squares(
            solve,
            h[:3],
            bounds=([12.0, 0.001, 1970.0], [180.0, 0.96, 2040.0]),
            ftol=2.0e-10,
            xtol=5.0e-11,
            gtol=1.0e-8,
            x_scale=[22.0, 0.22, 5.0],
            max_nfev=400,
        )
        ans = solve(obj.x, True)
        ans["success"] = bool(obj.success)
        return ans

    def best(self, seeds, offset=0.0, scale=None):
        fits = [self.fit(p, offset, scale) for p in seeds]
        return min((r for r in fits if r["success"]), key=lambda a: a["chi"])


def proposed():
    shapes = {}
    for a in candidates():
        shapes["Gaia " + a["window"]] = (
            float(a["grid_day"]),
            float(a["ecc"]),
            float(a["phase"]),
            np.array([float(a[x]) for x in "AFBG"]),
        )
    grid = read("results/scr_periods.csv")
    for stat in ["gain", "score"]:
        a = max(grid, key=lambda r: float(r[stat]))
        shapes["joint " + stat] = (float(a["day"]), 0.0, 0.0, coefficients(a, stat))
    return shapes


def evaluate(label, rows, shapes, **kw):
    m = Visual(rows, **kw)
    base = m.best([SEEDS[i] for i in (0, 1, 3, 4, 6, 8)])
    p, e, tp = base["theta"]
    out = []
    for name, shape in shapes.items():
        z = m.proposal(shape)
        seeds = [base["theta"], SEEDS[1], SEEDS[3]]
        unit = m.best(seeds, offset=z)
        opt = m.best(seeds, scale=z)
        if opt["chi"] > min(base["chi"], unit["chi"]) + 0.0001:
            opt = m.best(seeds + [unit["theta"]], scale=z)
        out.append(
            dict(
                sample=label,
                model=name,
                day=shape[0],
                n=m.m.n,
                period_yr=p,
                e=e,
                tp=tp,
                axis_mas=np.linalg.norm(base["b"].reshape(2, 2), 2),
                chi0=base["chi"],
                dof=2 * m.m.n - 7,
                chi1=unit["chi"],
                delta_fixed=unit["chi"] - base["chi"],
                scale=opt["b"][-1],
                sigma_scale=opt["sigma"],
                gain_scale=base["chi"] - opt["chi"],
                fixed_period_yr=unit["theta"][0],
                fit_period_yr=opt["theta"][0],
            )
        )
    print(
        label,
        len(rows),
        round(p, 2),
        round(base["chi"], 2),
        *[round(a["delta_fixed"], 2) for a in out],
        flush=True
    )
    return out


def main():
    rows = records()
    shapes = proposed()
    result = evaluate("all images", rows, shapes)
    for name, opt in [
        ("errors doubled", dict(floor=2.0)),
        ("independent plates", dict(independent=True)),
        ("north minus", dict(plate="minus")),
        ("north plus", dict(plate="plus")),
    ]:
        result += evaluate(name, rows, shapes, **opt)
    result += evaluate("2011 and later", rows[4:], shapes)
    result += evaluate("omit 2005", rows[2:], shapes)
    save("results/scr_visual.csv", result)
    drop = []
    for i, z in enumerate(rows):
        drop += evaluate(z["date"], rows[:i] + rows[i + 1 :], {"Gaia short": shapes["Gaia short"]})
    save("results/scr_visual_drop.csv", drop)


if __name__ == "__main__":
    main()
