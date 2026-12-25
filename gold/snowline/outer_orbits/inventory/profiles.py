"""Refit selected literature hypotheses. These are local likelihood comparisons."""
import argparse
from pathlib import Path
import json
import numpy as np
import pandas as pd

from five_model import HERE, INPUT, OUT, TAU, DAYS, HOST, GM_SUN, MODES, System, derive
from kepler_fit import MJ
from search import polish, center_on
from posterior import write


def max_velocity(period, e, mass, star):
    m = mass / MJ
    return (
        np.cbrt(TAU * GM_SUN / (period * 86400.0))
        * m
        / (star + m) ** (2.0 / 3.0)
        / np.sqrt(1.0 - e ** 2)
    )


class Fixed:
    def __init__(self, s, period=None, mass=None, side=0):
        self.s = s
        self.period = period
        self.mass = mass
        self.side = side
        self.__dict__.update(hd=s.hd, k=s.k, n=s.n, count=s.count, nrv=s.nrv, binary=s.binary)

    def enforce(self, x):
        z = x.copy()
        if self.side:
            z[:, -1] = self.side * abs(z[:, -1])
        if self.period:
            z[:, 0] = np.log(self.period)
        if self.mass:
            e = np.sum(z[:, 1:3] ** 2, axis=1)
            vmax = max_velocity(
                np.exp(z[:, 0]), np.clip(e, 0.0, 0.999), self.mass, HOST[self.hd][0]
            )
            z[:, 4] = np.log(vmax / np.cosh(z[:, 5]))
        return z

    def density(self, x):
        # Use the log integrated likelihood. Do not apply a density Jacobian
        # for the orbital coordinates to a fixed-orbit comparison.
        z = self.enforce(x)
        p, w = self.s.decode(z)
        good = np.isfinite(w)
        if good.any():
            w[good] = self.s.evaluate(p[good])[:, :2].sum(1)
        return w

    def start(self, x):
        v = np.array(x)
        if self.mass:
            k = np.exp(v[4])
            days = self.period or np.exp(v[0])
            maxk = max_velocity(days, v[1] ** 2 + v[2] ** 2, self.mass, HOST[self.hd][0])
            v[5] = np.copysign(np.arccosh(1.0 / min(0.994, k / maxk)), v[5])
        return self.enforce(v[None])[0]


def fit(s, tag, settings, variants):
    records = []
    for label, period, mass, side in variants:
        obj = Fixed(s, period, mass, side)
        trials = []
        for j, x in enumerate(settings):
            x = obj.start(x)
            if not np.isfinite(obj.density(x[None])[0]):
                continue
            w = polish(obj, x)
            best = obj.enforce(w[None])
            score = obj.density(best)[0]
            if np.isfinite(score):
                trials.append((score, best[0], j))
        if not trials:
            raise ArithmeticError((s.hd, tag, label))
        score, q, j = max(trials, key=lambda a: a[0])
        p = s.decode(q[None])[0]
        out = s.evaluate(p)[0]
        m = derive(p, np.array([HOST[s.hd][0]]))
        r = dict(
            hd=s.hd,
            mode=tag,
            condition=label,
            seed=j,
            trials=len(trials),
            score=score,
            best_repeat=sum(abs(v[0] - score) < 0.1 for v in trials),
            years=m["period_yr"][0],
            e=p[0, 1],
            mj=m["mj"][0],
            au=m["au"][0],
            inclination=m["inclination"][0],
            node=np.rad2deg(p[0, 6]) % 360.0,
            K=p[0, 4],
            q_hip=out[16],
            ll_rv=out[0],
            ll_sky=out[1],
            jitter=p[0, 14],
        )
        if s.binary:
            r["z"] = q[-1] * s.los[-1]
        if mass:
            np.testing.assert_allclose(r["mj"], mass, atol=1.0e-7)
        if period:
            np.testing.assert_allclose(p[0, 0], period, atol=1.0e-6)
        records.append(r)
        print(
            s.hd,
            tag,
            label,
            r["best_repeat"],
            np.round([score, r["years"], r["e"], r["mj"], r["inclination"]], 4),
            flush=True,
        )
    peak = max(r["score"] for r in records)
    for r in records:
        r["difference"] = peak - r["score"]
    return records


def run(lib, out, stars, searchdir):
    cui = pd.read_table(HERE.parents[1] / "selection/results/cui_orbits.tsv")
    all_results = []
    for hd in stars:
        q = cui[
            (cui.host == f"HD{hd}")
            & (cui.au >= 5.0)
            & (cui.au < 20.0)
            & (cui.mass >= 10.0)
            & (cui.mass < 20.0)
        ].iloc[0]
        variants = [
            ("free", None, None, 0),
            ("catalogue_period", q.years * DAYS, None, 0),
            ("catalogue_period_mass", q.years * DAYS, q.mass, 0),
        ]
        modes = ["joint"]
        if hd == 72659:
            modes.append("gaps")
            variants += [
                ("GAPS_period", 97.1 * DAYS, None, 0),
                ("GAPS_period_mass", 97.1 * DAYS, 19.4, 0),
            ]
        if hd == 204313:
            variants += [("ten_jupiters", None, 10.0, 0)]
        if hd == 142:
            modes.extend(["slow_binary", "fast_binary"])
            variants += [("behind", None, None, 1), ("in_front", None, None, -1)]
        for tag in modes:
            s = System(hd, lib, **MODES[tag])
            file = {"gaps": "modes5gaps", "joint": "modes5"}.get(tag, "modes5pair")
            rows = json.loads((searchdir / (file + ".json")).read_text())
            seeds = [np.array(a["x"]) for a in rows if a["hd"] == hd and a["mode"] == tag]
            if hd == 142:
                joint = json.loads((searchdir / "modes5.json").read_text())
                for sign in (1.0, -1.0):
                    w = np.array(
                        max([a for a in joint if a["hd"] == hd], key=lambda a: a["l"])["x"]
                    )
                    w[-1] = sign * min(0.98, 85.0 / s.los[-1])
                    seeds.append(w)
            if hd == 204313:
                for sign in [-1.0, 1.0]:
                    w = seeds[0].copy()
                    w[5] = sign * 3.2
                    w[6] = np.deg2rad(257.891)
                    seeds.append(w)
            all_results.extend(fit(s, tag, seeds, variants))
            write(all_results, "profiles", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--stars", type=int, nargs="+", default=[204313, 142, 72659, 62364, 156279])
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--searchdir", type=Path, default=INPUT)
    run(**vars(p.parse_args()))
