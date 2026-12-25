"""Profile the companion mass at a specified period allowing for stellar mass errors."""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from five_model import INPUT, OUT, HOST, MODES, System, DAYS, derive
from profiles import Fixed, max_velocity
from search import polish, scale
from posterior import write


class VariableHost(Fixed):
    def __init__(self, s, period, mass):
        super().__init__(s, period, mass)
        self.mu, self.sigma = HOST[s.hd]
        self.sx = scale(s)[4]
        self.center = s.start[4]

    def coordinates(self, x):
        z = x.copy()
        if self.period:
            z[:, 0] = np.log(self.period)
        a = (x[:, 4] - self.center) / self.sx
        star = self.mu + a * self.sigma
        e = np.sum(z[:, 1:3] * z[:, 1:3], axis=1)
        v = max_velocity(np.exp(z[:, 0]), np.clip(e, 0.0, 0.999), self.mass, np.maximum(0.1, star))
        z[:, 4] = np.log(v / np.cosh(z[:, 5]))
        return z, star, a

    def density(self, x):
        z, h, a = self.coordinates(x)
        p, w = self.s.decode(z)
        good = np.isfinite(w) & (h > 0.1) & (abs(a) < 6.0)
        q = np.full(len(x), -np.inf)
        if good.any():
            q[good] = self.s.evaluate(p[good])[:, :2].sum(1) - 0.5 * a[good] ** 2
        return q

    def anchor(self, x):
        v = super().start(x)
        v[4] = self.center
        return v


def compute(lib, profiles, out):
    df = pd.read_table(profiles)
    results = []
    for a in df.itertuples():
        if a.condition not in ("catalogue_period_mass", "GAPS_period_mass", "ten_jupiters"):
            continue
        if a.mode not in ("joint", "gaps"):
            continue
        s = System(a.hd, lib, **MODES[a.mode])
        f = VariableHost(s, None if a.condition == "ten_jupiters" else a.years * DAYS, a.mj)
        seeds = [
            np.array(b["x"])
            for b in json.loads(
                (INPUT / ("modes5gaps.json" if a.mode == "gaps" else "modes5.json")).read_text()
            )
            if b["hd"] == a.hd
        ]
        if a.hd == 204313:
            for sign in [-1.0, 1.0]:
                w = seeds[0].copy()
                w[5] = sign * 3.2
                w[6] = np.deg2rad(257.891)
                seeds.append(w)
        best = []
        for x in seeds:
            z = f.anchor(x)
            w = polish(f, z)
            y = f.density(w[None])[0]
            if np.isfinite(y):
                best.append((y, w))
        top, x = max(best, key=lambda r: r[0])
        z, star, ns = f.coordinates(x[None])
        p = s.decode(z)[0]
        v = derive(p, star)
        np.testing.assert_allclose(a.mj, v["mj"][0], rtol=1.0e-7)
        initial = a.score + a.difference
        row = dict(
            hd=a.hd,
            mode=a.mode,
            condition=a.condition,
            trials=len(best),
            repeat=sum(top - q[0] < 0.1 for q in best),
            fixed_star=a.difference,
            difference=initial - top,
            score=top,
            stellar=star[0],
            deviation=ns[0],
            years=p[0, 0] / DAYS,
            mj=v["mj"][0],
            e=p[0, 1],
            inclination=v["inclination"][0],
        )
        results.append(row)
        print(
            a.hd,
            a.mode,
            a.condition,
            np.round([a.difference, initial - top, star[0], ns[0]], 4),
            flush=True,
        )
    write(results, "stellar_profile", out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUT)
    p.add_argument("--profiles", type=Path, default=OUT / "profiles.tsv")
    p.add_argument("--lib", type=Path, required=True)
    compute(**vars(p.parse_args()))
