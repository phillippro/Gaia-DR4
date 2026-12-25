"""Hold out the independent FORS2 coordinates, then refit and repeat both searches.

Use the component perpendicular to the parallactic direction. A masked row
keeps the paired imaging layout compatible with the original two-host scan.
Its datum, design, orbital template and weight in every test are exactly zero.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import chi2

from indi_envelope import detailed
from indi_follow import make, measure, search, visits
from indi_primary import ACAT, Triple, gain_at, geometry
from indi_timing import standard, timings
from inventory import read, save
from satellite import jacobian, template

TAG = "FORS2 projected"


class Projected(Triple):
    def __init__(self, added, optical, kind="projected", scale=1.0, gaia=False):
        g, n = timings(read("results/indi_naco_log.csv"))
        if gaia:
            n = n.iloc[:0]
            added = []
        rows = [measure(r) for r in added]
        for r in optical:
            s = scale * float(r["uncertainty"])
            # The intermediate positive scale is replaced by the signed
            # cross-zenith measurement below.
            rows.append(
                dict(
                    instrument=TAG,
                    year=float(r["year"]),
                    pa=float(r["axis_pa"]),
                    rho=1.0,
                    srho=s / 1000.0,
                    spa=np.rad2deg(s / 1000.0),
                    width_d=float(r["width_d"]),
                )
            )
        n = (
            pd.concat([n, pd.DataFrame(rows)], ignore_index=True)
            .sort_values("year")
            .reset_index(drop=True)
        )
        super().__init__(standard(), g, n, float(ACAT["parallax"]) * geometry())
        self.cross = self.ng + np.flatnonzero((n.instrument == TAG).to_numpy())
        self.empty = self.cross + len(n)
        for i, r in zip(self.cross, optical):
            assert abs(self.year[i] - float(r["year"])) < 1.0e-9
            assert (
                abs(self.u[i] - float(r["u"])) < 1.0e-9 and abs(self.v[i] - float(r["v"])) < 1.0e-9
            )
            self.y[i] = float(r[kind])
        self.u[self.empty] = self.v[self.empty] = self.y[self.empty] = 0.0
        self.sigma[self.empty] = 1.0
        assert not self.base[self.empty].any()

    def whiten(self, arr):
        q = super().whiten(arr)
        q[self.empty] = 0.0
        return q

    def fit(self, *args, **kwargs):
        f = super().fit(*args, **kwargs)
        f.dof -= len(self.empty)
        assert np.all(f.white[self.empty] == 0.0)
        return f


def forecasts(old, new, fit0, ob, host="", period=None):
    j = new.cross
    if host:
        X = template(old, host, period)[0]
        F = template(new, host, period)[0]
        fit = old.fit(fit0.p, extra=X)
        p = fit.p[:-4]
        correction = F @ fit.p[-4:]
        A = np.column_stack((jacobian(old, p), old.whiten(X)))
        B = np.column_stack((jacobian(new, p), new.whiten(F)))[j]
    else:
        fit = fit0
        p = fit.p
        correction = 0.0
        A = jacobian(old, p)
        B = jacobian(new, p)[j]
    pred = (new.predict(p) + correction)[j]
    diff = new.y[j] - pred
    z = diff / new.sigma[j]
    C = np.eye(len(j)) + B @ np.linalg.solve(A.T @ A, B.T)
    chi = z @ np.linalg.solve(C, z)
    loss = chi + np.linalg.slogdet(C)[1]
    vals = []
    for k, r in enumerate(ob):
        se = new.sigma[j[k]] * np.sqrt(C[k, k])
        vals.append(
            dict(
                date=r["date"],
                projected=r["projected"],
                prediction=pred[k],
                difference=diff[k],
                sigma=se,
                residual=diff[k] / se,
                published_naco=r["published_naco"],
            )
        )
    return (
        dict(
            n=len(z),
            chi2_pred=chi,
            p_pred=chi2.sf(chi, len(j)),
            logdet=loss - chi,
            loss=loss,
            old_gain=fit0.white @ fit0.white - fit.white @ fit.white,
            max_z=max(abs(z) / np.sqrt(np.diag(C))),
        ),
        vals,
    )


def variants(added, rows, base, probes, out, full=True):
    states = [
        ("all", rows, {}),
        ("twice FORS2 errors", rows, dict(scale=2.0)),
        ("half FORS2 errors", rows, dict(scale=0.5)),
        ("fixed flux", rows, dict(kind="fixed_proj")),
        ("smaller aperture", rows, dict(kind="wing_proj")),
        ("separate dates", [r for r in rows if r["published_naco"] == "False"], {}),
        ("Gaia and FORS2", rows, dict(gaia=True)),
    ]
    fits = []
    gains = []
    contour = []
    curves = []
    for key, ob, kw in states:
        if not ob:
            continue
        model = Projected(added, ob, **kw)
        f = model.fit(base.p[:4])
        fits.append(
            dict(model=key, n_fors=len(ob), n_other_images=len(model.n) - len(ob), **f.summary())
        )
        for q in probes:
            gains.append(dict(model=key, **q, gain=gain_at(model, f, q["period"], q["host"])))
        if key == "all" or (
            full
            and key
            in ("Gaia and FORS2", "twice FORS2 errors", "half FORS2 errors", "separate dates")
        ):
            contour += detailed(model, key, [20.0, 30.0, 60.0, 100.0, 180.0], curves)
    save(out / "fors_binary.csv", fits)
    save(out / "fors_variants.csv", gains)
    save(out / "fors_bounds.csv", contour)


def run(pilot=False):
    root = Path("scratch" if pilot else "results")
    added = visits(root / "indi_extra.csv")
    optical = [r for r in read(root / "fors_epochs.csv") if r["accepted"] == "True"]
    assert optical and [r["date"] for r in optical] == sorted(set(r["date"] for r in optical))
    before = make(added)
    m = Projected(added, optical)
    fit0 = before.fit()
    fit = m.fit(fit0.p[:4])
    print("Binary without and with FORS2", fit0.summary(), fit.summary(), flush=True)
    tests = []
    for r in read("results/indi_timing_scan.csv"):
        if r["noise"] == "wild":
            tests.append(
                dict(origin="ESO timing", lo=r["lo"], host=r["host"], period=float(r["grid_day"]))
            )
    if not pilot:
        for r in read("results/indi_new_search.csv"):
            if r["noise"] == "wild":
                tests.append(
                    dict(origin="new NACO", lo=r["lo"], host=r["host"], period=float(r["period"]))
                )
    rows = []
    checks = []
    for q in [dict(origin="binary", lo="", host="", period=None)] + tests:
        a, b = forecasts(before, m, fit0, optical, q["host"], q["period"])
        if not q["host"]:
            null = a
        rows.extend([{**q, **r} for r in b])
        gain = gain_at(m, fit, q["period"], q["host"]) if q["host"] else 0.0
        checks.append(
            dict(
                **q,
                **a,
                change_chi2=a["chi2_pred"] - null["chi2_pred"],
                change_loss=a["loss"] - null["loss"],
                gain=gain
            )
        )
        print(
            q["host"], q["period"], "loss", round(a["loss"], 3), "gain", round(gain, 3), flush=True
        )
    save(root / "fors_predictions.csv", rows)
    save(root / "fors_checks.csv", checks)
    variants(added, optical, fit, tests, root, not pilot)
    if not pilot:
        search(m, fit, root, prefix="fors", seed=708049)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    run(p.parse_args().pilot)
