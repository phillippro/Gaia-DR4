"""Held-out tests and an independent fit after adding calibrated NACO days.

Only previously unused dates enter as new data. The 32 known dates are
retained once each, with the observing window inferred from the ESO archive.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

from indi_bounds import Plates
from indi_primary import ACAT, Triple, gain_at, geometry
from indi_timing import standard, timings
from inventory import read, save
from satellite import HOSTS, YEAR, Scan, jacobian, refit, template

TAG = "NACO new"


def visits(path="results/indi_extra.csv", pilot=False):
    rows = [
        r
        for r in read(path)
        if r["adopt"] == "True" or (pilot and r["quality"] == "True" and r["control"] == "False")
    ]
    known = {r["date"] for r in read("input/indi_log.csv")}
    assert not set(r["date"] for r in rows) & known
    assert len(rows) > 0 and len(set(r["date"] for r in rows)) == len(rows)
    return rows


def measure(row, method="", factor=1.0):
    east, north = float(row[method + "east"]), float(row[method + "north"])
    rho = np.hypot(east, north)
    return dict(
        year=float(row["year"]),
        instrument=TAG,
        pa=np.rad2deg(np.arctan2(east, north)) % 360.0,
        rho=rho / 1000.0,
        srho=float(row["sigma_r"]) * factor / 1000.0,
        spa=np.rad2deg(float(row["sigma_t"]) * factor / rho),
        width_d=float(row["width_d"]),
    )


def make(added, method="", factor=1.0, seasonal=False, full=True, part=None):
    g, n = timings(read("results/indi_naco_log.csv"))
    if part == "gaia":
        n = n.iloc[0:0]
    if part == "published":
        n = n[n.instrument == "NACO"]
    if added:
        extra = pd.DataFrame([measure(r, method, factor) for r in added])
        n = pd.concat([n, extra], ignore_index=True).sort_values("year").reset_index(drop=True)
    if not full:
        from indi_model import Model

        return Model(g, n)
    if seasonal:
        n.loc[n.instrument == TAG, "instrument"] = "NACO"
    cls = Plates if seasonal else Triple
    return cls(standard(), g, n, float(ACAT["parallax"]) * geometry())


def indices(m):
    k = np.flatnonzero((m.n.instrument == TAG).to_numpy())
    return m.ng + np.r_[k, len(m.n) + k]


def predict(old, new, dates, fit0, host="", period=None):
    # Compute a prediction in the withheld rows at the solution of the older data.
    # The propagated covariance is conditional on the tested host and frequency.
    ii = indices(new)
    observed = new.y[ii]
    if not host:
        fit = fit0
        p = fit.p
        n = 0.0
        terms = [jacobian(old, p)]
        extended = [jacobian(new, p)]
    else:
        x = template(old, host, period)[0]
        z = template(new, host, period)[0]
        fit = old.fit(fit0.p, extra=x)
        p = fit.p[:-4]
        n = z @ fit.p[-4:]
        terms = [jacobian(old, p), old.whiten(x)]
        extended = [jacobian(new, p), new.whiten(z)]
    H = np.column_stack(terms)
    J = np.column_stack(extended)[ii]
    cov = np.eye(len(ii)) + J @ np.linalg.inv(H.T @ H) @ J.T
    prediction = (new.predict(p) + n)[ii]
    resid = observed - prediction
    e = resid / new.sigma[ii]
    dev = e @ np.linalg.solve(cov, e)
    logdet = np.linalg.slogdet(cov)[1]
    proj = dev + logdet
    group = len(dates)
    assert group * 2 == len(ii)
    table = []
    for j, row in enumerate(dates):
        a = j + group
        u = np.deg2rad(float(row["pa"]))
        R = np.array([[np.sin(u), np.cos(u)], [np.cos(u), -np.sin(u)]])
        east, north = R @ prediction[[j, a]]
        ke = np.sqrt(cov[j, j]) * new.sigma[ii[j]]
        kn = np.sqrt(cov[a, a]) * new.sigma[ii[a]]
        table.append(
            dict(
                date=row["date"],
                obs_e=row["east"],
                obs_n=row["north"],
                pred_e=east,
                pred_n=north,
                radial=resid[j],
                transverse=resid[a],
                total=np.hypot(resid[j], resid[a]),
                radial_se=ke,
                transverse_se=kn,
            )
        )
    return (
        dict(
            n=group,
            chi2_pred=dev,
            det_term=logdet,
            loss=proj,
            rms_mas=np.sqrt(np.sum(resid ** 2) / group),
            max_mas=max(d["total"] for d in table),
            old_gain=fit0.white @ fit0.white - fit.white @ fit.white,
        ),
        table,
    )


def held_out(added, folder):
    old = make([])
    new = make(added)
    ref = old.fit()
    fit = new.fit(ref.p)
    probes = [dict(source="wide orbit", host="", lo="", period=None)]
    for r in read("results/indi_timing_scan.csv"):
        if r["noise"] != "wild":
            continue
        for key, label in [
            ("grid_day", "ESO window peak"),
            ("previous_day", "published time peak"),
        ]:
            probes.append(dict(source=label, host=r["host"], lo=r["lo"], period=float(r[key])))
    dates = []
    scores = []
    baseline = None
    for probe in probes:
        h = probe["host"]
        p = probe["period"]
        row, detail = predict(old, new, added, ref, h, p)
        if baseline is None:
            baseline = row
        gain = 0.0
        if h:
            full = new.fit(fit.p, extra=template(new, h, p)[0])
            gain = fit.white @ fit.white - full.white @ full.white
        dates.extend([{**probe, **r} for r in detail])
        scores.append(
            dict(
                **probe,
                **row,
                change_chi2=row["chi2_pred"] - baseline["chi2_pred"],
                change_loss=row["loss"] - baseline["loss"],
                new_gain=gain
            )
        )
    save(folder / "indi_new_checks.csv", scores)
    save(folder / "indi_new_predictions.csv", dates)
    print(
        "Old peak tests",
        [
            (
                a["host"],
                round(a["period"] or 0.0, 4),
                round(a["change_chi2"], 3),
                round(a["new_gain"], 3),
            )
            for a in scores
        ],
        flush=True,
    )
    return probes[1:], new, fit


def compare(added, probes, folder):
    configs = [
        ("without extras", [], {}),
        ("calibrated", added, {}),
        ("two sources", added, dict(full=False)),
        ("seasonal plates", added, dict(seasonal=True)),
        ("twice new errors", added, dict(factor=2.0)),
        ("DR4 calibration", added, dict(method="dr4_")),
        ("Moffat", added, dict(method="core_")),
        ("no colour correction", added, dict(method="no_colour_")),
        ("constant plate", added, dict(method="flat_")),
    ]
    configs += [
        ("exclude " + r["date"], [q for q in added if q["date"] != r["date"]], {}) for r in added
    ]
    results = []
    extra = []
    for name, selected, options in configs:
        m = make(selected, **options)
        fit = m.fit()
        H = jacobian(m, fit.p)
        cov = np.linalg.inv(H.T @ H)
        results.append(
            dict(
                model=name,
                dates=len(m.n),
                period_se=np.sqrt(cov[0, 0]),
                q_se=np.sqrt(cov[3, 3]),
                **fit.summary()
            )
        )
        for h in HOSTS:
            for probe in probes:
                if h != probe["host"]:
                    continue
                extra.append(dict(model=name, **probe, gain=gain_at(m, fit, probe["period"], h)))
    save(folder / "indi_new_orbits.csv", results)
    save(folder / "indi_new_variants.csv", extra)


def search(new, fit, folder, prefix="indi_new", seed=127728):
    stats = []
    draws = []
    for lo, hi, sampling in [(10, 180, 6), (1, 300, 5)]:
        span = np.ptp(new.year) * YEAR
        p = 1.0 / np.linspace(
            1.0 / hi, 1.0 / lo, 1 + int(np.ceil(sampling * span * (1.0 / lo - 1.0 / hi)))
        )
        scan = Scan(new, fit, periods=p)
        best = []
        for i, host in enumerate(HOSTS):
            idx = scan.scores[i].argmax()
            nonlinear = refit(new, fit, host, p[idx])
            best.append(
                dict(host=host, lo=lo, hi=hi, period=p[idx], gain=scan.scores[i, idx], **nonlinear)
            )
        rng = np.random.default_rng(seed + lo)
        for noise in ("wild", "gaussian"):
            q, d = scan.calibrate(rng, 4095, noise)
            for row in best:
                h = row["host"]
                fap = q[h]["both_hosts_fap"]
                stats.append(
                    dict(
                        **row,
                        noise=noise,
                        nfreq=len(p),
                        threshold=q["threshold_99"],
                        p=fap,
                        above=(d.gain >= row["gain"]).sum(),
                        n=len(d)
                    )
                )
                print(
                    lo,
                    h,
                    noise,
                    round(row["period"], 5),
                    round(row["gain"], 3),
                    round(fap, 5),
                    flush=True,
                )
            for j, z in enumerate(d.itertuples()):
                draws.append(
                    dict(
                        lo=lo,
                        noise=noise,
                        draw=j + 1,
                        Ba=z.Ba,
                        Bb=z.Bb,
                        gain=z.gain,
                        host=z.host,
                        period=z.period_d,
                    )
                )
        del scan
        save(folder / (prefix + "_search.csv"), stats)
        save(folder / (prefix + "_null.csv"), draws)


def main(pilot):
    folder = Path("scratch" if pilot else "results")
    added = visits(folder / "indi_extra.csv", pilot)
    probes, new, fit = held_out(added, folder)
    compare(added, probes, folder)
    if not pilot:
        search(new, fit, folder)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--pilot", action="store_true")
    main(p.parse_args().pilot)
