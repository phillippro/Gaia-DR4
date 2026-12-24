"""Calibrate the fixed-RV orientation search at the actual HD 4113 scan epochs."""
import argparse
import csv
import hashlib
import json
import platform
from pathlib import Path

import astropy
import numpy as np
import scipy
from scipy.stats import beta

from orbit import (INCL, NODE, PILOT, FENG, CHEETHAM, SOURCE, URL, Search, coefficients,
                   read_epoch)

TRUTHS = (6.5, 20, 33.5, 60, 90, 120, 146.5, 160, 173.5)
# label, total extra noise (uas), shared in simulation, shared in fitted covariance
CASES = (("independent30", 30, False, False), ("shared30", 30, True, True),
         ("ignored30", 30, True, False), ("independent60", 60, False, False),
         ("independent100", 100, False, False))


def write_table(path, rows):
    with path.open("w", newline="") as file:
        writer = csv.DictWriter(file, fieldnames=rows[0].keys(), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def intervals(delta, limit=3.84):
    selected = np.flatnonzero(delta <= limit)
    groups = np.split(selected, np.flatnonzero(np.diff(selected) > 1)+1)
    return [[float(INCL[g[0]]), float(INCL[g[-1]])] for g in groups]


def tail(gains, observed):
    n = len(gains)
    count = int(np.sum(gains >= observed))
    # Two-sided exact binomial interval for Monte Carlo sampling error only.
    low = beta.ppf(.025, count, n-count+1) if count else 0.
    high = beta.ppf(.975, count+1, n-count) if count < n else 1.
    return dict(trials=n, exceedances=count, rate=count/n, mc95=[low, high],
                at_least_14p8=int(np.sum(gains >= 14.8)),
                gain99=float(np.quantile(gains, .99)))


def simulate(fit, d, Z, cov, rng, n_null, n_inj):
    # Linearity lets us apply the entire simulated transit noise and the sky
    # orbit of C directly in the four-dimensional projected space.
    noise_map = fit.compress @ np.linalg.cholesky(cov)
    baseline = fit.compress @ d.outer

    def draws(n):
        return baseline + rng.standard_normal((n, len(d.y))) @ noise_map.T

    gains = fit.nearest(draws(n_null))[0]
    threshold = np.quantile(gains, .99)
    results = []
    for inc in TRUTHS:
        nodes = rng.uniform(0, 360, n_inj)
        signals = coefficients(inc, nodes) @ (fit.compress @ Z).T
        gain, i, o, delta = fit.nearest(draws(n_inj) + signals, inc)
        # Geometric angular error of the directed pole, including node wrapping.
        a, b, diff = np.deg2rad(inc), np.deg2rad(i), np.deg2rad(o-nodes)
        dot = np.cos(a)*np.cos(b) + np.sin(a)*np.sin(b)*np.cos(diff)
        results.append(dict(i_deg=inc, trials=n_inj, power_1pct=np.mean(gain >= threshold),
                            within_10deg=np.mean(abs(i-inc) <= 10),
                            pole_within_15deg=np.mean(dot >= np.cos(np.deg2rad(15))),
                            median_i_deg=np.median(i), coverage=np.mean(delta <= 3.84),
                            false_rejection=np.mean(delta > 3.84), delta95=np.quantile(delta, .95)))
    return gains, results


def wild_null(fit, d, rng, n):
    # HC2-adjusted restricted residuals. One random sign per observing group.
    hat = d.X @ fit.fit
    residual = (d.y - hat @ d.y)/np.sqrt(1 - np.diag(hat))
    signs = rng.choice([-1., 1.], size=(n, d.group.max()+1))
    grouped = np.eye(d.group.max()+1)[d.group]
    scores = signs @ (fit.compress @ (residual[:, None] * grouped)).T
    return fit.nearest(scores)[0]


def diagnostic_fits(d, Z, out):
    rows = []
    cov = d.covariance(30)
    for label, group in (("year", d.year), ("visit", d.group)):
        for k in np.unique(group):
            keep = group != k
            fit = Search(d.X[keep], Z[keep], cov[keep][:, keep])
            r, _, _ = fit.profile(d.y[keep])
            rows.append(dict(omit=label, value=k, first_jyear=2010+d.day[~keep].min()/365.25,
                             n_removed=sum(~keep), i_deg=r["i_deg"], node_deg=r["node_deg"],
                             gain=r["gain"], penalty_6p5=r["penalty_6p5"]))
    write_table(out / "holdouts.tsv", rows)
    fits = {}
    for label, orbit in [("hybrid_tdb", PILOT), ("feng_tdb", FENG), ("cheetham_M0_tdb", CHEETHAM)]:
        fit = Search(d.X, d.basis(orbit, legacy=False), cov)
        fits[label] = fit.profile(d.y)[0]
    keep = d.gates == "4"
    fits["pure_gate4"] = Search(d.X[keep], Z[keep], cov[keep][:, keep]).profile(d.y[keep])[0]
    return fits


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--epoch", type=Path, default=Path("work/epoch.xml"))
    parser.add_argument("--out", type=Path, default=Path("work/run"))
    parser.add_argument("--null", type=int, default=100000)
    parser.add_argument("--inject", type=int, default=5000, help="trials per inclination and noise case")
    parser.add_argument("--seed", type=int, default=4113)
    args = parser.parse_args()
    if args.null < 1 or args.inject < 1:
        parser.error("Trial counts must be positive")
    d = read_epoch(args.epoch)
    Z = d.basis()
    out = args.out
    out.mkdir(exist_ok=True, parents=True)
    info = dict(source_id=str(SOURCE), archive_url=URL,
                sha256=hashlib.sha256(args.epoch.read_bytes()).hexdigest(),
                python=platform.python_version(), numpy=np.__version__, scipy=scipy.__version__,
                astropy=astropy.__version__, seed=args.seed, null=args.null, per_inclination=args.inject,
                n_ccd=int(d.counts.sum()), n_transit=len(d.y), n_visit=int(d.group.max()+1),
                n_grid=len(INCL)*len(NODE), sensitivity=diagnostic_fits(d, Z, out))
    outputs = dict(metadata=info, observed={}, null={})
    rngs = [np.random.default_rng(s) for s in np.random.SeedSequence(args.seed).spawn(len(CASES)+1)]
    profiles, injections = dict(i_deg=INCL), []
    for (label, floor, gen_shared, fit_shared), rng in zip(CASES, rngs):
        fit = Search(d.X, Z, d.covariance(floor, fit_shared))
        r, delta, residual = fit.profile(d.y)
        r["reference_set_deg"] = intervals(delta)
        r["outer_only_residual_norm"] = float(np.linalg.norm(fit.residual @ d.outer))
        if gen_shared == fit_shared:
            outputs["observed"][label] = r
            profiles[label] = delta
        if label == "independent30":
            write_table(out / "residuals.tsv", [
                dict(transit_id=str(tid), jyear=2010+d.day[j]/365.25, group=d.group[j],
                     angle_deg=d.angle[j], gates=d.gates[j], n_ccd=d.counts[j],
                     colour=d.X[j, 5], sigma_uas=np.hypot(1000*d.err[j], 30),
                     resid_uas=1000*residual[j]) for j, tid in enumerate(d.ids)])
        gains, results = simulate(fit, d, Z, d.covariance(floor, gen_shared),
                                  rng, args.null, args.inject)
        outputs["null"][label] = dict(observed_gain=r["gain"], **tail(gains, r["gain"]))
        injections.extend(dict(case=label, **row) for row in results)
        print(label, outputs["null"][label], flush=True)
    fit = Search(d.X, Z, d.covariance(30))
    gain = outputs["observed"]["independent30"]["gain"]
    wild = wild_null(fit, d, rngs[-1], args.null)
    outputs["null"]["wild30"] = dict(observed_gain=gain, **tail(wild, gain))
    print("wild30", outputs["null"]["wild30"], flush=True)
    write_table(out / "recovery.tsv", injections)
    write_table(out / "profiles.tsv", [dict(zip(profiles, row)) for row in zip(*profiles.values())])
    (out / "summary.json").write_text(json.dumps(outputs, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
