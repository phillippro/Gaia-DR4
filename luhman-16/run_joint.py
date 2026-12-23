"""Reproduce the Luhman 16 DR4 + relative HST experiment from the project folder."""
import argparse
import json
from pathlib import Path
import platform

import numpy as np
import pandas as pd

from observations import (IDS, HST_URL, YEAR, digest, read_ccds, gaia_visits,
                          hst_table, hst_visits)
from orbit import Model, TARGET, describe, fit, relative
from search import HOSTS, Scan


def rms(x):
    return float(np.sqrt(np.mean(np.asarray(x)**2)))


def alignment(gaia_fit, table):
    east, north = relative(gaia_fit.p, table.year.to_numpy())
    points = table.assign(pred_east=east, pred_north=north)
    distance = np.hypot(table.east-east, table.north-north)
    reverse = np.hypot(table.east+east, table.north+north)
    result = dict(n=len(points), rms_mas=rms(distance), opposite_rms_mas=rms(reverse),
                  closer=int((distance < reverse).sum()))
    if result["closer"] != len(points):
        raise ValueError(f"Recheck Gaia and HST component identities: {result}")
    return result, points.assign(distance=distance, opposite=reverse)


def hst_only(hst):
    """Short arc control. A relative time series alone cannot identify the host."""
    result = {}
    for degree in (3, 4):
        t = hst.year.to_numpy() - hst.year.mean()
        phi = t * (2*np.pi*YEAR / TARGET)
        trend = np.vander(t, degree+1)
        wave = np.column_stack((np.cos(phi), np.sin(phi)))
        scores = {}
        for axis in ("east", "north"):
            mask = hst.axis.to_numpy() == axis
            sig = hst.sig.to_numpy()[mask]
            y = hst.y.to_numpy()[mask] / sig

            def rss(X):
                design = X[mask] / sig[:, None]
                p, _, rank, _ = np.linalg.lstsq(design, y, rcond=None)
                if rank < X.shape[1]:
                    raise ValueError("Insufficient HST epochs")
                return np.sum((y - design @ p)**2)

            scores[axis] = rss(trend) - rss(np.column_stack((trend, wave)))
        result[f"degree_{degree}"] = dict(**scores, total=sum(scores.values()))
    return result


def audit(ccds, model, null, out):
    # Evaluate every CCD on the same fitted orbit, including unused points.
    raw = Model(ccds.assign(sig=ccds.err))
    c = ccds.assign(residual=raw.y-raw.predict(null.p))
    d = model.rows.assign(residual=null.residual, inlier=null.good)
    c = c.merge(d[["host", "transit", "inlier"]], on=["host", "transit"], how="left",
                validate="many_to_one")
    c["retained"] = c.used & c.inlier.notna()
    c.to_csv(out/"ccd_audit.csv", index=False)
    counts = {}
    for host, sid in IDS.items():
        x = c[c.host == host]
        y = x[x.retained]
        z = y[y.inlier >= .5]
        largest = y.groupby("transit").residual.apply(lambda r: (r**2).sum())
        idx = largest.idxmax()
        visit = y[y.transit == idx]
        counts[host] = dict(source_id=sid, finite=len(x), used=int(x.used.sum()),
                            retained=len(y), visits=y.transit.nunique(),
                            multipeak_visits=y[y.multipeak].transit.nunique(),
                            blended_visits=y[y.blended].transit.nunique(),
                            downweighted_visits=y.transit.nunique()-z.transit.nunique(),
                            rms_all_ccds_mas=rms(y.residual), rms_inlier_visits_mas=rms(z.residual),
                            largest_transit=idx, largest_n=len(visit),
                            largest_median_mas=float(visit.residual.median()),
                            largest_ss_fraction=float(largest.max()/largest.sum()),
                            rms_excluding_largest_mas=rms(y[y.transit != idx].residual))
    return counts


def clipping(rows, initial, sigma):
    keep = np.ones(len(rows), dtype=bool)
    current = initial
    for _ in range(5):
        sub = rows[keep]
        jitter = sub.host.map(current.jitter).to_numpy()
        bad = abs(current.residual) > sigma * np.hypot(sub.sig.to_numpy(), jitter)
        if not bad.any() and current is not initial:
            return sub
        keep[np.flatnonzero(keep)[bad]] = False
        current = fit(Model(rows[keep]), robust=False, start=current)
    raise RuntimeError(f"{sigma} sigma visit clipping did not converge")


def refit(model, null, name, robust, period=TARGET):
    results = {}
    for h in HOSTS:
        alt = fit(model, robust, start=null, extra=model.wave(h, period))
        if alt.ll < null.ll - 1e-5:
            raise RuntimeError(f"Nested model failed at {name}, {period} d, {h}")
        major = np.linalg.svd(alt.p[-4:].reshape(2, 2), compute_uv=False)[0]
        results[h] = dict(twice_delta_lnL=2*(alt.ll-null.ll), alpha_mas=major,
                          coefficients=alt.p[-4:].tolist())
    return results


def summarize(model, null, name, robust):
    info = describe(null.p)
    info.update(n_visits={h: len(i)//(2 if h == "H" else 1) for h, i in model.groups.items()},
                jitter_mas=null.jitter, lnL=null.ll, fit_parameters=null.p.tolist(),
                downweighted_rows=int((null.good < .5).sum()),
                target=refit(model, null, name, robust))
    return info


def season_checks(rows, start):
    checks = []
    for year in np.unique(rows.year.astype(int)):
        subset = rows[rows.year.astype(int) != year]
        model = Model(subset)
        null = fit(model, start=start)
        target = refit(model, null, "season", True)
        checks.append(dict(omitted=int(year), **describe(null.p),
                           **{f"gain_{h}": target[h]["twice_delta_lnL"] for h in HOSTS}))
    return pd.DataFrame(checks)


def analyze(args):
    folder, out = args.data, args.out
    out.mkdir(parents=True, exist_ok=True)
    ccds = read_ccds(folder)
    gaia = gaia_visits(ccds)
    table = hst_table(folder, args.offline)
    hst = hst_visits(table)
    joint = pd.concat([gaia, hst], ignore_index=True)
    result = dict(evidence_type="observed astrometry and conditional simulations", seed=args.seed,
                  target_days=TARGET, null_draws=args.nulls, draws_per_cell=args.trials,
                  hst_url=HST_URL, fits={})
    m = Model(gaia)
    base = fit(m)
    result["hst_only"] = {band: hst_only(hst_visits(table, band)) for band in ("F814W", "F606W")}
    result["alignment"], comparison = alignment(base, table)
    comparison.to_csv(out/"alignment.csv", index=False)
    result["ccd_audit"] = audit(ccds, m, base, out)
    result["paired_visits"] = len(gaia) - gaia.block.nunique()
    print("Gaia-only prediction vs HST", result["alignment"], flush=True)

    cases = {"gaia": (gaia, True), "joint": (joint, True),
             "joint_drift": (joint, True),
             "gaia_gaussian": (gaia, False),
             "gaia_unflagged": (gaia_visits(ccds, clean=True), True),
             "joint_F606W": (pd.concat([gaia, hst_visits(table, "F606W")], ignore_index=True), True)}
    for cut in (4, 5):
        cases[f"gaia_clip{cut}"] = clipping(gaia, base, cut), False
    # Independent null streams per noise law, identical geometry and matched
    # Gaia block draws across instruments for the recovery comparison.
    seeds = np.random.SeedSequence(args.seed).spawn(7)
    for name, (rows, robust) in cases.items():
        model = Model(rows, frame_drift=name == "joint_drift")
        null = base if name == "gaia" else fit(model, robust)
        info = summarize(model, null, name, robust)
        result["fits"][name] = info
        print("binary", name, "q", round(info["q_BA"], 4), "target 2 dlnL",
              [round(info["target"][h]["twice_delta_lnL"], 3) for h in HOSTS], flush=True)
        if name not in ("gaia", "joint"):
            continue
        rows.assign(residual=null.residual, inlier=null.good, weight=null.weight).to_csv(
            out/f"{name}_visits.csv", index=False)
        scan = Scan(model, null)
        scan.table().to_csv(out/f"{name}_periods.csv", index=False)
        for k, suffix in enumerate(("", "_gaussian")):
            prefix = name + suffix
            rng = np.random.default_rng(seeds[2*k+int(name == "joint")])
            best, draws = scan.calibrate(rng, args.nulls, gaussian=bool(k))
            info["search"+suffix] = best
            if not k:
                best["nonlinear_refits"] = refit(model, null, name, True, best["period_d"])
                best["target_gain"] = dict(zip(HOSTS, scan.score[:, scan.period == TARGET].ravel()))
            draws.to_csv(out/f"{prefix}_null.csv", index=False)
            summary, trials = scan.inject(seeds[4:], args.trials, best["threshold_99"], gaussian=bool(k))
            summary.to_csv(out/f"{prefix}_recovery.csv", index=False)
            trials.to_csv(out/f"{prefix}_injections.csv", index=False)
            print("null simulation", prefix, "best", best["period_d"], "global tail", best["global_tail"], flush=True)
        if name == "joint":
            season_checks(rows, null).to_csv(out/"seasons.csv", index=False)

    import fitz
    import scipy
    result["versions"] = dict(python=platform.python_version(), numpy=np.__version__,
                              pandas=pd.__version__, scipy=scipy.__version__, pymupdf=fitz.VersionBind)
    sources = [folder/f"{kind}_{sid}.csv" for sid in IDS.values() for kind in ("epoch", "ccd")]
    sources += [folder/"bedin2017.pdf"]
    result["input_sha256"] = {f.name: digest(f) for f in sources}
    result["archive"] = [json.loads(p.read_text()) for p in sorted((folder/"cache").glob("*.json"))
                         if p.name.startswith(("gaia-", "epoch_"+IDS["A"], "epoch_"+IDS["B"]))]
    project = Path(__file__).resolve().parent
    scripts = [project/f for f in ("../archive.py", "run_joint.py", "observations.py",
                                   "search.py", "orbit.py")]
    result["code_sha256"] = {f.name: digest(f) for f in scripts}
    (out/"summary.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data", type=Path, default=Path("observed"))
    parser.add_argument("--out", type=Path, default=Path("joint_fit"))
    parser.add_argument("--offline", action="store_true", help="Require the cached HST PDF")
    parser.add_argument("--seed", type=int, default=21448)
    parser.add_argument("--nulls", type=int, default=10000)
    parser.add_argument("--trials", type=int, default=300)
    options = parser.parse_args()
    if options.nulls < 100 or options.trials < 1:
        parser.error("Use at least 100 null trials and one recovery trial per cell")
    analyze(options)
