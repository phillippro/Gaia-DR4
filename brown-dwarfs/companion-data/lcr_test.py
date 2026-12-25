"""One A minus B velocity per night. Never stack reductions of the same photons."""
import sys
from collections import defaultdict

import numpy as np
from astropy.time import Time

import luhman
from inventory import read, save
from lcr_rv import coadd, ingest, peak, resample
from orbits import JD, YR, projected


def intranight(partial):
    obs = ingest(partial)
    part = defaultdict(list)
    for r, x in obs:
        part[r["pair_id"]].append((r, x))
    pairs = []
    for key, block in sorted(part.items()):
        r = block[0][0]
        day = int(r["night"])
        contrib = []
        groups = resample(block)
        for i in range(1, 5):
            # Each position is based on both nods of one AB pair.
            two = [groups.get((day, i, h)) for h in "AB"]
            if not all(two) or len(two[0]) < 2:
                continue
            f, b = map(coadd, two)
            if f is None or b is None:
                continue
            q = peak(b, f)
            if q and q["r"] > 0.4:
                contrib.append(dict(chip=i, **q))
        if not contrib:
            continue
        tmp = [d["v"] for d in contrib]
        pairs.append(
            dict(
                pair_id=key,
                night=day,
                bjd_tdb=np.mean(list({r["frame"]: float(r["bjd_tdb"]) for r, _ in block}.values())),
                n=len(tmp),
                dv=np.median(tmp),
                scatter=np.std(tmp),
                **{"chip%d" % d["chip"]: d["v"] for d in contrib}
            )
        )
    return obs, pairs


def center(t):
    return Time(t, format="jd", scale="tdb").tcb.jd - JD


def timeseries(p, partial, dest):
    obs, pairs = intranight(partial)
    save(dest + "lcr_pairs.csv", pairs)
    tab = read(dest + "lcr_variants.csv")
    base = [r for r in tab if r["method"] == "main"]
    dates = [int(r["night"]) for r in base]
    assert sorted(dates) == dates
    n = np.array(dates)
    controls = {int(float(r["mjd"])): r for r in read("results/luhman_binary.csv")}
    tref = Time([float(r["mjd"]) for r in controls.values()], format="mjd", scale="utc").tcb.jd - JD
    binary = lambda t: projected(p[9:13], t, p[0] * YR, p[1], -p[2] / p[0], p[8])[0]
    sign = np.sign(
        np.median(np.array([float(r["predicted"]) for r in controls.values()]) / binary(tref))
    )
    assert (
        np.max(
            abs(sign * binary(tref) - np.array([float(r["predicted"]) for r in controls.values()]))
        )
        < 1.0e-7
    )
    rows = []
    epochs = []
    weights = []
    for r in base:
        day = int(r["night"])
        v = {u["method"]: float(u["direct"]) for u in tab if int(u["night"]) == day}
        d = v["main"]
        k = int(r["chips"])
        vals = [
            float(r["scatter"]) / np.sqrt(max(k - 1, 1)),
            0.5 * abs(v["nod A"] - v["nod B"]),
            abs(d - v["Gaussian"]),
            float(r["jack_se"]),
        ]
        se = max([0.2] + vals)
        meta = {q["frame"]: q for q, _ in obs if int(q["night"]) == day}
        t = center([float(q["bjd_tdb"]) for q in meta.values()])
        assert len(t) == int(r["exposures"])
        epochs.extend(t)
        weights.extend([day] * len(t))
        pred = np.mean(binary(t)) * sign
        z = controls.get(day)
        pub = float(z["V_A_minus_B_kms"]) if z else None
        mini = [q for q in pairs if q["night"] == day and q["n"] >= 3]
        dv = [q["dv"] for q in mini]
        scatter = 1.4826 * np.median(abs(np.asarray(dv) - np.median(dv))) if len(dv) > 1 else None
        rows.append(
            dict(
                night=day,
                mjd=r["mjd"],
                bjd_tdb=r["bjd_tdb"],
                exposures=len(t),
                hours=24 * np.ptp(t),
                dv_kms=d,
                working_kms=se,
                control=bool(z),
                published=pub,
                delta_published=d - pub if z else None,
                binary_kms=pred,
                difference=d - pred,
                detectors=k,
                detector_error=vals[0],
                nod_half_diff=vals[1],
                gaussian_shift=vals[2],
                relative_jack=vals[3],
                graph_kms=float(r["relative"]),
                pairs=len(dv),
                within_night_mad_kms=scatter,
            )
        )
    data = lambda key: np.array([a[key] for a in rows])
    sig = data("working_kms")
    for key in ("difference", "graph_kms"):
        y = data(key) - (data("binary_kms") if key == "graph_kms" else 0.0)
        y -= np.average(y, weights=sig ** -2)
        for r, v in zip(rows, y):
            r["residual" if key == "difference" else "graph_residual"] = v
    save(dest + "lcr_nights.csv", rows)
    W = np.equal.outer(n, np.asarray(weights)).astype(float)
    W /= W.sum(axis=1)[:, None]
    save(dest + "lcr_times.csv", [dict(night=k, tcb_from_epoch=t) for k, t in zip(weights, epochs)])
    return rows, np.asarray(epochs), W


def comparison(y, s, signal, labels):
    # Conditional on empirical errors, a free RV zero per concrete data reduction.
    def resid(z):
        r = z.copy()
        for k in np.unique(labels):
            sel = labels == k
            r[sel] -= np.average(z[sel], weights=s[sel] ** -2)
        return r / s

    u = resid(y)
    v = resid(signal)
    m = v @ v
    z = u @ v
    return dict(
        n=len(y),
        dof=len(y) - len(np.unique(labels)),
        chi0=u @ u,
        span=np.ptp(signal),
        expected_snr=np.sqrt(m),
        cost_minus=m + 2 * z,
        cost_plus=m - 2 * z,
        cost=m - 2 * abs(z),
        node=1 if z > 0 else -1,
        scale=z / m,
        scale_se=m ** -0.5,
    )


def main(partial=False):
    dest = "scratch/" if partial else "results/"
    p, d = luhman.load()
    rows, t, W = timeseries(p, partial, dest)
    n = np.array([a["night"] for a in rows])
    use = np.array([a["control"] for a in rows])
    sigma = np.array([a["working_kms"] for a in rows])
    direct = np.array([a["difference"] for a in rows])
    graph = np.array([a["graph_residual"] for a in rows])
    pub = np.array(
        [a["published"] - a["binary_kms"] if a["control"] else a["difference"] for a in rows]
    )
    tests = []
    scans = []
    predictions = []
    for q in read("input/luhman_peaks.csv"):
        if q["kind"] == "global" or (q["metric"] != "joint" and q["kind"] != "per_host"):
            continue
        P = float(q["period"])
        h = "AB".index(q["host"])
        for delta in np.linspace(-0.5, 0.5, 201) if q["kind"] == "per_host" else [0.0]:
            tr = 1.0 / (1.0 / P + delta / np.ptp(d["t"]))
            cf, score, amp = luhman.template(d, tr, h)
            wave, K = projected(cf, t, tr, 0.0, 0.0, p[8])
            signal = (1 - 2 * h) * (W @ wave)
            meta = dict(
                host=q["host"],
                metric=q["metric"],
                kind=q["kind"],
                base_d=P,
                delta=delta,
                period_d=tr,
                axis_mas=amp,
                K=K,
                gaia_hst=score,
            )
            if not delta:
                for i, a in enumerate(rows):
                    predictions.append(dict(**meta, night=a["night"], A_minus_B=signal[i]))
            for mode in (
                "direct",
                "additional only",
                "pub plus additional",
                "graph",
                "low scatter",
                "exclude control season",
                "published dates only",
            ):
                y = graph if mode == "graph" else pub if mode == "pub plus additional" else direct
                labels = (
                    use.astype(int) if mode == "pub plus additional" else np.zeros(len(use), int)
                )
                err = np.where(use, 0.2, sigma) if mode == "pub plus additional" else sigma
                usemask = {
                    "additional only": ~use,
                    "low scatter": sigma <= 0.35,
                    "exclude control season": n >= 56724,
                    "published dates only": use,
                }.get(mode, np.ones(len(n), bool))
                for jitter in [0.0, 0.2, 0.3, 0.5] if not delta else [0.0]:
                    ss = np.hypot(err, jitter)

                    def run(m):
                        return comparison(y[m], ss[m], signal[m], labels[m])

                    values = run(usemask)
                    if (
                        not jitter
                        and q["kind"] == "per_host"
                        and mode in ("direct", "additional only", "graph")
                    ):
                        scans.append(
                            dict(
                                **meta, series=mode, **values, combined_score=score - values["cost"]
                            )
                        )
                    if delta:
                        continue
                    loo = [run(usemask & (n != a))["cost"] for a in n[usemask]]
                    tests.append(
                        dict(
                            **meta,
                            series=mode,
                            jitter=jitter,
                            **values,
                            loo_min=min(loo),
                            loo_max=max(loo)
                        )
                    )
    save(dest + "lcr_tests.csv", tests)
    save(dest + "lcr_scan.csv", scans)
    save(dest + "lcr_signals.csv", predictions)
    for z in tests:
        if z["series"] in ("direct", "additional only", "graph") and not z["jitter"]:
            print(
                z["host"],
                z["metric"],
                z["series"],
                *[round(z[k], 3) for k in ("period_d", "K", "chi0", "cost", "loo_min")]
            )


if __name__ == "__main__":
    main("--partial" in sys.argv)
