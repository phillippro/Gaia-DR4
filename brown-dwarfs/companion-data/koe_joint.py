"""Use independently observed Königstuhl velocities to test the Gaia orbits.

Systematic floors dominate the formal errors. The log prior and linear prior
are separate sensitivity tests. Preserve nightly and instrument correlations.
"""
import sys
from collections import defaultdict

import numpy as np
import pandas as pd
from astropy.time import Time
from scipy.stats import chi2, qmc

from gj_joint import Kernel
from inventory import read, save
from orbits import JD, KM, MJ, TAU, YR, projected, wave
from pair import Projection, absolute
from power import metrics, semiamplitude, units
from uv_repeat import KOEB, TEMPLATE
from whole import kepler


def med(rows, key):
    a = np.array([float(r[key]) for r in rows if r.get(key, "") != ""])
    a = a[np.isfinite(a)]
    return np.median(a) if len(a) else np.nan


def uves():
    m = read("results/uv_multi_products.csv")
    d = read("results/uv_calibrated.csv")
    by = defaultdict(list)
    for a in d:
        if a["method"] == "template":
            by[a["key"]].append(a)
    products = []
    grp = defaultdict(list)
    for r in m:
        tag = r["key"]
        choices = by[tag]
        nom = [a for a in choices if a["subset"] == "all" and float(a["smooth"]) == 4.0]
        if len(nom) < 3:
            products.append(
                dict(
                    object=r["object"],
                    obs=r["obs"],
                    key=tag,
                    use=False,
                    reason="no secure atmospheric zero",
                )
            )
            continue
        v = med(nom, "v_model")
        va = [
            med(
                [
                    a
                    for a in choices
                    if a["subset"] == w and float(a["smooth"]) == s and float(a["contrast"]) > 6.0
                ],
                "v_model",
            )
            for s, w in [
                (2.0, "all"),
                (7.0, "all"),
                (4.0, "red"),
                (4.0, "without last"),
                (4.0, "last"),
            ]
        ]
        ok = (
            med(nom, "contrast") > 8.0
            and med(nom, "connected") > 0.9
            and med(nom, "air_count") > 0
            and med(nom, "atm_groups") >= 2
        )
        sc = np.median(np.abs([float(x["v_model"]) - v for x in nom])) * 1.48
        st = np.nanmedian(np.abs(np.array(va) - v)) * 1.48
        tentative = np.sqrt(sc ** 2 + st ** 2 + med(nom, "spread") ** 2 + med(nom, "sky_err") ** 2)
        a = dict(
            object=r["object"],
            obs=r["obs"],
            key=tag,
            setup=r["setup"],
            bjd_tdb=r["bjd_tdb"],
            rv_kms=v,
            oxygen=med(nom, "v_oxygen"),
            empirical=med(nom, "v"),
            no_air=med(nom, "no_air"),
            alt_change=st,
            template_spread=sc,
            internal=med(nom, "spread"),
            earth=med(nom, "sky_err"),
            total=tentative,
            use=bool(ok),
            reason=("usable" if ok else "too few bands or weak peak"),
        )
        products.append(a)
        if ok:
            grp[(r["object"], r["obs"])].append(a)
    saves = []
    for (obj, night), rows in sorted(grp.items()):
        x = np.array([r["rv_kms"] for r in rows])
        clipped = max(0.50, med(rows, "total"), np.ptp(x) / 2.0)
        saves.append(
            dict(
                object=obj,
                obs=night,
                source="UVES",
                setup=rows[0]["setup"],
                n=len(rows),
                bjd_tdb=np.mean([float(a["bjd_tdb"]) for a in rows]),
                rv_kms=np.median(x),
                error=clipped,
                targets="|".join(x["key"] for x in rows),
                night_range=np.ptp(x),
                label="blend" if "blend" in obj else "isolated",
            )
        )
    save("results/uv_screen.csv", products)
    save("results/uv_nights.csv", saves)
    return saves


def combine():
    uv = uves()
    h = [
        r
        for r in read("results/hires_velocity.csv")
        if r["key"] == "target" and r["style"] == "main" and r["subset"] == "all"
    ]
    match = next(r for r in read("results/hires_stars.csv") if r["key"] == "target")
    ref = [r for r in h if r["ref"] in TEMPLATE]
    assert len(ref) == 3 and med(ref, "contrast") > 9
    m = med(ref, "rv_kms")
    ko = [
        dict(
            object="Koe B",
            obs="1998-09-20",
            source="HIRES",
            setup="D1",
            n=1,
            bjd_tdb=float(match["bjd_tdb"]),
            rv_kms=m,
            error=max(0.75, med(ref, "omit_se")),
            targets="target",
            night_range="",
            label="isolated",
        )
    ]
    ko.extend(r for r in uv if r["object"] == "Koe B")
    cross = []
    for r in h:
        if r["ref"] in TEMPLATE:
            continue
        n = next((x for x in ko if r["ref"] in x["targets"].split("|")), None)
        if n is None:
            continue
        cross.append(
            dict(
                ref=r["ref"],
                date=n["obs"],
                template_diff=m - n["rv_kms"],
                direct_diff=r["rv_kms"],
                oxygen_only=r["oxygen_test"],
                direct_jack=r["omit_se"],
                orders=r["orders"],
            )
        )
    save("results/koe_velocity.csv", ko)
    save("results/koe_differences.csv", cross)
    for r in ko:
        print(r["obs"], r["source"], r["n"], round(r["rv_kms"], 3), round(r["error"], 3))
    return ko


def observed(rows):
    t = Time([r["bjd_tdb"] for r in rows], format="jd", scale="tdb").tcb.jd - JD
    y = np.array([r["rv_kms"] for r in rows])
    err = np.array([r["error"] for r in rows])
    groups = np.array([r["setup"] for r in rows])
    return t, y, err, groups


def RV(y, s, groups, which):
    keck = groups == "D1"
    use = (~keck) if which == "UVES" else np.ones(len(s), bool)
    jitter = 0.50 if which == "extra" else 0.0
    extra = 1.0 if which != "common" else 0.0
    inst = 0.50 if which == "setting" else 0.0
    c = np.diag(s * s + jitter * jitter + extra ** 2 * keck.astype(float))
    c += inst ** 2 * ((groups[:, None] == groups) & ~keck[None, :])
    j = np.where(use)[0]
    inv = np.zeros_like(c)
    inv[np.ix_(j, j)] = np.linalg.inv(c[np.ix_(j, j)])
    v = inv.sum(axis=0)
    h = inv - np.outer(v, v) / v.sum()
    return h, h @ y, y @ h @ y, y @ v / v.sum(), len(j) - 1


def test(rows):
    t, y, s, groups = observed(rows)
    out = []
    shapes = [r for r in read("input/joint_shapes.csv") if r["source_id"] == KOEB]
    assert len(shapes) == 3
    for q in shapes:
        p, e, ph, plx = map(float, [q[a] for a in ("grid_day", "ecc", "phase", "parallax_mas")])
        coef = np.array([float(q[k]) for k in "AFBG"])
        v, k = projected(coef, t, p, e, ph, plx)
        for label in ["UVES", "offset", "common", "extra", "setting"]:
            H, hy, chi, mu, df = RV(y, s, groups, label)
            out.append(
                dict(
                    window=q["window"],
                    period_d=p,
                    e=e,
                    phase=ph,
                    K=k,
                    span_kms=np.ptp(v[1:] if label == "UVES" else v),
                    model=label,
                    n=df + 1,
                    mean=mu,
                    chi=chi,
                    df=df,
                    constant_p=chi2.sf(chi, df),
                    cost=v @ H @ v - 2 * abs(v @ hy),
                    expected_snr=np.sqrt(max(0.0, v @ H @ v)),
                )
            )
    save("results/koe_fixed.csv", out)
    trials = []
    periods = np.array(
        [
            1.0,
            3.0,
            10.0,
            20.0,
            30.0,
            50.0,
            81.51484916,
            100.0,
            150.0,
            200.0,
            250.0,
            300.0,
            649.5652174,
            1351.705942,
        ]
    )
    masses = np.array([0.1, 0.3, 1.0, 2.0, 3.0, 5.0, 7.0, 10.0, 13.0])
    draws = qmc.Sobol(4, scramble=True, seed=181247).random_base2(12)
    for limit in (0.0, 0.6):
        signals = units(periods, t - t[0], limit, draws)
        for label in ("UVES", "offset", "extra"):
            err = np.hypot(s, 0.50 if label == "extra" else 0.0)
            err[0] = np.inf if label == "UVES" else np.hypot(s[0], 1.0)
            stat, prob = metrics(y, err)
            for host in (47.444955, 75.0):
                amp = semiamplitude(periods[:, None], masses[None, :], host)
                power, q = prob(signals, amp)
                for i, P in enumerate(periods):
                    for j, M in enumerate(masses):
                        trials.append(
                            dict(
                                model=label,
                                host_mass=host,
                                e_max=limit,
                                period_d=P,
                                mass_mj=M,
                                K_edge=amp[i, j],
                                power=power[i, j],
                                quiet_prob=q[i, j],
                                trials=len(draws),
                                **stat
                            )
                        )
    save("results/koe_power.csv", trials)


def integrate(rows, power=16, reps=6):
    data = absolute(KOEB)
    proj = Projection(*data)
    base = next(
        q
        for q in read("input/joint_shapes.csv")
        if q["source_id"] == KOEB and q["window"] == "short"
    )
    A = [Kernel(data, r) for r in (0.0, 0.5)]
    g = wave(proj.d, *[float(base[k]) for k in ("grid_day", "ecc", "phase")]) @ np.array(
        [float(base[k]) for k in "AFBG"]
    )
    assert abs(2 * A[0].value(g[None, :])[0] - float(base["gain"])) < 1.0e-5
    obs = observed(rows)
    kernels = {key: RV(*obs[1:], key) for key in ["UVES", "offset", "extra", "setting"]}
    t = np.r_[proj.t, obs[0]]
    n = len(proj.t)
    plx = float(base["parallax_mas"])
    out = []
    for seed in range(39192, 39192 + reps):
        pts = qmc.Sobol(7, scramble=True, seed=seed).random_base2(power)
        for low, high in [(1, 300), (300, 2000)]:
            store = defaultdict(list)
            for sl in range(0, len(pts), 1024):
                p, m, e, m0, w, ci, node = pts[sl : sl + 1024].T
                p = low * (high / low) ** p
                m = 0.05 + 12.95 * m
                e = e * 0.6
                ci = 2 * ci[:, None] - 1.0
                sn = np.sqrt(1.0 - ci ** 2)
                node = node[:, None] * TAU
                w = w[:, None] * TAU
                x, z, D = kepler(t, p, m0 * TAU, e)
                u = x * np.cos(w) - z * np.sin(w)
                v = x * np.sin(w) + z * np.cos(w)
                sky = plx * (
                    (u[:, :n] * np.sin(node) + v[:, :n] * np.cos(node) * ci) * proj.u
                    + (u[:, :n] * np.cos(node) - v[:, :n] * np.sin(node) * ci) * proj.v
                )
                rv = (
                    TAU
                    * KM
                    / (p * np.sqrt(1.0 - e ** 2))[:, None]
                    * sn
                    * (u[:, n:] / D[:, n:] + e[:, None] * np.cos(w))
                )
                for host in (47.444955, 75.0):
                    a = ((host + m) / MJ * (p / YR) ** 2) ** (1 / 3.0) * m / (m + host)
                    al = sky * a[:, None]
                    rv0 = rv * a[:, None]
                    rates = [m] + [np.exp(k.value(al)) for k in A]
                    for key, (H, hy, chi, mu, df) in kernels.items():
                        rates.append(
                            np.exp(-0.5 * np.sum(rv0 * (rv0 @ H), axis=1)) * np.cosh(rv0 @ hy)
                        )
                    store[host].append(np.column_stack(rates))
            for host, arrays in store.items():
                tab = np.vstack(arrays)
                m = tab[:, 0]
                for prior, w in [
                    ("log", 12.95 / (np.log(13 / 0.05) * m)),
                    ("flat", np.ones_like(m)),
                ]:
                    for j, model in enumerate(["independent", "group7"]):
                        g = w * tab[:, 1 + j]
                        for l, method in enumerate(kernels):
                            r = g * tab[:, 3 + l]
                            out.append(
                                dict(
                                    host_mj=host,
                                    window=str(low) + "-" + str(high),
                                    noise=model,
                                    prior=prior,
                                    rv=method,
                                    seed=seed,
                                    samples=len(m),
                                    G=g.mean(),
                                    GR=r.mean(),
                                    G5=np.mean(g * (m >= 5.0)),
                                    GR5=np.mean(r * (m >= 5.0)),
                                    ess=r.sum() ** 2 / (r @ r),
                                )
                            )
        print("joint velocity / scan draws", seed, flush=True)
    save("results/koe_repeats.csv", out)
    cols = ["host_mj", "window", "noise", "prior", "rv"]
    summary = []
    for k, d in pd.DataFrame(out).groupby(cols):
        summary.append(
            dict(
                zip(cols, k),
                n=d.samples.sum(),
                G=d.G.mean(),
                GR=d.GR.mean(),
                GR_se=d.GR.std() / np.sqrt(len(d)),
                heavy_G=d.G5.mean() / d.G.mean(),
                heavy_GR=d.GR5.mean() / d.GR.mean(),
                min_ESS=d.ess.min(),
                rv_factor=d.GR.mean() / d.G.mean(),
            )
        )
    save("results/koe_joint.csv", summary)


if __name__ == "__main__":
    data = combine()
    test(data)
    if "--measure" not in sys.argv:
        integrate(data)
