"""Forecast new velocities of HD 4113 A from the two public-input fits.

Use the student fits and the matching secular integrations in ../work/kozai.
Every visit belongs to a single new instrument era.
The input RV zero point is eliminated exactly. No new RV measurements enter.
"""
import os

for name in (
    "OPENBLAS_NUM_THREADS",
    "MKL_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
):
    os.environ[name] = "1"
import csv
import json
import sys
from pathlib import Path
import numpy as np
from scipy.linalg import helmert
from scipy.special import ndtr
from astropy.coordinates import EarthLocation, SkyCoord, AltAz, get_sun, get_body
from astropy import units as u
from astropy.time import Time
from astropy.utils import iers
from datetime import date, timedelta

iers.conf.auto_download = False
iers.conf.auto_max_age = None
iers.conf.iers_degraded_accuracy = "warn"
ROOT = Path(__file__).resolve().parent
STUDENT = ROOT.parent
sys.path.insert(0, str(STUDENT / "analysis"))
from kozai import CACHE, CHAINS, PER_CHAIN, sample, histories
from fourth import fourth_parameters
from orbits import barycentric
from secular import MJ

TARGET = SkyCoord(10.802786349103785 * u.deg, -37.9831881747796 * u.deg)
SITE = EarthLocation.from_geodetic(-70.731694 * u.deg, -29.260972 * u.deg, 2400 * u.m)
AUV = 4740.470463533348
SEED = 20270928
LEVELS = [0.025, 0.16, 0.5, 0.84, 0.975]
NOISE = {"quiet": (1.0, 0.0, 5.0), "base": (2.0, 2.0, 5.0), "noisy": (4.0, 2.0, 5.0)}


def q(x):
    return np.quantile(x, LEVELS, axis=0).tolist()


def records(name):
    with (ROOT / name).open(newline="") as stream:
        return list(csv.DictReader(stream))


def record(name, rows):
    with (ROOT / name).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def save(name, obj):
    (ROOT / name).write_text(
        json.dumps(obj, indent=2, allow_nan=False, default=lambda x: x.item()) + "\n"
    )


def visits():
    dates = [(date(2027, 9, 28) + timedelta(days=i)).isoformat() + "T05:00" for i in range(-10, 12)]
    # Sample the wider observing season at night. Same nominal site for comparisons.
    for yr in range(2027, 2032):
        dates += [
            f"{yr}-07-25T08:00",
            f"{yr}-08-25T07:00",
            f"{yr}-09-25T05:00",
            f"{yr}-10-25T04:00",
            f"{yr}-11-25T02:00",
            f"{yr}-12-15T02:00",
        ]
    return sorted(set(dates))


def timing(names):
    t = Time(names, format="isot", scale="utc", location=SITE)
    frame = AltAz(location=SITE, obstime=t, pressure=0 * u.hPa)
    a = TARGET.transform_to(frame)
    s = get_sun(t).transform_to(frame)
    m = get_body("moon", t, location=SITE).transform_to(frame)
    ltt = t.light_travel_time(TARGET, kind="barycentric", ephemeris="builtin")
    tj = (t.tdb + ltt).jd
    rows = [
        dict(
            utc=name,
            bjd_tdb=round(float(tj[j]), 8),
            alt_deg=round(float(a.alt.deg[j]), 1),
            airmass=round(float(a.secz.value[j]), 3),
            sun_alt_deg=round(float(s.alt.deg[j]), 1),
            moon_separation_deg=round(float(a.separation(m).deg[j]), 1),
        )
        for j, name in enumerate(names)
    ]
    assert all(row["sun_alt_deg"] < -18 and row["alt_deg"] > 40 for row in rows), [
        row for row in rows if not (row["sun_alt_deg"] < -18 and row["alt_deg"] > 40)
    ]
    return tj, rows


def bjd_to_utc(times):
    guess = Time(times, format="jd", scale="tdb", location=SITE)
    for _ in range(3):
        corr = guess.light_travel_time(TARGET, kind="barycentric", ephemeris="builtin")
        guess = Time(times, format="jd", scale="tdb", location=SITE) - corr
    return guess.utc.isot.tolist()


def load(k):
    """Load matched full posterior states and classifications, using the shared cache checks."""
    if not (CACHE / f"{k}.npz").is_file():
        raise FileNotFoundError(f"Run student/analysis/kozai.py first. Missing {CACHE}/{k}.npz")
    d = sample(k)
    a = histories(k, d, fourth_parameters(d), workers=1)
    lib = np.isin(a["code"], [2, 3])
    low = a["emin"] < 0.10
    assert lib.shape == low.shape == d["P_b"].shape
    d["K_C"] = (
        2.0
        * np.pi
        * AUV
        * d["a_C"]
        / d["P_C"]
        * np.sin(np.radians(d["i_C"]))
        / np.sqrt(1.0 - d["e_C"] ** 2)
        * d["m_C"]
        / (d["star"] * MJ + d["m_b"] + d["m_C"])
    )
    d["t_pass"] = d["Tp_b"] + 20 * d["P_b"]
    d["libration"] = lib.astype(float)
    d["low"] = low.astype(float)
    return d


def reflex(d, body, t):
    """Positive velocity away from observer. b has stellar omega, C relative omega."""

    def f(key):
        return d[key + "_" + body][:, None]

    outer = body == "C"
    w = np.radians(f("omega"))
    e = f("e")
    p = f("P") * (365.25 if outer else 1.0)
    M = (2 * np.pi * (np.asarray(t) - f("Tp")) / p + np.pi) % (2 * np.pi) - np.pi
    E = np.where(M >= 0, np.pi, -np.pi)
    for _ in range(14):
        c = (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
        E -= c
        if np.amax(np.abs(c)) < 1.0e-13:
            break
    assert np.max(abs(E - e * np.sin(E) - M)) < 1.0e-11
    cf = (np.cos(E) - e) / (1 - e * np.cos(E))
    sf = np.sqrt(1.0 - e * e) * np.sin(E) / (1.0 - e * np.cos(E))
    return (-1.0 if outer else 1.0) * f("K") * ((cf + e) * np.cos(w) - sf * np.sin(w))


def observables(k, d, t):
    """Check the projected reflex velocities and summarize T_peri and the later RV peak."""
    v, w = reflex(d, "b", t), reflex(d, "C", t)
    rv = v + w
    small = {x: y[::151] for x, y in d.items()}
    vel = barycentric(small, t)[:, :, 0, 5] * AUV
    np.testing.assert_allclose(vel, rv[::151], atol=1.0e-6, rtol=0)
    tp = d["t_pass"]
    # Pure inner RV maximum lies at true anomaly -omega_b.
    f = -np.deg2rad(d["omega_b"])
    e = d["e_b"]
    E = 2 * np.arctan2(np.sqrt(1 - e) * np.sin(f / 2), np.sqrt(1 + e) * np.cos(f / 2))
    mx = tp + (E - e * np.sin(E)) * d["P_b"] / (2 * np.pi)
    props = dict(
        n=len(tp),
        T_BJD=q(tp),
        T_UTC=bjd_to_utc(q(tp)),
        T_std_h=float(np.std(tp) * 24.0),
        b_peak_UTC=bjd_to_utc(q(mx)),
        b_peak_delay_days=q(mx - tp),
        e=q(e),
        P_b=q(d["P_b"]),
        P_C=q(d["P_C"]),
        i_C=q(d["i_C"]),
        m_C=q(d["m_C"]),
        tilt=q(d["mutual"]),
        prob_lib=float(d["libration"].mean()),
    )
    print(k, props["T_UTC"], props["T_std_h"], props["b_peak_UTC"][2], flush=True)
    return rv, w, props


def begin():
    names = visits()
    t, rows = timing(names)
    ref = names.index("2027-09-26T05:00")
    R = {}
    outer = {}
    p = {}
    d = {}
    for k in "HL":
        d[k] = load(k)
        R[k], outer[k], p[k] = observables(k, d[k], t)
        delta = R[k] - R[k][:, ref, None]
        dC = outer[k] - outer[k][:, ref, None]
        med = np.quantile(delta, [0.16, 0.5, 0.84], axis=0)
        cm = np.median(dC, axis=0)
        for j, row in enumerate(rows):
            for idx, field in enumerate(["p16", "median", "p84"]):
                row[k + "_dv_" + field] = round(float(med[idx, j]), 4)
            row[k + "_dC_median"] = round(float(cm[j]), 4)
    for row in rows:
        row["dv_H_minus_L"] = round(row["H_dv_median"] - row["L_dv_median"], 4)
    record("visits.csv", rows)
    save("ephemeris.json", p)
    return names, t, d, R, outer, p


# Forecast designs below.


def noise(t, pars):
    white, red, scale = pars
    return np.eye(len(t)) * white ** 2 + red ** 2 * np.exp(-np.abs(np.subtract.outer(t, t)) / scale)


def targets(d):
    # All times relative to a reference epoch to avoid loss of precision
    return dict(
        T_hr=(d["t_pass"] - 2461676.0) * 24,
        P_b_d=d["P_b"],
        e_b=d["e_b"],
        K_b_mps=d["K_b"],
        m_b_Mj=d["m_b"],
        i_b_deg=d["i_b"],
        mutual_deg=d["mutual"],
        i_C_deg=d["i_C"],
        P_C_yr=d["P_C"],
        m_C_Mj=d["m_C"],
        KL=d["libration"],
        low=d["low"],
    )


def designs(names):
    """Day 31 denotes 1 October. The 34-night example adds four_flanks to five_seasons."""

    def dates(*days):
        return [
            names.index((date(2027, 9, 1) + timedelta(days=day - 1)).isoformat() + "T05:00")
            for day in days
        ]

    def season(y):
        return [
            j
            for j, name in enumerate(names)
            if name[:4] == str(y)
            and name[5:10] in {"07-25", "08-25", "09-25", "10-25", "11-25", "12-15"}
        ]

    c = dates(26, 28, 32, 34)
    return {
        "two_flanks": dates(27, 32),
        "two_rising": dates(26, 28),
        "preferred4": dates(27, 28, 31, 32),
        "contiguous4": dates(28, 29, 30, 31),
        "four_flanks": c,
        "four_consecutive": dates(27, 28, 29, 30),
        "four_paired": dates(26, 27, 32, 33),
        "six_flanks": dates(24, 26, 28, 30, 32, 35),
        "one_season": season(2027),
        "four_and_anchors": sorted(c + [season(2027)[i] for i in (0, 1, 4, 5)]),
        "three_seasons": sum([season(y) for y in range(2027, 2030)], []),
        "five_seasons": sum([season(y) for y in range(2027, 2032)], []),
        "five_plus_passage": sorted(c + sum([season(y) for y in range(2027, 2032)], [])),
    }


def moment(x):
    return np.mean(x, axis=0), np.cov(x, rowvar=False, ddof=0)


def ridge_risk(y, zc, v, fit, valid):
    # Optimal linear forecast of the posterior state, trained on alternating chains.
    # Integrate over the prospective measurement noise analytically.
    m, c = moment(np.column_stack([zc, y])[fit])
    n = zc.shape[1]
    A = np.linalg.solve(c[:n, :n] + v, c[:n, n:])
    errors = y[valid] - m[n:] - (zc[valid] - m[:n]) @ A
    return np.sqrt(np.mean(errors ** 2, axis=0) + (A * (v @ A)).sum(axis=0))


def separation(z, v, fit, valid):
    # Optimal linear direction assuming pooled covariance. Held-out predictive
    # accuracy from the empirical mixture and the exact projected noise distribution.
    m = [z[k][fit].mean(axis=0) for k in "HL"]
    s = sum(np.atleast_2d(np.cov(z[k][fit].T, ddof=0)) / 2 for k in "HL") + v
    delta = m[1] - m[0]
    a = np.linalg.solve(s, delta)
    sig = np.sqrt(a @ v @ a)
    center = (m[1] + m[0]) * 0.5
    stats = np.array(
        [
            ndtr(sign * ((z[k][valid] - center) @ a) / sig).mean()
            for sign, k in [(-1, "H"), (1, "L")]
        ]
    )
    return float(np.mean(stats))


def benchmark(design, idx, ecase, R, d, names, t):
    """Evaluate each schedule in both directions of a split by posterior chain."""
    idx = np.array(idx)
    H = helmert(len(idx))
    assert np.allclose(H @ np.ones(len(idx)), 0)
    cov = noise(t[idx], NOISE[ecase])
    V = H @ cov @ H.T
    obs = {k: R[k][:, idx] for k in "HL"}
    z = {k: obs[k] @ H.T for k in "HL"}
    train = np.repeat(np.arange(CHAINS) % 2 == 0, PER_CHAIN)
    accuracy = np.mean([separation(z, V, g, ~g) for g in (train, ~train)])
    delta = [obs[k] - obs[k][:, :1] for k in "HL"]
    diff = np.median(delta[0], axis=0) - np.median(delta[1], axis=0)
    row = dict(
        design=design,
        visits=len(idx),
        noise=ecase,
        max_model_gap_mps=float(np.max(abs(diff))),
        max_pair_gap_mps=float(np.ptp(diff)),
        linear_HL_accuracy=float(accuracy),
    )
    for k in "HL":
        y = targets(d[k])
        yy = np.column_stack(list(y.values()))
        rms = np.sqrt(
            np.mean([ridge_risk(yy, z[k], V, g, ~g) ** 2 for g in (train, ~train)], axis=0)
        )
        for u, val in zip(y, rms):
            row[k + "_" + u] = val
    row["times_utc"] = " ".join(names[j] for j in idx)
    return row


def optimize(names, t, d, R):
    """Choose fixed UTC date pairs and quadruplets by expected timing rms on half of H."""
    from itertools import combinations

    sel = np.array([j for j, s in enumerate(names) if "2027-09-23" <= s < "2027-10-07"])
    ix = np.repeat(np.arange(CHAINS) % 2 == 0, PER_CHAIN)
    a = R["H"][:, sel]
    blocks = []
    for group in [ix, ~ix]:
        z = np.column_stack([a[group], targets(d["H"])["T_hr"][group]])
        m, C = moment(z)
        C[:-1, :-1] += noise(t[sel], NOISE["base"])
        blocks.append((m, C))
    best = []
    for n in [2, 4]:
        Q = helmert(n)
        scans = []
        m, C = blocks[0]
        for choice in combinations(range(len(sel)), n):
            j = list(choice)
            r = Q @ C[j, -1]
            A = Q.T @ np.linalg.solve(Q @ C[np.ix_(j, j)] @ Q.T, r)
            loss = C[-1, -1] - C[j, -1] @ A
            scans.append((loss, j, A))
        for mode in ["free", "adjacent", "pairs"]:
            if n == 2 and mode == "pairs":
                continue
            for score, j, A in sorted(scans, key=lambda z: z[0]):
                if mode == "adjacent" and j[-1] - j[0] != n - 1:
                    continue
                if mode == "pairs" and (j[1] != j[0] + 1 or j[3] != j[2] + 1):
                    continue
                m1, C1 = blocks[1]
                val = (
                    C1[-1, -1]
                    - 2 * A @ C1[j, -1]
                    + A @ C1[np.ix_(j, j)] @ A
                    + (m1[-1] - m[-1] - A @ (m1[j] - m[j])) ** 2
                )
                best.append(
                    dict(
                        n=n,
                        mode=mode,
                        train_hr=np.sqrt(score),
                        held_out_hr=np.sqrt(val),
                        times_utc=" ".join(names[sel[i]] for i in j),
                    )
                )
                break
    return best


def main():
    names, t, d, R, outer, p = begin()
    baseline = {
        k: {field: float(np.std(y)) for field, y in targets(v).items()} for k, v in d.items()
    }
    save("before.json", baseline)
    rows = []
    for case in NOISE:
        for name, idx in designs(names).items():
            b = benchmark(name, idx, case, R, d, names, t)
            rows.append(b)
            if case == "base":
                print(
                    name,
                    *[
                        round(b[i], 5)
                        for i in (
                            "H_T_hr",
                            "L_T_hr",
                            "H_mutual_deg",
                            "H_P_C_yr",
                            "linear_HL_accuracy",
                            "max_model_gap_mps",
                        )
                    ],
                    flush=True,
                )
    record("designs.csv", rows)
    record("date_search.csv", optimize(names, t, d, R))
    summary = []
    j0 = names.index("2027-09-27T05:00")
    for j in designs(names)["preferred4"]:
        a = dict(
            utc=names[j], local_evening=str(date.fromisoformat(names[j][:10]) - timedelta(days=1))
        )
        for k in "HL":
            dv = R[k][:, j] - R[k][:, j0]
            for tag, value in zip(["p16", "p50", "p84"], np.quantile(dv, [0.16, 0.5, 0.84])):
                a[k + "_delta_rv_mps_" + tag] = round(value, 4)
            a[k + "_outer_delta_rv_mps_p50"] = round(np.median(outer[k][:, j] - outer[k][:, j0]), 4)
        a["delta_H_minus_L_mps"] = round(a["H_delta_rv_mps_p50"] - a["L_delta_rv_mps_p50"], 4)
        summary.append(a)
    record("harps_2027.csv", summary)


if __name__ == "__main__":
    main()
