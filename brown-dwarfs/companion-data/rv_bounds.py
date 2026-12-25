"""Phase-independent limits on a circular Doppler semiamplitude at each period.

The two sinusoidal coefficients have a joint confidence ellipse. Its farthest
point from the origin gives a bound allowing every phase. The calculation
profiles offsets and uses the finite exposure windows when available.
"""
import json
from pathlib import Path

import astropy.units as u
import numpy as np
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.time import Time
from astropy.utils import iers

from inventory import FOCUS, read, save
from orbits import KM, MJ, TAU, YR
from queries import catalog
from readings import CASES, FIELDS, LU_A, LU_B, table

iers.conf.auto_download = False
B = FOCUS[1]
GJ = FIELDS["gj1048"]
KO = FIELDS["koe"]
LUM = json.loads(Path("input/binary_fits.json").read_text())["luhman"]["mass_mj"]
MASS = {B: 41.79, GJ: 65.0, KO: 47.444955, LU_A: LUM[0], LU_B: LUM[1]}
JITTER = {B: 0.5, GJ: 0.25, KO: 0.5, LU_A: 0.2}
THRESHOLD = -2.0 * np.log(0.01)  # exact joint 99% chi-square quantile with 2 dof
BANDS = [1.0, 3.0, 10.0, 30.0, 100.0, 300.0]
NGRID = 4096
TICKS = [
    1.0,
    1.5,
    2.0,
    3.0,
    5.0,
    7.0,
    10.0,
    15.0,
    20.0,
    30.0,
    50.0,
    75.0,
    100.0,
    150.0,
    200.0,
    300.0,
]


def keck(sid, products):
    # A timing plausibility check for the rounded HJD measurements.
    # Inclusion here does not validate a particular spectral extraction.
    target = catalog()[sid]
    pos = SkyCoord(float(target["ra"]) * u.deg, float(target["dec"]) * u.deg)
    site = EarthLocation.from_geodetic(-155.478 * u.deg, 19.826 * u.deg, 4145 * u.m)
    ex = np.array([float(r["elaptime"]) for r in products])
    start = np.array([float(r["mjd"]) for r in products])
    t = Time(start + 0.5 * ex / 86400.0, format="mjd", scale="utc", location=site)
    jd = (t.tdb + t.light_travel_time(pos)).jd
    return {r["koaid"]: (x, v) for r, x, v in zip(products, jd, ex)}


def windows():
    allrows = table("companion_rvs")
    k1510 = {
        item
        for r in allrows
        if r["source_id"] == B and r["instrument"] == "NIRSPEC"
        for item in r["products"].split("|")
    }
    kdata = [r for r in read("raw/k_nirspec_00.csv") if r["koaid"] in k1510]
    assert len(kdata) == 6
    products = keck(B, kdata)
    uv = {r["key"]: (float(r["bjd_tdb"]), float(r["exptime_s"])) for r in table("uves_products")}
    for r in allrows:
        if r["source_id"] == B and r["instrument"] == "UVES":
            for item in r["products"].split("|"):
                products[item] = uv["B" + item[-3:]]
    for r in table("uv_multi_products"):
        if r["object"] == "Koe B":
            products[r["dp_id"]] = (float(r["bjd_tdb"]), float(r["exptime_s"]))
    for r in table("hires_stars"):
        if r["key"] == "target":
            products[r["koaid"]] = (float(r["bjd_tdb"]), float(r["exposure"]))
    for r in read("input/lcr.csv"):
        products[r["dp_id"]] = (float(r["bjd_tdb"]), float(r["exptime"]))
    lc = {r["night"]: float(r["binary_kms"]) for r in table("lcr_nights")}
    gj = [
        r
        for r in read("raw/k_nirspec_02.csv")
        if r["object"] == "2MASS0235-23" and float(r["elaptime"]) > 100.0
    ]
    products.update(keck(GJ, gj))
    groups = {s: [] for s in JITTER}
    out = []
    for r in allrows:
        sid = r["source_id"]
        if sid not in groups or r["usage"] == "sensitivity only":
            continue
        epoch = float(r["epoch"])
        if sid == GJ:
            match = sorted(a["koaid"] for a in gj if abs(products[a["koaid"]][0] - epoch) < 0.06)
            assert len(match) == 2
        else:
            match = r["products"].split("|")
        vals = np.array([products[k] for k in match])
        delta = vals[:, 0].mean() - epoch
        if sid != GJ:
            assert abs(delta) < 1.0 / 86400.0, (sid, delta)
        row = dict(
            r,
            exposures=vals,
            value=float(r["rv_kms"]) - (lc[r["origin_key"]] if sid == LU_A else 0.0),
        )
        groups[sid].append(row)
        for key, (mid, sec) in zip(match, vals):
            out.append(
                dict(
                    source_id=sid,
                    instrument=r["instrument"],
                    origin_key=r["origin_key"],
                    time_standard=r["time_standard"],
                    adopted_epoch=epoch,
                    product=key,
                    bjd_tdb=mid,
                    exposure_s=sec,
                    mean_minus_adopted_min=delta * 1440.0,
                    status="candidate pair for timing check only"
                    if sid == GJ
                    else "exposure model",
                )
            )
    assert {s: len(g) for s, g in groups.items()} == {B: 4, GJ: 6, KO: 7, LU_A: 11}
    assert len({r["product"] for r in out}) == len(out)
    save("results/rv_windows.csv", out)
    return groups


def farthest(lengths, center):
    """Exact radial supremum on a 2D ellipse by monotone scalar bisection.

    In the eigenbasis, the farthest point is in the quadrant of the center.
    Half the derivative of squared radius, divided by sin(x) cos(x), is
    b|v|/sin(x) - a|u|/cos(x) - (a*a-b*b). Include endpoint solutions.
    """
    a, b = lengths.T
    u, v = np.abs(center).T
    lo = np.zeros_like(a)
    hi = lo + np.pi / 2
    for _ in range(40):
        x = (lo + hi) * 0.5
        s, c = np.sin(x), np.cos(x)
        up = b * v * c - a * u * s > (a * a - b * b) * s * c
        lo = np.where(up, x, lo)
        hi = np.where(up, hi, x)
    return np.hypot(u + a * c, v + b * s)


def confidence(Q, h):
    # Q is the projected normal matrix. h is the projected RHS.
    eig, R = np.linalg.eigh(Q)
    assert np.all(eig[:, 0] > 1.0e-13 * eig[:, 1]), "rank deficiency, no finite bound"
    center = np.einsum("kji,kj->ki", R, h) / eig
    axes = np.sqrt(THRESHOLD / eig)
    improvement = np.sum(eig * center ** 2, axis=1)
    return dict(
        K_best=np.linalg.norm(center, axis=1),
        K_max=farthest(axes, center),
        gain=improvement,
        sigma_weak=1 / np.sqrt(eig[:, 0]),
        sigma_strong=1 / np.sqrt(eig[:, 1]),
    )


def design(p, g, instant):
    # One complex response per exposure, averaged over each contiguous
    # integration and over all exposures entering the nighttime estimate.
    t0 = float(g[0]["epoch"])
    u = []
    for r in g:
        if instant:
            mid, dt = np.array([float(r["epoch"])]), np.zeros(1)
        else:
            mid, dt = r["exposures"].T
        phase = (mid - t0) / p[:, None]
        u.append(np.mean(np.exp(1j * TAU * phase) * np.sinc(dt / 86400.0 / p[:, None]), axis=1))
    z = np.column_stack(u)
    return np.stack((z.real, z.imag), axis=2)


def preparation(series, variant):
    sid = series[0]["source_id"]
    g = series
    if variant == "one instrument":
        g = [r for r in series if not r["calibration_prior_kms"]]
    if variant == "eight nights":
        g = [r for r in series if not r["usage"].startswith("overlap")]
    sig = np.array(
        [np.hypot(float(r["sigma_kms"]), float(r["calibration_prior_kms"] or 0.0)) for r in g]
    )
    jitter = JITTER[sid] if variant == "extra noise" else 0.0
    sig = np.hypot(sig, jitter)
    t = np.array([float(r["epoch"]) for r in g])
    y = np.array([r["value"] for r in g])
    A = np.ones((len(g), 1))
    if variant == "free drift":
        A = np.column_stack((A, (t - t.mean()) / np.ptp(t)))
    W = np.diag(1.0 / sig)
    b = np.linalg.qr(W @ A)[0]
    H = W - b @ (b.T @ W)
    z = H @ y
    instant = (sid == GJ and variant != "candidate archive times") or variant == "midpoint"
    meta = dict(
        variant=variant,
        n=len(g),
        null_df=len(g) - A.shape[1],
        jitter_kms=jitter,
        chi_const=z @ z,
        confidence=0.99,
        exposure_average=not instant,
    )
    return meta, g, sig, H, z, instant


def solution(p, series, variant):
    meta, g, _, H, z, instant = preparation(series, variant)
    batches = []
    for chunk in np.array_split(p, int(np.ceil(len(p) / 512))):
        X = H @ design(chunk, g, instant)
        Q = np.einsum("kji,kjl->kil", X, X)
        h = np.einsum("kji,j->ki", X, z)
        batches.append(confidence(Q, h))
    sol = {k: np.concatenate([a[k] for a in batches]) for k in batches[0]}
    return meta, sol


def amplitudes(s, p, m):
    total = MASS[s] + (0 if s in (LU_A, LU_B) else m)
    return TAU * KM * (m / total) * (total / MJ / YR ** 2 / p) ** (1.0 / 3.0)


def edge_mass(s, p, k):
    # Keep the component total fixed in the dynamically weighed binary.
    # Do not extrapolate beyond an equal-mass system.
    high = MASS[s] / 2 if s in (LU_A, LU_B) else MASS[s]
    lo = np.zeros_like(k)
    hi = lo + high
    for _ in range(45):
        m = (lo + hi) * 0.5
        up = amplitudes(s, p, m) < k
        lo = np.where(up, m, lo)
        hi = np.where(up, hi, m)
    return np.where(k <= amplitudes(s, p, high), hi, np.inf)


def main():
    systems = windows()
    limits = []
    intervals = []
    anchors = {
        B: [float(table("rv1510_fixed")[0]["period_d"])],
        GJ: [float(table("projected_checks")[0]["period_d"])],
        KO: [float(table("koe_fixed")[0]["period_d"])],
        LU_A: [28.319891645631962, 46.166198313930146, 214.48],
    }
    for sid, observations in systems.items():
        checks = {
            B: ["one instrument", "midpoint"],
            GJ: ["candidate archive times"],
            KO: ["one instrument", "midpoint"],
            LU_A: ["eight nights", "free drift", "midpoint"],
        }[sid]
        selected = np.array(sorted(TICKS + anchors[sid]))
        edges = list(zip(BANDS[:-1], BANDS[1:]))
        grid = np.concatenate(
            [np.exp(np.log(a) + (np.arange(NGRID) + 0.5) / NGRID * np.log(b / a)) for a, b in edges]
        )
        for variant in ["nominal", "extra noise"] + checks:
            p = (
                np.r_[selected, grid]
                if variant in ("nominal", "extra noise", "candidate archive times")
                else selected
            )
            meta, sol = solution(p, observations, variant)
            assert np.all(sol["gain"] <= meta["chi_const"] + 1.0e-8)
            for host in (LU_A, LU_B) if sid == LU_A else (sid,):
                desc = dict(
                    source_id=host,
                    target=CASES[host][0],
                    host_or_total_mj=MASS[host],
                    fixed_total=host in (LU_A, LU_B),
                    **meta,
                )
                k = sol["K_max"]
                masses = edge_mass(host, p, k)
                for j, T in enumerate(selected):
                    limits.append(
                        dict(
                            **desc,
                            period_d=T,
                            **{key: v[j] for key, v in sol.items()},
                            edge_mj=masses[j] if np.isfinite(masses[j]) else "",
                            below_equal_mass=np.isfinite(masses[j]),
                            excludes_1mj_edge=k[j] < amplitudes(host, T, 1.0),
                            excludes_5mj_edge=k[j] < amplitudes(host, T, 5.0),
                        )
                    )
                if len(p) == len(selected):
                    continue
                for j, (a, b) in enumerate(edges):
                    sl = slice(len(selected) + j * NGRID, len(selected) + (j + 1) * NGRID)
                    q = np.quantile(k[sl], [0.1, 0.5, 0.9])
                    f = {
                        f"fraction_{m}mj_edge": np.mean(k[sl] < amplitudes(host, p[sl], m))
                        for m in (1, 2, 5, 10)
                    }
                    intervals.append(
                        dict(
                            **desc,
                            low_d=a,
                            high_d=b,
                            grid=NGRID,
                            K_p10=q[0],
                            K_median=q[1],
                            K_p90=q[2],
                            **f,
                        )
                    )
    save("results/rv_phase_limits.csv", limits)
    save("results/rv_phase_bands.csv", intervals)
    for r in limits:
        if r["variant"] == "nominal" and (
            r["period_d"] in [3.0, 10.0, 30.0] or r["period_d"] not in TICKS
        ):
            print(
                r["target"],
                round(r["period_d"], 3),
                round(r["K_max"], 3),
                round(r["edge_mj"], 2) if r["edge_mj"] else "-",
            )


if __name__ == "__main__":
    main()
