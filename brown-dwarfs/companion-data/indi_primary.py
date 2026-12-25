"""Check epsilon Indi Ba and Bb against an explicit third Gaia time series.

The distant A can help set parallax and diagnose shared scan residuals.
Give A its own position, space motion, colour term and curvature. A depth
constraint connects the parallaxes. No short orbital displacement of a BD
is imposed on A. Keep its radial velocities separate.
"""
import sys
from pathlib import Path

import numpy as np
import pandas as pd

from indi import data
from indi_model import EPOCH, Model
from inventory import read, save
from orbits import KM, YR
from primary_visits import read_file
from rv_archive import get
from satellite import HOSTS, Scan, jacobian, template

AID = "6412595290592307840"
ACAT = next(r for r in read("raw/india_cat.csv") if r["source_id"] == AID)


def series():
    v, counts, masked = read_file(Path("raw/india_gaia.csv"))
    assert set(counts) == {AID}
    v = v.loc[~v.multi].reset_index(drop=True)
    v["year"] = 2010.0 + v.day / YR
    v["pa"] = np.rad2deg(np.arctan2(v.u, v.v))
    v["sig"] = np.hypot(v.formal, 0.10)
    v["host"] = "A"
    v["pair"] = -np.arange(len(v)) - 2
    v["transit"] = v.transit_id
    return v, counts[AID]


def design(a, acc=2):
    t = a.year.to_numpy() - EPOCH
    u, v = a.u.to_numpy(), a.v.to_numpy()
    f = (
        1.0
        - t * float(ACAT["rv_used_in_astrometry"]) * YR / KM * float(ACAT["parallax"]) / 206264806.0
    )
    cols = [u, v, u * t * f, v * t * f, a.pf.to_numpy() * f, a.colour.to_numpy()]
    if acc >= 2:
        cols.extend([0.5 * u * t * t, 0.5 * v * t * t])
    if acc >= 3:
        cols.extend([u * t ** 3 / 6.0, v * t ** 3 / 6.0])
    return np.column_stack(cols)


def alone(a, count):
    rows = []
    for order in [1, 2, 3]:
        X = design(a, order)
        for floor in [0.0, 0.05, 0.10, 0.20]:
            s = np.hypot(a.formal.to_numpy(), floor)
            H = X / s[:, None]
            z = a.y.to_numpy() / s
            b = np.linalg.lstsq(H, z, rcond=None)[0]
            err = np.linalg.inv(H.T @ H).diagonal() ** 0.5
            res = z - H @ b
            chi = res @ res
            df = len(s) - len(b)
            rows.append(
                dict(
                    order=order,
                    floor=floor,
                    records=count,
                    used=len(s),
                    ccd=a.n.sum(),
                    plx=b[4],
                    plx_se=err[4],
                    pmra=b[2],
                    pmdec=b[3],
                    plx_catalog=float(ACAT["parallax"]),
                    catalog_sigma=float(ACAT["parallax_error"]),
                    pmra_catalog=float(ACAT["pmra"]),
                    pmdec_catalog=float(ACAT["pmdec"]),
                    chi=chi,
                    df=df,
                    rms_mas=np.mean((res * s) ** 2) ** 0.5,
                    acc_e=b[6] if order >= 2 else None,
                    acc_n=b[7] if order >= 2 else None,
                    acc_e_se=err[6] if order >= 2 else None,
                    acc_n_se=err[7] if order >= 2 else None,
                )
            )
            if floor == 0.1 and order == 2:
                a["residual_mas"] = res * s
            if floor == 0.1:
                print("A", rows[-1], flush=True)
    save("results/india_alone.csv", rows)
    a.to_csv("results/india_transits.csv", index=False)
    vr = get()
    vr = vr[
        (vr.source_id == AID)
        & vr.rv_validity_flag
        & (vr.radial_velocity_error > 0)
        & vr.radial_velocity.notna()
    ]
    y = vr.radial_velocity.to_numpy()
    s = vr.radial_velocity_error.to_numpy()
    t = vr.obs_time_rv.to_numpy() / YR - 7.5
    # Transverse velocity and secular acceleration in km/s and km/s per yr.
    vt = KM / YR * np.hypot(float(ACAT["pmra"]), float(ACAT["pmdec"])) / float(ACAT["parallax"])
    accel = vt * vt / (KM * 206264806.0 / float(ACAT["parallax"])) * YR
    z = np.column_stack([np.ones(len(y)), t]) / s[:, None]
    coef = np.linalg.lstsq(z, y / s, rcond=None)[0]
    se = np.linalg.inv(z.T @ z).diagonal() ** 0.5
    pred = coef[0] + coef[1] * t
    save(
        "results/india_rv.csv",
        [
            dict(
                n=len(y),
                span_yr=np.ptp(t),
                epoch=EPOCH,
                v_ref_kms=coef[0],
                v_ref_se=se[0],
                slope_kms_yr=coef[1],
                slope_se=se[1],
                transverse_kms=vt,
                perspective_kms_yr=accel,
                chi=np.sum(((y - pred) / s) ** 2),
                dof=len(y) - 2,
            )
        ],
    )
    return rows


if __name__ == "__main__" and "--alone" in sys.argv:
    a, n = series()
    alone(a, n)


def geometry():
    # Tangent-plane approximation suffices for the scale of a depth prior.
    b = next(r for r in read("raw/india_cat.csv") if r["source_id"] == "6412596012147286784")
    east = (float(b["ra"]) - float(ACAT["ra"])) * np.cos(np.deg2rad(float(ACAT["dec"])))
    north = float(b["dec"]) - float(ACAT["dec"])
    return np.deg2rad(np.hypot(east, north))


def matches(a, g):
    rows = []
    for i, r in a.iterrows():
        delta = (g.year - r.year) * YR * 86400.0
        angle = (g.pa - r.pa + 180.0) % 360.0 - 180.0
        for h in HOSTS:
            sel = (abs(delta) < 30.0) & (abs(angle) < 0.5) & (g.host == h)
            if not sel.any():
                continue
            assert sel.sum() == 1
            k = g.index[sel][0]
            rows.append(
                dict(
                    A=r.transit,
                    component=h,
                    transit=g.loc[k, "transit"],
                    dt_s=delta[k],
                    angle=angle[k],
                    residual_A=r.residual_mas,
                )
            )
    return rows


class Triple(Model):
    """A separate polynomial for A and a noisy constraint on parallax B-A."""

    def __init__(self, a, g, n, depth, degree=2, common_A=0.0, floor=0.10):
        self.depth = depth
        frame = a.copy()
        frame["sig"] = np.hypot(a.formal, floor)
        # Non-astrometric row with its own block, preceding all the data.
        prior = dict(
            host="depth",
            day=0.0,
            year=2010.0,
            transit="depth",
            u=0.0,
            v=0.0,
            pf=0.0,
            y=0.0,
            sig=depth,
            pair=-1,
        )
        frame = pd.concat(
            [g, frame[g.columns.intersection(frame.columns)], pd.DataFrame([prior])],
            ignore_index=True,
        )
        frame = frame.sort_values("year").reset_index(drop=True)
        super().__init__(frame, n)
        self.star = np.flatnonzero(frame.host == "A")
        self.tie = np.flatnonzero(frame.host == "depth")[0]
        assert self.tie == 0 and len(self.star) == len(a)
        assert np.array_equal(frame.iloc[self.star].transit, a.transit)
        X = design(a, degree)
        self.base[self.star, :] = 0.0
        self.base[self.tie, 4] = 1.0
        self.base = np.column_stack([self.base, np.zeros((len(self.y), X.shape[1]))])
        self.base[self.star, 9:] = X
        self.base[self.tie, 9 + 4] = -1.0
        self.sigma[self.star] = frame.sig.values[self.star]
        self.sigma[self.tie] = depth
        self.tweak = None
        if common_A:
            # Optional shared-attitude covariance. Keep each object's
            # marginal uncertainty fixed and include the Ba-Bb covariance.
            W = super().whiten(np.eye(len(self.y)))
            C = np.linalg.inv(W.T @ W)
            bytrans = dict(zip(frame.transit, frame.index))
            for m in matches(a, g):
                i, j = bytrans[m["A"]], bytrans[m["transit"]]
                C[i, j] = C[j, i] = 0.50 * common_A * self.sigma[i]
            transform = np.linalg.inv(np.linalg.cholesky(C))
            index = np.flatnonzero(np.max(abs(W - transform), axis=1) > 1.0e-10)
            self.tweak = index, transform[index]
            np.testing.assert_allclose(
                self.whiten(np.eye(len(C))) @ C @ self.whiten(np.eye(len(C))).T,
                np.eye(len(C)),
                atol=1.0e-8,
            )

    def design(self, theta):
        A = super().design(theta)
        A[self.star, 5:9] = 0.0
        return A

    def whiten(self, arr):
        w = super().whiten(arr)
        if self.tweak is not None:
            i, B = self.tweak
            w[i] = B @ arr
        return w


def gain_at(m, fit, P, host):
    H = jacobian(m, fit.p)
    B = np.linalg.qr(H)[0]
    X = m.whiten(template(m, host, [P])[0])
    X -= B @ (B.T @ X)
    Q = np.linalg.qr(X)[0]
    return np.sum((Q.T @ fit.white) ** 2)


def test(full=True):
    a, count = series()
    alone(a, count)
    g, n = data(pd.read_csv("results/indi_epochs.csv"))
    baseline = Model(g, n)
    old = baseline.fit()
    found = matches(a, g)
    big = dict(zip(g.transit, old.residual[: len(g)]))
    for r in found:
        r["residual_BD"] = big[r["transit"]]
    save("results/india_matches.csv", found)
    assert len(found) == len({r["transit"] for r in found})
    width = float(ACAT["parallax"]) * geometry()
    grid = [
        ("depth", width, 2, 0.0, 0.10),
        ("free", 1.0e4, 2, 0.0, 0.10),
        ("common distance", 0.001, 2, 0.0, 0.10),
        ("triple depth", width * 3.0, 2, 0.0, 0.10),
        ("linear A", width, 1, 0.0, 0.10),
        ("cubic A", width, 3, 0.0, 0.10),
        ("larger error A", width, 2, 0.0, 0.20),
        ("shared scans", width, 2, 0.5, 0.10),
    ]
    epochs = read("results/indi_peaks.csv")
    probes = [(r["host"], float(r["period_grid"])) for r in epochs]
    probes += [
        (r["host"], float(r["day"]))
        for r in read("results/indi_10_180.csv")
        if r["dataset"] == "added" and r["noise"] == "wild"
    ]
    assert len(probes) == 4
    out = []
    checks = []
    for label, depth, d, rho, floor in grid:
        m = Triple(a, g, n, depth, d, rho, floor)
        fit = m.fit(start=old.p[:4])
        J = jacobian(m, fit.p)
        cov = np.linalg.inv(J.T @ J)
        if label == "free":
            assert abs(fit.p[8] - old.p[8]) < 0.001
            assert (
                abs(
                    fit.p[17]
                    - next(
                        float(r["plx"])
                        for r in read("results/india_alone.csv")
                        if r["floor"] == "0.1" and r["order"] == "2"
                    )
                )
                < 1e-5
            )
        out.append(
            dict(
                model=label,
                sep_arcsec=geometry() * 206264.806,
                line_depth_mas=depth,
                order_A=d,
                floor_A=floor,
                common_A=rho,
                parallax_A=fit.p[17],
                parallax_A_se=np.sqrt(cov[17, 17]),
                parallax_B_se=np.sqrt(cov[8, 8]),
                pmra_A=fit.p[15],
                pmdec_A=fit.p[16],
                n_A=len(a),
                matched=len(found),
                **fit.summary()
            )
        )
        print(
            label, len(a), len(found), out[-1]["period"], out[-1]["mass_Ba"], fit.p[8], flush=True
        )
        for h, P in probes:
            checks.append(
                dict(
                    model=label,
                    host=h,
                    period_d=P,
                    previous_score=gain_at(baseline, old, P, h),
                    score=gain_at(m, fit, P, h),
                )
            )
        if label == "depth":
            trio = m, fit
    save("results/india_binary.csv", out)
    save("results/india_templates.csv", checks)
    if not full:
        return
    stats = []
    m, fit = trio
    span = np.ptp(m.year) * YR
    # Use the preceding two-host frequency grid for direct comparison.
    for lo, hi, oversample in [(10, 180, 6), (1, 300, 5)]:
        periods = 1.0 / np.linspace(
            1.0 / hi, 1.0 / lo, int(np.ceil(oversample * span * (1.0 / lo - 1.0 / hi))) + 1
        )
        scan = Scan(m, fit, periods=periods)
        rng = np.random.default_rng(127728 + lo)
        for kind in ("wild", "gaussian"):
            summary, draws = scan.calibrate(rng, 4095, kind)
            for j, h in enumerate(HOSTS):
                k = scan.scores[j].argmax()
                stats.append(
                    dict(
                        lo=lo,
                        hi=hi,
                        noise=kind,
                        host=h,
                        period_d=periods[k],
                        score=scan.scores[j, k],
                        fap=summary[h]["both_hosts_fap"],
                        threshold=summary["threshold_99"],
                        nfreq=len(periods),
                        draws=len(draws),
                    )
                )
                print(stats[-1], flush=True)
        del scan
    save("results/india_scan.csv", stats)


if __name__ == "__main__" and "--alone" not in sys.argv:
    test("--quick" not in sys.argv)
