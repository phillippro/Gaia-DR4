"""External infrared test of fixed Gaia templates on independent dates.

Fit additive correction to predicted position, proper motion and parallax,
with axes east and north in mas. No epoch is selected by its orbital phase.
"""
import sys
from collections import Counter, defaultdict

import numpy as np
from scipy.stats import chi2

from inventory import FOCUS, read, save
from orbits import YR, xy
from queries import catalog
from vframes import parallax


def nightly(samples, sid, label):
    nights = defaultdict(list)
    for m in samples:
        nights[int(m[0])].append(m)
    out = []
    for k, group in sorted(nights.items()):
        m, x, y, sx, sy = np.transpose(group)
        # Replicates taken minutes apart can share atmospheric and plate errors.
        out.append(
            dict(
                source_id=sid,
                series=label,
                night=k,
                n=len(group),
                mjd=m.mean(),
                east=np.median(x),
                north=np.median(y),
                se=max(np.median(sx), np.std(x)),
                sn=max(np.median(sy), np.std(y)),
            )
        )
    return out


def virac(g):
    rr = read("results/virac_matches.csv")
    match = [q for q in rr if q["matched"] == "1" and q["rejected"] == "0"]
    mult = Counter(r["sourceid"] for r in match)
    out = []
    for src in match:
        n = src["sourceid"]
        sid = src["source_id"]
        cat = g[sid]
        if mult[n] != 1:
            continue
        a, b, mu, mv, px = [float(cat[k]) for k in ("ra", "dec", "pmra", "pmdec", "parallax")]
        rows = [
            r
            for r in read("raw/virac_lc_" + n + ".csv")
            if r["filter"] == "Ks" and r["ambiguous_match"] == "0" and r["era"] and r["edec"]
        ]
        mjd = np.array([float(r["mjdobs"]) for r in rows])
        t, pe, pn = parallax(mjd, a, b)
        mode = defaultdict(list)
        for d, p, q, m, r in zip(t, pe, pn, mjd, rows):
            x = (float(r["ra"]) - a) * 3.6e6 * np.cos(np.deg2rad(b)) - mu * d / YR - px * p
            y = (float(r["de"]) - b) * 3.6e6 - mv * d / YR - px * q
            # Propagate catalogued errors as local tangent errors. The alternative
            # convention is retained to test sensitivity to the RA definition.
            u, v = float(r["era"]), float(r["edec"])
            if min(u, v) <= 0 or r["objtype"] not in ("1", "7"):
                continue
            item = [m, x, y, np.hypot(u, 3.0), np.hypot(v, 3.0)]
            mode["virac_Ks"].append(item)
            mode["virac_cos"].append(
                [m, x, y, np.hypot(u * np.cos(np.deg2rad(b)), 3.0), np.hypot(v, 3.0)]
            )
            if r["phot_flag"] == "0" and r["objtype"] == "1":
                mode["virac_clean"].append(item)
        for k, seq in mode.items():
            out.extend(nightly(seq, sid, k))
    return out


def tiles():
    out = []
    rr = read("results/vista_plates.csv")
    # The registration error is conservatively set by a typical omitted star,
    # rather than reducing this scatter by sqrt(number of stars).
    for s in [FOCUS[2], FOCUS[5]]:
        for prof in ["moffat", "gauss"]:
            r = [
                a
                for a in rr
                if a["target_id"] == s
                and a["profile"] == prof
                and a["role"] == "target"
                and a["admit"] == "1"
                and a["band"] == "Ks"
            ]
            for tr in ["plate", "translation"]:
                pts = []
                for a in r:
                    x, y = ("east", "north") if tr == "plate" else ("shift_e", "shift_n")
                    e = max(5.0, 145.0 * float(a["fwhm_px"]) / float(a["contrast"]))
                    pts.append(
                        [
                            float(a["mjd"]),
                            float(a[x]),
                            float(a[y]),
                            np.hypot(float(a["scatter_e"]), e),
                            np.hypot(float(a["scatter_n"]), e),
                        ]
                    )
                out.extend(nightly(pts, s, "tile_" + prof + "_" + tr))
    return out


def templates(s):
    for r in read("input/joint_shapes.csv"):
        if r["source_id"] == s:
            yield "joint " + r["window"], float(r["grid_day"]), float(r["ecc"]), float(
                r["phase"]
            ), r
    if s in [FOCUS[2], FOCUS[5]]:
        for r in read("input/long_physics.csv"):
            if (
                r["source_id"] == s
                and r["variant"] in ("linear", "quadratic")
                and r["kepler"] == "False"
            ):
                yield r["variant"] + (" capped" if r["bound"] == "True" else " free"), float(
                    r["day"]
                ), 0.0, 0.0, r
        if s == FOCUS[2]:
            r = next(a for a in read("results/faint_robust.csv") if a["primary"] == "sky and RV")
            yield "corrected relative", float(r["period_d"]), 0.0, 0.0, r


def fits(rows, sid, g, variant):
    if len(rows) < 6:
        return [], []
    arr = lambda key: np.array([float(r[key]) for r in rows])
    m = arr("mjd")
    t, a, b = parallax(m, float(g[sid]["ra"]), float(g[sid]["dec"]))
    u, v = np.ones_like(t), np.zeros_like(t)
    T = (t - np.mean(t)) / YR
    X = np.column_stack([np.r_[u, v], np.r_[v, u], np.r_[T, v], np.r_[v, T]])
    if variant != "fix parallax":
        X = np.column_stack([X, np.r_[a, b]])
    y = np.r_[arr("east"), arr("north")]
    e = np.r_[arr("se"), arr("sn")]
    sel = np.ones(len(rows), bool)

    def wfit(sel):
        use = np.tile(sel, 2)
        H = X[use] / e[use, None]
        q = np.linalg.qr(H)[0]
        y0 = y[use] / e[use]
        z = np.linalg.lstsq(H, y0, rcond=None)[0]
        return use, q, z, y0 - q @ (q.T @ y0)

    if variant == "robust":
        for _ in range(4):
            use, q, z, r = wfit(sel)
            zz = np.linalg.norm(((y - X @ z) / e).reshape(2, -1), axis=0)
            updated = zz < 4.5
            if np.all(updated == sel) or updated.sum() < 6:
                break
            sel = updated
    mask, q, beta, r = wfit(sel)
    residual = (y - X @ beta).reshape(2, -1)
    for i, rec in enumerate(rows):
        if variant == "standard":
            rec.update(resid_e=residual[0, i], resid_n=residual[1, i])
    err = e[mask]
    chi = r @ r
    df = len(r) - q.shape[1]
    scale = max(1.0, np.sqrt(chi / df))
    info = dict(
        source_id=sid,
        object=g[sid]["name"],
        series=rows[0]["series"],
        variant=variant,
        n=sel.sum(),
        measurements=sum(int(a["n"]) for j, a in enumerate(rows) if sel[j]),
        span=np.ptp(t[sel]),
        sigma_mas=np.median(err),
        rms_mas=np.sqrt(np.mean(residual[:, sel] ** 2)),
        dpm_e=beta[2],
        dpm_n=beta[3],
        dplx=beta[4] if len(beta) > 4 else None,
        chi0=chi,
        dof=df,
        p0=chi2.sf(chi, df),
        error_scale=scale,
    )
    out = []
    for label, period, ecc, ph, src in templates(sid):
        A, F, B, G = coeff = [float(src[k]) for k in "AFBG"]
        x, z = xy(t, period, ecc, ph)
        w = np.r_[A * x + F * z, B * x + G * z][mask] / err
        w -= q @ (q.T @ w)
        ideal = np.linalg.norm(w)
        amp = np.linalg.norm(np.reshape(coeff, (2, 2)), ord=2)
        out.append(
            dict(
                **info,
                orbit=label,
                period_d=period,
                axis_mas=amp,
                snr=ideal / scale,
                fixed_cost=(w @ w - 2 * w @ r) / scale ** 2,
                scale_fit=w @ r / (w @ w),
                scale_se=scale / ideal,
                formal_score=w @ r / (scale * ideal)
            )
        )
    return [info], out


def main(no_images=False):
    g = catalog()
    data = virac(g)
    if not no_images:
        data += tiles()
    groups = defaultdict(list)
    for r in data:
        groups[r["source_id"], r["series"]].append(r)
    out = []
    fits0 = []
    for (s, name), items in groups.items():
        for variant in ["standard", "robust", "fix parallax"]:
            fit, checks = fits(items, s, g, variant)
            out += checks
            fits0 += fit
    prefix = "scratch/" if no_images else "results/"
    save(prefix + "infrared_nights.csv", data)
    save(prefix + "infrared_fits.csv", fits0)
    save(prefix + "infrared_tests.csv", out)
    for x in out:
        if x["series"] in ("tile_moffat_plate", "virac_Ks") and x["variant"] == "standard":
            print(
                x["object"],
                x["orbit"],
                x["measurements"],
                x["n"],
                *[
                    round(x[k], 3)
                    for k in (
                        "sigma_mas",
                        "rms_mas",
                        "period_d",
                        "axis_mas",
                        "snr",
                        "fixed_cost",
                        "formal_score",
                    )
                ]
            )


if __name__ == "__main__":
    main("--virac" in sys.argv)
