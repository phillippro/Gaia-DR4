"""An optimistic test of the information in the RVS pixels, beyond the catalogue.

Use three independent archives of epoch spectra as templates. Include a positive
control on a brighter binary where individual transit velocities are informative.
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.io.votable import parse_single_table
from scipy.interpolate import CubicSpline
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar

from inventory import FOCUS, read, save
from orbits import EPOCH, design, ordinary_rv, projected, scans, solve, wave
from pair import info
from primary import BRIGHT, elements
from queries import catalog

C = 299792.458
WL = 846.0 + np.arange(961) * 0.025
B = FOCUS[0]
A = info(B)["companion_id"]
PLX = float(info(B)["search_parallax_mas"])
META = catalog()
STD = {
    k: json.loads(Path("queries/std_" + k + ".json").read_text())["targets"][0]
    for k in ("gj406", "vb10", "gl752")
}


def get(p, sid):
    t = parse_single_table(p).array
    assert all(str(i) == sid for i in t["source_id"])

    def stack(name):
        return np.ma.asarray(np.ma.vstack([np.ma.asarray(a) for a in t[name]]), dtype=float).filled(
            np.nan
        )

    y = stack("flux")
    e = stack("flux_error")
    assert y.shape == e.shape == (len(t), 961)
    # Work within the common region, away from rows with incomplete detector support.
    r = np.isfinite(y) & np.isfinite(e) & (e > 0) & (WL > 846.5) & (WL < 869.5)
    w = np.zeros_like(y)
    w[r] = e[r] ** -2
    cols = [
        "transit_id",
        "obs_time_rv",
        "combined_ccds",
        "deblended_ccds",
        "normalisation_method",
        "is_contaminated",
    ]
    d = pd.DataFrame(
        {k: np.asarray(t[k]).astype(str if k == "transit_id" else t[k].dtype.type) for k in cols}
    )
    d["id"] = sid
    d["med_error"] = np.nanmedian(np.where(r, e, np.nan), axis=1)
    d["pixel_snr"] = np.nanmedian(np.where(r, y, np.nan), axis=1) / d.med_error
    d["points"] = r.sum(axis=1)
    d["use"] = (
        (d.combined_ccds > 0)
        & (d.points > 700)
        & (~d.is_contaminated)
        & (d.normalisation_method != 2)
    )
    # Method 2 can carry known problematic very faint spectra. Only method 3
    # is present in the science sources considered here.
    return d, np.where(r, y, 0.0), w


def template(label):
    sid = STD[label]
    d, y, w = get("raw/std_" + label + ".xml", sid)
    pick = d.use.to_numpy() & (d.deblended_ccds == 0)
    if pick.sum() < 5:
        pick = d.use.to_numpy()
    ref = float(
        next(r["radial_velocity"] for r in read("raw/local_templates.csv") if r["source_id"] == sid)
    )
    w = w[pick]
    y = y[pick]
    # Equalize the weights within each transit so absorption lines do not
    # change the relative contribution of different epochs to the template.
    w = (w > 0) / d.med_error.values[pick, None] ** 2
    total = w.sum(0)
    ok = total > 0
    mu = (w * y).sum(0)[ok] / total[ok]
    mu = np.interp(WL, WL[ok], mu)
    mu /= np.median(mu)
    z = gaussian_filter1d(mu, 1.05 if label == "vb10" else 0.55)
    fn = CubicSpline(WL, z)
    return (
        lambda vel: fn(WL[None, :] * (1 + ref / C) / (1 + np.atleast_1d(vel)[:, None] / C)),
        dict(
            label=label,
            source_id=sid,
            velocity=ref,
            n=len(d),
            accepted=int(pick.sum()),
            median_snr=np.median(d.pixel_snr[pick]),
            coadd_proxy=np.sqrt(np.sum(d.pixel_snr[pick] ** 2)),
        ),
    )


def science(sid):
    d, y, w = get("raw/spec_" + sid + ".xml", sid)
    z = pd.read_csv("raw/transits_00.csv", dtype={"transit_id": str, "source_id": str})
    z = z[z.source_id == sid].set_index("transit_id").loc[d.transit_id].reset_index()
    d["timing_diff_s"] = (d.obs_time_rv - z.obs_time_rv) * 86400.0
    # CCD masks can differ between the products. Keep the spectrum time.
    assert d.timing_diff_s.abs().max() < 25.0
    for k in [
        "rv_validity_flag",
        "rv_invalid_reason",
        "radial_velocity",
        "radial_velocity_error",
        "outlier_status",
        "expected_sig_to_noise",
    ]:
        d[k] = z[k]
    return d, y, w


def predictions(sid, t):
    if sid == BRIGHT:
        p, e, tp, i, omega, n, a = elements()
        yield "100 d bright", p, e, -9.947312 * ordinary_rv(t, p, e, tp, omega), 9.947312
        return
    for key, label in [
        ("relative", "difference circular"),
        ("relative_shapes", "difference eccentric"),
    ]:
        r = next(
            r
            for r in read("input/" + key + ".csv")
            if r["source_id"] == B and r["window"] == "short"
        )
        c = np.array([float(r[k]) for k in ["A", "F", "B", "G"]])
        p, e, ph = [float(r[k]) for k in ["grid_day", "ecc", "phase"]]
        vel, k = projected(c if sid == B else -c, t, p, e, ph, PLX)
        yield label, p, e, vel, k
    if sid == A:
        return
    for key, label in [("joint_shape_grid", "pair circular"), ("joint_shapes", "pair eccentric")]:
        r = next(
            r
            for r in read("input/" + key + ".csv")
            if r["source_id"] == B
            and r["window"] == "short"
            and (key != "joint_shape_grid" or float(r["ecc"]) == 0)
        )
        c = [float(r[k]) for k in ["A", "F", "B", "G"]]
        p, e, ph = [float(r[k]) for k in ["grid_day", "ecc", "phase"]]
        vel, k = projected(c, t, p, e, ph, PLX)
        yield label, p, e, vel, k
    b = scans(B)

    def model(p):
        c, r, _ = solve(np.column_stack([design(b), wave(b, p)]), b.y.values, b.sigma.values)
        return r @ r, c[-4:]

    p = minimize_scalar(lambda p: model(p)[0], bounds=(31.6, 32.25), method="bounded").x
    vel, k = projected(model(p)[1], t, p, 0.0, 0.0, PLX)
    yield "B circular", p, 0.0, vel, k


def maps(y, w, fun, prior):
    """Continuum-profiled pixel cross terms and per-transit velocity information."""
    grid = np.arange(prior - 96.0, prior + 96.05, 0.4)
    spec = fun(grid)
    poly = np.polynomial.legendre.legvander((WL - 858.0) / 12.0, 4)
    # Summed, inverse-variance weighted dot products after removing a private
    # degree-four continuum from every observed or shifted spectrum.
    gram = np.einsum("ip,pk,pl->ikl", w, poly, poly, optimize=True)
    inv = np.linalg.pinv(gram)
    wx = w[:, :, None] * poly
    sky = (
        (spec @ wx.transpose(1, 0, 2).reshape(len(WL), -1))
        .reshape(len(grid), len(y), 5)
        .transpose(1, 0, 2)
    )
    mapped = w * (y - (np.einsum("ij,ijk->ik", y, wx)[:, None, :] @ inv @ poly.T)[:, 0, :])
    dot = mapped @ spec.T
    norm = w @ (spec ** 2).T - np.einsum("ijk,ijk->ij", sky @ inv, sky)
    assert np.min(norm) > 0
    # Local information with the template depth fixed and the zero point free.
    deriv = (fun(prior + 0.5) - fun(prior - 0.5))[0]
    D = deriv[None, :] - ((deriv @ wx)[:, None, :] @ inv @ poly.T)[:, 0, :]
    info = (w * D ** 2).sum(axis=1)
    return grid, dot, norm, info


def profile(arr, mask, v):
    g, dot, norm, inf = arr
    n = mask.sum()
    syst = g[80:-80]
    j = np.tile(syst, (n, 1)) + v[mask, None]
    assert j.min() >= g[0] and j.max() <= g[-1]
    xy = np.sum([np.interp(x, g, b) for x, b in zip(j, dot[mask])], axis=0)
    xx = np.sum([np.interp(x, g, b) for x, b in zip(j, norm[mask])], axis=0)
    scale = np.maximum(0.0, xy / xx)
    score = scale * xy
    k = np.argmax(score)
    return float(syst[k]), float(scale[k]), float(score[k])


def analysis():
    tmps = {}
    meta = []
    for name in STD:
        tmps[name], row = template(name)
        meta.append(row)
    save("results/gaia_templates.csv", meta)
    choices = []
    epochs = []
    for sid in [B, A, BRIGHT]:
        d, y, w = science(sid)
        prior = float(META[sid]["radial_velocity"])
        t = d.obs_time_rv.values - EPOCH
        for name, fun in tmps.items():
            a = maps(y, w, fun, prior)
            d["sigma_ideal_" + name] = 1 / np.sqrt(a[-1])
            for select, ok in [
                ("usable", d.use),
                ("no deblending", d.use & (d.deblended_ccds == 0)),
                ("valid RV", d.use & d.rv_validity_flag),
            ]:
                ok = ok.to_numpy()
                if not ok.any():
                    continue
                v0, scale, score = profile(a, ok, np.zeros(len(t)))
                for label, p, e, vel, K in predictions(sid, t):
                    f = a[-1][ok]
                    pred = vel[ok]
                    sn = np.sqrt(np.sum(f * (pred - np.average(pred, weights=f)) ** 2))
                    vp, hp, sp = profile(a, ok, vel)
                    vm, hm, sm = profile(a, ok, -vel)
                    choices.append(
                        dict(
                            source_id=sid,
                            template=name,
                            selection=select,
                            signal=label,
                            period_d=p,
                            ecc=e,
                            K_kms=K,
                            n=len(f),
                            median_pixel_snr=np.median(d.pixel_snr[ok]),
                            median_ideal_se=np.median(f ** -0.5),
                            ideal_mean_se=f.sum() ** -0.5,
                            ideal_signal_snr=sn,
                            constant_center=v0,
                            constant_line_scale=scale,
                            constant_score=score,
                            plus_gamma=vp,
                            plus_line_scale=hp,
                            plus_gain=sp - score,
                            minus_gamma=vm,
                            minus_line_scale=hm,
                            minus_gain=sm - score,
                        )
                    )
                    if select == "usable" and name == "gj406":
                        print(
                            sid,
                            label,
                            len(f),
                            np.round(
                                [np.median(f ** -0.5), sn, v0, scale, sp - score, sm - score], 3
                            ),
                        )
        epochs.append(d)
    save("results/rvs_information.csv", choices)
    pd.concat(epochs).to_csv("results/rvs_pixels.csv", index=False)


if __name__ == "__main__":
    analysis()
