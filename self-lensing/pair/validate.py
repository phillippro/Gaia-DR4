"""Out-of-fit predicted AF visits, external RV and posterior median orbital residuals."""

import numpy as np
import pandas as pd

from transit import out, root


def medchain(st):
    d = pd.read_csv(out / f"posterior_{st}1.csv.gz")
    x = pd.read_csv(out / "posterior.csv")
    med = x[x.model == st + "1"].set_index("parameter").p50
    return d, med


def af(st):
    d, _med = medchain(st)
    sid = {"A": 668547707285277440, "B": 5583084926455785728}[st]
    f = np.load(root / f"inputs/{sid}.npz")
    w = np.where(f["good"], 1 / f["err"] ** 2, 0.0)
    t = (w * f["t"]).sum(1) / w.sum(1)
    y = np.sum(np.where(f["good"], f["flux"], 0.0) * w, 1) / w.sum(1)
    sig = 1e6 / np.median(y) / np.sqrt(w.sum(1))
    val = (y / np.median(y) - 1) * 1e6
    sig = np.sqrt(
        sig**2
        + max(
            0.0,
            (1.482602 * np.median(abs(val - np.median(val)))) ** 2
            - np.median(sig) ** 2,
        )
    )
    val -= np.average(val, weights=sig**-2)
    xx = []
    for side in ["tc", "occ"]:
        dt = ((t[:, None] - d[side].to_numpy()) / d.P.to_numpy() + 0.5) % 1 - 0.5
        dt *= 24 * d.P.to_numpy()
        dur = d["D_h" if side == "tc" else "D_occ_h"].to_numpy()
        prob = (abs(dt) < dur / 2).mean(1)
        dz = np.median(dt, axis=1)
        chosen = prob > 0
        chosen[np.argmin(abs(dz))] = True
        for j in np.where(chosen)[0]:
            xx.append(
                [st, side, int(f["tid"][j]), t[j], dz[j], prob[j], val[j], sig[j]]
            )
    return xx


def predicted(st):
    d, m = medchain(st)
    from astrometry.compare_gaia import components
    from fit import Joint

    A = st == "A"
    j = Joint(st)
    sample = d.iloc[::4]
    x = np.tile(j.init, (len(sample), 1))
    for ii, field in enumerate(
        [
            "P",
            "T",
            "h",
            "k",
            "abs_cos",
            "node",
            "K",
            "M1",
            "R1",
            "ast_jitter",
            "ground_jitter",
            "radius_trial",
            "beta_G",
            "u",
        ]
    ):
        if field in sample:
            x[:, ii] = sample[field]
        elif field == "T":
            x[:, ii] = sample.occ if A else sample.tc
        elif field == "radius_trial":
            x[:, ii] = sample.R2
        else:
            x[:, ii] = m[field]
    b = j.model(x)
    p = x[:, 0]
    o = np.deg2rad(m.node)

    def uv(t):
        return components(
            t[:, None], p, b[:, 20], np.arctan2(x[:, 3], x[:, 2]), b[:, 16]
        )

    v = j.rv
    rv = uv(v[:, 0])[2] * x[:, 6]
    g = v[:, 3].astype(int)
    gamma = b[:, 4:7][:, g].T
    off = np.median(gamma, 1)
    pred = np.median(rv + gamma, 1)
    r = predict_frame(st, sample, v[:, 0])
    r["obs"] = v[:, 1]
    r["err"] = v[:, 2]
    r["pred"] = pred
    r["residual"] = r.obs - r.pred
    r["offset"] = off
    r["instrument"] = np.asarray(["Gaia", "APOGEE", "NEID"])[g]
    a = j.ast
    u, vv, _ = uv(a[:, 0])
    orb = (b[:, 19] - x[:, 12] * b[:, 8]) * (
        (a[:, 1, None] * np.sin(o) + a[:, 2, None] * np.cos(o)) * u
        - (a[:, 1, None] * np.cos(o) - a[:, 2, None] * np.sin(o)) * vv * x[:, 4]
    )
    aa = predict_frame(st, sample, a[:, 0])
    y = a[:, 5]
    sig = np.hypot(a[:, 6], m.ast_jitter)
    F = np.c_[a[:, 1:3], a[:, 1:3] * a[:, 3, None], a[:, 4]]

    def best(M):
        sol = np.linalg.lstsq(M / sig[:, None], y / sig, rcond=None)[0]
        return sol, y - M @ sol

    K = F.copy()
    K[:, 4] += np.median(orb, axis=1)
    intercept, res = best(K)
    z = F @ intercept
    aa["al_mas"] = y
    aa["err_mas"] = sig
    aa["five_param_only_resid"] = best(F)[1]
    aa["binary_al_mas"] = y - z
    aa["resid_mas"] = res
    aa["pred_orbit"] = y - z - res
    print(
        st,
        "AL std mas",
        np.std(aa.five_param_only_resid),
        np.std(res),
        "plx",
        intercept[4],
        "RVS residual rms",
        r.groupby("instrument").residual.agg(lambda x: np.mean(x * x) ** 0.5).to_dict(),
    )
    return aa, r


def predict_frame(st, sample, t):
    ph = ((t - sample.tc.median()) / sample.P.median() + 0.5) % 1 - 0.5
    return pd.DataFrame({"star": st, "btjd": t, "phase": ph})


if __name__ == "__main__":
    import sys

    sys.path.insert(0, str(root / "astrometry"))
    afs = []
    al = []
    rv = []
    for s in "AB":
        afs += af(s)
        a, r = predicted(s)
        al.append(a)
        rv.append(r)
    gaia = pd.DataFrame(
        afs,
        columns=[
            "star",
            "side",
            "tid",
            "btjd",
            "dt_h",
            "p_hit",
            "excess_ppm",
            "err_ppm",
        ],
    )
    gaia.to_csv(out / "af_prediction.csv", index=False)
    print(gaia.round(3).to_string(index=False))
    pd.concat(al).to_csv(out / "astrometry_check.csv", index=False)
    pd.concat(rv).to_csv(out / "rv_check.csv", index=False)
