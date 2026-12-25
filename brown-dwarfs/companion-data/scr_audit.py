"""Influence, CCD scatter, independent-pair and validation checks on the 72 d feature."""
import numpy as np
import pandas as pd

from inventory import read, save
from orbits import EPOCH, design, xy
from scr_analysis import DOMINANT
from scr_orbit import SEEDS, A, B, Pair, records
from scr_search import coefficients, setup
from scr_visual import Visual


def visits():
    return pd.read_csv("input/scr_visits.csv", dtype={"source_id": str, "transit_id": str})


def pairs():
    f = visits()
    a = f[(f.source_id == A) & ~f.multi].reset_index(drop=True)
    b = f[(f.source_id == B) & ~f.multi].reset_index(drop=True)
    ok = (np.abs(a.day.values[:, None] - b.day.values) < 60.0 / 86400.0) & (
        a.u.values[:, None] * b.u.values + a.v.values[:, None] * b.v.values > 0.999999
    )
    keep = ok & (ok.sum(0) == 1) & (ok.sum(1)[:, None] == 1)
    i, j = np.nonzero(keep)
    return a, b, a.iloc[i].reset_index(drop=True), b.iloc[j].reset_index(drop=True)


def fields(z, name, boolean=False):
    s = z[name].strip()
    assert s.startswith("(") and s.endswith(")")
    tokens = s[1:-1].split(",")[1:]
    assert len(tokens) == 9
    if boolean:
        return np.array([t.strip() == "true" for t in tokens])
    return np.array(tokens, dtype=float)


def ccd():
    _, b, _, d = pairs()
    rows = read("input/scr_epochs.csv")
    star = [a for a in rows if a["source_id"] == A]
    data = {a["transit_id"]: a for a in rows if a["source_id"] == B}
    refs = np.array([fields(r, "obs_time_tcb")[0] for r in star])
    summary = []
    marks = []
    for r in b.itertuples(index=False):
        x = data[r.transit_id]
        t = fields(x, "obs_time_tcb")
        dist = abs(refs - t[0]) * 1.0e-9
        k = dist.argmin()
        near = star[k] if dist[k] < 60.0 else None
        y = fields(x, "centroid_pos_al")
        s = fields(x, "centroid_pos_error_al")
        used = fields(x, "used_by_agis_al", True)
        valid = used & np.isfinite(y) & np.isfinite(s) & (s > 0) & (t > 0)
        ok = valid & (abs(y - np.median(y[valid])) <= 5.0 * np.hypot(s, np.median(s[valid])))
        assert int(ok.sum()) == r.n
        z = np.average(y[ok], weights=s[ok] ** -2)
        assert abs(z - r.y) < 1.0e-7
        chi = np.sum(((y[ok] - z) / s[ok]) ** 2)
        reduced = chi / (r.n - 1)
        varied = np.hypot(0.2, r.formal * max(1.0, np.sqrt(reduced)))
        summary.append(
            dict(
                transit_id=r.transit_id,
                day=r.day,
                tcb=r.day - EPOCH,
                n=r.n,
                red_chi=reduced,
                formal=r.formal,
                sigma=r.sigma,
                sigma_scatter=varied,
                sigma_fit=np.hypot(r.sigma, 2.5),
                sigma_fit_scatter=np.hypot(varied, 2.5),
                af_spread=np.ptp(y[ok]),
                median_minus_mean=np.median(y[ok]) - z,
                g=x["g_mag"],
                ac_rate=x["ac_rate"],
                proc=x["transit_proc_flags"],
                blended=x["blended"],
                matched=r.transit_id in set(d.transit_id),
                raw_A=near["transit_id"] if near else "",
                raw_A_blended=near["blended"] if near else "",
                raw_A_n=fields(near, "used_by_agis_al", True).sum() if near else "",
                time_gap_s=dist[k] if near else "",
            )
        )
        for j in range(9):
            marks.append(
                dict(
                    transit_id=r.transit_id,
                    af=j + 1,
                    used=used[j],
                    kept=ok[j],
                    value=y[j],
                    sigma=s[j],
                    difference=y[j] - z,
                    flag=int(fields(x, "ccd_proc_flags")[j]),
                )
            )
    return summary, marks


def signal():
    best = max(
        (a for a in read("results/scr_ecc_shapes.csv") if a["statistic"] == "score"),
        key=lambda a: float(a["score"]),
    )
    return float(best["day"]), float(best["ecc"]), float(best["phase"]), coefficients(best, "score")


def special(label, meta, images=None):
    common = setup("joint")
    if label == "joint":
        return common
    masks = {
        "matched": dict(skip=[a["transit_id"] for a in meta if not a["matched"]]),
        "scatter": dict(errors={a["transit_id"]: a["sigma_scatter"] for a in meta}),
        "without extreme": dict(exclude=DOMINANT),
        "conservative noise": dict(jitter=5.0),
        "all unblended": dict(full=True),
        "drift": dict(refit=True),
    }
    m = Pair(records() if images is None else images, **masks[label])
    r, _ = m.best([common[1]["theta"], SEEDS[1], SEEDS[5]])
    return m, r


def score_fit(label, m, r, shape):
    w = m.fixed(*shape)
    fixed = m.fit(r["theta"], offset=w)
    amp = m.fit(r["theta"], extra=w[:, None])
    u = m.white(w)
    q = m.tangent(amp)
    sigma = 1.0 / np.linalg.norm(u - q @ (q.T @ u))
    dg = r["z"] ** 2 - fixed["z"] ** 2
    return dict(
        label=label,
        n_a=int((~m.b).sum()),
        n_b=int(m.b.sum()),
        images=m.n,
        chi2=r["chi"],
        gain_full=dg.sum(),
        gain_a=np.sum(dg[: m.ng][~m.b]),
        gain_b=np.sum(dg[: m.ng][m.b]),
        gain_image=dg[m.ng :].sum(),
        scale=amp["beta"][-1],
        sigma_scale=sigma,
        gain_scale=r["chi"] - amp["chi"],
        valid=fixed["ok"] and amp["ok"],
    )


def test_linear(b, X, sigma, which):
    p, e, ph, c = signal()
    x, y = xy(b.day.values - EPOCH, p, e, ph)
    wave = np.column_stack([x * b.u, y * b.u, x * b.v, y * b.v]) @ c
    W = X / sigma[:, None]
    assert np.linalg.matrix_rank(W) == W.shape[1]
    Q = np.linalg.qr(W)[0]
    mat = np.stack([b.y.values, wave], axis=1) / sigma[:, None]
    z, v = (mat - Q @ (Q.T @ mat)).T
    a = (v @ z) / (v @ v)
    return dict(
        which=which,
        n=len(z),
        rank=W.shape[1],
        chi0=z @ z,
        scale=a,
        sigma=1.0 / np.linalg.norm(v),
        gain_fixed=2.0 * (z @ v) - v @ v,
        gain_free=(v @ z) ** 2 / (v @ v),
    )


def differences(summary):
    a, b, r, d = pairs()
    rows = []
    error = {x["transit_id"]: x["sigma_scatter"] for x in summary}
    for order in (2, 3):
        mx = design(a, degree=order)
        p = np.linalg.lstsq(mx / a.sigma.values[:, None], a.y / a.sigma, rcond=None)[0]
        m = 2 * order + 3
        correction = (design(r, order)[:, :m] - design(d, order)[:, :m]) @ p[:m]
        delta = d.assign(y=d.y - r.y + correction, sigma=np.hypot(d.sigma, r.sigma))
        for key, obs in [
            ("B", b),
            ("B without extreme", b[b.transit_id != DOMINANT]),
            ("B paired only", d),
            ("B minus A", delta),
        ]:
            t = design(obs, degree=order)
            if key == "B minus A":
                t = np.column_stack([t, r.colour])
            for mode in ("baseline", "scatter"):
                sig = obs.sigma.values
                if mode == "scatter":
                    sig = np.array([error[k] for k in obs.transit_id])
                    if key == "B minus A":
                        sig = np.hypot(sig, r.sigma.values)
                result = test_linear(obs, t, np.hypot(sig, 2.5), key)
                rows.append(dict(order=order, error=mode, **result))
    save("results/scr_pair_test.csv", rows)


def main():
    meta, marks = ccd()
    save("results/scr_ccd.csv", marks)
    m, r = setup("joint")
    shape = signal()
    w = m.fixed(*shape)
    test = m.fit(r["theta"], offset=w)
    d = r["z"][: m.ng] * m.sig
    e = test["z"][: m.ng] * m.sig
    rows = records()
    out = []
    for k in (
        "joint",
        "matched",
        "scatter",
        "without extreme",
        "conservative noise",
        "all unblended",
        "drift",
    ):
        mm, rr = special(k, meta)
        val = score_fit(k, mm, rr, shape)
        print(k, mm.ng, round(val["gain_full"], 3), round(val["scale"], 3), flush=True)
        out.append(val)
    save("results/scr_validation.csv", out)
    differences(meta)
    im = Visual(rows)
    base = im.best([SEEDS[j] for j in (0, 1, 3, 4, 6)])
    offset = im.proposal(shape)
    fixed = im.best([base["theta"], SEEDS[1], SEEDS[5]], offset)
    amp = im.best([base["theta"], SEEDS[1], SEEDS[5]], scale=offset)
    save(
        "results/scr_image_test.csv",
        [
            dict(
                day=shape[0],
                chi0=base["chi"],
                gain_fixed=base["chi"] - fixed["chi"],
                scale=amp["b"][-1],
                sigma=amp["sigma"],
                gain_scale=base["chi"] - amp["chi"],
            )
        ],
    )
    for item in meta:
        key = item["transit_id"]
        j = np.flatnonzero(m.g.transit_id.values == key)[0]
        mm = Pair(rows, exclude=key)
        rr = mm.fit(r["theta"])
        value = score_fit(key, mm, rr, shape)
        assert rr["ok"] and value["valid"]
        item.update(
            residual=d[j],
            conditional_residual=e[j],
            signal=w[j],
            standardized=r["z"][j],
            phase=(m.t[j] / shape[0] + shape[2]) % 1.0,
            scan_angle=np.rad2deg(np.arctan2(m.u[j], m.v[j])),
            point_gain=r["z"][j] ** 2 - test["z"][j] ** 2,
            leave_gain=value["gain_full"],
            leave_scale=value["scale"],
            leave_sigma=value["sigma_scale"],
            model_shift=d[j] - e[j],
        )
        if key == DOMINANT:
            print("Influential", item, flush=True)
    save("results/scr_influence.csv", meta)


if __name__ == "__main__":
    main()
