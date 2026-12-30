"""Same-passage covariance and out-of-field transfer. Limit BLAS to one thread."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sample import DESIGN, project

DT = np.array([0.0, 1, 3, 10, 20, 40, 61])
AC = np.array([0.0, 0.025, 0.075, 0.15, 0.30, 0.5, 0.82])
SEP = np.array([0.0, 0.025, 0.075, 0.15, 0.30, 0.5, 0.75, 1.01])
CHANNELS = ["AL", "G"]
FEATURES = [
    "pass",
    "medium",
    "short",
    "same_row",
    "row_short",
    "colour",
    "similar",
    "fast",
]
B = 2000
F = ["LMC", "SMC"]


def bootweights(ns):
    rng = np.random.default_rng(491621)
    return np.column_stack([rng.multinomial(n, np.ones(n) / n, size=B) for n in ns])


def xyz(d):
    a, b = np.deg2rad(d.ra.to_numpy()), np.deg2rad(d.dec.to_numpy())
    return np.column_stack([np.cos(a) * np.cos(b), np.sin(a) * np.cos(b), np.sin(b)])


def shuffle(d, ys):
    """Break contemporaneity, retaining each source, FoV, and paired channel values."""
    ix = np.arange(len(d))
    rng = np.random.default_rng(4093)
    for k in d.groupby(["source_id", "fov"], sort=False).indices.values():
        ix[k] = rng.permutation(k)
    return ys[ix]


def covariance(d):
    ys = (
        d[CHANNELS].to_numpy()
        - d.groupby("source_id")[CHANNELS].transform("mean").to_numpy()
    )
    perm = shuffle(d, ys)
    t, z, r = d.t.to_numpy(), d.ac.to_numpy(), d.row.to_numpy()
    sky = xyz(d)
    bins = (len(DT) - 1) * (len(AC) - 1)
    splits = {
        "joint": bins,
        "time": len(DT) - 1,
        "ac": len(AC) - 1,
        "sky": len(SEP) - 1,
        "row": 2,
        "all": 1,
        "near": 1,
        "far": 1,
    }
    offsets = np.cumsum([0] + list(splits.values()))
    stats = np.zeros((d.block.nunique(), offsets[-1], 11))
    for ix in d.groupby("passage", sort=False).indices.values():
        if len(ix) < 2:
            continue
        h = d.block.iloc[ix[0]]
        ii, jj = np.triu_indices(len(ix), k=1)
        i, j = ix[ii], ix[jj]
        sep = np.rad2deg(2 * np.arcsin(0.5 * np.linalg.norm(sky[i] - sky[j], axis=1)))
        dt, ac = abs(t[i] - t[j]), abs(z[i] - z[j])
        sel = (sep >= 10.0 / 3600) & (dt < DT[-1])
        i, j, dt, ac, sep = (q[sel] for q in (i, j, dt, ac, sep))
        if not len(i):
            continue
        assert np.all(d.source_id.values[i] != d.source_id.values[j])
        a, g = ys[i].T
        b, k = ys[j].T
        it = np.searchsorted(DT, dt, side="right") - 1
        iz = np.searchsorted(AC, ac, side="right") - 1
        ih = np.searchsorted(SEP, sep, side="right") - 1
        assert iz.max() < len(AC) - 1 and ih.max() < len(SEP) - 1
        ab = perm[i] * perm[j]
        obs = [
            np.ones(len(i)),
            a * b,
            g * k,
            0.5 * (a * k + b * g),
            0.5 * (a * a + b * b),
            0.5 * (g * g + k * k),
            ab[:, 0],
            ab[:, 1],
            dt,
            ac,
            sep,
        ]
        codes = (it * (len(AC) - 1) + iz, it, iz, ih, (r[i] != r[j]).astype(int))
        for n, code in enumerate(codes):
            for col, q in enumerate(obs):
                stats[h, offsets[n] : offsets[n + 1], col] += np.bincount(
                    code, weights=q, minlength=offsets[n + 1] - offsets[n]
                )
        for col, q in enumerate(obs):
            stats[h, -3:, col] += [
                q.sum(),
                q[(dt < 3) & (ac < 0.075)].sum(),
                q[(dt >= 20) & (ac >= 0.30)].sum(),
            ]
    return stats, splits


def summarize_cov(stats, splits, ns, field):
    w = bootweights(ns)
    out = []
    j = 0
    for kind, n in splits.items():
        for x in range(n):
            a = stats[:, j]
            j += 1
            m = a.sum(0)
            b = w @ a
            if m[0] == 0:
                continue
            row = dict(
                field=field,
                axis=kind,
                bin=x,
                pairs=int(m[0]),
                episodes=int((a[:, 0] > 0).sum()),
                dt_s=m[8] / m[0],
                ac_deg=m[9] / m[0],
                sky_deg=m[10] / m[0],
            )
            for label, ind, edges in [
                ("dt", x // (len(AC) - 1) if kind == "joint" else x, DT),
                ("ac", x % (len(AC) - 1) if kind == "joint" else x, AC),
                ("sky", x, SEP),
            ]:
                if kind == {"dt": "time", "ac": "ac", "sky": "sky"}[label] or (
                    kind == "joint" and label != "sky"
                ):
                    row[label + "_lo"] = edges[ind]
                    row[label + "_hi"] = edges[ind + 1]
            for channel, col in [("AL", 1), ("G", 2), ("AL_G", 3)]:
                row[channel + "_cov"] = m[col] / m[0]
                row[channel + "_lo"], row[channel + "_hi"] = np.nanpercentile(
                    b[:, col] / np.where(b[:, 0] > 0, b[:, 0], np.nan), [2.5, 97.5]
                )
                denom = m[col + 3] if col < 3 else np.sqrt(m[4] * m[5])
                row[channel + "_rho"] = m[col] / denom
                if col < 3:
                    row[channel + "_shuffle"] = m[col + 5] / m[0]
            out.append(row)
    return out


def get_cov(data, out):
    parts = []
    cov = []
    for f, d in data.items():
        c, splits = covariance(d)
        parts.append(c)
        cov += summarize_cov(c, splits, [len(c)], f)
    cov += summarize_cov(np.concatenate(parts), splits, [len(c) for c in parts], "Both")
    tab = pd.DataFrame(cov)
    tab.to_csv(out / "covariance.csv", index=False, float_format="%.10g")
    print(
        tab.query("axis in ['all','near','far']")[
            [
                "field",
                "axis",
                "pairs",
                "AL_cov",
                "AL_lo",
                "AL_hi",
                "G_cov",
                "G_lo",
                "G_hi",
            ]
        ].to_string(index=False)
    )


def datasets(base):
    return {f: pd.read_parquet(base / (f + "_sample.parquet")) for f in F}


def predict_features(d, al_only=False):
    """Five rotating reference folds. No target residuals, even from a different band."""
    t, z, r = d.t.to_numpy(), d.ac.to_numpy(), d.row.to_numpy()
    sky = xyz(d)
    col, mag = d.bp_rp.to_numpy(), d.phot_g_mean_mag.to_numpy()
    folds = d.fold.to_numpy()
    # The second column is unused padding in AL-only tests.
    cols = ["AL", "AL"] if al_only else CHANNELS
    y = d[cols].to_numpy()
    perm = shuffle(d, y)
    sig = d.groupby("source_id")[cols].transform("std").to_numpy()
    assert (
        np.isfinite(sig).all() and (sig > 0).all()
    ), "Supply full series with valid scatter"
    w = np.clip((np.array([100.0, 3.0]) / sig) ** 2, 0.08, 5)
    terms = np.column_stack([w, w * y, w * perm])
    x = np.zeros((len(d), len(FEATURES), 4))
    for i in d.groupby("passage", sort=False).indices.values():

        def delta(a):
            return np.abs(a[i, None] - a[i])

        mask = (delta(folds) > 0) & (
            (sky[i] @ sky[i].T) < np.cos(np.deg2rad(10 / 3600))
        )
        dt, da = delta(t), delta(z)
        broad = np.exp(-0.5 * ((dt / 10) ** 2 + (da / 0.20) ** 2))
        short = np.exp(-0.5 * ((dt / 2) ** 2 + (da / 0.05) ** 2))
        same = delta(r) == 0
        similar = np.exp(-0.5 * ((delta(col) / 0.4) ** 2 + (delta(mag) / 0.8) ** 2))
        kernels = (
            1.0,
            broad,
            short,
            same,
            same * np.exp(-0.5 * (dt / 5) ** 2),
            similar,
            similar * broad,
            np.exp(-0.5 * (dt / 2) ** 2),
        )
        for j, k in enumerate(kernels):
            q = (mask * k) @ terms[i]
            x[i, j] = q[:, 2:] / np.tile(3 + q[:, :2], 2)
    design = d[DESIGN].values
    for i in d.groupby("source_id", sort=False).indices.values():
        v = x[i].reshape(len(i), len(FEATURES), 2, 2)
        u = v[:, :, :, 0].reshape(len(i), -1)
        v[:, :, :, 0] = project(design[i], u).reshape(v.shape[:3])
        v[:, :, :, 1] -= v[:, :, :, 1].mean(axis=0)
        x[i] = v.reshape(len(i), len(FEATURES), 4)
    return x


def compare(data, features, al_only=False):
    scores = []
    coefs = []
    for fi, f in enumerate(F):
        train = F[1 - fi]
        test = data[f]
        ref = data[train]
        for ch, cname in enumerate(CHANNELS[:1] if al_only else CHANNELS):
            for model in ["pass", "colour", "kernels", "shuffle"]:
                cc = ch + 2 * (model == "shuffle")
                inds = {"pass": [0], "colour": [0, 5]}.get(
                    model, list(range(len(FEATURES)))
                )
                m = len(inds)
                x = features[train][:, inds, cc]
                xt = features[f][:, inds, cc]
                scale = np.sqrt((x * x).mean(axis=0))
                z = x / scale
                beta = (
                    np.linalg.solve(
                        z.T @ z + 0.02 * len(z) * np.eye(m), z.T @ ref[cname].values
                    )
                    / scale
                )
                coefs.extend(
                    dict(
                        train=train,
                        test=f,
                        channel=cname,
                        model=model,
                        feature=FEATURES[inds[j]],
                        beta=b,
                    )
                    for j, b in enumerate(beta)
                )
                y = test[cname].to_numpy()
                pred = xt @ beta
                sc = pd.DataFrame(
                    dict(
                        field=f,
                        model=model,
                        channel=cname,
                        block=test.block,
                        source=test.source_id,
                        y2=y**2,
                        post2=(y - pred) ** 2,
                        pred2=pred**2,
                        n=1,
                        mag=test.phot_g_mean_mag,
                    )
                )
                scores.append(sc)
    return pd.concat(scores, ignore_index=True), pd.DataFrame(coefs)


def summary(scores):
    rows = []
    for field in [*F, "Both"]:
        ss = scores if field == "Both" else scores.loc[scores.field == field]
        for (channel, model), s in ss.groupby(["channel", "model"]):
            base = dict(
                field=field,
                channel=channel,
                model=model,
                n=len(s),
                stars=s.source.nunique(),
            )
            u = s.groupby(["field", "block"])[["n", "y2", "post2", "pred2"]].sum()
            v = s.groupby(["field", "source"])[["n", "y2", "post2"]].sum()
            n, r, q, p = u.sum()
            row = {
                **base,
                "rms": np.sqrt(r / n),
                "after": np.sqrt(q / n),
                "prediction_rms": np.sqrt(p / n),
                "variance_pct": 100 * (1 - q / r),
                "rms_pct": 100 * (1 - np.sqrt(q / r)),
                "rms_drop": np.sqrt(r / n) - np.sqrt(q / n),
                "quadrature": np.sqrt(max(0, (r - q) / n)),
                "stars_improved": int((v.post2 < v.y2).sum()),
                "median_star_pct": np.median(100 * (1 - np.sqrt(v.post2 / v.y2))),
            }
            for name, obj in [("block", u), ("source", v)]:
                w = bootweights(obj.groupby(level=0).size())
                boot = w @ obj.to_numpy()
                row[name + "_lo"], row[name + "_hi"] = np.percentile(
                    100 * (1 - np.sqrt(boot[:, 2] / boot[:, 1])), [2.5, 97.5]
                )
                if name == "block":
                    row["var_lo"], row["var_hi"] = np.percentile(
                        100 * (1 - boot[:, 2] / boot[:, 1]), [2.5, 97.5]
                    )
            rows.append(row)
    return pd.DataFrame(rows)


def main(base, out):
    out.mkdir(exist_ok=True, parents=True)
    data = datasets(base)
    features = {}
    counts = []
    for f, d in data.items():
        counts.append(
            dict(
                field=f,
                stars=d.source_id.nunique(),
                visits=len(d),
                n_pass=d.passage.nunique(),
                n_block=d.block.nunique(),
                n_al=d.n_al.sum(),
                n_g=d.n_g.sum(),
                t0=d.t.min(),
                t1=d.t.max(),
                mag_min=d.phot_g_mean_mag.min(),
                mag_max=d.phot_g_mean_mag.max(),
                med_stars_per_pass=d.groupby("passage").size().median(),
                n_af4=d.dt_g.notna().sum(),
                max_dt4=d.dt_g.abs().max(),
            )
        )
        print("Reference predictions", f, flush=True)
        features[f] = predict_features(d)
    pd.DataFrame(counts).to_csv(out / "counts.csv", index=False)
    scores, coefs = compare(data, features)
    coefs.to_csv(out / "coefficients.csv", index=False, float_format="%.10g")
    scores.groupby(["field", "channel", "model", "block"])[
        ["n", "y2", "post2", "pred2"]
    ].sum().to_csv(out / "episodes.csv", float_format="%.12g")
    res = summary(scores)
    res.to_csv(out / "performance.csv", index=False, float_format="%.10g")
    print(
        res[
            [
                "field",
                "channel",
                "model",
                "rms",
                "after",
                "rms_pct",
                "block_lo",
                "block_hi",
                "stars_improved",
            ]
        ].to_string(index=False)
    )
    g = scores.query('model=="kernels"').copy()
    g["Gbin"] = g.mag.astype(int)
    bymag = (
        g.groupby(["field", "channel", "Gbin"])
        .agg(
            stars=("source", "nunique"),
            n=("n", "sum"),
            rms=("y2", "mean"),
            after=("post2", "mean"),
        )
        .reset_index()
    )
    bymag[["rms", "after"]] = np.sqrt(bymag[["rms", "after"]])
    bymag["gain_pct"] = 100 * (1 - bymag.after / bymag.rms)
    bymag.to_csv(out / "magnitude.csv", index=False, float_format="%.10g")
    get_cov(data, out)


if __name__ == "__main__":
    main(Path(sys.argv[1]), Path(sys.argv[2]))
