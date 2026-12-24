"""Fit the real target and matched controls with analytic and empirical 2-D models."""
import numpy as np
from observations import (
    ROOT,
    C,
    CACHE,
    INPUT,
    OUT,
    FILES,
    b,
    gw,
    csv_rows,
    read,
    controls,
    archived_records,
)
from profiles import train, fit

Q = 0.05625
SIZES = (6, 12)


def extract(im, ast, primary=False, mask=None, *, catalogue=None):
    """Load flux-normalized CCDs. Alignment by (source_id, transit_id, AF)."""
    if not ast or im["g_class"] != "0":
        return
    if (
        not primary
        and catalogue is None
        and (ast["blended"] != "false" or ast["multipeak"] != "false")
    ):
        return
    tab = {
        **gw.decode(im, gw.AF_COLUMNS + ("sample_size_ac", "shear_term_ac")),
        **gw.decode(ast, gw.AST_COLUMNS),
    }
    tid = im["transit_id"]
    samples = np.array([gw.numeric(v) for v in gw.tokens(im["af19_samples"])])
    row = int(im["ccd_row"])
    if row == 4 and samples.size == 1836:
        if not np.isnan(samples[1620:]).all() or any(
            tab[k][9] != 0 for k in ("n_samp_al", "n_samp_ac")
        ):
            raise ValueError("corrupt row-4 padding")
        samples = samples[:1620]
    if len(samples) != (1620 if row == 4 else 1836):
        # The December CSV for one training star truncates the array at
        # 1620 even on rows with AF9. Never impute the missing samples.
        if not primary and len(samples) == 1620 and row != 4:
            return
        raise ValueError("unexpected AF size")
    for j in range(1, 9 if row == 4 else 10):
        m = 6 if j == 1 else 12
        if not tab["used_by_agis_al"][j] or tab["n_samp_al"][j] != 18 or tab["n_samp_ac"][j] != m:
            continue
        if primary and (tid, j) not in mask:
            continue
        i = 0 if j == 1 else 108 + 216 * (j - 2)
        z = samples[i : i + 18 * m].reshape(18, m)
        w = tab["sample_size_al"][j]
        x0 = tab["sample_pos_al"][j] + (m - 1) / 2 * tab["shear_term_al"][j]
        u = tab["centroid_pos_al"][j]
        h = np.deg2rad(tab["scan_pos_angle"][j])
        t = (tab["obs_time_tcb"][j] + gw.numeric(ast["obs_time_bary_corr"])) / 3.15576e16 - 7.5
        p = gw.numeric(ast["parallax_factor_al"])
        val = (-42.74 * np.sin(h) + 65.188 * np.cos(h)) * t + 25.17 * p if primary else u
        if catalogue is not None:
            # Independent catalogue pairs. Express A relative to this transit's
            # own astrometric tangent point before projecting its linear motion.
            if primary:
                raise ValueError("conflicting source policies")
            de = (float(catalogue["ra"]) - float(ast["ra0"]) + 180) % 360 - 180
            de *= 3.6e6 * np.cos(np.deg2rad(float(ast["dec0"])))
            dn = (float(catalogue["dec"]) - float(ast["dec0"])) * 3.6e6
            val = (
                (de + float(catalogue["pmra"]) * t) * np.sin(h)
                + (dn + float(catalogue["pmdec"]) * t) * np.cos(h)
                + float(catalogue["parallax"]) * p
            )
            if not np.isfinite([t, h, p, u, val, tab["colour_factor_al"][j]]).all():
                continue
        cx = (val - x0) / w
        if not (
            np.isfinite(z).all()
            and 4 < cx < 13
            and 57 < w < 61
            and z.sum() > 10000
            and abs(z.sum(1).argmax() - cx) < 1.5
        ):
            continue
        yield dict(
            sid=im["source_id"],
            tid=tid,
            row=row,
            af=j,
            gate=int(tab["gates"][j]),
            t=t,
            h=h,
            p=p,
            u=u,
            c=tab["colour_factor_al"][j],
            w=w,
            x0=x0,
            cx=cx,
            ac_scale=tab["sample_size_ac"][j],
            shear_al=tab["shear_term_al"][j],
            shear_ac=tab["shear_term_ac"][j],
            Z=np.pad(z / z.sum(), ((0, 0), (0, 12 - m))),
        )


def target():
    i = gw.read_csv(INPUT / "images.csv", gw.AF_COLUMNS)
    a = gw.read_csv(INPUT / "astrometry.csv", gw.AST_COLUMNS)
    kept, counts, _ = gw.select(i, a)
    mask = {(r["transit_id"], r["af"]): r["time_group"] for r in kept}
    cells = [d for tid, im in i.items() for d in extract(im, a.get(tid), True, mask)]
    if len(cells) != gw.PILOT["used_windows"] or len(cells) != len(mask):
        raise ValueError(f"target windows changed {counts}")
    cells.sort(key=lambda d: (d["t"], d["tid"], d["af"]))
    for d in cells:
        d["group"] = mask[d["tid"], d["af"]]
    return {k: np.array([d[k] for d in cells]) for k in cells[0]}


def control_cells():
    rows = []
    short = {}
    for key, entry in FILES.items():
        if not key.endswith("EPOCH_IMAGE.zip"):
            continue
        ids = entry["source_ids"]
        ast = archived_records(INPUT / key.replace("_IMAGE", "_ASTROMETRY"), ids)
        index = {(d["source_id"], d["transit_id"]): d for d in ast}
        for im in archived_records(INPUT / key, ids):
            k = im["source_id"], im["transit_id"]
            if (
                im["g_class"] == "0"
                and im["ccd_row"] != "4"
                and im["af19_samples"].count(",") == 1619
            ):
                short[k[0]] = short.get(k[0], 0) + 1
            rows.extend(extract(im, index.get(k)))
        print("controls", key, len(rows), flush=True)
    rows.sort(key=lambda r: (r["sid"], r["tid"], r["af"]))
    if len(set((d["sid"], d["tid"], d["af"]) for d in rows)) != len(rows):
        raise ValueError("duplicate control window")
    b.save_json(OUT / "control_short_records.json", short)
    return {k: np.array([d[k] for d in rows]) for k in rows[0]}


def geometry(t, label):
    if label in ("catalogue", "detector", "reversed"):
        return 104.382 + 3.575 * t, -252.513 + 12.179 * t
    if label not in ("speckle", "no2014", "recent"):
        raise ValueError(label)
    r = read("speckle_sources.tsv", C / "followup")
    keep = [
        d
        for d in r
        if float(d["byear"]) >= (2015 if label == "recent" else 2013)
        and (label != "no2014" or int(float(d["byear"])) != 2014)
    ]
    tt, rho, pa = np.array(
        [[float(u[k]) for k in ("jd", "sep_mas", "trial_PA_deg")] for u in keep]
    ).T
    X = np.c_[np.ones(len(tt)), (tt - b.EPOCH) / b.YEAR]
    points = rho[:, None] * np.c_[np.sin(np.radians(pa)), np.cos(np.radians(pa))]
    return (np.c_[np.ones(len(t)), t] @ np.linalg.lstsq(X, points, rcond=None)[0]).T


def offsets(d, I, m, label):
    east, north = geometry(d["t"][I], label)
    h = d["h"][I]
    u = east * np.sin(h) + north * np.cos(h)
    v = -east * np.cos(h) + north * np.sin(h)
    if label == "detector":
        mat = np.stack(
            [d[k][I] for k in ("w", "shear_al", "shear_ac", "ac_scale")], axis=1
        ).reshape(-1, 2, 2)
        return (np.linalg.inv(mat) @ np.c_[u, v][:, :, None])[:, :, 0].T
    return u / d["w"][I], v / (176.8 * (12 / m)) * (-1 if label == "reversed" else 1)


def squared(Z, M):
    return np.sum((Z - M) ** 2, axis=(1, 2))


def mask_size(d, m):
    return (d["af"] == 1) == (m == 6)


def calibration(d, ctrl):
    templates = {}
    meta = controls()
    val = np.isin(ctrl["sid"], [i["source_id"] for i in meta if i["role"] == "holdout"])
    counts = []
    for row in meta:
        I = ctrl["sid"] == row["source_id"]
        counts.append(
            dict(
                **row,
                windows=I.sum(),
                transits=len(set(ctrl["tid"][I])),
                AF1=(I & mask_size(ctrl, 6)).sum(),
                others=(I & mask_size(ctrl, 12)).sum(),
            )
        )
        if min(counts[-1]["AF1"], counts[-1]["others"]) == 0:
            raise ValueError("control lacks one of the two sizes")
    b.write_table(OUT / "control_counts.tsv", counts)
    coverage = []
    for key in np.unique(d["gate"]):
        coverage.append(
            dict(
                gate=int(key),
                target=int(sum(d["gate"] == key)),
                train=int(sum((~val) & (ctrl["gate"] == key))),
                test=int(sum(val & (ctrl["gate"] == key))),
            )
        )
    print("gates", coverage, flush=True)
    b.write_table(OUT / "gates.tsv", coverage)
    report = []
    by_star = []
    for m in SIZES:
        I = mask_size(ctrl, m)
        for name, M in [("train", I & ~val), ("holdout", I & val)]:
            templates[f"{name}{m}"] = train(ctrl["Z"][M, :, :m], ctrl["cx"][M])
        J = I & val
        Z = ctrl["Z"][J, :, :m]
        cx = ctrl["cx"][J]
        for method, ps in [("analytic", None), ("empirical", templates[f"train{m}"])]:
            # Batching keeps the memory cost bounded for thousands of images.
            result = [fit(Z[k : k + 256], cx[k : k + 256], ps=ps) for k in range(0, len(Z), 256)]
            par, model = map(np.concatenate, zip(*result))
            err = (par[:, 0] - cx) * ctrl["w"][J]
            loss = squared(Z, model)
            for star in [None] + list(np.unique(ctrl["sid"][J])):
                s = (ctrl["sid"][J] == star) if star else np.ones(len(Z), bool)
                r = dict(
                    m=m,
                    method=method,
                    train=int(sum(I & ~val)),
                    validation=int(sum(s)),
                    signed_mas=np.median(err[s]),
                    med_abs_mas=np.median(abs(err[s])),
                    p90_abs_mas=np.percentile(abs(err[s]), 90),
                    median_SSE=np.median(loss[s]),
                )
                if star:
                    by_star.append(dict(source_id=star, **r))
                else:
                    report.append(r)
                    print(r, flush=True)
    np.savez(CACHE / "templates.npz", **templates)
    b.write_table(OUT / "control_validation.tsv", report)
    b.write_table(OUT / "control_by_star.tsv", by_star)
    return templates


# The primary estimator and prespecified sensitivity reductions.
VARIANTS = {
    "pilot": (0.054, "catalogue", "analytic"),
    "flipped": (0.054, "reversed", "analytic"),
    "empirical": (Q, "catalogue", "train"),
    "low_q": (0.035, "catalogue", "train"),
    "pilot_q": (0.054, "catalogue", "train"),
    "high_q": (0.075, "catalogue", "train"),
    "speckle": (Q, "speckle", "train"),
    "no2014": (Q, "no2014", "train"),
    "recent": (Q, "recent", "train"),
    "detector": (Q, "detector", "train"),
    "emp_flipped": (Q, "reversed", "train"),
    "alternate": (Q, "catalogue", "holdout"),
}


def transits(d):
    return sorted(np.unique(d["tid"]), key=lambda k: np.median(d["t"][d["tid"] == k]))


def reduce_images(d, templates, analytic_only=False):
    n = len(d["t"])
    loss = {}
    pos = {}
    params = {}
    recipes = {
        "analytic_single": (0.0, "catalogue", "analytic"),
        "emp_single": (0.0, "catalogue", "train"),
        "alternate_single": (0.0, "catalogue", "holdout"),
        **VARIANTS,
    }
    for name, (q, label, method) in recipes.items():
        if analytic_only and method != "analytic":
            continue
        loss[name] = np.empty(n)
        pos[name] = np.empty(n)
        params[name] = np.empty((n, 6))
        for m in SIZES:
            I = mask_size(d, m)
            Z = d["Z"][I, :, :m]
            dx, dy = offsets(d, I, m, label)
            ps = None if method == "analytic" else templates[f"{method}{m}"]
            p, M = fit(Z, d["cx"][I], dx, dy, ps, q)
            pos[name][I] = d["x0"][I] + d["w"][I] * p[:, 0]
            loss[name][I] = squared(Z, M)
            params[name][I] = p
    y = dict(gaia=d["u"])
    stats = []
    for name, (q, label, method) in recipes.items():
        if name not in loss:
            continue
        anchor = {
            "analytic": "analytic_single",
            "train": "emp_single",
            "holdout": "alternate_single",
        }[method]
        if q:
            y[name] = d["u"] + pos[name] - pos[anchor]
            if name == "empirical":
                y["direct"] = pos[name]
        else:
            y[name] = pos[name]
        g = d["group"]
        wins = loss[name] < loss[anchor]
        stats.append(
            dict(
                method=name,
                q=q,
                geometry=label,
                profile=method,
                windows=n,
                gain_windows=int(sum(wins)),
                group_majorities=int(sum(np.mean(wins[g == k]) > 0.5 for k in np.unique(g))),
                median_SSE=np.median(loss[name]),
                median_shift_mas=np.median(abs(pos[name] - pos[anchor])),
                x_clipped=int(sum(abs(params[name][:, 0] - d["cx"]) >= 0.899999)),
            )
        )
    records = []
    for tid in transits(d):
        s = d["tid"] == tid
        values = {k: np.median(d[k][s]) for k in ("t", "h", "p", "c")}
        records.append(
            dict(
                transit_id=tid,
                group=int(d["group"][s][0]),
                n=int(s.sum()),
                bjd_tcb=b.EPOCH + b.YEAR * values["t"],
                **values,
                **{k: np.median(v[s]) for k, v in y.items()},
            )
        )
    legacy = ROOT / "work/pilot/matched2D.csv"
    if legacy.exists():
        pilot = csv_rows(legacy)
        assert [r["transit_id"] for r in records] == [r["transit_id"] for r in pilot]
        for key, old in zip(
            ("t", "h", "p", "c", "gaia", "pilot"),
            ("t_years", "scan_rad", "pf", "colour", "Gaia", "differential"),
        ):
            np.testing.assert_allclose(
                [r[key] for r in records], [float(r[old]) for r in pilot], atol=2e-7, rtol=0
            )
        print("Verified against original pilot", flush=True)
    print(
        "median loss and wins",
        [(r["method"], round(r["median_SSE"], 7), r["gain_windows"]) for r in stats],
        flush=True,
    )
    if analytic_only:
        return
    np.savez_compressed(CACHE / "positions.npz", **params)
    b.write_table(OUT / "transits.tsv", records)
    b.write_table(OUT / "image_summary.tsv", stats)
    b.write_table(
        OUT / "image_residuals.tsv",
        [
            dict(
                transit_id=d["tid"][i],
                group=g[i],
                af=d["af"][i],
                gate=d["gate"][i],
                row=d["row"][i],
                **{k: v[i] for k, v in loss.items()},
            )
            for i in range(n)
        ],
    )
    b.write_table(
        OUT / "relative_geometry.tsv",
        [
            dict(model=label, year_offset=t, east_mas=e, north_mas=v)
            for label in ("catalogue", "speckle", "no2014", "recent")
            for t, (e, v) in zip(
                (-2.0, 0.0, 2.0), np.array(geometry(np.array([-2.0, 0.0, 2.0]), label)).T
            )
        ],
    )


def run():
    d = target()
    np.savez_compressed(CACHE / "windows.npz", **d)
    ctrl = control_cells()
    templates = calibration(d, ctrl)
    reduce_images(d, templates)


if __name__ == "__main__":
    run()
