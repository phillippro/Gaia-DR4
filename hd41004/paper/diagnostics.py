"""Target selection, control of light ratio and astrometric diagnostics."""
import numpy as np
from observations import b, gw, OUT, INPUT, CACHE, read, speckle
from predict import design, observed
from reduce import offsets, mask_size, Q, transits
from profiles import fit


def ratio():
    # Only windows outside the 42 orbit transits enter this grid check.
    d = observed()
    im = gw.read_csv(INPUT / "images.csv", gw.AF_COLUMNS)
    ast = gw.read_csv(INPUT / "astrometry.csv", gw.AST_COLUMNS)
    old = set(d["transit_id"])
    spare = {k: v for k, v in im.items() if k not in old}
    both = {
        k: dict(v, used_by_agis_al="(false,true,true,true,true,true,true,true,true,true)")
        for k, v in ast.items()
        if k not in old
    }
    # Missing centroid or colour values are irrelevant to pixel photometry.
    for r in both.values():
        r["centroid_pos_al"] = r["colour_factor_al"] = "(0,0,0,0,0,0,0,0,0,0)"
    selected, _, _ = gw.select(spare, both)
    selected = [s for s in selected if s["af"] > 1 and abs(s["pilot_al_mas"]) > 180]
    from reduce import extract

    mask = {(r["transit_id"], r["af"]) for r in selected}
    rows = [d for tid, r in spare.items() for d in extract(r, both.get(tid), True, mask)]
    if len(rows) != len(mask):
        raise ValueError("flux samples changed")
    a = {k: np.array([v[k] for v in rows]) for k in rows[0]}
    assert not set(a["tid"]) & old
    ps = np.load(CACHE / "templates.npz")["train12"]
    dx, dy = offsets(a, np.ones(len(rows), bool), 12, "catalogue")
    grid = np.arange(3, 27) * 0.005
    costs = []
    for q in grid:
        p, M = fit(a["Z"], a["cx"], dx, dy, ps, q)
        costs.append(np.sum((M - a["Z"]) ** 2 / np.maximum(0.001, M), axis=(1, 2)))
    best = grid[np.argmin(costs, axis=0)]
    rec = []
    for tid in transits(a):
        I = a["tid"] == tid
        rec.append(
            dict(
                transit_id=tid,
                windows=sum(I),
                ratio=np.median(best[I]),
                bjd=b.EPOCH + b.YEAR * np.median(a["t"][I]),
                multipeak=ast[tid]["multipeak"],
            )
        )
    b.write_table(OUT / "unused_ratios.tsv", rec)
    qs = np.array([r["ratio"] for r in rec])
    g = np.cumsum(np.r_[True, np.diff([r["bjd"] for r in rec]) > 4])
    G = np.unique(g)
    rng = np.random.default_rng(441)
    sims = [
        np.median(np.concatenate([qs[g == k] for k in batch]))
        for batch in rng.choice(G, (5000, len(G)))
    ]
    summary = dict(
        windows=len(best),
        transits=len(qs),
        groups=len(G),
        ratio_16_50_84=np.percentile(qs, [16, 50, 84]).tolist(),
        bootstrap_median_025_975=np.percentile(sims, [2.5, 97.5]).tolist(),
        grid_edge_windows=int(sum((best == grid.min()) | (best == grid.max()))),
    )
    print(summary, flush=True)
    b.save_json(OUT / "unused_q.json", summary)
    return np.median(qs)


def corrected(A, templates, pars, q, geometry):
    # Sensitivity using the Julian epochs in the consolidated SOAR table.
    t = A["t"]
    east, north = 0, 0
    if geometry == "SOAR":
        records = [r for r in speckle() if 2013 <= r["year"] <= 2022.5]
        T, pa, rho = np.array(
            [[r["year"] - 2017.5, np.radians(r["pa_deg"]), r["sep_mas"]] for r in records]
        ).T
        values = rho[:, None] * np.c_[np.sin(pa), np.cos(pa)]
        mat = np.linalg.lstsq(np.c_[np.ones(len(T)), T], values, rcond=None)[0]
        east, north = (np.c_[np.ones(len(t)), t] @ mat).T
    y = np.empty(len(t))
    for m in (6, 12):
        I = mask_size(A, m)
        dx, dy = offsets(A, I, m, "catalogue")
        if geometry == "SOAR":
            h = A["h"][I]
            dx = (east[I] * np.sin(h) + north[I] * np.cos(h)) / A["w"][I]
            dy = (-east[I] * np.cos(h) + north[I] * np.sin(h)) / (176.8 * 12 / m)
        p, M = fit(A["Z"][I, :, :m], A["cx"][I], dx, dy, templates[f"train{m}"], q)
        y[I] = A["u"][I] + A["w"][I] * (p[:, 0] - pars["emp_single"][I, 0])
    return y


def extra(q):
    a = dict(np.load(CACHE / "windows.npz"))
    p = dict(np.load(CACHE / "positions.npz"))
    ps = dict(np.load(CACHE / "templates.npz"))
    emp = a["u"] + a["w"] * (p["empirical"][:, 0] - p["emp_single"][:, 0])
    alt = dict(soar=corrected(a, ps, p, Q, "SOAR"), refit_q=corrected(a, ps, p, q, "catalogue"))
    d = observed()
    rows = []
    for i, tid in enumerate(d["transit_id"]):
        I = a["tid"] == tid
        common = I & np.isin(a["gate"], [4, 7, 8])
        no_af1 = I & (a["af"] > 1)
        assert np.isclose(np.median(emp[I]), d["empirical"][i])
        rows.append(
            dict(
                transit_id=tid,
                common_ccds=sum(common),
                af2to9=sum(no_af1),
                common_gates=np.median(emp[common]) if common.any() else "",
                no_af1=np.median(emp[no_af1]),
                **{k: np.median(v[I]) for k, v in alt.items()},
            )
        )
    b.write_table(OUT / "alternatives.tsv", rows)


def geometry_diagnostics():
    d = observed()
    rows = []
    theta = np.arctan2(104.382, -252.513)
    rotation = np.array([[np.sin(theta), np.cos(theta)], [np.cos(theta), -np.sin(theta)]])
    methods = [
        "gaia",
        "pilot",
        "empirical",
        "low_q",
        "pilot_q",
        "high_q",
        "speckle",
        "alternate",
        "detector",
    ]
    for name in methods:
        X = design(d)
        X[:, 6:8] *= 0.5
        y = d[name]
        P = np.linalg.pinv(X)
        par = P @ y
        res = y - X @ par
        # Cluster sandwich for diagnostic scale only, with a CR1 correction.
        G = d["group"]
        n = len(G)
        ng = max(G)
        scores = np.stack([P[:, G == k] @ res[G == k] for k in np.unique(G)])
        V = scores.T @ scores * ng / (ng - 1) * (n - 1) / (n - X.shape[1])
        r = rotation @ par[6:8]
        E = rotation @ V[6:8, 6:8] @ rotation.T
        rows.append(
            dict(
                method=name,
                plx=par[2],
                east=par[6],
                north=par[7],
                toward_B=r[0],
                cross=r[1],
                se_east=np.sqrt(V[6, 6]),
                se_north=np.sqrt(V[7, 7]),
                se_toward=np.sqrt(E[0, 0]),
                se_cross=np.sqrt(E[1, 1]),
                residual_sigma=np.sqrt(res @ res / (n - X.shape[1])),
            )
        )
    b.write_table(OUT / "acceleration.tsv", rows)
    # Compare test residuals in matched folds and the break-down by image quality.
    rows = read("image_residuals.tsv")
    cat = gw.read_csv(INPUT / "astrometry.csv", gw.AST_COLUMNS)
    assert all(cat[i]["blended"] == "true" for i in d["transit_id"])
    result = []
    for method, base in [("empirical", "emp_single"), ("pilot", "analytic_single")]:
        for label, subset in [("all", rows)] + [
            (str(k), [r for r in rows if int(r["group"]) == k]) for k in np.unique(d["group"])
        ]:
            a, c = np.array([[float(r[base]), float(r[method])] for r in subset]).T
            result.append(
                dict(
                    method=method,
                    group=label,
                    n=len(a),
                    winmean=np.mean(c < a),
                    ratio_medians=np.median(c) / np.median(a),
                    median_ratio=np.median(c / a),
                )
            )
    b.write_table(OUT / "image_groups.tsv", result)


if __name__ == "__main__":
    geometry_diagnostics()
    extra(ratio())
