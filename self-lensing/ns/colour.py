"""Simultaneous per-transit G/BP/RP search and individual AF outlier audit."""

from search_ns import *
from single_visit import scores
from scipy.stats import chi2
from signals import mad


def af_audit(sid, x):
    path = base / "phot" / f"{sid}.npz"
    if not path.is_file():
        return []
    with np.load(path) as d:
        t, f, e, tid, flags, good = [
            d[k] for k in ["t", "flux", "err", "tid", "flags", "good"]
        ]
    flux, sd, z, w = scores(f, e, good)
    tg = (t * w).sum(1)
    h = abs(dtime(x, tg)) < duration(x)[:, None] * 0.5
    valid = h.any(0)
    if not valid.any():
        return []
    order = np.argsort(tg)
    j = order[valid[order]]
    # Shift the entire transit series. The support includes all allowed trial visits.
    shiftmax = np.array(
        [np.roll(z[order], k)[valid[order]].max() for k in range(len(order))]
    )
    a = []
    for i in j:
        u = good[i]
        dev = f[i, u] - flux[i]
        wt = w[i, u]
        dropped = flux[i] - dev * wt / (1 - wt)
        pred = x[h[:, i]]
        limb = np.clip(3 * (1 - pred[:, 5] / pred[:, 4]), 0, 1)
        peak = pred[:, 4] * (1 - limb + limb * np.sqrt(1 - pred[:, 2] ** 2))
        a.append(
            dict(
                transit_id=int(tid[i]),
                btjd=tg[i],
                hits=int(h[:, i].sum()),
                nAF=u.sum(),
                AF_z=z[i],
                AF_ppm=1e6 * (flux[i] / np.median(flux) - 1),
                AF_min_drop_z=(dropped.min() - np.average(flux, weights=sd**-2))
                / sd[i],
                AF_median_ppm=(np.median(f[i, u]) / np.median(flux) - 1) * 1e6,
                p_constant=chi2.sf(np.sum((dev / e[i, u]) ** 2), u.sum() - 1),
                flagged=int(((flags[i, u] & 128) > 0).sum()),
                trial_peak_ppm=np.median(peak),
                p_AF_scan=np.mean(shiftmax >= z[i] - 1e-10),
            )
        )
    return a


def multicolour(d, x):
    d = d.sort_values("gt").reset_index(drop=True)
    res = d[["transit_id", "gt"]].copy()
    valid = np.ones(len(d), bool)
    lo = np.full(len(d), np.inf)
    hi = -lo
    counts = {}
    for b in ["g", "bp", "rp"]:
        t, f, e = [d[b + c].to_numpy().copy() for c in ["t", "f", "e"]]
        j = np.isfinite(t + f + e) & (f > 0) & (e > 0)
        if b == "g":
            j &= d.n.to_numpy() >= 5
        valid &= j
        counts["n_" + b] = j.sum()
        f[~j] = np.nan
        if j.any():
            m = np.median(f[j])
            s = np.sqrt(e**2 + max(0, mad(f[j]) ** 2 - np.median(e[j]) ** 2))
            res[b + "_ppm"] = (f / m - 1) * 1e6
            res[b + "_z"] = (f - m) / s
        else:
            res[b + "_ppm"] = res[b + "_z"] = np.nan
        lo = np.minimum(t, lo)
        hi = np.maximum(t, hi)
    counts["complete"] = valid.sum()
    band_hits = abs(dtime(x, res["gt"].to_numpy())) < duration(x)[:, None] * 0.5
    both = np.maximum(abs(dtime(x, lo)), abs(dtime(x, hi))) < duration(x)[:, None] * 0.5
    both[:, ~valid] = False
    res["three_hits"] = both.sum(0)
    res["G_hits"] = band_hits.sum(0) * (res.g_z.notna().to_numpy())
    res["zmin"] = res[["g_z", "bp_z", "rp_z"]].min(axis=1, skipna=False)
    ix = (res.three_hits > 0).to_numpy()
    counts.update(
        n_trial_visits=ix.sum(),
        n_G_trials=(res.G_hits > 0).sum(),
        draws_any=both.any(1).sum(),
    )
    res["p_min_scan"] = np.nan
    if ix.any():
        z = res.zmin.to_numpy()[valid]
        null = np.array([np.max(np.roll(z, k)[ix[valid]]) for k in range(len(z))])
        res.loc[ix, "p_min_scan"] = [np.mean(null >= v - 1e-10) for v in res.zmin[ix]]
    return res[(res.G_hits > 0) | ix], counts


if __name__ == "__main__":
    data = pd.read_parquet("cache/epoch_photometry.parquet")
    a = cohort()
    counts = []
    events = []
    for r in a[a.active].itertuples():
        d = data[data.source_id == r.source_id]
        x = trajectories(r)
        q, c = multicolour(d, x)
        flags = af_audit(r.source_id, x)
        if flags:
            q = q.merge(pd.DataFrame(flags), on="transit_id", how="outer")
        counts.append(
            dict(
                source_id=r.source_id,
                origin=r.origin,
                primary=r.phot_primary,
                n_raw=len(d),
                **c,
            )
        )
        if len(q):
            events.append(
                q.assign(
                    source_id=r.source_id,
                    origin=r.origin,
                    p_visit=q.three_hits / r.n_valid,
                )
            )
    c = pd.DataFrame(counts)
    v = pd.concat(events, ignore_index=True)
    v["p_min_family"] = (v.p_min_scan * (c.n_trial_visits > 0).sum()).clip(upper=1)
    v["p_AF_family"] = (
        v.p_AF_scan * v[v.AF_z.notna()].groupby(["source_id", "origin"]).ngroups
    ).clip(upper=1)
    v["transit_id"] = "id" + v.transit_id.astype(str)
    v.to_csv(out / "events.csv", index=False, float_format="%.10g")
    c.to_csv(out / "colours.csv", index=False)
    print(c[c.primary].iloc[:, 3:].sum())
    for name in ["three_hits", "G_hits", "AF_z"]:
        q = v[v[name].notna() if name == "AF_z" else v[name] > 0].drop_duplicates(
            ["source_id", "transit_id"]
        )
        print(name, len(q), q.source_id.nunique())
    print(
        v.nlargest(9, "AF_z")[
            [
                "source_id",
                "transit_id",
                "AF_z",
                "AF_min_drop_z",
                "p_constant",
                "AF_ppm",
                "trial_peak_ppm",
                "g_z",
                "bp_z",
                "rp_z",
                "p_AF_scan",
            ]
        ].to_string(index=False)
    )
    print(
        v[v.three_hits > 0]
        .nlargest(6, "zmin")[
            ["source_id", "gt", "g_z", "bp_z", "rp_z", "p_min_scan", "p_visit"]
        ]
        .to_string(index=False)
    )
