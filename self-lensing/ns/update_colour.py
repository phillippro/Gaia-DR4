"""Search G/BP/RP again at the local epoch fits and obtain source inventory."""

from colour import *
from refit import tmp

if __name__ == "__main__":
    d = pd.concat(
        [
            pd.read_parquet(Path(k) / "epoch_photometry.parquet")
            for k in ["cache", "additional"]
        ],
        ignore_index=True,
    )
    for b in ["g", "bp", "rp"]:
        d[b] = (
            np.isfinite(d[b + "t"] + d[b + "f"] + d[b + "e"])
            & (d[b + "e"] > 0)
            & (d[b + "f"] > 0)
        )
    d["g"] &= d.n >= 5
    d["triple"] = d.g & d.bp & d.rp
    d["raw"] = 1
    z = d.groupby("source_id")[["raw", "g", "bp", "rp", "triple"]].sum()
    print("Inventory", z.sum())
    z.to_csv(out / "inventory.csv")
    fits = pd.read_csv(out / "epoch_fit.csv")
    events = []
    summ = []
    for r in fits[fits.p_cross > 0].itertuples():
        sid = r.source_id
        with np.load(tmp / f"{sid}.npz") as a:
            x = a["x"]
        q, c = multicolour(d[d.source_id == sid], x)
        c.update(
            source_id=sid,
            n_draw=r.n_draw,
            p_cross=r.p_cross,
            p_any=c["draws_any"] / r.n_draw,
        )
        s = Series(sid, r.dur_h, r.P_fit)
        g, t = s.hits(x)
        c.update(n_AF=s.ng, n_T=s.nc, hit_G=int(g.sum()), hit_T=int(t.sum()))
        if (g | t).sum() >= 2:
            l = np.random.default_rng(sid).permutation(x[g | t])
            k = min(128, (len(l) + 1) // 2)
            c.update(
                simulate(
                    s, l[:k], l[k : k + 256], np.random.default_rng(100 + sid), N=4999
                )
            )
        summ.append(c)
        if len(q):
            events.append(q.assign(source_id=sid, p_visit=q.three_hits / r.n_draw))
    w = pd.DataFrame(summ)
    w.to_csv(out / "joint_scan.csv", index=False, float_format="%.10g")
    v = pd.concat(events, ignore_index=True)
    v["transit_id"] = "id" + v.transit_id.astype(str)
    v.to_csv(out / "joint_events.csv", index=False, float_format="%.10g")
    print(
        w[
            [
                "source_id",
                "p_cross",
                "p_any",
                "n_trial_visits",
                "n_AF",
                "n_T",
                "z",
                "z_rep",
                "z_neg",
                "fap_rep",
                "fit_factor",
            ]
        ]
        .round(5)
        .to_string(index=False)
    )
    print(
        v[v.three_hits > 0]
        .nlargest(6, "zmin")[
            ["source_id", "gt", "g_z", "bp_z", "rp_z", "p_min_scan", "p_visit"]
        ]
        .to_string(index=False)
    )
