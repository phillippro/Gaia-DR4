"""Point lens radius with correlated orbits. Requires sibling ../survey."""

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from multiprocessing import Pool
from types import SimpleNamespace

root = Path(__file__).resolve().parent
out = root / "results"
out.mkdir(exist_ok=True)
sys.path.insert(0, str(root.parent / "survey"))
from screen import targets
from orbit import base, samples, duration, dtime, TIC
from signals import Series
from search import simulate


def cohort():
    d = targets()
    g = pd.read_csv(base / "results/geometry.csv")
    assert np.all(d.source_id == g.source_id) and np.all(d.origin == g.origin)
    d = d.join(g[["n_draw", "p_cross", "n_valid", "n_cross", "p_plus"]])
    a = d[d.m2.between(1.2, 2.5)].copy()
    a["active"] = a.p_cross > 0
    a["preferred"] = ~a.source_id.duplicated()
    a["phot_primary"] = a.active & ~a.source_id.where(a.active).duplicated()
    assert (
        len(a) == 1215
        and a.source_id.nunique() == 845
        and a[a.active].source_id.nunique() == 148
    )
    return a


def trajectories(row):
    x = samples(row, int(row.n_draw))
    if row.source_id != TIC or row.origin != "NSS":
        x[:, 5] = 2e6 * x[:, 6] ** 2
        x[:, 4] = x[:, 5] / (1 - 0.5 / 3)
    assert len(x) == row.n_valid and sum(x[:, 2] < 1) == row.n_cross
    return x[x[:, 2] < 1]


def run(row):
    x = trajectories(row)
    sid = row.source_id
    h = np.median(duration(x)) * 24
    d = Series(sid, h, row.P)
    g, t = d.hits(x)
    u = np.clip(3 * (1 - x[:, 5] / x[:, 4]), 0, 1)
    z = dict(
        source_id=sid,
        origin=row.origin,
        label=row.label,
        preferred=row.phot_primary,
        M2=row.m2,
        rv=row.rv,
        period=row.P,
        n_valid=row.n_valid,
        n_cross=len(x),
        p_cross=row.p_cross,
        dur_h=h,
        peak_ppm=np.median(x[:, 4] * (1 - u + u * np.sqrt(1 - x[:, 2] ** 2))),
        re_over_r=np.median(x[:, 6]),
        n_G=d.ng,
        n_ccd=d.nccd,
        n_T=d.nc,
        n_sector=len(d.tess),
        hit_G=g.sum(),
        hit_T=t.sum(),
        hit_both=(g & t).sum(),
        hit_union=(g | t).sum(),
        p_G=g.sum() / row.n_valid if d.ng else np.nan,
        p_T=t.sum() / row.n_valid if d.nc else np.nan,
    )
    if not (g | t).any():
        return [z | dict(mode="GT", n_temp=0, n_inj=0)]
    rng = np.random.default_rng(sid % 2147483647 + 109)
    a = rng.permutation(x[g | t])
    k = min(128, (len(a) + 1) // 2)
    bank, trial = a[:k], a[k : k + 256]
    results = []
    for mode in (["GT", "G", "T"] if d.ng and d.nc else ["GT"]):
        b = Series(sid, h, row.P)
        if mode == "G":
            b.epochs = b.epochs[:1]
            b.tess = []
        if mode == "T":
            b.ng = 0
            b.epochs = b.epochs[1:]
        r = simulate(
            b, bank, trial, np.random.default_rng(616 + sid % 2147483647), N=3999
        )
        if mode == "G" and not g.any() or mode == "T" and not t.any():
            r["z"] = r["z_neg"] = r["fit_factor"] = np.nan
        results.append(z | dict(mode=mode, n_inj=0) | r)
    return results


if __name__ == "__main__":
    a = cohort()
    a["af"] = a.source_id.map(lambda s: (base / f"phot/{s}.npz").is_file())
    a["tess"] = a.source_id.map(lambda s: (base / f"tess/{s}.npz").is_file())
    a["nss_like"] = a.origin != "OO"
    a["oo"] = a.origin == "OO"
    a["over144"] = a.m2 >= 1.44
    a["transition"] = ~a.over144
    a.groupby("source_id").agg(
        n_solutions=("origin", "size"),
        nss_or_sb1=("nss_like", "max"),
        oo=("oo", "max"),
        m2_min=("m2", "min"),
        m2_max=("m2", "max"),
        over144=("over144", "max"),
        transition=("transition", "max"),
        p_cross_max=("p_cross", "max"),
        active=("active", "max"),
        AF=("af", "max"),
        TESS=("tess", "max"),
    ).reset_index().to_csv(out / "systems.csv", index=False)
    cols = "source_id origin label preferred active phot_primary n_draw n_valid n_cross p_cross p_plus ra dec g m1 m2 r1 P e i w tp sP se si sw stp rv".split()
    a[cols].to_csv(out / "solutions.csv", index=False)
    a.loc[a.active, "source_id"].drop_duplicates().to_csv(
        out / "ids.txt", index=False, header=False
    )
    work = [SimpleNamespace(**r) for r in a[a.active].to_dict("records")]
    with Pool(4) as p:
        rows = []
        for j, res in enumerate(p.imap(run, work)):
            rows.extend(res)
            if j % 15 == 0:
                print(j, flush=True)
    allres = pd.DataFrame(rows)
    r = allres.query("mode=='GT'").copy()
    n = (r.n_temp > 0).sum()
    r["p_family"] = (r.fap_rep * n).clip(upper=1)
    r["screen_pass"] = (
        (r.z_rep >= 6)
        & (r.p_family <= 0.01)
        & (r.z > r.z_neg)
        & r.fit_factor.between(0.25, 4)
    )
    r.to_csv(out / "combined.csv", index=False, float_format="%.10g")
    pair = allres[
        (allres.preferred) & (allres.n_G > 0) & (allres.n_T > 0) & (allres.n_inj > 0)
    ]
    assert (pair.groupby("source_id").size() == 3).all()
    pair.to_csv(out / "paired.csv", index=False, float_format="%.10g")
    print(
        pair.groupby("mode")[
            ["n_inj", "rec_phys", "rec_null", "rec_half", "rec_twice"]
        ].sum()
    )
    print(
        r.sort_values("z_rep", ascending=False)[
            ["source_id", "z", "z_neg", "z_rep", "fap_rep", "p_family", "fit_factor"]
        ].head()
    )
