"""Orbit uncertainty for all reference detections and possible entrants in the 200 pc analysis."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import GROUPS, INPUT, OUTPUT, band, groups, write, require
from boundary import refit
from dr4_epochs import DIRECT, reduce
from entrants import broad, window
from orbit_uncertainty import resample
from overlap import invert
from volume import VOLUME
from volume_stellar import stellar
from volume_catalogue import sample_frame

EXTRA = "surveyextra"


def pool(folder):
    a = sample_frame(folder)[0]
    mask = a.eligible & a.unflagged & window(a.mass_function_msun, 3.0, 30.0)
    h = a.loc[mask].copy().sort_index()
    old = broad()
    h["subset"] = old["subset"].reindex(h.index).fillna(EXTRA)
    h["original"] = h.selected
    h["M1"] = h.host_msun
    h["g"] = h.phot_g_mean_mag
    h["n_target"] = 0
    require(
        set(a.index[a.eligible & a.selected]) == set(h.index[h.original]),
        "Missing volume detection",
    )
    require(
        h.index.is_unique
        and len(h) == 726
        and h.original.sum() == 448
        and h.subset.eq(EXTRA).sum() == 252,
        "Different volume guard sample",
    )
    return h.join(
        stellar(folder)[["mass_flame", "mass_flame_upper", "mass_flame_lower", "flags_flame"]]
    )


def acquire(h, folder, root, fetch):
    hosts = h[h.subset.eq(EXTRA)]
    if fetch:
        import download_dr4 as dd

        d = root / EXTRA
        d.mkdir(parents=True, exist_ok=True)
        ids = list(map(int, hosts.index))
        qry = "SELECT " + dd.META + " FROM gaiadr4.gaia_source WHERE source_id IN ({values})"
        dd.tap(ids, d, "meta", qry, len(ids))
        dd.epochs(ids, d / "delivery.vot")
    reduce(root, EXTRA, folder, hosts=hosts)


def draws(h, folder):
    pieces, meta = [], []
    for tag, t in h.groupby("subset"):
        base = folder if tag == EXTRA else DIRECT
        prefix = "" if tag == "target" else tag + "_"
        z = pd.read_parquet(base / (prefix + "draws.parquet"))
        fit = pd.read_parquet(base / (tag + "_real.parquet")).set_index("source_id").loc[t.index]
        if tag == "target":
            fit = fit.join(pd.read_csv(DIRECT / "profile.tsv", sep="\t", index_col="source_id"))
        match = fit.admitted & fit.bits.eq(0)
        if tag == EXTRA:
            require(match[t.original].all(), "Changed primary admission")
        else:
            require(match.all(), "Changed catalogue masks")
        fit["refit_match"] = match
        np.testing.assert_allclose(fit.period_days, t.days, rtol=1.0e-6)
        np.testing.assert_allclose(fit.mass_function_msun, t.mass_function_msun, rtol=1.0e-5)
        check = fit.period_days.gt(1000.0) & match
        np.testing.assert_allclose(
            fit.loc[check, "lp_ess"], fit.loc[check, "profile_ess"], rtol=1.0e-5
        )
        retained = [
            np.unpackbits(np.frombuffer(v.keep, dtype=np.uint8), count=v.n).sum()
            for v in fit.itertuples()
        ]
        np.testing.assert_array_equal(retained, t.n_epochs)
        meta.append(fit[["profile_ess", "n", "parallax_corrected_mas", "refit_match"]])
        pieces.append(z[z.source_id.isin(t.index)])
    p = pd.concat(pieces, ignore_index=True).sort_values(["source_id", "draw"])
    require(
        np.array_equal(p.source_id, np.repeat(h.index, 2048))
        and np.array_equal(p.draw, np.tile(np.arange(2048), len(h))),
        "Bad joint draw ordering",
    )
    h = h.join(pd.concat(meta)[["profile_ess", "n", "refit_match"]])
    days, parallax, fm, amp = [
        p[k].to_numpy().reshape(len(h), 2048)
        for k in ("days", "parallax_mas", "mass_function_msun", "a0_mas")
    ]
    np.testing.assert_allclose((amp / parallax) ** 3 / (days / 365.25) ** 2, fm, rtol=1.0e-10)
    return h, days, parallax, fm


def report(h, folder, dest, rep):
    h, days, plx, fm = draws(h, folder)
    m = invert(fm, h.host_msun.to_numpy()[:, None])
    keep = (m >= 5.0) & (m < 20.0)
    bands = band(days, h.host_msun.to_numpy()[:, None], m)
    v = h[
        [
            "subset",
            "original",
            "host_msun",
            "days",
            "mass_mj",
            "n",
            "n_epochs",
            "profile_ess",
            "mass_flame",
            "flags_flame",
            "refit_match",
        ]
    ].copy()
    v["in_mass"] = keep.mean(1)
    for label in ("centre", "inner", "outer"):
        v[label + "_and_selected"] = (keep & (bands == label)).mean(1)
    write(v.reset_index(), "volume_orbit_profiles", dest)
    print(
        len(v),
        "objects,",
        v.original.sum(),
        "detections,",
        round(v.in_mass.sum(), 3),
        "expected in fitted band",
        flush=True,
    )
    rows = []
    for j, (name, gate, flame) in enumerate(
        [
            ("selected_only", h.original, False),
            ("adopted", h.host_msun.gt(0), False),
            ("log_prior", h.host_msun.gt(0), False),
            ("stellar_10pct", h.host_msun.gt(0), False),
            ("parallax_cmd", h.host_msun.gt(0), False),
            ("flame_uncertainty", h.mass_flame.gt(0), True),
            ("matching_refit", h.refit_match, False),
        ]
    ):
        t = h.loc[gate].copy()
        if flame:
            t["host_msun"] = t.mass_flame
        r = resample(
            name,
            rep,
            t,
            days[gate],
            plx[gate],
            fm[gate],
            20122660 + j,
            pool=True,
            mass_errors=flame,
        )
        r.update(n_possible=len(t), n_original=t.original.sum())
        print(name, len(t), r["ratio_median"], r["ratio_lo"], r["ratio_hi"], flush=True)
        rows.append(r)
    write(rows, "volume_orbit_scaling", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--archive", type=Path)
    p.add_argument("--fetch", action="store_true")
    p.add_argument("--refit", action="store_true")
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    a = p.parse_args()
    if a.fetch and not a.archive:
        p.error("Supply a raw archive path for downloads")
    h = pool(a.folder)
    if a.archive:
        acquire(h, a.folder, a.archive, a.fetch)
    if a.refit:
        refit(a.folder, a.folder, EXTRA, h[h.subset.eq(EXTRA)], check_release=True)
    report(h, a.folder, a.out, a.rep)
