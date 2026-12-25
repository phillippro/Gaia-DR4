"""Reapply host and companion mass cuts to joint draws, including potential new entrants."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd

from audit import GROUPS, BANDS, OUTPUT, band, write
from boundary import expanded, refit
from dr4_epochs import DIRECT, reduce
from frames import raw, DEFAULT_ARCHIVE, require
from mass_checks import possible
from native import MJ
from overlap import invert
from star_checks import ap


def window(f, lo, hi):
    """All measured mass functions that can place the companion in [lo,hi] at any allowed M1."""
    return f.between((lo / MJ) ** 3 / (1.4 + lo / MJ) ** 2, (hi / MJ) ** 3 / (0.6 + hi / MJ) ** 2)


def broad():
    d, _ = raw(DEFAULT_ARCHIVE)
    h = d[d.o_ok & d.clean & d.o_flag_bits.eq(0) & d.d.le(500)].copy().sort_index()
    m = h.om / MJ
    h["fm_extract"] = m ** 3 / (h.M1 + m) ** 2
    a = h[window(h.fm_extract, 3, 30)].copy()
    h0 = expanded()
    a["original"] = a.index.isin(h0.index[h0.original])
    a["subset"] = np.where(a.original, "target", np.where(a.index.isin(h0.index), "edge", "wide"))
    a["n_target"] = 0
    require(
        len(a) == 916 and h0.index.isin(a.index).all() and possible().index.isin(a.index).all(),
        "The broad candidate pool must contain all possible point-estimate entrants",
    )
    return a


def extra():
    return broad().query("subset=='wide'")


def acquire(folder, archive, download=False):
    h = extra()
    if download:
        import download_dr4 as dd

        out = archive / "wide"
        out.mkdir(parents=True, exist_ok=True)
        ids = list(map(int, h.index))
        query = "SELECT " + dd.META + " FROM gaiadr4.gaia_source WHERE source_id IN ({values})"
        dd.tap(ids, out, "meta", query, 100)
        dd.epochs(ids, out / "delivery.vot")
    reduce(archive, "wide", folder, hosts=h)


def posterior_pool(folder):
    a = broad().join(ap(folder))
    s = []
    metadata = []
    for tag, data in a.groupby("subset"):
        name = "" if tag == "target" else tag + "_"
        y = pd.read_parquet(folder / (name + "draws.parquet"))
        m = pd.read_parquet(folder / (tag + "_real.parquet")).set_index("source_id")
        if tag == "target":
            m = m.join(pd.read_csv(folder / "profile.tsv", sep="\t", index_col="source_id"))
        require(
            set(m.index) == set(data.index) and m.admitted.all() and m.bits.eq(0).all(),
            "Changed real measurements in " + tag,
        )
        np.testing.assert_allclose(m.period_days, data.loc[m.index, "o_P"], rtol=1.0e-6)
        x = m.period_days.gt(1000.0)
        np.testing.assert_allclose(m.loc[x, "lp_ess"], m.loc[x, "profile_ess"], rtol=1.0e-5)
        require(
            y.groupby("source_id").size().eq(2048).all() and set(y.source_id) == set(data.index),
            "Missing profile samples",
        )
        metadata.append(m[["profile_ess", "period_days", "parallax_bias_mas", "fit_mj"]])
        s.append(y)
    d = pd.concat(s, ignore_index=True).sort_values(["source_id", "draw"])
    require(
        np.array_equal(d.source_id.to_numpy(), np.repeat(a.index.to_numpy(), 2048))
        and np.array_equal(d.draw.to_numpy(), np.tile(np.arange(2048), len(a))),
        "Misordered profile sample",
    )
    a = a.join(pd.concat(metadata))
    a["days"] = a.o_P
    a["mass_mj"] = a.om
    p, plx, fm, amp = [
        d[k].to_numpy().reshape(len(a), -1)
        for k in ("days", "parallax_mas", "mass_function_msun", "a0_mas")
    ]
    require((plx > 0).all() and (fm > 0).all(), "Nonpositive parallax or mass function")
    np.testing.assert_allclose((amp / plx) ** 3 / (p / 365.25) ** 2, fm, rtol=1.0e-10)
    return a, p, plx, fm


def membership(a, p, fm, dest):
    # These are conditional profile weights, not inverse inclusion probabilities.
    out = a[
        [
            "subset",
            "original",
            "M1",
            "om",
            "days",
            "fit_mj",
            "profile_ess",
            "mass_flame",
            "mass_flame_lower",
            "mass_flame_upper",
            "flags_flame",
        ]
    ].copy()
    for k, field in [("adopted", "M1"), ("flame", "mass_flame")]:
        use = a[field].notna()
        x = a.loc[use, field].to_numpy()[:, None]
        m = invert(fm[use], x)
        ok = (x >= 0.6) & (x <= 1.4) & (m >= 5) & (m < 20)
        central = band(p[use], x, m) == "centre"
        out.loc[use, "pass_" + k] = ok.mean(axis=1)
        out.loc[use, "central_" + k] = (ok & central).mean(axis=1)
    write(out.reset_index(), "expanded_membership", dest)
    rows = []
    for group, g in out.groupby("subset"):
        rows.append(
            dict(
                sample=group,
                n=len(g),
                long=int((g.days > 1000).sum()),
                ess_min=g.profile_ess.min(),
                ess_median=g.profile_ess.median(),
                n_flame=g.pass_flame.count(),
                adopted=g.pass_adopted.sum(),
                flame=g.pass_flame.sum(),
                adopted_central=g.central_adopted.sum(),
                flame_central=g.central_flame.sum(),
            )
        )
    write(rows, "expanded_counts", dest)


def report(folder, dest, rep):
    from orbit_uncertainty import resample

    a, p, plx, fm = posterior_pool(folder)
    membership(a, p, fm, dest)
    rows = []
    for j, (label, field, gate, error) in enumerate(
        [
            ("edge_only", "M1", a.subset.ne("wide"), False),
            ("adopted_4_25", "M1", window(a.fm_extract, 4, 25), False),
            ("adopted", "M1", a.M1.gt(0), False),
            ("log_prior", "M1", a.M1.gt(0), False),
            ("stellar_10pct", "M1", a.M1.gt(0), False),
            ("parallax_cmd", "M1", a.M1.gt(0), False),
            ("flame_point", "mass_flame", a.mass_flame.gt(0), False),
            ("flame_uncertainty", "mass_flame", a.mass_flame.gt(0), True),
            (
                "flame_high_snr",
                "mass_flame",
                a.mass_flame.gt(0) & a.flags_flame.str.match("00.0", na=False),
                True,
            ),
        ]
    ):
        h = a[gate].copy()
        h["host_msun"] = h[field]
        h["g"] = h.phot_g_mean_mag
        r = resample(
            label, rep, h, p[gate], plx[gate], fm[gate], 261224251 + j, pool=True, mass_errors=error
        )
        r.update(
            n_possible=len(h),
            n_original=int(h.original.sum()),
            n_caution=int(h.flags_flame.str[2].isin(["1", "3"]).sum()),
        )
        print(
            label,
            len(h),
            "initial",
            r["n_original"],
            "retained",
            r["retained_median"],
            "alpha",
            r["alpha_median"],
            "mode ratio",
            r["ratio_median"],
            flush=True,
        )
        rows.append(r)
    write(rows, "expanded_scaling", dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=DIRECT)
    p.add_argument("--archive", type=Path)
    p.add_argument("--download", action="store_true")
    p.add_argument("--refit", action="store_true")
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    args = p.parse_args()
    if args.download and not args.archive:
        p.error("Please set --archive to a new raw data directory")
    if args.archive:
        acquire(args.folder, args.archive, args.download)
    if args.refit:
        refit(args.folder, args.folder, "wide", extra())
    report(args.folder, args.out, args.rep)
