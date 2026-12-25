"""Native fits for the sky-stratified 200 pc experiment. Uses direct.run and its checkpoints."""
import argparse
from pathlib import Path
import direct
import numpy as np
import pandas as pd

from frames import require
from native import FIELDS, dark_mass
from real_dr4 import series, save
from volume import VOLUME, sample

BATCH = ("sky_a", "sky_b")


def fit(tag, folder):
    """The observation check is separate from the choice of hosts and from the injections."""
    import gaiamock as gm
    import gaiamock.dr4 as dr

    require(gm.__version__ == "1.1.0", "Wrong solver")
    v = sample(folder).query("batch==@tag").set_index("source_id")
    gs = pd.read_csv(
        folder / (tag + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
    )
    ep = pd.read_parquet(folder / (tag + "_epochs.parquet"))
    check = pd.read_csv(folder / (tag + "_counts.csv.gz"), index_col="source_id")
    require(set(gs.index) == set(check.index) == set(v.index), "Missing volume trial data")
    require(set(ep.source_id) == set(check.index[check.n.gt(0)]), "Wrong reduced transit set")
    for col in ("phot_g_mean_mag", "bp_rp", "parallax", "ipd_frac_multi_peak"):
        np.testing.assert_allclose(gs.reindex(v.index)[col], v[col], rtol=1.0e-7)
    meta, rows = [], []
    by_id = ep.groupby("source_id")
    for sid in sorted(v.index):
        x = by_id.get_group(sid) if check.at[sid, "n"] else ep.iloc[:0]
        g = gs.loc[sid]
        h = v.loc[sid]
        t, psi, pf, y, err, tid = series(x)
        k = dr.k_for_fit(g.phot_g_mean_mag, g.bp_rp)[0]
        bias = dr.fill_parallax_bias(g.tentative_parallax_bias, g.phot_g_mean_mag, g.bp_rp)[0]
        distance = 1000.0 / (g.parallax - bias)
        meta.append(
            dict(
                star=int(h.star),
                design="volume",
                source_id=int(sid),
                donor_id=int(sid),
                sky=int(h.sky),
                n=len(t),
                n_target=len(t),
                host_msun=h.host_msun,
                distance_pc=distance,
                g=g.phot_g_mean_mag,
                color=g.bp_rp,
                k=k,
                ipd=g.ipd_frac_multi_peak,
                median_sigma_mas=k * np.median(err) if len(err) else np.nan,
                stratum=int(h.stratum),
                weight=h.weight,
                half=int(h.half),
                near=bool(h.near),
                group=h.group,
            )
        )
        r = dr.fit_catalog_solution(
            t,
            psi,
            pf,
            y,
            err,
            g.phot_g_mean_mag,
            g.bp_rp,
            g.tentative_parallax_bias,
            source_id=int(sid),
            transit_id=tid,
            ipd_frac_multi_peak=g.ipd_frac_multi_peak,
            run_jackknife="auto",
            perspective=dr.perspective_inputs(g),
        )
        admitted = bool(r["in_catalog"])
        vis = dr.catalog.visibility_periods(t)
        if len(t) < 13 or vis < 12:
            require(
                not admitted and r["status"] == "insufficient_coverage", "Coverage rule changed"
            )
        row = dict(
            source_id=int(sid),
            star=int(h.star),
            n=len(t),
            visibility=vis,
            admitted=admitted,
            status=r["status"],
            bits=int(r.get("flag_bits", -1)),
            triage=bool(r["triage_pass"]),
            template=bool(r["template_used"]),
            perspective_corrected=r["perspective_corrected"],
            solution=None,
        )
        row.update({name: r.get(name, np.nan) for name in FIELDS})
        row["fit_mj"] = dark_mass(row["mass_function_msun"], h.host_msun)
        if admitted:
            row["solution"] = (
                np.r_[r["parameters"], r["covariance"][np.tril_indices(12)]].astype("<f8").tobytes()
            )
        rows.append(row)
        if len(rows) % 100 == 0:
            print(tag, len(rows), "stellar refits", flush=True)
    results = pd.DataFrame(rows)
    save(results, folder / (tag + "_real.parquet"))
    pd.DataFrame(meta).sort_values("star").to_csv(
        folder / (tag + "_hosts.tsv"), sep="\t", index=False
    )
    print(tag, len(results), "stars", results.admitted.sum(), "admissions", flush=True)


def covered_frames(folder, dest):
    """Materialize the series with at least 13 epochs for direct.run. Keep all original indices and weights."""
    from dr4_epochs import compress

    dest.mkdir(exist_ok=True, parents=True)
    for tag in BATCH:
        h = direct.frame(tag, folder)
        base = lambda suffix: folder / (tag + suffix)
        save_to = lambda suffix: dest / (tag + suffix)
        g = pd.read_csv(base("_source.csv.gz"), float_precision="round_trip")
        o = pd.read_parquet(base("_real.parquet"))
        e = pd.read_parquet(base("_epochs.parquet"))
        ids = h.loc[h.n >= 13, "source_id"]
        require(
            set(e.source_id) == set(h.loc[h.n > 0, "source_id"]), "Mismatch in available transits"
        )
        h[h.n >= 13].to_csv(save_to("_hosts.tsv"), sep="\t", index=False)
        compress(g[g.source_id.isin(ids)], save_to("_source.csv.gz"))
        save(o[o.source_id.isin(ids)], save_to("_real.parquet"))
        save(e[e.source_id.isin(ids)], save_to("_epochs.parquet"))


def short_trials(folder, stars, profile, blocks):
    """Triage rejects series with fewer than 13 epochs whatever their ordinates.

    Evaluate the pipeline on the actual arrays, including zero-length arrays.
    For short series use measured coordinates and, where possible, add the
    signal. No noise estimation is meaningful before this deterministic veto.
    """
    import gaiamock.dr4 as dr
    import native as nt
    from gaiamock.dr4.catalog import c_funcs

    nt.STATE.update(dr=dr, c=c_funcs())
    out = []
    for tag in BATCH:
        h = direct.frame(tag, folder)
        g = pd.read_csv(
            folder / (tag + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
        )
        ep = pd.read_parquet(folder / (tag + "_epochs.parquet"))
        for s in h[h.star.isin(stars) & h.n.lt(13)].itertuples(index=False):
            sid = int(s.source_id)
            meta = g.loc[sid].to_dict()
            x = ep[ep.source_id == sid]
            require(len(x) == s.n, "Wrong number of short-series epochs")
            a = {
                k: np.ascontiguousarray(x[k].to_numpy())
                for k in ("t", "psi", "pf", "error", "transit_id")
            }
            y = np.ascontiguousarray(x.y.to_numpy())
            for block in range(blocks):
                for geom in nt.draw_grid(s.source_id, profile, block):
                    trial, p, m, e, _, _, _, _, w = geom
                    true = m if profile == "field" else nt.twin_masses(s.host_msun, m)[1] * nt.MJ
                    signal = nt.injected(s, a, geom, profile) if s.n else np.empty(0)
                    for noise in ("synthetic", "residual"):
                        for injected in (False, True):
                            r = direct.solve(s, a, meta, y + signal if injected else y)
                            require(
                                not r["admitted"] and r["status"] == "insufficient_coverage",
                                "A short series received an orbit",
                            )
                            r.update(
                                star=int(s.star),
                                block=block,
                                trial=int(trial),
                                noise=noise,
                                injected=injected,
                                true_days=p if injected else np.nan,
                                true_mj=true if injected else np.nan,
                                true_e=e if injected else np.nan,
                                area=w,
                            )
                            if profile == "twins":
                                r["q_true"] = m if injected else np.nan
                            out.append(r)
    return pd.DataFrame(out)


def run_survey(args):
    # Keep every star in the trials and in the denominator. The usual reader
    # groups actual observation rows, so handle zero and short series separately.
    h = pd.concat([direct.frame(tag, args.folder) for tag in BATCH]).sort_values("star")
    if args.limit:
        h = h.iloc[: args.limit]
    selected = h.star.to_numpy()
    short = h.loc[h.n.lt(13), "star"].to_numpy()
    local = argparse.Namespace(**vars(args))
    local.folder = args.work / "nonempty" / args.profile
    local.out = args.work / "fitted"
    local.limit = len(h) - len(short) if args.limit else 0
    covered_frames(args.folder, local.folder)
    parts = []
    if len(short) < len(h):
        direct.run(local)
        parts.append(pd.read_parquet(local.out / (args.profile + ".parquet")))
    if len(short):
        parts.append(short_trials(args.folder, short, args.profile, args.blocks))
    r = pd.concat(parts, ignore_index=True)
    keys = ["star", "block", "trial", "noise", "injected"]
    n = 64 if args.profile == "field" else 48
    require(not r.duplicated(keys).any() and set(r.star) == set(selected), "Incorrect trial IDs")
    require(r.groupby("star").size().eq(n * args.blocks).all(), "Trial count changed")
    args.out.mkdir(parents=True, exist_ok=True)
    direct.put(r.sort_values(keys), args.out / (args.profile + ".parquet"))
    print(
        args.profile,
        len(h),
        "stars",
        len(short),
        "short or empty series",
        len(r),
        "evaluations",
        r.admitted.sum(),
        "admitted",
        flush=True,
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("mode", choices=["fit", "sky_a", "sky_b", "planets", "twins"])
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path)
    p.add_argument("--work", type=Path)
    p.add_argument("--blocks", type=int, default=3)
    p.add_argument("--limit", type=int, default=0)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--chunk", type=int, default=3)
    args = p.parse_args()
    if args.mode in ("fit", *BATCH):
        for tag in BATCH:
            if args.mode in ("fit", tag):
                fit(tag, args.folder)
        return
    if args.work is None:
        p.error("Specify a separate --work path for volume checkpoints")
    if args.limit and (args.out is None or args.out.resolve() == args.folder.resolve()):
        p.error("Supply a separate --out folder for a partial run")
    if args.out is None:
        args.out = args.folder
    # Reuse the field and twin RNG profiles. Source IDs are part of every seed.
    args.profile = "field" if args.mode == "planets" else "twins"
    run_survey(args)


if __name__ in ("__main__", "__mp_main__"):
    # The worker pool uses spawn. Register the same frame in the CLI and child processes.
    direct.TAGS.update(field=BATCH, twins=BATCH)
if __name__ == "__main__":
    main()
