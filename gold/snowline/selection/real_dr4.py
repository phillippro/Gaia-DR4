"""Fit real AIP measurements, and propagate orbit errors for all primary targets."""
import argparse
import os
from pathlib import Path

import numpy as np
import pandas as pd
from dr4_epochs import DIRECT, SETS, EPOCH_NAMES, sources
from frames import INPUT, candidates, require
from native import FIELDS, dark_mass, unpack
from overlap import posterior

EXTRA = (
    "parallax_bias_mas perspective_dchi2 perspective_corrected chi2_orbit template_alpha "
    "lp_ess lp_n_draws lp_dchi2_best lp_P_025 lp_P_975 lp_fm_16 lp_fm_50 lp_fm_84 "
    "lp_prob_P_gt_1p3 gap runner_up_period sigma_parallax_mas"
).split()


def inputs(tag, folder=DIRECT):
    h = sources().query("sample==@tag")
    g = pd.read_csv(
        folder / (tag + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
    )
    a = pd.read_parquet(folder / (tag + "_epochs.parquet"))
    require(set(a.source_id) == set(h.index) == set(g.index), "Mismatched epoch products")
    return h.join(g), a


def series(a):
    return [np.ascontiguousarray(a[k].to_numpy()) for k in EPOCH_NAMES]


def corrected(g, arr, use):
    import gaiamock.dr4 as dr

    t, psi, pf, y = arr[:4]
    return y - dr.perspective_correction(t, psi, pf, **dr.perspective_inputs(g)) if use else y


def save(tab, path):
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".tmp")
    tab.to_parquet(tmp, index=False, compression="zstd", compression_level=8)
    os.replace(tmp, path)


def fit(tag, folder, dest):
    import gaiamock as gm
    import gaiamock.dr4 as dr

    require(gm.__version__ == "1.1.0", "Use the frozen OpenOrbit solver")
    h, epochs = inputs(tag, folder)
    records = []
    meta = []
    for i, (sid, a) in enumerate(epochs.groupby("source_id")):
        g = h.loc[sid]
        t, psi, pf, y, err, tid = series(a)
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
        row = dict(
            star=int(g.star),
            source_id=int(sid),
            n=len(t),
            status=r["status"],
            admitted=admitted,
            bits=int(r.get("flag_bits", -1)),
            triage=r["triage_pass"],
            template=r["template_used"],
            first_pass=r["first_pass"],
            rule_A=r["rule_A"],
            k=r["k"],
            solution=None,
            keep=None,
            n_clipped=int(r.get("n_clipped", 0) or 0),
        )
        for key in FIELDS + EXTRA:
            row[key] = r.get(key, np.nan)
        row["fit_mj"] = dark_mass(row["mass_function_msun"], g.host_msun)
        if admitted:
            v = np.r_[r["parameters"], r["covariance"][np.tril_indices(12)]]
            row["solution"] = v.astype("<f8").tobytes()
            row["keep"] = np.packbits(r["keep"]).tobytes()
        records.append(row)
        k = dr.k_for_fit(g.phot_g_mean_mag, g.bp_rp)[0]
        meta.append(
            dict(
                star=int(g.star),
                design=g.design,
                source_id=int(sid),
                donor_id=int(sid),
                region=g.region,
                sky=int(g.sky),
                separation_deg=0.0,
                n_target=len(t),
                n=len(t),
                host_msun=g.host_msun,
                distance_pc=g.distance_pc,
                g=g.phot_g_mean_mag,
                color=g.bp_rp,
                k=k,
                ipd=g.ipd_frac_multi_peak,
                median_sigma_mas=k * np.median(err),
                sample=tag,
            )
        )
        if (i + 1) % 100 == 0:
            print(tag, i + 1, "admitted", sum(v["admitted"] for v in records), flush=True)
    fits = pd.DataFrame(records)
    require(fits.admitted.equals(fits.solution.notna()), "Bad solution")
    save(fits, dest / (tag + "_real.parquet"))
    pd.DataFrame(meta).to_csv(dest / (tag + "_hosts.tsv"), sep="\t", index=False)
    if tag == "target":
        truth = candidates()[["source_id", "days", "mass_mj", "e", "flag_bits"]]
        cmp = truth.merge(fits, on="source_id", validate="one_to_one")
        print(
            "zero",
            cmp.bits.eq(0).sum(),
            "of",
            len(cmp),
            "max relative period and mass differences",
            abs(cmp.period_days / cmp.days - 1).max(),
            abs(cmp.fit_mj / cmp.mass_mj - 1).max(),
            "max abs e",
            abs(cmp.eccentricity - cmp.e).max(),
        )
        print(
            "differing sources",
            cmp.loc[
                ~cmp.bits.eq(0) | abs(cmp.period_days / cmp.days - 1).gt(1e-4), "source_id"
            ].tolist()[:15],
        )
    else:
        truth = pd.read_csv(
            INPUT / ("field.csv.gz" if tag == "field" else "validation_hosts.csv.gz")
        )
        cmp = truth.merge(fits, on="source_id", validate="one_to_one", suffixes=("_ref", ""))
        print(
            tag,
            "admitted",
            cmp.admitted.sum(),
            "of",
            len(cmp),
            "mismatches count/admission/status",
            cmp.n.ne(cmp.n_ref).sum(),
            cmp.admitted.ne(cmp.admitted_ref).sum(),
            cmp.status.ne(cmp.status_ref).sum(),
            "max period diff",
            abs(cmp.period_days / cmp.admitted_days - 1).max(),
        )


def draws(folder, dest, work):
    """Reuse exact native fit inputs, sample with released long_period.draw even for P <= 1000."""
    import gaiamock.dr4 as dr
    from dr4_epochs import checksum

    h, epochs = inputs("target", folder)
    fits = pd.read_parquet(folder / "target_real.parquet").set_index("source_id")
    require(fits.admitted.all() and fits.bits.eq(0).all(), "Encountered a rejected real target")
    key = checksum(folder / "target_real.parquet")[:16]
    work = work / ("profile_" + key)
    work.mkdir(exist_ok=True, parents=True)
    files = []
    for i, (sid, a) in enumerate(epochs.groupby("source_id")):
        file = work / (str(sid) + ".parquet")
        files.append(file)
        if file.exists():
            continue
        g = h.loc[sid]
        r = fits.loc[sid].to_dict()
        r["parameters"], r["covariance"] = unpack(r["solution"])
        r["template_used"] = r["template"]
        r["keep"] = np.unpackbits(np.frombuffer(r["keep"], dtype=np.uint8), count=len(a)).astype(
            bool
        )
        arr = series(a)
        arr[3] = corrected(g, arr, r["perspective_corrected"])
        arr[4] = arr[4] * r["k"]
        template = dr.field_template(arr[0], arr[5], g.bp_rp)
        try:
            z = posterior(sid, r, arr[:5], template)
        except Exception:
            print(
                "Failed on source",
                sid,
                "period",
                r["period_days"],
                "eccentricity",
                r["eccentricity"],
                flush=True,
            )
            raise
        # Uniformly thin the stratified sample by a factor of two, with a random phase for each pair.
        j = 2 * np.arange(2048) + np.random.default_rng([12361223, int(sid)]).integers(2, size=2048)
        z = z.iloc[j].copy()
        z["draw"] = np.arange(len(z))
        for name in ["profile_ess", "profile_n", "profile_dchi2"]:
            z[name] = r[name]
        save(z, file)
        if i % 10 == 0:
            print("Sampled", i + 1, "of", len(h), "ESS", round(r["profile_ess"]), flush=True)
    v = pd.concat([pd.read_parquet(p) for p in files], ignore_index=True)
    require(len(v) == len(h) * 2048, "Missing orbit draws")
    info = v.groupby("source_id")[["profile_ess", "profile_n", "profile_dchi2"]].first()
    print(info.describe())
    info.to_csv(dest / "profile.tsv", sep="\t")
    save(v.drop(columns=info.columns), dest / "draws.parquet")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("task", choices=(*SETS, "all", "draws"))
    p.add_argument("--folder", type=Path, default=DIRECT)
    p.add_argument("--out", type=Path, default=DIRECT)
    p.add_argument("--work", type=Path)
    a = p.parse_args()
    if a.task == "draws":
        if a.work is None:
            p.error("Supply a fresh --work directory for profile draws or resume the same fit")
        draws(a.folder, a.out, a.work)
    else:
        for k in SETS:
            if a.task in ("all", k):
                fit(k, a.folder, a.out)
