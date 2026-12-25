"""Repeat the companion-mass cut with native bias-corrected parallax."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from audit import GROUPS, groups, OUTPUT, band, write
from direct import ARCHIVE_MJ
from dr4_epochs import DIRECT, reduce
from frames import raw, DEFAULT_ARCHIVE, require
from native import MJ, dark_mass
from overlap import invert, posterior
from peaks import multiple_modes
from real_dr4 import corrected, series, save
from scaling import point, sample, WIDTH


def expanded():
    d = raw(DEFAULT_ARCHIVE)[0]
    h = (
        d[
            d.o_ok
            & d.clean
            & d.o_flag_bits.eq(0)
            & d.M1.between(0.6, 1.4)
            & d.d.le(500)
            & d.om.ge(4)
            & d.om.lt(25)
        ]
        .copy()
        .sort_index()
    )
    h["original"] = h.om.ge(5) & h.om.lt(20)
    h["n_target"] = 0
    require(len(h) == 570 and h.original.sum() == 461, "Changed boundary sample")
    return h


def refit(folder, dest, tag="edge", hosts=None, check_release=False):
    import gaiamock.dr4 as dr

    z = expanded().query("not original") if hosts is None else hosts
    gs = pd.read_csv(
        folder / (tag + "_source.csv.gz"), index_col="source_id", float_precision="round_trip"
    )
    out, samples = [], []
    for sid, a in pd.read_parquet(folder / (tag + "_epochs.parquet")).groupby("source_id"):
        g = gs.loc[sid]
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
        row = dict(
            source_id=int(sid), bits=r.get("flag_bits", -1), admitted=r["in_catalog"], n=len(t)
        )
        for k in [
            "a0_mas",
            "period_days",
            "eccentricity",
            "parallax_corrected_mas",
            "parallax_bias_mas",
            "mass_function_msun",
            "lp_P_50",
            "lp_ess",
        ]:
            row[k] = r.get(k, np.nan)
        row["fit_mj"] = dark_mass(row["mass_function_msun"], z.loc[sid, "M1"])
        if check_release:
            # In the nearby guard pool only, compare each fitted solution to the
            # independently stored public selection. Never change a local decision.
            require(r["status"] == "orbital", "Missing guard orbit " + str(sid))
            np.testing.assert_allclose(row["period_days"], z.at[sid, "days"], rtol=1.0e-6)
            np.testing.assert_allclose(
                row["mass_function_msun"], z.at[sid, "mass_function_msun"], rtol=1.0e-5
            )
            for k in ("sigma_a0_mas", "sigma_period_days", "a0_over_error", "first_pass"):
                row[k] = r.get(k, np.nan)
            if not row["admitted"] or row["bits"] != 0:
                print("Admission or mask mismatch", sid, row["a0_over_error"], flush=True)
        else:
            require(row["admitted"] and row["bits"] == 0, "Unconfirmed source " + str(sid))
        row["solution"] = (
            np.r_[r["parameters"], r["covariance"][np.tril_indices(12)]].astype("<f8").tobytes()
        )
        row["perspective_corrected"] = r["perspective_corrected"]
        row["template"] = r["template_used"]
        row["chi2_orbit"] = r["chi2_orbit"]
        row["k"] = r["k"]
        row["keep"] = np.packbits(r["keep"]).tobytes()
        arr = series(a)
        arr[3] = corrected(g, arr, r["perspective_corrected"])
        arr[4] = arr[4] * r["k"]
        template = dr.field_template(arr[0], arr[5], g.bp_rp)
        draws = posterior(sid, r, arr[:5], template)
        j = 2 * np.arange(2048) + np.random.default_rng([12361223, int(sid)]).integers(2, size=2048)
        draws = draws.iloc[j].copy()
        draws["draw"] = np.arange(len(draws))
        samples.append(draws)
        for name in ["profile_ess", "profile_n", "profile_dchi2"]:
            row[name] = r[name]
        out.append(row)
        if len(out) % 20 == 0:
            print(tag, len(out), "of", len(z), "draws", len(draws), flush=True)
    o = pd.DataFrame(out)
    save(o, dest / (tag + "_real.parquet"))
    save(pd.concat(samples, ignore_index=True), dest / (tag + "_draws.parquet"))
    print(len(o), "stars", o.bits.eq(0).sum(), "unflagged")
    require(set(o.source_id) == set(z.index), "Boundary star missing")


def describe(d, label, rng, rep):
    ab, score = point(d)
    draws = sample(d, ab, WIDTH, rng, rep)
    group = groups(d.host_msun)
    a = dict(
        case=label,
        n=len(d),
        alpha=ab[0],
        centre_au=10 ** ab[1],
        score=score,
        central=int((band(d.days, d.host_msun, d.mass_mj) == "centre").sum()),
        alpha_lo=np.quantile(draws[:, 0], 0.025),
        alpha_hi=np.quantile(draws[:, 0], 0.975),
    )
    for g in GROUPS:
        periods = d.days.to_numpy()[group == g]
        a["n_" + g] = len(periods)
        a["mode_" + g] = multiple_modes(periods[None, :])[0] if len(periods) else np.nan
    a["ratio"] = a["mode_high"] / a["mode_low"]
    return a


def report(folder, dest, rep=2048):
    h = expanded()
    cols = "source_id admitted n bits period_days eccentricity a0_mas parallax_corrected_mas parallax_bias_mas fit_mj".split()
    z = pd.concat(
        [
            pd.read_parquet(folder / (tag + "_real.parquet"), columns=cols)
            for tag in ("target", "edge")
        ]
    ).set_index("source_id")
    require(set(h.index) == set(z.index) and z.index.is_unique, "Bad source crossmatch")
    a = h.join(z)
    require(a.admitted.all() and a.bits.eq(0).all(), "Different admissions on real stars")
    a["parallax_raw"] = a.parallax_corrected_mas + a.parallax_bias_mas
    for label, k in [("archive_mj", "parallax_raw"), ("bias_only_mj", "parallax_corrected_mas")]:
        f = (a.a0_mas / a[k]) ** 3 / (a.period_days / 365.25) ** 2
        a[label] = invert(f.to_numpy(), a.M1.to_numpy()) * ARCHIVE_MJ / MJ
    a["rel_mass_difference"] = a.archive_mj / a.om - 1.0
    a["rel_period_difference"] = a.period_days / a.o_P - 1.0
    require(
        a.rel_mass_difference.abs().max() < 1.0e-5 and a.rel_period_difference.abs().max() < 1.0e-5,
        "Boundary refit differs from input",
    )
    a["corrected"] = a.fit_mj.ge(5) & a.fit_mj.lt(20)
    a["bias_only"] = a.bias_only_mj.ge(5) & a.bias_only_mj.lt(20)
    a["shift"] = a.fit_mj / a.om - 1.0
    a["group"] = groups(a.M1)
    write(
        a.reset_index()[
            [
                "source_id",
                "group",
                "M1",
                "om",
                "archive_mj",
                "bias_only_mj",
                "fit_mj",
                "original",
                "corrected",
                "bias_only",
                "parallax_raw",
                "parallax_bias_mas",
                "rel_mass_difference",
                "rel_period_difference",
                "shift",
            ]
        ],
        "boundary_objects",
        dest,
    )
    rows = []
    rng = np.random.default_rng(228103)
    for label, k in [("original", "om"), ("bias_only", "bias_only_mj"), ("corrected", "fit_mj")]:
        b = a[a[label]].copy()
        d = pd.DataFrame(dict(host_msun=b.M1, days=b.o_P, mass_mj=b[k], sky=b.index // (1 << 59)))
        stats = describe(d, label, rng, rep)
        stats.update(
            joined=int((~a.original & a[label]).sum()), left=int((a.original & ~a[label]).sum())
        )
        rows.append(stats)
    write(rows, "boundary_sensitivity", dest)
    print(pd.DataFrame(rows).to_string(index=False))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path)
    p.add_argument("--refit", action="store_true")
    p.add_argument("--folder", type=Path, default=DIRECT)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=2048)
    x = p.parse_args()
    if x.archive:
        reduce(x.archive, "edge", x.folder, expanded().query("not original"))
    if x.refit:
        refit(x.folder, x.folder)
    report(x.folder, x.out, x.rep)
