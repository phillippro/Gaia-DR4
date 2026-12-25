"""Count the selected fraction on an explicit Gaia source frame and independently check the FITS."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import beta

from audit import OUTPUT, GROUPS, BANDS, P0, band, write
from boundary import describe, expanded
from direct import ARCHIVE_MJ
from dr4_epochs import DIRECT
from frames import INPUT, raw, DEFAULT_ARCHIVE, require
from native import MJ
from overlap import invert
from peaks import multiple_modes
from release import RELEASE, COUNT, LENGTH, DIGEST
from volume import parent, VOLUME


def release(folder=RELEASE):
    check = pd.read_csv(folder / "catalogue.tsv", sep="\t").iloc[0]
    require(
        check.sha256 == DIGEST and check.rows == COUNT and check.bytes == LENGTH,
        "Unverified release",
    )
    ids = pd.read_parquet(folder / "source_ids.parquet").source_id.to_numpy()
    require(len(ids) == COUNT and (np.diff(ids) > 0).all(), "Invalid release source list")
    cat = pd.read_parquet(folder / "openorbit.parquet").set_index("source_id")
    require(
        len(cat) == check.retained and cat.index.is_unique and cat.index.isin(ids).all(),
        "Invalid rows",
    )
    return ids, cat


def verification(ids, cat, dest):
    d, _ = raw(DEFAULT_ARCHIVE)
    subset = d[d.o_P.notna()].copy()
    require(subset.index.isin(cat.index).all(), "Missing archived OpenOrbit source")
    fit = cat.loc[subset.index]
    dperiod = abs(fit.period_days / subset.o_P - 1)
    dm = invert(fit.mass_function_uncorrected_msun.to_numpy(), subset.M1.to_numpy()) * (
        ARCHIVE_MJ / MJ
    )
    dmass = abs(dm / subset.om - 1)
    row = dict(
        sample="candidate_union",
        stars=len(d),
        recorded=len(subset),
        release=int(d.index.isin(ids).sum()),
        matching=int(subset.index.isin(ids).sum()),
        period_relative_max=dperiod.max(),
        mass_relative_median=dmass.median(),
        mass_relative_max=dmass.max(),
        masks_known=int(subset.o_flag_bits.notna().sum()),
        mask_agree=int(fit.flag_bits.eq(subset.o_flag_bits).sum()),
    )
    rows = [row]
    for tag in ("field", "validation", "target", "edge", "wide", "sky_a", "sky_b"):
        folder = VOLUME if tag.startswith("sky_") else DIRECT
        z = pd.read_parquet(folder / (tag + "_real.parquet")).set_index("source_id")
        match = z.index.isin(ids)
        require(z.index[match].isin(cat.index).all(), "Missing FITS information in " + tag)
        y = cat.reindex(z.index)
        both = match & z.admitted
        rows.append(
            dict(
                sample=tag,
                stars=len(z),
                recorded=int(z.admitted.sum()),
                release=int(match.sum()),
                matching=int(z.admitted.eq(match).sum()),
                period_relative_max=abs(z.period_days[both] / y.period_days[both] - 1).max(),
                masks_known=int(both.sum()),
                mask_agree=int(z.bits[both].eq(y.flag_bits[both]).sum()),
                unchanged_by_clipping=int(z.n[both].eq(y.n_epochs[both]).sum()),
                mass_function_max=abs(
                    z.mass_function_msun[both] / y.mass_function_msun[both] - 1
                ).max(),
            )
        )
    write(rows, "release_verification", dest)
    print(pd.DataFrame(rows).to_string(index=False))
    # Check every archived unflagged host for entries from outside the 4-25 Jupiter mass guard.
    e = d[d.clean & d.o_ok & d.o_flag_bits.eq(0) & d.d.le(500) & d.M1.between(0.6, 1.4)]
    m = invert(cat.loc[e.index, "mass_function_msun"].to_numpy(), e.M1.to_numpy())
    new = e.index[(m >= 5) & (m < 20)]
    old = e.index[e.om.ge(5) & e.om.lt(20)]
    require(new.isin(expanded().index).all(), "An object outside the boundary sample entered")
    require(
        len(old) == 461 and len(new) == 459 and len(old.intersection(new)) == 457,
        "Correction differs",
    )
    write(
        [
            dict(
                n_tested=len(e),
                selected=len(old),
                corrected=len(new),
                enter=len(new.difference(old)),
                leave=len(old.difference(new)),
                entered_outside_guard=len(new.difference(expanded().index)),
            )
        ],
        "release_mass_guard",
        dest,
    )


def sample_frame(folder=VOLUME, source=RELEASE):
    h = parent(folder)
    ids, cat = release(source)
    mask = h.source_id.isin(ids)
    index = h.set_index("source_id")
    ids_in = index.index[mask]
    require(ids_in.isin(cat.index).all(), "Missing OpenOrbit data in the all-sky parent frame")
    cols = (
        "period_days sigma_period_days eccentricity flag_bits mass_function_msun "
        "mass_function_uncorrected_msun sample lp_a0_over_error lp_P_50 n_epochs parallax_corrected_mas "
        "rv_assumed_sb2 unreliable_astrometry unreliable_g_photometry"
    ).split()
    a = index.join(cat[cols].reindex(ids_in))
    require(a.period_days.notna().eq(mask.to_numpy()).all(), "Incomplete source join")
    a["admitted"] = mask.to_numpy()
    a["unflagged"] = a.flag_bits.eq(0)
    a["mass_mj"] = np.nan
    a["archive_mj"] = np.nan
    j = a.admitted
    for col, field, factor in [
        ("mass_mj", "mass_function_msun", 1.0),
        ("archive_mj", "mass_function_uncorrected_msun", ARCHIVE_MJ / MJ),
    ]:
        a.loc[j, col] = (
            invert(a.loc[j, field].to_numpy(), a.loc[j, "host_msun"].to_numpy()) * factor
        )
    a["days"] = a.period_days
    a["selected"] = a.unflagged & a.mass_mj.ge(5) & a.mass_mj.lt(20)
    a["archive_selected"] = a.unflagged & a.archive_mj.ge(5) & a.archive_mj.lt(20)
    a["keep4"] = a.flag_bits.isin((0, 4)) & a.mass_mj.ge(5) & a.mass_mj.lt(20)
    return a, ids, cat


def interval(k, n):
    return beta.ppf([0.025, 0.975], k + 0.5, n - k + 0.5)


def observed(a):
    z = a[a.eligible & a.selected].copy()
    z["fit_band"] = band(z.days, z.host_msun, z.mass_mj)
    return z.reset_index()


def cases(a):
    use = a.host_msun.between(0.6, 1.4)
    yield "primary", a.eligible, "selected"
    yield "colour_010", use & a.colour_delta.abs().le(0.10), "selected"
    yield "colour_020", use & a.colour_delta.abs().le(0.20), "selected"
    yield "low_ipd", a.eligible & a.ipd_frac_multi_peak.le(2), "selected"
    yield "near", a.eligible & a.near, "selected"
    yield "far", a.eligible & ~a.near, "selected"
    yield "archived_mass", a.eligible, "archive_selected"
    yield "keep4", a.eligible, "keep4"


def run(folder, source, dest, rep):
    a, ids, cat = sample_frame(folder, source)
    verification(ids, cat, dest)
    old = expanded().query("original").index
    d = observed(a)
    d["candidate_overlap"] = d.source_id.isin(old)
    keep = (
        "source_id sky near group host_msun M_G colour_delta phot_g_mean_mag bp_rp parallax "
        "parallax_error n_epochs mass_mj archive_mj days sigma_period_days eccentricity fit_band "
        "lp_P_50 lp_a0_over_error candidate_overlap ipd_frac_multi_peak rv_assumed_sb2 unreliable_astrometry"
    ).split()
    write(d[keep], "volume_detections", dest)
    rows = []
    shifts = []
    rng = np.random.default_rng(261223621)
    for name, star, criterion in cases(a):
        h = a[star]
        z = h[h[criterion]].copy()
        if criterion == "archive_selected":
            z["mass_mj"] = z.archive_mj
        z["fit_band"] = band(z.days, z.host_msun, z.mass_mj)
        z["fixed"] = np.abs(2.0 / 3 * np.log10(z.days / P0)) < 0.075
        bootstrap = {}
        for group in ("all", *GROUPS):
            x = h if group == "all" else h[h.group == group]
            y = z if group == "all" else z[z.group == group]
            n, k = len(x), len(y)
            lo, hi = interval(k, n)
            item = dict(
                case=name,
                group=group,
                stars=n,
                admitted=int(x.admitted.sum()),
                absent=n - int(x.admitted.sum()),
                unflagged=int(x.unflagged.sum()),
                selected=k,
                overlap=int(y.index.isin(old).sum()),
                rate_per_10000=k / n * 10000,
                lo_per_10000=lo * 10000,
                hi_per_10000=hi * 10000,
                median_host=y.host_msun.median(),
                nominal_median=(
                    P0 * y.host_msun ** 1.5 / (y.host_msun + y.mass_mj / MJ) ** 0.5
                ).median(),
                fixed_band=int(y.fixed.sum()),
            )
            item.update({b: int(y.fit_band.eq(b).sum()) for b in BANDS})
            if k >= 8:
                pred = (P0 * y.host_msun ** 1.5 / (y.host_msun + y.mass_mj / MJ) ** 0.5).to_numpy()
                item["nominal"] = multiple_modes(pred[None, :])[0]
                p = y.days.to_numpy()
                item["mode"] = multiple_modes(p[None, :])[0]
                boot = multiple_modes(rng.choice(p, size=(rep, k), replace=True))
                item["mode_lo"], item["mode_hi"] = np.quantile(boot, [0.025, 0.975])
                bootstrap[group] = boot
            rows.append(item)
        if all(g in bootstrap for g in GROUPS):
            r = describe(z.reset_index(), name, rng, rep)
            q = bootstrap["high"] / bootstrap["low"]
            r["ratio_lo"], r["ratio_hi"] = np.quantile(q, [0.025, 0.975])
            r["nominal_ratio"] = rows[-1]["nominal"] / rows[-3]["nominal"]
            shifts.append(r)
    write(rows, "volume_census", dest)
    write(shifts, "volume_scaling", dest)
    by_cell = []
    for key, x in a[a.eligible].groupby("stratum"):
        by_cell.append(
            dict(
                stratum=key,
                N=len(x),
                admitted=x.admitted.sum(),
                absent=(~x.admitted).sum(),
                unflagged=x.unflagged.sum(),
                selected=x.selected.sum(),
            )
        )
    write(by_cell, "volume_stratum_counts", dest)
    print(pd.DataFrame(rows).query("case=='primary'").to_string(index=False))
    print(
        pd.DataFrame(shifts)[["case", "n", "alpha", "ratio", "nominal_ratio"]].to_string(
            index=False
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--source", type=Path, default=RELEASE)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=4096)
    args = p.parse_args()
    run(args.folder, args.source, args.out, args.rep)
