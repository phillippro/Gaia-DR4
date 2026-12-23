"""Reconstruct Gaia DR4 self-lensing input tables via GAMS and ESA TAP.

Run python nss.py --out <results> --cache <empty-cache> on a networked host.
Cached CSV files are reused on subsequent runs. Start a new cache for a fresh
GAMS release. Use --offline to forbid downloads, --pilot for RV sign checks.
"""

import argparse
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time
from scipy.special import ndtr

GAMS = "https://tap.gams-triage.org/tap/sync"
ESA = "https://gea.esac.esa.int/tap-server/tap/sync"
RATIO = 1 - 1.550519768e-8
BASE = [
    "source_id",
    "ra",
    "dec",
    "g",
    "m1",
    "m2",
    "r1",
    "P",
    "e",
    "i",
    "w",
    "tp",
    "sP",
    "se",
    "si",
    "sw",
    "stp",
    "rv",
    "kind",
    "label",
]
CORR = [f"corr_{i}" for i in range(10)]
RENAME = {
    "phot_g_mean_mag": "g",
    "period": "P",
    "period_error": "sP",
    "eccentricity": "e",
    "eccentricity_error": "se",
    "inclination": "i",
    "inclination_error": "si",
    "arg_periastron": "w",
    "arg_periastron_error": "sw",
    "t_periastron_error": "stp",
}
BULK = "SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,nss_solution_type,bit_index,period,period_error,t_periastron,t_periastron_error,eccentricity,eccentricity_error,inclination,inclination_error,arg_periastron,arg_periastron_error,pos_ascending_node,pos_ascending_node_error,semi_major_axis,semi_major_axis_error,m1,m1_lower,m1_upper,q_min,sigma_q_min,m1_flag_m,m1_flag_g,m1_flag_s,m1_combination_method,p_tr,fraction_outside,q_nss41_orbit_cuts,parallax_corrected,g_absmag,ce_mg,ag_gspphot,ebpminrp_gspphot,teff_gspphot,logg_gspphot,ipd_frac_multi_peak,blended,unreliable_g_photometry,significance,goodness_of_fit FROM gams_dr4.catalog_default WHERE p_tr < 0.01"
SB1 = "SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,nss_solution_type,bit_index,period,period_error,t_periastron,t_periastron_error,eccentricity,eccentricity_error,inclination,inclination_error,arg_periastron,arg_periastron_error,pos_ascending_node,pos_ascending_node_error,semi_major_axis,semi_major_axis_error,m1,m1_lower,m1_upper,q_min,sigma_q_min,m1_flag_m,m1_flag_g,m1_flag_s,m1_combination_method,p_tr,fraction_outside,q_nss41_orbit_cuts,parallax_corrected,g_absmag,ce_mg,ag_gspphot,ebpminrp_gspphot,teff_gspphot,logg_gspphot,ipd_frac_multi_peak,blended,unreliable_g_photometry,significance,goodness_of_fit,parallax_nss,parallax_error,semi_amplitude_primary,semi_amplitude_primary_error,center_of_mass_velocity FROM gams_dr4.catalog_default WHERE phot_g_mean_mag < 14.5 AND nss_solution_type='AstroSpectroSB1' AND inclination BETWEEN 87 AND 93 AND inclination_error<3 AND period BETWEEN 5 AND 1200 AND significance>10 AND goodness_of_fit<5 AND parallax_nss>10*parallax_error"
SB1SUPP = "SELECT source_id,solution_type,bit_index,period,period_error,t_periastron,t_periastron_error,eccentricity,eccentricity_error,inclination,inclination_error,arg_periastron,arg_periastron_error,semi_amplitude_primary,semi_amplitude_primary_error,center_of_mass_velocity,parallax,parallax_error,ra,dec,significance,gof,correlations FROM gaiadr4.nss_two_body_orbit_supp WHERE solution_type='AstroSpectroSB1' AND inclination BETWEEN 87 AND 93 AND inclination_error<3 AND period BETWEEN 5 AND 1200 AND significance>10 AND gof<5 AND parallax>10*parallax_error"
SB1M = "SELECT source_id,solution_type,bit_index,period,period_error,t_periastron,t_periastron_error,eccentricity,eccentricity_error,inclination,inclination_error,arg_periastron,arg_periastron_error,semi_amplitude_primary,semi_amplitude_primary_error,center_of_mass_velocity,parallax,parallax_error,ra,dec,significance,gof,correlations FROM gaiadr4.nss_two_body_orbit WHERE solution_type='AstroSpectroSB1' AND inclination BETWEEN 87 AND 93 AND inclination_error<3 AND period BETWEEN 5 AND 1200 AND significance>10 AND gof<5 AND parallax>10*parallax_error"
SX = "SELECT source_id,phot_g_mean_mag,bp_rp,teff,logg,ap_origin,blended,unreliable_g_photometry,ipd_frac_multi_peak FROM gaiadr4.gaia_source"
SMF = "SELECT source_id,m1,m2,m1_lower,m1_upper,m2_lower,m2_upper,fluxratio,fluxratio_lower,fluxratio_upper,combination_method,flag FROM gaiadr4.nss_masses_supp"
BHEX = "SELECT source_id,teff AS teff_gspphot,logg AS logg_gspphot,ap_origin,ag AS ag_gspphot,ebpminrp AS ebpminrp_gspphot FROM gaiadr4.gaia_source"
MAIN0 = "SELECT source_id,m1,m2,m1_lower,m1_upper,m2_lower,m2_upper,fluxratio,fluxratio_lower,fluxratio_upper,combination_method,flag FROM gaiadr4.nss_masses"
CTRL = "SELECT source_id,solution_type,bit_index,period,correlations FROM gaiadr4.nss_two_body_orbit WHERE source_id IN (1957170078000152064, 4763604543604790272,5213080743808714112)"
BH = "SELECT b.*,s.ra AS sra,s.dec AS sdec,s.pmra AS spmra,s.pmdec AS spmdec,s.parallax AS splx,s.ref_epoch FROM gaiadr4.bh_two_body_orbit AS b JOIN gaiadr4.gaia_source AS s ON b.source_id=s.source_id ORDER BY b.gaia_black_hole_candidate_id"
GIDS = "SELECT * FROM gams_dr4.catalog_default WHERE source_id IN (1957170078000152064, 4763604543604790272,5213080743808714112)"
NSS = "SELECT source_id,solution_type,bit_index,period,correlations FROM gaiadr4.nss_two_body_orbit"


def by_id(query, ids):
    return query + " WHERE source_id IN (" + ",".join(ids) + ")"


class Tap:
    def __init__(self, path, offline):
        self.path, self.offline = path, offline

    def __call__(self, name, query, url=ESA):
        path = self.path / (name + ".csv")
        aq = path.with_suffix(".adql")
        if path.exists() and aq.exists() and aq.read_text() != query:
            raise ValueError(f"Cached query differs for {path}. Use a fresh cache.")
        if not path.exists():
            if self.offline:
                raise FileNotFoundError(path)
            path.parent.mkdir(parents=True, exist_ok=True)
            for j in range(4):
                try:
                    r = requests.get(
                        url,
                        params={
                            "REQUEST": "doQuery",
                            "LANG": "ADQL",
                            "FORMAT": "csv",
                            "MAXREC": 1000000,
                            "QUERY": query,
                        },
                        timeout=180,
                    )
                    r.raise_for_status()
                    if r.content.lstrip().startswith(b"<"):
                        raise ValueError(r.text[:250])
                    aq.write_text(query)
                    tmp = path.with_suffix(".part")
                    tmp.write_bytes(r.content)
                    tmp.replace(path)
                    break
                except requests.RequestException:
                    if j == 3:
                        raise
                    time.sleep(4 * 2**j)
        return pd.read_csv(path, dtype={"source_id": str})


def corr5(code, raw):
    """Upper triangle by column equals lower triangle by row (no diagonal)."""
    order = {
        8191: [10, 9, 8, 6, 11],
        8155: [10, 9, 8, 6, 11],
        32767: [12, 11, 8, 6, 13],
        32635: [12, 11, 8, 6, 13],
        262143: [10, 9, 15, 13, 11],
    }[int(code)]
    n = int(code).bit_length() - 1
    vals = np.fromstring(raw.strip("()[]"), sep=",")
    if len(vals) != n * (n - 1) // 2:
        raise ValueError((code, n, len(vals)))
    c = np.eye(n)
    c[np.tril_indices(n, -1)] = vals
    c += np.tril(c, -1).T
    s = c[np.ix_(order, order)]
    if code in (8155, 32635):
        # No fitted eccentricity or omega. Their standard errors also vanish.
        s[[1, 3], :] = 0
        s[:, [1, 3]] = 0
        np.fill_diagonal(s, 1)
    return s[np.tril_indices(5, -1)]


def kind(m):
    return np.select(
        [m < 0.2, m < 1.2, m < 1.44, m <= 2.5],
        ["light", "WD", "WD/NS", "NS"],
        "massive",
    )


def radius(x):
    return np.sqrt(x.m1 * 10 ** (4.438 - x.logg_gspphot))


def prep(x):
    x = x.copy()
    x["rv"] = (x.nss_solution_type == "AstroSpectroSB1").astype(int)
    x["tp"] = (
        Time(2457936.875 + x.t_periastron.to_numpy(), format="jd", scale="tcb").tdb.jd
        - 2457000
    )
    for key in ["period", "period_error", "t_periastron_error"]:
        x[key] *= RATIO
    x = x.rename(columns=RENAME)
    x.loc[x.bit_index.isin([8155, 32635]), ["e", "se", "w", "sw"]] = 0.0
    x = x.dropna(subset=BASE).copy()
    x[CORR] = np.asarray([corr5(i, r) for i, r in zip(x.bit_index, x.correlations)])
    c = np.tile(np.eye(5), (len(x), 1, 1))
    ii, jj = np.tril_indices(5, -1)
    c[:, ii, jj] = c[:, jj, ii] = x[CORR].values
    ok = np.isfinite(c).all(axis=(1, 2)) & (
        np.linalg.eigvalsh(np.nan_to_num(c))[:, 0] > 0
    )
    if not ok.all():
        print("Invalid correlation matrix", x.loc[~ok, "source_id"].tolist())
    if x.source_id.duplicated().any():
        raise ValueError("duplicate Gaia source")
    return x[ok].copy()


def attach(x, nss):
    c = nss[
        ["source_id", "solution_type", "bit_index", "period", "correlations"]
    ].rename(columns={"solution_type": "nss_solution_type", "period": "period_esa"})
    t = x.merge(
        c,
        on=["source_id", "nss_solution_type", "bit_index"],
        how="left",
        validate="1:1",
    )
    if not np.allclose(t.period, t.period_esa, atol=1e-6, rtol=0):
        raise ValueError("NSS period or ID mismatch")
    return t


def primary(tap):
    b = tap("bh", BH)
    bh = b[b.confidence_level <= 2].copy()
    meta = tap("bhex", by_id(BHEX, bh.source_id))
    bh = bh.dropna(subset=["m1", "m2", "inclination"]).merge(
        meta, on="source_id", how="left", validate="1:1"
    )
    bh["label"] = bh.gaia_black_hole_candidate_id
    bh["kind"] = "BH"
    bh["nss_solution_type"] = bh.solution_type
    a = tap("bulk", BULK, GAMS)
    count = tap(
        "gcount",
        "SELECT count(*) FROM gams_dr4.catalog_default WHERE p_tr < 0.01",
        GAMS,
    )
    if len(a) != int(count.iloc[0, 0]):
        raise ValueError("TAP truncation or GAMS update")
    a["quality"] = a.q_nss41_orbit_cuts & ~a.m1_flag_m & (a.fraction_outside <= 0.5)
    a["m2"] = a.m1 * a.q_min
    a["kind"] = kind(a.m2)
    a["label"] = np.where(a.quality, "GAMS", "GAMS_loose")
    # A heuristic for early download order only, never an acceptance test.
    r = a.m1**0.8
    th = np.rad2deg(r * 0.00465 / ((a.m1 + a.m2) * (a.period / 365.25) ** 2) ** (1 / 3))
    prob = ndtr((90 + th - a.inclination) / a.inclination_error) - ndtr(
        (90 - th - a.inclination) / a.inclination_error
    )
    a["rank"] = (
        prob
        * 10 ** (-0.12 * (a.phot_g_mean_mag - 12))
        * np.sqrt(a.period)
        * a.m2
        / r**2
    )
    ids = a.sort_values(["quality", "rank"], ascending=False).source_id.tolist()
    corr = pd.concat(
        tap(f"corr/c{i:05d}", by_id(NSS, ids[i : i + 235]))
        for i in range(0, len(ids), 235)
    )
    a = attach(a, corr)
    print(
        "GAMS raw, quality, quality BH matches, BH modeled",
        len(a),
        a.quality.sum(),
        sum(a.quality & a.source_id.isin(b.source_id)),
        len(bh),
    )
    x = pd.concat([bh, a[~a.source_id.isin(b.source_id)]], ignore_index=True)
    x["r1"] = radius(x).fillna(x.m1**0.8)
    y = prep(x)
    return y[y.label != "GAMS_loose"].sort_values("rank", ascending=False), y[
        y.label == "GAMS_loose"
    ]


def secondary(tap, main):
    m = tap("sb1", SB1, GAMS)
    n = tap("sb1m", SB1M)
    m = attach(m, n)
    a = tap("sb1supp", SB1SUPP)
    s = a.merge(
        tap("smf", by_id(SMF, a.source_id)), on="source_id", validate="1:1"
    ).merge(tap("sx", by_id(SX, a.source_id)), on="source_id", validate="1:1")
    s = s.rename(columns={"logg": "logg_gspphot", "solution_type": "nss_solution_type"})
    m["label"] = "NSS_SB1"
    s["label"] = "SUPP_SB1"
    t = pd.concat([m, s], ignore_index=True)
    t["r1"] = radius(t)
    fm = (
        1.036149e-7
        * t.period
        * t.semi_amplitude_primary**3
        * (1 - t.eccentricity.fillna(0) ** 2) ** 1.5
        / np.sin(np.deg2rad(t.inclination)) ** 3
    )
    q = np.cbrt(fm / t.m1)
    for _ in range(35):
        q = np.cbrt(fm / t.m1 * (1 + q) ** 2)
    t["m2"] = q * t.m1
    t["kind"] = kind(t.m2)
    z = t[
        (t.phot_g_mean_mag < 13.5)
        & (abs(t.inclination - 90) <= 1.5)
        & (t.r1 < 2.5)
        & (t.m2 >= 0.30)
        & (t.period < 200)
    ].copy()
    print(
        "SB1 raw, GAMS, supp, supp matched, before dedup",
        len(n),
        len(m),
        len(a),
        len(s),
        len(z),
    )
    ids = z[z.label == "NSS_SB1"].sort_values("source_id").source_id.tolist()
    mm = pd.concat(
        [
            tap(f"main{i}", by_id(MAIN0, ids[i : i + 195]))
            for i in range(0, len(ids), 195)
        ]
    )
    fields = ["source_id", "fluxratio", "fluxratio_lower", "fluxratio_upper"]
    z = z.drop(columns=fields[1:]).merge(
        pd.concat([mm[fields], s[fields]]), on="source_id", how="left", validate="1:1"
    )
    return prep(z[~z.source_id.isin(main.source_id)])


def controls(tap, pilot):
    g = tap("gids", GIDS, GAMS)
    d = attach(g, tap("ctrl", CTRL))
    d = d[d.source_id != "1957170078000152064"].copy()
    d["m2"] = d.m1 * d.q_min
    d["r1"] = radius(d)
    d["label"] = "positive_control"
    d["kind"] = "WD"
    d = prep(d)
    if pilot:
        targets = pd.read_csv(pilot / "targets.csv", dtype={"source_id": str})
        for m in targets.itertuples():
            if not m.P:
                continue
            x = d.loc[d.source_id == m.source_id].iloc[0]
            rv = fits.getdata(pilot / (m.source_id + "rv.fits"))
            t = (
                Time(2455197.5 + rv["obs_time_rv"], format="jd", scale="tcb").tdb.jd
                - 2457000
            )
            M = (t - x.tp) * 2 * np.pi / x.P
            E = M.copy()
            for _ in range(5):
                E -= (E - x.e * np.sin(E) - M) / (1 - x.e * np.cos(E))
            nu = np.arctan2(np.sqrt(1 - x.e**2) * np.sin(E), np.cos(E) - x.e)
            for node in [0, 180]:
                w = np.deg2rad(x.w + node)
                f = np.pi / 2 - w
                Ec = np.arctan2(np.sqrt(1 - x.e * x.e) * np.sin(f), x.e + np.cos(f))
                tc = x.tp + x.P * (Ec - x.e * np.sin(Ec)) / (2 * np.pi)
                tc += x.P * np.round((m.tc - tc) / x.P)
                res = np.nanstd(
                    rv["radial_velocity"]
                    - m.gamma
                    - m.K * (np.cos(w + nu) + x.e * np.cos(w))
                )
                print(
                    "RV check (node degrees, BTJD, delta hours, km/s, N)",
                    m.name,
                    node,
                    tc,
                    (tc - m.tc) * 24,
                    res,
                    np.isfinite(rv["radial_velocity"]).sum(),
                )
    return d


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("cache_nss"))
    p.add_argument("--out", type=Path, default=Path("derived_nss"))
    p.add_argument("--offline", action="store_true")
    p.add_argument(
        "--pilot", type=Path, help="path to original self-lensing/data, optional"
    )
    args = p.parse_args()
    tap = Tap(args.cache, args.offline)
    a, b = primary(tap)
    s = secondary(tap, a)
    b = b[~b.source_id.isin(s.source_id)]
    d = controls(tap, args.pilot)
    args.out.mkdir(parents=True, exist_ok=True)
    for label, v in [("targets", a), ("secondary", s), ("other", b), ("controls", d)]:
        print(label, len(v), v.kind.value_counts().to_dict())
        v[BASE + CORR].to_csv(args.out / (label + ".csv"), index=False)
    s[
        [
            "source_id",
            "label",
            "m1",
            "m2",
            "fluxratio",
            "fluxratio_lower",
            "fluxratio_upper",
        ]
    ].to_csv(args.out / "secondary_fluxes.csv", index=False)


if __name__ == "__main__":
    main()
