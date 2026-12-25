"""External motion test using same-frame WISE and NEOWISE positions.

Fit seasonal relative astrometry, allowing for the scan parity and changes of
survey configuration. The templates are entirely determined outside WISE.
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from scipy.linalg import block_diag, orth

from inventory import read, save
from orbits import JD, YR, xy
from queries import catalog, query

FIELDS = {
    "al": "4649547258951535232",
    "g196": "824017070904063488",
    "koe": "4992141475709008128",
    "j1316": "1566378730380179712",
    "gj1048": "5125415028162047488",
}
COLUMNS = "ra,dec,sigra,sigdec,sigradec,frame_num,scan_id,source_id,mjd,w1mpro,w1sigmpro,w1snr,w1rchi2,w2mpro,w2sigmpro,w2snr,w2rchi2,rchi2,nb,na,w1sat,w2sat,cc_flags,det_bit,ph_qual,sso_flg,qual_frame,qi_fact,saa_sep,moon_masked,w1x,w1y,w2x,w2y"


def prepare():
    c = catalog()
    for key, sid in FIELDS.items():
        i = c[sid]["links"]
        ra = (float(c[sid]["ra"]) + float(c[i]["ra"])) / 2
        de = (float(c[sid]["dec"]) + float(c[i]["dec"])) / 2
        radius = 0.014 if key == "koe" else 0.010
        for tag in ["2", "3", "4", "neo"] if key in ("al", "g196") else ["neo"]:
            tab = "neowiser_p1bs_psd" if tag == "neo" else "allsky_" + tag + "band_p1bs_psd"
            cut = f"CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.7f},{de:.7f},{radius:.4f}))=1"
            query(
                "wise_" + key + "_" + tag,
                "irsa",
                "SELECT " + COLUMNS + " FROM " + tab + " WHERE " + cut,
                limit=95000,
                group=[sid, i],
            )


def geometry(mjd, q):
    # Mid-exposure UTC converted to barycentric date for the external orbit.
    a, d = np.deg2rad([float(q["ra"]), float(q["dec"])])
    los = np.array([np.cos(a) * np.cos(d), np.sin(a) * np.cos(d), np.sin(d)])
    east = np.array([-np.sin(a), np.cos(a), 0.0])
    north = np.cross(los, east)
    pole = np.array([0.0, -np.sin(np.deg2rad(23.4393)), np.cos(np.deg2rad(23.4393))])
    t = Time(mjd, scale="utc", format="mjd")
    loc = get_body_barycentric("earth", t).xyz.to_value("au")
    day = t.tcb.jd - JD + los @ loc * 499.00478 / 86400.0
    parity = np.sign(np.cross(pole, los) @ loc)
    return day, -east @ loc, -north @ loc, parity


def select_frame(d, q, who, key, tag):
    # Candidate radius is small compared with all separations used here.
    # Use each star's own Gaia motion for the prediction.
    src = q["source_id"]
    if d.empty:
        return (
            pd.DataFrame(),
            dict(field=key, era=tag, which=who, source_id=src, records=0, near=0, good=0),
        )
    c = np.cos(np.deg2rad(float(q["dec"])))
    dt = (d.mjd.to_numpy() - 51544.5) / YR - 17.5
    x = (d.ra - float(q["ra"])) * c * 3.6e6
    y = (d.dec - float(q["dec"])) * 3.6e6
    sep = np.hypot(x - dt * float(q["pmra"]), y - dt * float(q["pmdec"]))
    mask = sep < 1500.0
    f = d[mask].copy()
    if f.empty:
        return f, dict(field=key, era=tag, which=who, source_id=src, records=len(d), near=0, good=0)
    t, pe, pn, parity = geometry(f.mjd.values, q)
    f["which"] = who
    f["field"] = key
    f["era"] = tag
    f["gaia_id"] = src
    f["sep_mas"] = sep.loc[mask]
    f["days"] = t
    f["pf_e"] = pe
    f["pf_n"] = pn
    f["parity"] = parity
    f["east"] = x.loc[mask] - t / YR * float(q["pmra"]) - pe * float(q["parallax"])
    f["north"] = y.loc[mask] - t / YR * float(q["pmdec"]) - pn * float(q["parallax"])
    f["var_e"] = (1000.0 * f.sigra) ** 2
    f["var_n"] = (1000.0 * f.sigdec) ** 2
    f["cov"] = 1.0e6 * f.sigradec * abs(f.sigradec)
    unamb = ~f.duplicated(["scan_id", "frame_num"], keep=False)
    clean = f.cc_flags.str[:2] == "00"
    single = (f.nb == 1) & (f.na == 0)
    unsat = (f.w1sat == 0) & (f.w2sat == 0)
    # The quoted co-sigma carries the sign of the covariance.
    pos = (
        (f.var_e * f.var_n > f["cov"] ** 2)
        & (f.sigra > 0)
        & (f.sigdec > 0)
        & (f.sigra < 0.6)
        & (f.sigdec < 0.6)
    )
    usable = (
        (f.qual_frame >= 5)
        & (f.w1snr >= 10)
        & (f.rchi2 < 5)
        & (f.sso_flg == 0)
        & (f.moon_masked.str[:2] == "00")
        & (f.sep_mas < 1250.0)
    )
    f["good"] = unamb & clean & single & unsat & usable & pos
    f["relaxed"] = unamb & clean & unsat & usable & pos
    f["strict"] = f.good & (f.qual_frame == 10) & (f.w2snr >= 5) & (f.w1snr >= 13)
    row = dict(
        field=key,
        era=tag,
        which=who,
        source_id=src,
        records=len(d),
        near=len(f),
        clean=clean.sum(),
        unique=unamb.sum(),
        single=single.sum(),
        unsaturated=unsat.sum(),
        halo=f.cc_flags.str[:2].str.contains("[Hh]").sum(),
        good=f.good.sum(),
        strict=f.strict.sum(),
        relaxed=f.relaxed.sum(),
        W1=f.w1mpro.median(),
        W2=f.w2mpro.median(),
        W1_snr=f.w1snr.median(),
        sig_e_mas=1000 * f.sigra.median(),
        sig_n_mas=1000 * f.sigdec.median(),
    )
    return f, row


def assemble():
    c = catalog()
    matched = []
    checks = []
    pairs = []
    for key, sid in FIELDS.items():
        ref = c[sid]["links"]
        for a in sorted(Path("raw").glob("wise_" + key + "_*.csv")):
            tag = a.stem.split("_")[-1]
            d = pd.read_csv(
                a,
                dtype={
                    k: str for k in ("source_id", "scan_id", "cc_flags", "ph_qual", "moon_masked")
                },
            )
            assert len(d) < 95000
            b, r = select_frame(d, c[sid], "B", key, tag)
            aa, w = select_frame(d, c[ref], "A", key, tag)
            checks.extend([r, w])
            matched.extend([f for f in (aa, b) if not f.empty])
            if aa.empty or b.empty:
                continue
            assert not set(b.source_id) & set(aa.source_id)
            sel = [
                "east",
                "north",
                "var_e",
                "var_n",
                "cov",
                "mjd",
                "w1mpro",
                "w2mpro",
                "source_id",
                "good",
                "strict",
                "w1snr",
                "nb",
                "days",
                "parity",
                "pf_e",
                "pf_n",
            ]
            bs = b.loc[b.relaxed, sel + ["scan_id", "frame_num"]]
            aa = aa.loc[aa.relaxed, sel + ["scan_id", "frame_num"]]
            joined = bs.merge(
                aa, on=["scan_id", "frame_num"], suffixes=("_B", "_A"), validate="one_to_one"
            )
            if joined.empty:
                continue
            assert (abs(joined.mjd_B - joined.mjd_A) < 1.0e-6).all()
            assert (joined.parity_A == joined.parity_B).all()
            for u in ("east", "north"):
                joined[u] = joined[u + "_B"] - joined[u + "_A"]
            for u in ("var_e", "var_n", "cov"):
                joined[u] = joined[u + "_B"] + joined[u + "_A"]
            for u in ("strict", "good"):
                joined[u] = joined[u + "_B"] & joined[u + "_A"]
            joined["field"] = key
            joined["era"] = tag
            pairs.append(joined)
    save("results/wise_quality.csv", checks)
    sources = pd.concat(matched, ignore_index=True)
    sources.rename(columns={"source_id": "wise_source_id"}).sort_values(
        ["field", "which", "mjd"]
    ).to_csv("results/wise_matches.csv", index=False)
    df = pd.concat(pairs, ignore_index=True).sort_values(["field", "mjd_B"])
    assert not df.duplicated(["field", "scan_id", "frame_num"]).any()
    df.to_csv("results/wise_pairs.csv", index=False)
    return df


def stack(g, kind="robust"):
    # Inverse-covariance weighted centroid. The covariance propagated here
    # is only the within-pass statistical uncertainty.
    v = g[["east", "north"]].values
    V = g[["var_e", "cov", "cov", "var_n"]].values.reshape(-1, 2, 2)
    W = np.linalg.inv(V)
    z = np.median(v, axis=0)
    for iteration in range(8):
        res = v - z
        chi = np.einsum("ij,ijk,ik->i", res, W, res)
        w = np.minimum(1.0, 2.8 / np.sqrt(chi.clip(1.0e-10)))
        a = w[:, None, None] * W
        C = np.linalg.inv(a.sum(axis=0))
        z = C @ np.einsum("ijk,ik->j", a, v)
    chi_red = float(chi @ w) / max(1, 2 * len(v) - 2)
    response = C @ a
    assert np.allclose(response.sum(axis=0), np.eye(2), atol=1.0e-11)
    C *= max(1.0, chi_red)
    if kind == "median":
        z = np.median(v, axis=0)
        C *= np.pi / 2.0
        response = np.broadcast_to(np.eye(2) / len(g), a.shape)
    weights = w * np.trace(W, axis1=1, axis2=2)
    weights /= weights.sum()
    # Model a velocity and a parallax with the same matrix weights as
    # the astrometry. Use scalar weights only for the reported time.
    mjd = g.mjd_B.to_numpy()
    pm = np.einsum("ijk,i->jk", response, g.days_B.values) / YR
    pf = np.einsum("ijk,ik->j", response, g[["pf_e_B", "pf_n_B"]].values)
    return (
        dict(
            n=len(g),
            downweight=sum(w < 1.0),
            date=Time(weights @ mjd, format="mjd").isot[:10],
            mjd=weights @ mjd,
            day=weights @ g.days_B.values,
            duration_d=np.ptp(mjd),
            parity=int(g.parity_B.iloc[0]),
            era=g.era.iloc[0],
            pf_e=pf[0],
            pf_n=pf[1],
            pm_ee=pm[0, 0],
            pm_en=pm[0, 1],
            pm_ne=pm[1, 0],
            pm_nn=pm[1, 1],
            east=z[0],
            north=z[1],
            var_e=C[0, 0],
            var_n=C[1, 1],
            cov=C[0, 1],
            se=C[0, 0] ** 0.5,
            sn=C[1, 1] ** 0.5,
            chi_red=chi_red,
            w1=g.w1mpro_B.median(),
            w2=g.w2mpro_B.median(),
        ),
        response,
    )


def series(pairs, key, cut, kind):
    d = pairs[pairs.field == key]
    if cut != "relaxed":
        d = d[d[cut]]
    d = d.sort_values("mjd_B").reset_index(drop=True)
    grp = ((d.mjd_B.diff() > 20.0) | (d.parity_B.diff() != 0) | (d.era != d.era.shift())).cumsum()
    rows = []
    slices = []
    for _, g in d.groupby(grp):
        if len(g) < 3:
            continue
        row, w = stack(g, kind)
        rows.append(dict(field=key, cut=cut, centroid=kind, **row))
        slices.append((g.days_B.to_numpy(), w))
    return rows, slices


def templates(s):
    for r in read("input/joint_shapes.csv"):
        if r["source_id"] == s:
            yield (
                r["window"],
                *[float(r[k]) for k in ("grid_day", "ecc", "phase")],
                np.array([float(r[k]) for k in "AFBG"]),
            )
    for r in read("input/prior_long_checks.csv"):
        if r["source_id"] == s:
            yield "original long", float(r["day"]), 0.0, 0.0, np.array(
                [float(r[k]) for k in ("cos_E", "sin_E", "cos_N", "sin_N")]
            )
    if s == FIELDS["al"]:
        for r in read("results/al_kepler.csv"):
            if (
                r["scenario"] in ("standard", "Gaia only")
                and r["limit"] == "free"
                and r["shape"] == "circular"
            ):
                yield "Gaia and VISTA" if r["scenario"] == "standard" else "both Gaia", float(
                    r["period_d"]
                ), float(r["ecc"]), float(r["phase"]), np.array([float(r[k]) for k in "AFBG"])


def projection(rows, floor, parity, free_plx):
    a = pd.DataFrame(rows)
    x = np.ones((len(a), 1))
    if parity:
        x = np.column_stack([x, a.parity])
    for era in sorted(set(a.era) - {"neo"}):
        x = np.column_stack([x, (a.era == era).astype(float)])
    V = a[["var_e", "cov", "cov", "var_n"]].values.reshape(-1, 2, 2)
    V += floor ** 2 * np.eye(2)
    W = block_diag(*np.linalg.inv(np.linalg.cholesky(V)))
    slopes = a[["pm_ee", "pm_en", "pm_ne", "pm_nn"]].values.reshape(-1, 2)
    x = np.column_stack([np.kron(x, np.eye(2)), slopes])
    if free_plx:
        x = np.column_stack([x, a[["pf_e", "pf_n"]].values.ravel()])
    Q = orth(W @ x)
    P = W - Q @ (Q.T @ W)
    y = P @ a[["east", "north"]].values.ravel()
    return P, y, len(y) - Q.shape[1]


def tests(df):
    from al_holdout import wild

    results = []
    epochs = []
    for key in FIELDS:
        for cut, cen in [
            ("good", "robust"),
            ("strict", "robust"),
            ("relaxed", "robust"),
            ("good", "median"),
        ]:
            dates, frames = series(df, key, cut, cen)
            epochs.extend(dates)
            if not dates:
                continue
            base = [("nominal", 15.0, True, True, False)]
            if cut == "good" and cen == "robust":
                base += [
                    ("within pass only", 0.0, True, True, False),
                    ("large floor", 35.0, True, True, False),
                    ("fixed differential parallax", 15.0, True, False, False),
                    ("no parity", 15.0, False, True, False),
                    ("all eras", 15.0, True, True, True),
                ]
            for variant, floor, parity, free, all_eras in base:
                take = [i for i, r in enumerate(dates) if all_eras or r["era"] == "neo"]
                subset = [dates[i] for i in take]
                if len(subset) < 8:
                    continue
                P, y, dfree = projection(subset, floor, parity, free)
                for name, period, e, ph, c in templates(FIELDS[key]):

                    def signal(i):
                        t, w = frames[i]
                        displacement = np.column_stack(xy(t, period, e, ph)) @ c.reshape(2, 2).T
                        return np.einsum("ijk,ik->j", w, displacement)

                    m = np.array([signal(i) for i in take])
                    u = P @ m.ravel()
                    chi = y @ y
                    signal2 = u @ u
                    k = y @ u / signal2
                    err = max(1.0, np.sqrt((y - k * u) @ (y - k * u) / (dfree - 1))) / np.sqrt(
                        signal2
                    )
                    groups = np.repeat(np.arange(len(take)), 2)
                    signs = wild(y, u, groups, 16383)
                    results.append(
                        dict(
                            field=key,
                            source_id=FIELDS[key],
                            selection=cut,
                            centroid=cen,
                            variant=variant,
                            template=name,
                            period_d=period,
                            axis_mas=np.linalg.norm(c.reshape(2, 2), 2),
                            n=sum(r["n"] for r in subset),
                            epochs=len(take),
                            span_d=subset[-1]["mjd"] - subset[0]["mjd"],
                            floor_mas=floor,
                            parity=parity,
                            free_plx=free,
                            dof_null=dfree,
                            null_chi=chi,
                            expected_snr=np.sqrt(signal2),
                            gain=2 * y @ u - signal2,
                            scale=k,
                            scale_se=err,
                            local_sign_p=signs,
                        )
                    )
    save("results/wise_epochs.csv", epochs)
    save("results/wise_orbits.csv", results)
    for r in results:
        if r["variant"] == "nominal" and r["selection"] == "good" and r["centroid"] == "robust":
            print(
                r["field"],
                r["template"],
                r["n"],
                r["epochs"],
                np.round(
                    [
                        r[x]
                        for x in (
                            "period_d",
                            "expected_snr",
                            "scale",
                            "scale_se",
                            "gain",
                            "local_sign_p",
                        )
                    ],
                    3,
                ),
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--prepare", action="store_true")
    if parser.parse_args().prepare:
        prepare()
    else:
        tests(assemble())
