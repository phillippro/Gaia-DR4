"""Extract a transparent OpenOrbit v2.4 sub-sample for uncertainty propagation."""

import base64
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.special import ndtr

from oo_download import url, work
from oo_draw import REF, orbit

SCALE = 1 - 1.550519768e-8
OUT = [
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
NATIVE = ["phi", "sphi", "A", "B", "F", "G", "sA", "sB", "sF", "sG", "oo_corr"]
extra = [
    "amrf",
    "amrf_guard",
    "flag_bits",
    "period_frac_diff",
    "mass_function_msun",
    "logg",
    "ipd_frac_multi_peak",
    "rv_assumed_sb2",
]


def getdata(filename, endpoint, digest):
    if not filename.exists():
        r = requests.get(endpoint, timeout=60)
        r.raise_for_status()
        filename.write_bytes(r.content)
    assert hashlib.sha256(filename.read_bytes()).hexdigest() == digest
    return filename


def external():
    bh = getdata(
        work / "bh_oo.csv",
        url.replace("2663043674393", "2663057627539"),
        "2887586a3ca837fd3f3dab899d4e7462a14911b4c22652e71ac5a8cc535de467",
    )
    mam = getdata(
        work / "mamajek",
        "https://www.pas.rochester.edu/~emamajek/EEM_dwarf_UBVIJHK_colors_Teff.txt",
        "1de2edeec17bb3346e0e4e70b999de5ee29947df38474e64cddb7cfacc164b7f",
    )
    ref = []
    for l in mam.read_text().splitlines():
        p = l.split()
        if len(p) != 32 or l.startswith("#"):
            continue
        try:
            ref.append([float(p[i]) for i in [13, 11, 30, 6]])
        except ValueError:
            pass
    return pd.read_csv(bh).set_index("source_id"), np.array(ref).T


def select(x, gams, bh, seq):
    mg = x.phot_g_mean_mag + 5 * np.log10(x.parallax_corrected_mas) - 10 - x.ag.clip(0)
    col = x.bp_rp - x.ebpminrp.clip(0)
    gsm = x.source_id.isin(gams.index)
    bhm = x.source_id.isin(bh.index)
    quality = (
        (x.flag_bits == 0)
        & ~x.unreliable_g_photometry
        & ~x.rv_assumed_sb2
        & (x.ipd_frac_multi_peak <= 2)
    )
    dwarfs = (
        quality
        & mg.between(2.5, 11)
        & ((col - np.interp(mg, seq[0], seq[1])).abs() < 0.25)
        & (x.parallax_corrected_mas >= 0.5)
    )
    m1 = pd.Series(np.interp(mg, seq[0], seq[2]), index=x.index)
    m1 = m1.mask(gsm, x.source_id.map(gams.m1)).mask(bhm, x.source_id.map(bh.M1_msun))
    amrf = (x.mass_function_msun / m1) ** (1.0 / 3)
    frac = np.sqrt(
        (x.sigma_a0_mas / x.a0_mas) ** 2
        + (x.sigma_parallax_mas / x.parallax_corrected_mas) ** 2
        + (2 * x.sigma_period_days / x.period_days / 3) ** 2
        + (0.10 / 3) ** 2
    )
    # A conservative selection statistic only; not a posterior or a multiple-star exclusion.
    guard = amrf * (1 - 2 * frac)
    cut = (
        bhm
        | (gsm & (x.flag_bits == 0))
        | (dwarfs & (guard > 0.62) & (x.mass_function_msun < 2.5))
    )
    y = x.loc[cut].copy()
    y["m1"] = m1[cut]
    y["amrf"] = amrf[cut]
    y["amrf_guard"] = guard[cut]
    y["r1"] = np.sqrt(y.m1 * 10 ** (4.438 - y.logg)).fillna(y.m1**0.8)
    y["label"] = np.where(gsm[cut], "OO_GAMS", "OO_AMRF")
    y.loc[bhm[cut], "label"] = "OO_" + y.loc[bhm[cut], "source_id"].map(bh.name)
    y["period_frac_diff"] = y.period_days / y.source_id.map(gams.period) - 1
    return y, {
        "cached": len(x),
        "bh_match": int(bhm.sum()),
        "gams_match": int(gsm.sum()),
        "gams_zero_flag": int((gsm & (x.flag_bits == 0)).sum()),
        "independent": int((cut & ~gsm & ~bhm).sum()),
    }


def finish(a):
    x = a.rename(
        columns=dict(
            phot_g_mean_mag="g",
            period_days="P",
            sigma_period_days="sP",
            eccentricity="e",
            sigma_eccentricity="se",
            inclination_deg="i",
            sigma_inclination_deg="si",
            arg_periastron_deg="w",
            sigma_arg_periastron_deg="sw",
            sigma_t_periastron_days="stp",
            phi_peri_rad="phi",
            sigma_phi_peri_rad="sphi",
            **{f"{p}{j}_mas": p[:1] + j for j in "ABFG" for p in ["", "sigma_"]},
        )
    ).copy()
    x["tp"] = REF + x.t_periastron_days.astype(float) * SCALE
    for f in ["sP", "P", "stp"]:
        x[f] = x[f].astype(float) * SCALE
    x["rv"] = 0
    x["m2"] = x.mass_function_msun.copy()
    for _ in range(50):
        x["m2"] = (x.mass_function_msun * (x.m1 + x.m2) ** 2) ** (1.0 / 3)
    x["kind"] = np.select(
        [
            x.label.str.startswith("OO_BH"),
            x.m2 < 0.2,
            x.m2 < 1.2,
            x.m2 < 1.44,
            x.m2 <= 2.5,
        ],
        ["BH", "light", "WD", "WD/NS", "NS"],
        "massive",
    )
    keep = np.tril_indices(12, -1)[1] >= 5
    x["oo_corr"] = x.corr_vec.map(
        lambda c: (
            base64.b64encode(np.frombuffer(c, ">f4")[keep].tobytes()).decode()
            if c
            else None
        )
    )
    x = x[OUT + NATIVE + extra].dropna(subset=OUT + NATIVE).copy()
    inc, w, tp = orbit(x[["P", "e", "phi", "A", "B", "F", "G"]].values, x.w.values)[
        :, 2:
    ].T
    assert np.allclose(inc, x.i, atol=1.0e-4)
    assert np.allclose(w, x.w, atol=1.0e-4)
    assert np.allclose(tp, x.tp, atol=1.0e-4)
    theta = np.degrees(
        x.r1 * 0.00465 / ((x.m1 + x.m2) * (x.P / 365.25) ** 2) ** (1 / 3)
    )
    prob = ndtr((90 + theta - x.i) / x.si) - ndtr((90 - theta - x.i) / x.si)
    x["proxy"] = prob * 10 ** (-0.12 * (x.g - 12)) * np.sqrt(x.P) * x.m2 / x.r1**2
    return x.sort_values("proxy", ascending=False)


def run(gams_file, partial=False):
    bh, seq = external()
    gs = pd.read_csv(gams_file)
    g = gs[
        gs.q_nss41_orbit_cuts & ~gs.m1_flag_m & (gs.fraction_outside <= 0.5)
    ].set_index("source_id")
    # Main ID columns remain int64.
    data = []
    stats = []
    files = sorted(work.glob("oo_*.pq"))
    if not partial:
        assert len(files) == 311
    for path in files:
        y, s = select(pd.read_parquet(path), g, bh, seq)
        data.append(y)
        stats.append(s)
    a = pd.concat(data, ignore_index=True)
    x = finish(a)
    meta = {k: int(v) for k, v in pd.DataFrame(stats).sum().items()}
    meta.update(
        shards=len(files),
        input_bh=len(bh),
        input_gams=len(g),
        selected=len(a),
        complete=len(x),
    )
    print(meta)
    print(x.groupby([x.label.str[:7], x.kind]).size())
    print(x[x.label != "OO_GAMS"].head(18)[OUT + ["proxy"]].to_string(index=False))
    stem = "partial" if partial else "targets"
    x.to_csv(stem + ".csv", index=False, float_format="%.12g")
    Path(stem + ".json").write_text(json.dumps(meta, indent=2))


if __name__ == "__main__":
    import argparse

    p = argparse.ArgumentParser()
    p.add_argument("gams_file")
    p.add_argument("--partial", action="store_true")
    args = p.parse_args()
    run(args.gams_file, args.partial)
