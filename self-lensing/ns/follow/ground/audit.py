"""Independent time blocks and alternate ASAS-SN reductions for TIC 52869343.
This is conditional on the B1 table from Gaia+TESS, not a new orbital fit.
"""

import os, json, hashlib, time
from pathlib import Path
from urllib.request import urlopen
import numpy as np, pandas as pd
from scipy.stats import binomtest

BASE = Path(__file__).resolve().parent
CACHE = Path(os.getenv("ASAS_CACHE", BASE / "cache"))
B1 = Path(
    os.getenv(
        "SL_B1",
        next(
            (
                p / "pair/results/posterior_B1.csv.gz"
                for p in BASE.parents
                if (p / "pair/results/posterior_B1.csv.gz").exists()
            ),
            "posterior_B1.csv.gz",
        ),
    )
)
STARS = [113363462, 113363109, 113363475]
URL = "https://asassn-v3.ifa.hawaii.edu/v3/stars/"
MANIFEST = []
KEY = ["camera", "field", "image_num"]


def save(name, items):
    pd.DataFrame(items).to_csv(
        BASE / (name + ".csv"), index=False, float_format="%.10g"
    )


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def fetch(name, url):
    p = CACHE / name
    if not p.exists():
        for i in range(4):
            try:
                with urlopen(url, timeout=180) as r:
                    data = r.read()
                assert data.startswith((b"#", b"{"))
                p.write_bytes(data)
                break
            except Exception:
                if i == 3:
                    raise
                time.sleep(5 * (i + 1))
    return p


def read(star, kind):
    url = (
        URL
        + str(star)
        + "/lc?format=csv"
        + ("&product=sub_ref" if kind == "sub" else "")
    )
    p = fetch(str(star) + kind + ".csv", url)
    d = pd.read_csv(p, comment="#")
    meta = dict(star=star, kind=kind or "direct", url=url, sha256=sha(p), raw=len(d))
    if kind == "sub":
        d = d[(d.native_quality == 0) & (d.good_image == 1)].copy()
        d["image_num"] = d.image.str[2:].astype(int)
        d["flux"], d["flux_err"], d["aperture"] = (
            d.flux_mjy,
            d.flux_err_mjy,
            d.aperture_pixels,
        )
        assert (d.source_id == star).all()
    else:
        d = d[(d.quality & 0x617) == 0].copy()
    d = d[np.isfinite(d.flux + d.flux_err + d.bjd) & (d.flux_err > 0)].copy()
    d = d.sort_values("flux_err").drop_duplicates(["camera", "bjd", "image_num"])
    d["grp"] = d.band + "_" + d.field + "_" + d.camera + "_" + d.aperture.astype(str)
    groups = d.groupby("grp")
    med = groups.flux.transform("median")
    d["y"] = (d.flux / med - 1) * 1e6
    d["sigma"] = np.maximum(
        1e6 * d.flux_err / med, 1.4826 * d.y.abs().groupby(d.grp).transform("median")
    )
    keep = (groups.flux.transform("size") >= 12) & (med > 0) & (d.y.abs() < 7 * d.sigma)
    z = d[keep].sort_values("bjd").reset_index(drop=True)
    z["t"] = z.bjd - 2457000
    assert not z.duplicated(KEY).any()
    MANIFEST.append(dict(**meta, valid=len(z), first=z.t.min(), last=z.t.max()))
    return z


def template(z, tab):
    t = z.t.to_numpy()
    P = tab.P.median()
    tc = tab.tc.median()
    z["cycle"] = np.rint((t - tc) / P).astype(int)
    z["year"] = pd.to_datetime(z.bjd.to_numpy(), unit="D", origin="julian").year
    z["hr"] = 24 * (t - tc - P * z.cycle)
    z["day"] = np.floor(t).astype(int)

    # Integrate the fixed B1 box and limb-darkened curves over all conditional draws.
    wt = np.zeros(len(t))
    pr = wt.copy()
    point = wt.copy()
    for r in tab.itertuples():
        dist = (t - r.tc + r.P * 0.5) % r.P - r.P * 0.5
        ok = np.abs(dist) < r.D_h / 48
        mu = np.sqrt(
            np.maximum(0, (1 - r.b * r.b) * (1 - (dist[ok] / (r.D_h / 48)) ** 2))
        )
        norm = 1 - r.u + r.u * np.sqrt(1 - r.b * r.b)
        profile = (1 - r.u + r.u * mu) / norm
        wt[ok] += 1
        pr[ok] += r.peak_phys * profile
        point[ok] += (
            r.peak_phys + 1e6 * (r.R2 / r.R1) ** 2 * norm / (1 - r.u / 3)
        ) * profile
    z["h"], z["model"], z["point"] = wt / len(tab), pr / len(tab), point / len(tab)
    return z


def center(v, k, w):
    return v - (np.bincount(k, w * v) / np.bincount(k, w))[k]


def residuals(z, group="grp", trend=False, controls=()):
    key = z.grp if group == "grp" else z.grp + "_" + z[group].astype(str)
    k = pd.factorize(key)[0]
    w = z.sigma.to_numpy() ** -2

    def project(v):
        return center(v, k, w)

    if trend:
        dt = project(z.hr.to_numpy())
        var = np.bincount(k, w * dt * dt)

        def project(v):
            u = center(v, k, w)
            return u - dt * (np.bincount(k, w * dt * u) / np.maximum(var, 1e-12))[k]

    if controls:
        A = np.array([project(z[c].to_numpy()) for c in controls]).T

        def clean(v):
            b = project(v)
            return b - A @ np.linalg.solve(A.T @ (w[:, None] * A), A.T @ (w * b))

    else:
        clean = project
    return w, clean


def fit(z, sample, test, group="grp", trend=False, controls=(), which="y", infer=False):
    w, proj = residuals(z, group, trend, controls)
    h = proj(z.h.to_numpy())
    y = proj(z[which].to_numpy())
    den = w @ (h * h)
    hit = z.h >= 0.5
    out = dict(
        sample=sample,
        test=test,
        n=len(z),
        n50=hit.sum(),
        cycles50=z[hit].cycle.nunique(),
    )
    if den < 1e-15:
        return out
    a = w * h / den
    idx = pd.factorize(z.cycle)[0]
    q = np.bincount(idx, a * y)
    v = np.bincount(idx, w * h * h / den)
    r = q.sum()
    scale = np.linalg.norm(q)
    s = q - v * r
    out.update(
        A_ppm=r,
        physical_ppm=a @ z.model.to_numpy(),
        point_ppm=a @ z.point.to_numpy(),
        cycle_scale_ppm=scale,
        score=r / scale,
        effective_cycles=1 / (v @ v),
        fixed_projection_loo_norm_ppm=(
            np.sqrt(np.sum((s / (1 - v + 1e-12)) ** 2)) if v.max() < 0.999 else np.nan
        ),
    )
    if infer:
        rng = np.random.default_rng(52869343)
        nr = 0
        for j in range(20):
            flips = rng.choice([-1.0, 1.0], size=(5000, len(q)))
            nr += np.sum((flips @ q) >= r - 1e-8)
        out["p_signflip_local"] = (nr + 1) / 100001
        if v.max() < 0.999 and group == "cycle" and not controls:
            loo = (r - q) / (1 - v)
            out["omit_cycle_min"] = loo.min()
            out["omit_cycle_max"] = loo.max()
    return out


def audit(z, label):
    rows = []
    yearly = []
    cycles = []
    for name, g, trend in [
        ("global", "grp", False),
        ("year", "year", False),
        ("cycle", "cycle", False),
        ("cycle_linear", "cycle", True),
        ("same_day", "day", False),
    ]:
        rows.append(fit(z, label, name, g, trend, infer=True))
    for k in range(2):
        rows.append(fit(z[z.cycle % 2 == k], label, ["even", "odd"][k], "cycle"))
    for yr, v in z.groupby("year"):
        if v.h.max() >= 0.5:
            yearly.append(dict(year=yr, **fit(v, label, "cycle", "cycle")))
            rows.append(fit(z[z.year != yr], label, f"omit_{yr}", "cycle"))
    for n, v in z.groupby("cycle"):
        if v.h.max() >= 0.5:
            these = v[v.h >= 0.5]
            eligible = set(these.grp) & set(v[v.h < 0.05].grp)
            n_base = ((v.h < 0.05) & v.grp.isin(eligible)).sum()
            d = (
                fit(v[v.grp.isin(eligible)], label, "cycle", "cycle")
                if n_base
                else {"sample": label, "n": 0, "n50": 0}
            )
            cycles.append(
                dict(
                    cycle=n,
                    year=these.year.mode()[0],
                    n_groups=these.grp.nunique(),
                    n50_all=len(these),
                    n_base=n_base,
                    first_h=these.hr.min(),
                    last_h=these.hr.max(),
                    same_group_day_both=sum(
                        (a.h.max() >= 0.5 and a.h.min() < 0.05)
                        for _, a in v.groupby(["day", "grp"])
                    ),
                    **{
                        key: d[key]
                        for key in ("sample", "n", "n50", "A_ppm", "physical_ppm")
                        if key in d
                    },
                )
            )
    summ = []
    for key, x in [("year", yearly), ("cycle", cycles)]:
        a = pd.DataFrame(x).A_ppm.dropna()
        npos = int((a > 0).sum())
        summ.append(
            dict(
                sample=label,
                group=key,
                n=len(a),
                positive=npos,
                median_ppm=a.median(),
                p_binom=binomtest(npos, len(a), 0.5, alternative="greater").pvalue,
            )
        )
    return rows, yearly, cycles, summ


def main():
    CACHE.mkdir(exist_ok=True, parents=True)
    tab = pd.read_csv(B1)
    assert (
        len(tab) == 1600
        and sha(B1)
        == "cb91eb974edabe5cbff048797e8a8ee705b74dad0adf95c1e770445b5be94156"
    )
    datasets = {}
    tables = [[], [], [], []]
    paired = []
    for kind, label in [("", "direct"), ("sub", "sub_ref")]:
        z = template(read(STARS[0], kind), tab)
        datasets[label] = z
        for a, b in zip(tables, audit(z, label)):
            a.extend(b)
        print(label, len(z), flush=True)
        for j, star in enumerate(STARS[1:]):
            control = read(star, kind)
            z = z.merge(
                control[KEY + ["y", "bjd"]].rename(
                    columns={"y": f"c{j}", "bjd": "bjd_c"}
                ),
                on=KEY,
                validate="one_to_one",
            )
            assert np.max(abs(z.bjd - z.bjd_c)) < 2 / 86400
            z = z.drop(columns="bjd_c")
        for col in ["y", "c0", "c1"]:
            row = fit(z, label, col, "cycle", which=col)
            if col != "y":
                row.update(physical_ppm=0, point_ppm=0)
            paired.append(row)
        paired.append(
            fit(z, label, "adjusted", "cycle", controls=["c0", "c1"], infer=True)
        )
    d = datasets["direct"]
    s = datasets["sub_ref"]
    common = d.merge(
        s[KEY + ["y", "bjd"]].rename(columns={"y": "sub", "bjd": "bjd_sub"}),
        on=KEY,
        validate="one_to_one",
    )
    common = common.loc[abs(common.bjd - common.bjd_sub) < 2 / 86400].copy()
    common["diff"] = common.y - common["sub"]
    taken = set(map(tuple, common[KEY].to_numpy()))
    extra = s[~s[KEY].apply(tuple, axis=1).isin(taken)]
    paired.append(fit(extra, "unmatched_sub", "sub_unmatched", "cycle", infer=True))
    for z, label in [(d, "direct"), (s, "sub_ref")]:
        z = z.copy()
        z["key"] = z.grp + "_" + z.cycle.astype(str)
        good = z.key.isin(set(z[z.h >= 0.5].key) & set(z[z.h < 0.05].key))
        paired.append(fit(z[good], label, "local_high_coverage", "cycle", infer=True))
        good2 = (z.groupby("key").h.transform("min") < 0.05) & (
            z.groupby("key").h.transform("max") >= 0.5
        )
        assert np.all(good == good2)
        z["key"] = z.grp + "_" + z.day.astype(str)
        good = z.key.isin(set(z[z.h >= 0.5].key) & set(z[z.h < 0.05].key))
        paired.append(fit(z[good], label, "same_day_high_coverage", "day", infer=True))
    for col in ["y", "sub", "diff"]:
        row = fit(common, "matched", col, "cycle", which=col, infer=True)
        if col == "diff":
            row.update(physical_ppm=0, point_ppm=0)
        paired.append(row)
    for name, x in zip(["tests", "years", "cycles", "signs"], tables):
        save(name, x)
    save("comparison", paired)
    save("manifest", MANIFEST)
    field = json.loads(
        fetch("field.json", URL + "cone?ra=102.0736385&dec=-33.017875&r=60").read_text()
    )
    meta = json.loads(fetch("object.json", URL + str(STARS[0])).read_text())
    assert (
        meta["gaia"]["dr4"]["source_id"] == "5583084926455785728"
        and not field["truncated"]
    )
    info = pd.DataFrame(field["rows"])[["star_id", "ra", "dec", "sep_arcsec", "mag"]]
    info["neighbor_pct_2px"] = np.where(
        info.star_id == STARS[0], meta["crowding"]["apertures"][0]["percent"], np.nan
    )
    save("field", info)
    print(pd.DataFrame(paired).to_string(index=False))
    print(tables[-1])


if __name__ == "__main__":
    main()
