"""Posterior summaries. Independent emcee ensembles have separate initial draws."""

import sys

import numpy as np
import pandas as pd

from fit import Joint, derived, names
from transit import out, root


def analyze(tag):
    star = tag[0]
    mode = int(tag[1])
    fl = tag[2:]
    model = Joint(
        star,
        mode,
        redscale={"white": 0, "red": 2}.get(fl, 1),
        raw=fl == "raw",
        printed=fl == "jd",
    )
    seed = 7128 + sum(map(ord, tag))
    rng = np.random.default_rng(seed)
    z = []
    ac = []
    acc = []
    params = []
    for i in range(2):
        with np.load(root / f"chains/chain_{tag}_{i}.npz") as data:
            chain = data["chain"].astype(float)
            z.extend(np.split(chain, 2, axis=0))
            ac.append(data["ac"])
            acc.append(data["accept"])
            raw = chain.reshape(-1, len(model.active))
            params.append(raw[rng.choice(len(raw), 4000, replace=False)])
    re = np.array(z).reshape(4, -1, len(model.active))
    rhat = np.sqrt(
        1.0
        - 1 / re.shape[1]
        + np.var(np.mean(re, 1), 0, ddof=1) / np.mean(np.var(re, 1, ddof=1), 0)
    )
    df = model.frame(np.vstack(params), seed)
    if tag in ("A1", "B1", "A2", "B2", "B3", "A0", "B0", "A4"):
        df["ensemble"] = np.repeat([0, 1], 4000)
        cols = [
            "ensemble",
            "P",
            "tc",
            "occ",
            "M1",
            "R1",
            "K",
            "M2",
            "h",
            "k",
            "b",
            "D_h",
            "b_occ",
            "D_occ_h",
            "a",
            "abs_cos",
            "u",
            "R2",
            "peak_phys",
        ]
        if mode:
            cols += ["peak_free"]
        if mode and star == "A":
            cols += ["depth_occ"]
        if tag in ["A1", "B1", "A4", "B2", "B3"]:
            df[cols].iloc[::5].to_csv(
                out / f"posterior_{tag}.csv.gz",
                index=False,
                float_format="%.12g",
                compression={"method": "gzip", "mtime": 0, "compresslevel": 5},
            )
    di = {
        "model": tag,
        "walkers": chain.shape[1],
        "ensembles": 2,
        "post_steps": chain.shape[0] * 6,
        "accept": np.mean(acc),
        "max_tau": np.max(ac),
        "min_ess": 2 * chain.shape[1] * chain.shape[0] * 6 / np.max(ac),
        "max_ensemble_split_R": np.max(rhat),
        "p_cross": np.mean(df.b < 1),
        "mass_gt_120": np.mean(df.M2 > 1.20),
        "mass_gt_135": np.mean(df.M2 > 1.35),
        "mass_gt_144": np.mean(df.M2 > 1.44),
        "p_retro": df.retrograde.mean(),
    }
    if mode and (star == "A" or mode == 1):
        di.update(
            Pr_peak_gt_phys=np.mean(df.peak_free > df.peak_phys),
            mean_excess=np.median(df.peak_free - df.peak_phys),
        )
    if tag == "B2":
        # Same priors and common mass interval for this template-shape comparison.
        dA = 1.0e6 * (df.R2 / df.R1) ** 2 / (1 - df.u / 3)
        ratio = np.exp(dA * (df.D - df.H * (df.A0 + 0.5 * dA)))
        di.update(
            ln_like_ratio_point_vs_wd=np.log(ratio.mean()),
            ess_ratio=ratio.sum() ** 2 / (ratio**2).sum(),
            peak_delta_point_ppm=np.median(
                dA * (1 - df.u + df.u * np.sqrt(np.maximum(0.0, 1 - df.b**2)))
            ),
        )
    if tag == "A1":
        di.update(
            Pr_gt_point=np.mean(
                df.peak_free
                > (df.A0 + 1.0e6 * (df.R2 / df.R1) ** 2 / (1 - df.u / 3))
                * (1 - df.u + df.u * np.sqrt(np.maximum(0.0, 1 - df.b**2)))
            )
        )
    print(
        tag,
        round(di["max_ensemble_split_R"], 4),
        round(di["p_cross"], 3),
        round(di["mass_gt_135"], 3),
        round(di["p_retro"], 3),
        np.round(
            df[
                ["tc", "P", "M2", "K", "b", "D_h", "peak_phys"]
                + (["peak_free"] if mode else [])
            ]
            .median()
            .values,
            6,
        ),
        flush=True,
    )
    cols = [
        c
        for c in names + derived
        if c
        not in (
            "plx_fit",
            "gamma_gaia",
            "gamma_apo",
            "gamma_neid",
            "lnAL",
            "lnRV",
            "tp",
            "D",
            "H",
            "Ho",
            "Do",
            "radius_trial",
        )
    ] + ["inclination", "D_h", "D_occ_h", "omega", "A_disk_ppm", "peak_phys"]
    if mode:
        cols += ["peak_free", "lnL_gain"]
    if mode and star == "A":
        cols += ["depth_occ"]
    tab = df[cols].quantile([0.025, 0.16, 0.5, 0.84, 0.975]).T
    tab.columns = ["p025", "p16", "p50", "p84", "p975"]
    tab.index.name = "parameter"
    tab["model"] = tag
    return tab.reset_index(), di


if __name__ == "__main__":
    jobs = sys.argv[1:] or [
        "A0",
        "B0",
        "A1",
        "B1",
        "A2",
        "B2",
        "B3",
        "A4",
        "A1red",
        "B1red",
        "A1jd",
        "A1white",
        "B1white",
        "A1raw",
        "B1raw",
    ]
    t, d = zip(*(analyze(tag) for tag in jobs))
    if not sys.argv[1:]:
        pd.concat(t).to_csv(out / "posterior.csv", index=False, float_format="%.12g")
        pd.DataFrame(d).to_csv(
            out / "diagnostics.csv", index=False, float_format="%.9g"
        )
