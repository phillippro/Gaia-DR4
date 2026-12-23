"""Recompute posterior observables from both ensembles and score the held-out pulses."""

import sys
import numpy as np, pandas as pd
from scipy.special import logsumexp, ndtr
from joint import classes, System, chains, out


def summarize(tag, n=2400, save=True):
    j = System(tag)
    records = [np.load(chains / f"{tag}_{i}.npz") for i in range(2)]
    p = np.array([r["chain"].astype(float) for r in records])
    tau = max(float(r["tau"].max()) for r in records)
    steps = int(records[0]["steps"])
    sp = p.reshape(2, 2, -1, j.n)
    W = np.mean(sp.var(axis=2), axis=(0, 1))
    B = sp.mean(axis=2).reshape(-1, j.n).var(axis=0, ddof=1)
    split = np.sqrt(1 + B / W).max()
    rows = []
    for i in range(2):
        flat = p[i].reshape(-1, j.n)
        sub = flat[
            np.random.default_rng(1920 + i).choice(len(flat), n // 2, replace=False)
        ]
        d = j.eval(sub, True, seed=19071 + i)
        d["rep"] = i
        rows.append(d)
    d = pd.concat(rows, ignore_index=True)
    d["FUV_stellar"] = d.FUV - d.exFUV
    d["NUV_stellar"] = d.NUV - d.exNUV
    d["depth_diff"] = d.occ_draw - d.depth_occ
    d["R1_needed"] = d.R1 * np.sqrt(
        np.maximum(0, d.peak_phys / np.maximum(d.peak_fit, 10))
    )
    if tag == "geometry":
        d[
            [
                "logg",
                "T2",
                "NUV",
                "FUV",
                "depth_occ",
                "depth_diff",
                "FUV_stellar",
                "NUV_stellar",
            ]
        ] = np.nan
    if save:
        table = d.quantile([0.025, 0.16, 0.5, 0.84, 0.975]).T.set_axis(
            ["p025", "p16", "p50", "p84", "p975"], axis=1
        )
        table["model"] = tag
        table.index.name = "parameter"
        table.to_csv(out / f"interval_{tag}.csv", float_format="%.11g")
        dest = "native" if tag == "joint" else tag
        exp = d if tag in ("joint", "forecast") else d.iloc[::4]
        exp.to_csv(
            out / (dest + ".csv.gz"),
            index=False,
            float_format="%.11g",
            compression={"method": "gzip", "mtime": 0},
        )
    # Use only for forecast models. The reference statistic is the projected
    # residual along that draw's physical shape. This is not a blind-search FAP.
    D, H = d.D.to_numpy(), d.H.to_numpy()
    gain = D - 0.5 * H
    var = (700 / np.maximum(1, np.abs(d.peak_phys.to_numpy()))) ** 2
    flex = gain + 0.5 * (D - H) ** 2 * var / (1 + H * var) - 0.5 * np.log1p(H * var)
    chk = dict(
        model=tag,
        ensembles=2,
        walkers=p.shape[2],
        steps=steps,
        accept=np.mean([r["acc"] for r in records]),
        max_tau=tau,
        ess_est=p.shape[2] * steps / tau,
        max_split_proxy=split,
        diff_M2_in_sd=abs(rows[0].M2.mean() - rows[1].M2.mean()) / d.M2.std(),
        diff_R2_in_sd=abs(rows[0].R2.mean() - rows[1].R2.mean()) / d.R2.std(),
        M2_R2=d.M2.corr(d.R_earth),
        M1_M2=d.M1.corr(d.M2),
        T2_R2=d.T2.corr(d.R_earth) if tag != "geometry" else np.nan,
        p_upper_EBV=(d.EBV > 0.05).mean(),
        p_Rgt130=(d.R_earth > 1.3).mean(),
        p_Mgt120=(d.M2 > 1.20).mean(),
        median_chi_sed=-2 * d.logSED.median(),
    )
    if tag in ("forecast", "weak0"):
        chk.update(
            tail_one=np.mean(ndtr(-d.resid_z)),
            tail_abs=np.mean(2 * ndtr(-abs(d.resid_z))),
            ln_predictive_vs_flat=logsumexp(gain) - np.log(len(d)),
            log_ratio_extra_over_physical=logsumexp(flex) - logsumexp(gain),
            lnratio_ess=np.exp(2 * logsumexp(gain) - logsumexp(2 * gain)),
            p_fit_exceeds_unblocked=(d.peak_draw > d.peak_transparent).mean(),
        )
    return d, chk


if __name__ == "__main__":
    diagnostics = []
    for tag in sys.argv[1:] or classes:
        d, chk = summarize(tag)
        print(
            tag,
            np.round(
                [
                    chk["max_tau"],
                    chk["max_split_proxy"],
                    chk["diff_M2_in_sd"],
                    chk["diff_R2_in_sd"],
                ],
                3,
            ),
            d[
                [
                    "M1",
                    "M2",
                    "R1",
                    "R_earth",
                    "T2",
                    "peak_phys",
                    "peak_fit",
                    "peak_sigma",
                    "depth_occ",
                    "exNUV",
                    "logSED",
                ]
            ]
            .median()
            .round(3)
            .tolist(),
            flush=True,
        )
        diagnostics.append(chk)
    if len(diagnostics) == len(classes):
        pd.DataFrame(diagnostics).to_csv(
            out / "diagnostics.csv", index=False, float_format="%.10g"
        )
        table = pd.concat([pd.read_csv(out / f"interval_{tag}.csv") for tag in classes])
        table.to_csv(out / "intervals.csv", index=False, float_format="%.11g")
