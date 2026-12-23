"""Joint physical-posterior injection into native TESS pixels at shifted phases."""

import os

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import median_abs_deviation as mad

from difference import DIR, OUT, Stamp, prepare


def primitive(z):
    return 0.5 * (z * np.sqrt(np.maximum(0, 1 - z * z)) + np.arcsin(z))


def integrate(dt, w, b, u, e):
    if w <= 0 or b >= 1:
        return np.zeros_like(dt)
    mu = np.sqrt(1 - b * b)
    lo = np.clip((dt - 0.5 * e) / w, -1, 1)
    hi = np.clip((dt + 0.5 * e) / w, -1, 1)
    return (
        (w / e)
        * ((1 - u) * (hi - lo) + u * mu * (primitive(hi) - primitive(lo)))
        / (1 - u + u * mu)
    )


def run(tag, draw, sectors, ref):
    n = len(draw)
    gen = np.random.default_rng(52691 + int(tag.startswith("B")))
    peak = draw.peak_phys.to_numpy() * (0.9958 if tag.startswith("A") else 1)
    num = np.zeros(n)
    blank = np.zeros(n)
    response = np.zeros(n)
    den = obs = 0
    rows = draw[["P", "tc", "D_h", "b", "u"]].to_numpy()
    for a, d in sectors:
        t = a.templates([0, 0])[0]
        m = t @ d["W"]
        m /= mad(d["off"] @ m / np.sqrt(m @ t), scale="normal") ** 2
        norm = m @ t
        den += norm
        obs += d["raw"] @ m
        shifts = gen.integers(0, len(d["off"]), n)
        blank += d["off"][shifts] @ m
        for j, k in enumerate(shifts):
            ii, w, _ = d["packed"][k]
            x = a.t[ii] - d["offsets"][k]
            p, tc, dur, b, u = rows[j]
            dt = x - (tc + p * np.rint((x - a.t0) / a.p))
            s = integrate(dt, dur / 48, b, u, a.texp)
            image = w @ (a.f[ii] + (s * peak[j])[:, None] * t[None, :])
            num[j] += image @ m
            response[j] += (w @ s) * norm
    np.testing.assert_allclose(num - blank, peak * response, atol=1e-7)
    z0 = blank / np.sqrt(den)
    z = num / np.sqrt(den)
    zo = obs / np.sqrt(den)
    np.testing.assert_allclose(zo, ref.nominal_z, atol=1e-6)
    threshold = ref.threshold_p01
    result = {
        "tag": tag,
        "n": n,
        "positive_rate": np.mean(peak > 0),
        "obs_z": zo,
        "cut01": threshold,
        "blank_z5": np.mean(z0 >= 5),
        "blank_p01": np.mean(z0 >= threshold),
        "z5": np.mean(z >= 5),
        "p01": np.mean(z >= threshold),
        "ge_obs": np.mean(z >= zo),
        "z5_new": np.mean(z[z0 < 5] >= 5),
        "p01_new": np.mean(z[z0 < threshold] >= threshold),
    }
    for name, v in [
        ("peak_ppm", peak),
        ("projected_ppm", peak * response / den),
        ("observed_ppm", num / den),
    ]:
        for q in (16, 50, 84):
            result[f"{name}_{q}"] = np.percentile(v, q)
    out = pd.DataFrame(
        {
            "tag": tag,
            "row": np.arange(n),
            "input_ppm": peak,
            "projected_ppm": peak * response / den,
            "measured_ppm": num / den,
            "blank_z": z0,
            "z": z,
        }
    )
    print(tag, result, flush=True)
    return result, out


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("posterior_dir", type=Path)
    args = parser.parse_args()
    summary = []
    rows = []
    refs = pd.read_csv(OUT / "localization.csv").set_index("target")
    for key, g in pd.read_csv(DIR / "mast_coverage.csv").groupby("target"):
        sectors = []
        for sec in g.sector:
            a = Stamp(key, int(sec))
            a.fit_prf()
            _, _, d = prepare(a)
            if d is not None:
                sectors.append((a, d))
        for file in sorted(args.posterior_dir.glob(f"posterior_{key}*.csv.gz")):
            tag = file.name.split(".")[0].split("_")[-1]
            result, draws = run(tag, pd.read_csv(file), sectors, refs.loc[key])
            summary.append(result)
            rows.append(draws)
    pd.DataFrame(summary).to_csv(
        OUT / "physical.csv", index=False, float_format="%.10g"
    )
    pd.concat(rows, ignore_index=True).to_csv(
        OUT / "physical_draws.csv.gz", index=False, float_format="%.10g"
    )


if __name__ == "__main__":
    main()
