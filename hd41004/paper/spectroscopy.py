"""Separate check of the 37 DR4 RVS observations as an uncertain tracer of A.

No spectrum re-extraction. The identity and scale of this blended RV signal
are assumptions. Never include these data in the CORALIE-driven orbit bank.
"""
import numpy as np
from scipy.special import logsumexp
from observations import b, OUT, CACHE, INPUT, TARGET, gw, csv_rows
from predict import residual_matrix, PERIODS
from doppler import forecast_rv


def get_rvs():
    entries = csv_rows(INPUT / "epoch_rvs.csv")
    ids = [d["transit_id"] for d in entries]
    if len(set(ids)) != len(entries) or set(r["source_id"] for r in entries) != {TARGET}:
        raise ValueError("RVS exposure identities")
    kept = [
        r for r in entries if r["rv_validity_flag"] == "true" and r["rv_assumed_sb2"] == "false"
    ]
    im = gw.read_csv(INPUT / "images.csv", gw.AF_COLUMNS)
    # ESA EPOCH_PARAMETERS_RVS_SINGLE already includes the Rømer correction.
    data = []
    for r in kept:
        tid = r["transit_id"]
        angles = gw.decode(im[tid], ["scan_pos_angle"])["scan_pos_angle"][1:]
        h = np.deg2rad(np.nanmedian(angles)) if np.isfinite(angles).any() else np.nan
        data.append(
            [
                float(r["obs_time_rv"]) + 2455197.5,
                1000 * float(r["radial_velocity"]),
                1000 * float(r["radial_velocity_error"]),
                h,
            ]
        )
    t, v, err, h = np.array(sorted(data)).T
    if len(t) != 37 or not np.isfinite([t, v, err]).all() or np.min(err) < 100:
        raise ValueError("new RVS data or wrong units")
    return t, v, err, h


def velocity_banks(tag="trend"):
    models = []
    for p in PERIODS:
        r = np.load(CACHE / f"rv_{tag}_{p}_31.npy")
        s = np.load(CACHE / f"rv_{tag}_{p}_79.npy")
        models.append(np.vstack([r, s]))
    return models


def run():
    t, y, err, h = get_rvs()
    mean = np.average(y, weights=err ** -2)
    data = dict(
        n=len(t),
        min_jd=t.min(),
        max_jd=t.max(),
        median_sigma_mps=np.median(err),
        median_rv_mps=np.median(y),
        weighted_mean=mean,
        scatter_mps=np.std(y, ddof=1),
    )
    print(data, flush=True)
    b.save_json(OUT / "rvs.json", data)
    models = velocity_banks()
    forecasts = [np.vstack([forecast_rv(k, t) for k in np.array_split(a, 32)]) for a in models]
    results = []
    y = y - mean
    for model in ("offset", "trend", "scan"):
        x = np.ones((len(t), 1))
        if model != "offset":
            x = np.c_[x, (t - t.mean()) / b.YEAR]
        if model == "scan":
            x = np.c_[x, np.sin(2 * h), np.cos(2 * h)]
        I = np.isfinite(x).all(axis=1)
        for floor in (0.0, 150.0):
            C = np.diag(err[I] ** 2 + floor ** 2)
            R = residual_matrix(x[I], C)
            z = y[I] @ R @ y[I]
            for p, f in zip(PERIODS, forecasts):
                d = y[I] - f[:, I]
                zz = ((d @ R) * d).sum(axis=1)
                lf = -0.5 * (zz - z)
                ls = -0.5 * (sum(I) - x.shape[1]) * np.log(zz / z)
                results.append(
                    dict(
                        nuisance=model,
                        n=sum(I),
                        floor_mps=floor,
                        P=p,
                        reference_chi2=z,
                        median_model_chi2=np.median(zz),
                        lnR_fixed=logsumexp(lf) - np.log(len(f)),
                        lnR_scale_free=logsumexp(ls) - np.log(len(f)),
                    )
                )
    b.write_table(OUT / "rvs_checks.tsv", results)
    for r in results:
        if r["floor_mps"] == 0:
            print(r["nuisance"], r["P"], round(r["lnR_fixed"], 3), flush=True)


if __name__ == "__main__":
    run()
