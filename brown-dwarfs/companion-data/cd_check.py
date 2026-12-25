"""Assess public-pipeline RV transfer, including two dates with no published RV."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

from inventory import save

BASE = "results/"


def regression(t, x, y, mode="offset"):
    # Fit the instrument response, then solve for an RV on the literature scale.
    des = np.stack([np.ones(len(x)), x, y], axis=1)
    cols = {"offset": [0], "air velocity": [0, 1], "response": [0, 2], "both": [0, 1, 2]}[mode]

    def fit(train):
        good = train & np.isfinite(t + y)
        p = np.array([0.0, 0.0, 1.0])
        a = des[good][:, cols]
        p[cols] = np.linalg.lstsq(a, t[good] - (0 if 2 in cols else y[good]), rcond=None)[0]
        return p, (t - p[0] - x * p[1]) / p[2]

    p, pred = fit(np.ones(len(x), bool))
    loo = np.array([fit(np.arange(len(x)) != i)[1][i] for i in range(len(x))])
    return p, pred, loo


def periodogram(t, y, weight, decor=None):
    base = np.ones((len(t), 1)) if decor is None else np.column_stack([np.ones(len(t)), decor])
    q = np.linalg.qr(base * weight[:, None])[0]
    n = np.eye(len(t)) - q @ q.T
    raw = (y - np.mean(y)) * weight
    z = n @ raw
    f = np.linspace(1 / 800.0, 1 / 2.0, int(np.ceil(12 * np.ptp(t) * (0.5 - 1.0 / 800.0))) + 1)

    def bank(freq):
        m = 2 * np.pi * (t - t[0])[None, :] * np.atleast_1d(freq)[:, None]
        v = n @ (np.stack([np.sin(m), np.cos(m)], axis=2) * weight[None, :, None])
        return np.linalg.qr(v)[0].transpose(0, 2, 1)

    m = bank(f)
    s = np.sum((m @ z) ** 2, axis=1) / (z @ z)
    i = np.argmax(s)
    peak = minimize_scalar(
        lambda fr: -np.sum((bank(fr) @ z) ** 2) / (z @ z),
        bounds=(f[max(0, i - 1)], f[min(len(f) - 1, i + 1)]),
        method="bounded",
        options={"xatol": 1.0e-13},
    )
    p = 1 / peak.x
    theta = 2 * np.pi * (t - t[0]) / p
    X = np.column_stack([base, np.sin(theta), np.cos(theta)])
    b = np.linalg.lstsq(X * weight[:, None], y * weight, rcond=None)[0]
    return dict(
        n=len(t),
        nfreq=len(f),
        period_d=p,
        power=-peak.fun,
        amplitude_ms=np.linalg.norm(b[-2:]),
        residual_rms_ms=np.mean((X @ b - y) ** 2) ** 0.5,
    )


def run():
    obs = pd.read_csv(BASE + "cd_reductions.csv")
    header = pd.read_csv("input/crires_headers.csv")
    ref = pd.read_csv("input/cd_curve.csv")
    rows = []
    cv = []
    rare = []
    periods = []
    for label, d in obs.groupby("model"):
        d = d.reset_index(drop=True)
        assert np.all(header.date == d.date)
        x = header.bary_kms.values
        y = d.signal.values
        v = d.raw_ms.values
        for mode in ["offset", "air velocity", "response", "both"]:
            par, pred, loo = regression(v, x, y, mode)
            q = loo - y
            resid = q[d.published]
            z = dict(
                reduction=label,
                transfer=mode,
                intercept=par[0],
                bary_coefficient=par[1],
                response=par[2],
                loo_rms=np.sqrt(np.nanmean(resid ** 2)),
                loo_mad=1.4826 * np.nanmedian(abs(resid)),
            )
            for i in d.index[~d.published]:
                z["date_" + d.date[i].replace("-", "")] = pred[i]
            rows.append(z)
            if label == "nominal":
                for i in d.index:
                    cv.append(
                        dict(
                            transfer=mode,
                            date=d.date[i],
                            bary=x[i],
                            published=y[i],
                            prediction=loo[i],
                            held_error=q[i],
                        )
                    )
        ok = np.isfinite(v) & d.published.values
        for sub, keep in [
            ("overlap", ok),
            ("plus Dec 19", np.isfinite(v) & (d.pix_snr.values >= 6.0) & (d.chips.values >= 8)),
        ]:
            for remove in [False, True]:
                for wt in [False, True]:
                    if keep.sum() < 10:
                        continue
                    t = d.bjd_tdb.values[keep]
                    w = 1.0 / np.hypot(60.0, d.internal_ms.values[keep]) if wt else np.ones(len(t))
                    f = periodogram(t, v[keep], w, x[keep] if remove else None)
                    periods.append(
                        dict(reduction=label, subset=sub, downweight=wt, remove_berv=remove, **f)
                    )
    p = pd.DataFrame(rows)
    save(BASE + "cd_transfer.csv", rows)
    save(BASE + "cd_validation.csv", cv)
    save(BASE + "cd_periods.csv", periods)
    nominal = obs[obs.model == "nominal"].reset_index(drop=True)
    q = pd.DataFrame(cv)
    for i in nominal.index[~nominal.published]:
        day = nominal.date[i]
        time = nominal.bjd_tdb[i]
        raw = nominal.relative_ms[i]
        snr = nominal.pix_snr[i]
        n = nominal.chips[i]
        cal = q[q.date == day].prediction
        v = p["date_" + day.replace("-", "")].dropna()
        err = nominal.internal_ms[i]
        transfer = p.loc[(p.reduction == "nominal") & (p.transfer == "offset"), "loo_rms"].item()
        sens = 1.4826 * np.median(abs(v - np.median(v)))
        # A conservative error budget, not a calibrated confidence interval.
        alt = np.max(abs(cal - raw))
        noise = np.sqrt(err ** 2 + transfer ** 2 + max(sens, alt) ** 2)
        times = np.loadtxt("input/cd_rv.dat")[:, 0]
        qtiles = [np.interp(time, ref.bjd, ref[k]) for k in ["p05_ms", "p50_ms", "p95_ms"]]
        usable = snr >= 6 and n >= 8
        rare.append(
            dict(
                date=day,
                bjd_tdb=time,
                pix_snr=snr,
                chips=n,
                derived_relative_ms=raw if usable else "",
                internal_ms=err,
                offset_loo_rms=transfer,
                variant_mad=sens,
                transfer_shift=alt,
                working_error=10 * np.ceil(noise / 10.0) if usable else "",
                nearest_published_d=np.min(abs(time - times)),
                usable=usable,
                assessment="conditional check" if usable else "reject, low signal or few chips",
                prior_predictive_median=qtiles[1],
                prior_q05=qtiles[0],
                prior_q95=qtiles[2],
            )
        )
    save(BASE + "cd_additional.csv", rare)
    print(pd.DataFrame(rare).T.to_string())
    print(pd.DataFrame(periods).query("reduction=='nominal'").round(3).to_string(index=False))


if __name__ == "__main__":
    run()
