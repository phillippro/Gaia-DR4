"""Reconstruct Gaia DR4 fits for plotting on the actual one-dimensional scans.

The full fit is a posterior mean evaluated at the observed scan angles.
For group predictions we refit explicitly. This is deliberately independent
of the Schur-complement implementation used in predict.py. All coordinates
and widths are milliarcseconds, except where otherwise specified.
"""
import numpy as np
from scipy.special import logsumexp

from observations import b, OUT, read
from predict import SEEDS, PERIODS, observed, design, orbits


def rms(a):
    return float(np.sqrt(np.mean(a * a)))


def column_quantiles(a, w, quantiles=(0.16, 0.84)):
    bounds = []
    for col in a.T:
        order = np.argsort(col)
        p = np.cumsum(w[order])
        bounds.append(col[order[np.searchsorted(p, quantiles)]])
    return np.array(bounds).T


def fit_scans(X, y, s, train, test, *, full=False):
    """Condition on training positions and marginalize nuisance and variance.

    With d=n_train-p, the posterior predictive variance conditional on
    each orbit is RSS/(d-2) times [1 + x_test (X'X)^-1 x_test']. Average
    over orbits and add the variance of their conditional means. A scan
    in a withheld group is predicted without observing any other member.
    """
    A = X[train]
    if np.linalg.matrix_rank(A) != A.shape[1]:
        raise ValueError("unidentified nuisance coefficients")
    df = len(A) - A.shape[1]
    if df <= 2:
        raise ValueError("predictive variance undefined")
    pin = np.linalg.pinv(A)
    beta = pin @ y[train]
    r = y[train] - A @ beta
    u = s[:, train]
    coef = u @ pin.T
    residuals = r - (u - coef @ A.T)
    rss = np.einsum("ij,ij->i", residuals, residuals)
    logw = -0.5 * df * np.log(rss / (r @ r))
    z = logsumexp(logw)
    w = np.exp(logw - z)
    offset = s[:, test] - coef @ X[test].T
    mean = w @ offset
    ref = X[test] @ beta
    out = dict(ref=ref, fitted=ref + mean, offset=mean)
    stats = dict(lnR=float(z - np.log(len(w))), ess=float(1 / (w @ w)))
    if full:
        # Percentiles of the *projected* orbit contribution. These exclude
        # fresh measurement noise and do not describe a physical sky orbit.
        out["q16"], out["q84"] = column_quantiles(offset, w)
        out["sky_al"] = w @ s[:, test]
        stats.update(
            beta=(beta - w @ coef).tolist(),
            fitted_rms=rms(y[test] - out["fitted"]),
            projected_mean_rms=rms(mean),
            mean_projected_power=float(w @ np.mean(offset * offset, axis=1)),
        )
    else:
        # Law of total variance for a mixture of Student t distributions.
        leverage = np.sum((X[test] @ pin) ** 2, axis=1)
        out["pred_sd"] = np.sqrt((w @ rss) / (df - 2) * (1 + leverage) + w @ ((offset - mean) ** 2))
    return out, stats


def check_against_scores(rows, period, y, preds, group, full_lnr):
    """The tabulated log scores and squared residuals come from predict.py."""
    saved = [
        row
        for row in rows
        if row["rv"] == "trend"
        and int(row["days"]) == 4
        and row["design"] == "standard"
        and row["method"] == "empirical"
        and float(row["rho"]) == 0
        and row["P"] == str(period)
    ]
    np.testing.assert_array_equal([int(r["group"]) for r in saved], np.unique(group))
    for row in saved:
        j = group == int(row["group"])
        np.testing.assert_allclose(
            [
                np.sum((y[j] - preds["ref"][j]) ** 2),
                np.sum((y[j] - preds["fitted"][j]) ** 2),
                full_lnr - preds["lnR"][j][0],
            ],
            [float(row[k]) for k in ("ref_sse", "pred_sse", "log_score")],
            atol=2e-9,
            rtol=0,
        )


def physical_fit(d, record):
    """Reconstruct one Section 8 local minimum with the same eight linear terms.

    Convert only the model to sky coordinates. The observed quantity is
    the scalar projection of the displacement of A onto each scan direction.
    """
    x = np.array([float(record[k]) for k in b.PARAMS])
    plx = 25.17
    ma, mb = float(record["ma"]), float(record["mb"])
    t = d["bjd_tcb"]
    scan = np.array([np.sin(d["h"]), np.cos(d["h"])])
    wide = -plx * b.outer(t, x, ma + mb, plx)[0] * mb / (ma + mb)
    sky = plx * b.reflex(t, x[6:])
    y = d["empirical"]
    X = design(d)[:, [0, 1, 2, 3, 4, 5, 8, 9]]
    w = (wide * scan).sum(axis=0)
    p = (sky * scan).sum(axis=0)
    lin = X @ np.linalg.lstsq(X, y - w - p, rcond=None)[0]
    obs = y - w - lin
    oc = obs - p
    np.testing.assert_allclose(rms(oc), float(record["rms_al"]), rtol=0, atol=2e-9)
    return dict(
        east=sky[0], north=sky[1], wide_al=w, linear_al=lin, obs_al=obs, orbit_al=p, residual=oc,
    )


def physical_rows():
    records = [
        r for r in read("coupled.tsv") if r["case"] == "standard" and r["method"] == "empirical"
    ]
    if sorted(int(float(r["P_A_d"])) for r in records) != list(PERIODS):
        raise ValueError("unexpected number or order of profile fits")
    return {int(float(r["P_A_d"])): r for r in records}


def export_table(filename, cols):
    if not len(set(map(len, cols.values()))) == 1:
        raise ValueError("mixed lengths")
    rows = [dict(zip(cols, row)) for row in zip(*cols.values())]
    b.write_table(OUT / filename, rows)


def run():
    d = observed()
    X = design(d)
    y = d["empirical"]
    group = d["group"]
    all_t = np.ones(len(X), dtype=bool)
    fields = dict(
        transit=np.arange(len(X)) + 1,
        **{k: d[k] for k in ("transit_id", "group", "n", "bjd_tcb", "h")},
        year_tcb=2017.5 + d["t"],
        released=d["gaia"],
        corrected=y,
        correction=y - d["gaia"],
    )
    info = dict(
        source_id="4794830231453653888",
        units="mas except for scan angle h (rad), dates, counts and dimensionless quantities",
        beta_columns=[
            "east",
            "north",
            "plx",
            "pm_e",
            "pm_n",
            "colour",
            "half_acc_e",
            "half_acc_n",
            "sin3h",
            "cos3h",
        ],
        notes="Values fit the corrected AL data with flat linear priors and a log-flat noise scale. "
        "q16 and q84 bound the projected latent orbit after nuisance removal. "
        "pred_sd is the predictive standard deviation for a new observation in an omitted group.",
        n_transits=int(len(y)),
        n_groups=int(len(np.unique(group))),
    )
    for key, val in [("released", d["gaia"]), ("reference", y)]:
        fit = X @ np.linalg.lstsq(X, val, rcond=None)[0]
        fields[key + "_fit"] = fit
        fields[key + "_oc"] = val - fit
        info[key + "_rms"] = rms(val - fit)
    score_rows = read("group_scores.tsv")
    physical = physical_rows()
    joint = {k: fields[k] for k in ("transit", "transit_id", "bjd_tcb", "h")}
    for period in PERIODS:
        label = str(period)
        s = np.vstack([orbits(d, "trend", period, seed, repeats=2)[0] for seed in SEEDS])
        full, stats = fit_scans(X, y, s, all_t, all_t, full=True)
        pred = {k: np.empty(len(y)) for k in ("fitted", "ref", "pred_sd", "lnR")}
        for k in np.unique(group):
            j = group == k
            part, aux = fit_scans(X, y, s, ~j, j)
            for name in ("fitted", "ref", "pred_sd"):
                pred[name][j] = part[name]
            pred["lnR"][j] = aux["lnR"]
        check_against_scores(score_rows, period, y, pred, group, stats["lnR"])
        np.testing.assert_allclose(full["ref"], fields["reference_fit"], atol=1e-10, rtol=0)
        fields["reference_pred"] = pred["ref"]
        fields["reference_held_oc"] = y - pred["ref"]
        for key in ("fitted", "sky_al", "offset", "q16", "q84"):
            fields[f"{key}_{label}"] = full[key]
        fields[f"oc_{label}"] = oc = y - full["fitted"]
        fields[f"pred_{label}"] = pred["fitted"]
        fields[f"held_oc_{label}"] = held = y - pred["fitted"]
        fields[f"pred_sd_{label}"] = pred["pred_sd"]
        stats.update(
            draws=len(s),
            held_rms=rms(held),
            held_within_one_sd=int(sum(abs(held) <= pred["pred_sd"])),
            held_within_two_sd=int(sum(abs(held) <= 2 * pred["pred_sd"])),
            rms_standardized=rms(held / pred["pred_sd"]),
            mean_pred_sd=float(np.mean(pred["pred_sd"])),
            max_abs_fitted_oc=float(np.max(abs(oc))),
        )
        info[label] = stats
        for name, v in physical_fit(d, physical[period]).items():
            joint[f"{name}_{label}"] = v
        print(period, stats["lnR"], stats["fitted_rms"], stats["held_rms"], flush=True)
        del s
    info.update(
        reference_held_rms=rms(fields["reference_held_oc"]),
        fit_difference_rms=rms(fields["fitted_821"] - fields["fitted_963"]),
        pred_difference_rms=rms(fields["pred_821"] - fields["pred_963"]),
        fit_difference_max=float(np.max(abs(fields["fitted_821"] - fields["fitted_963"]))),
    )
    export_table("gaia_fit.tsv", fields)
    export_table("gaia_joint.tsv", joint)
    b.save_json(OUT / "gaia_fit_summary.json", info)


if __name__ == "__main__":
    run()
