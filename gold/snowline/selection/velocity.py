"""Predict Gaia epoch radial velocities from the physical astrometric draws."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import gammaincc, logsumexp

from audit import OUTPUT, GROUPS, require, write
from baseline import quantiles
from orbit_integrals import SUMMARY, PARTS, OUTPUT_DRAWS, TAU
from peaks import multiple_modes
from physical import data_frames
from velocity_inputs import coverage
from velocity_native import VELOCITY, posteriors
from volume_nss import scaling

FLOORS = dict(reference=0.3, formal=0.0, low=0.1, high=1.0, keep_all=0.3)
YEAR = 365.25
AUYR = 4.74047046
THRESHOLD = 0.05 / 609.0
MIN_VISITS = 6


def kepler(mean, e):
    """Halley iteration for the e <= 0.9 physical draws."""
    m = (mean + np.pi) % TAU - np.pi
    E = m + np.sign(m) * 0.85 * e
    for _ in range(6):
        u = e * np.sin(E)
        v = 1.0 - e * np.cos(E)
        f = E - u - m
        E -= f / (v - 0.5 * f * u / v)
    require(np.max(abs(E - e * np.sin(E) - m)) < 5.0e-11, "Kepler solver did not converge")
    return E


def predict(days, orbit):
    """Velocity with either a common plus or a common minus sign for all transits."""
    p, e, phase, C, H = orbit[:, :, None]
    E = kepler(TAU * days[None, :] / p - phase, e)
    c = np.cos(E)
    return TAU * YEAR * AUYR / p * (-C * np.sin(E) + H * np.sqrt(1.0 - e * e) * c) / (1.0 - e * c)


def amplitude(orbit):
    p, e, _, C, H = orbit
    return TAU * YEAR * AUYR / p * np.hypot(C, H) / np.sqrt(1.0 - e * e)


def combine(days, velocity, error, model):
    """Aggregate model and data with the same linear map in non-overlapping visits."""
    require(np.all(np.diff(days) >= 0) and np.all(error > 0.0), "Bad time or weight")
    start = []
    j = 0
    while j < len(days):
        start.append(j)
        j = np.searchsorted(days, days[j] + 4.0, side="right")
    weight = 1.0 / error ** 2
    total = np.add.reduceat(weight, start)

    def mean(a):
        return np.add.reduceat(a * weight, start, axis=-1) / total

    return mean(velocity), 1.0 / total, mean(model)


def squares(resid, weight):
    """Weighted squared deviations and best leave-one-group-out value, refitting the mean."""
    leverage = weight / weight.sum()
    centered = resid - (resid @ leverage)[..., None]
    contribution = weight * centered ** 2
    q = np.sum(contribution, axis=-1)
    best = q - np.max(contribution / (1.0 - leverage), axis=-1)
    return q, np.maximum(best, 0.0)


def compare(y, var, pred, sigma):
    w = 1.0 / (var + sigma ** 2)
    single, _ = squares(y, w)
    plus, del1 = squares(y - pred, w)
    minus, del2 = squares(y + pred, w)
    qbest = min(plus.min(), minus.min())
    leave = min(del1.min(), del2.min())
    # Use stable likelihoods even if the velocity variation is very large.
    mix = np.logaddexp(-0.5 * plus, -0.5 * minus) - np.log(2.0)
    tail = gammaincc(0.5 * (len(y) - 2), 0.5 * leave)
    stats = dict(
        q_const=single,
        min_q=qbest,
        min_delete_q=leave,
        delete_tail=tail,
        discrepant=bool(tail < THRESHOLD),
        median_error=np.sqrt(np.median(var + sigma ** 2)),
        rms=np.sqrt(single / w.sum()),
        span=np.ptp(y),
    )
    return mix, stats


def weights(z):
    return np.exp(z - logsumexp(z))


def sample_quantiles(days, w, u):
    idx = np.argsort(days)
    c = np.cumsum(w[idx])
    return days[idx[np.searchsorted(c, u * c[-1])]]


def distinct(j, w):
    z = np.bincount(j, weights=w)
    return 1.0 / (z @ z), z.max()


def sets(sid, rv, period, ecc, side, meta, keys, rep):
    n = period.size
    orbit = np.vstack([period.ravel(), ecc.ravel(), side.transpose(1, 0, 2).reshape(3, n)]).astype(
        float
    )
    ld = meta[:, SUMMARY.index("dark_log")]
    logw = np.repeat(ld - logsumexp(ld) - np.log(OUTPUT_DRAWS), OUTPUT_DRAWS)
    w = np.exp(logw)
    p = orbit[0]
    # Systematic resampling can select an integration node many times.
    # Predict each orbit just once and accumulate its total statistical weight.
    nodes, j = np.unique(orbit, axis=1, return_inverse=True)
    j = j.reshape(-1)
    k = amplitude(orbit)
    meta0 = dict(
        **keys,
        semi=quantiles(k, w)[1],
        original_days=quantiles(p, w)[1],
        distinct=len(nodes.T),
        ess_prior=distinct(j, w)[0]
    )
    rv = rv[rv.valid]
    days = rv.days.to_numpy()
    if len(days):
        vel = predict(days, nodes)
    u = (np.arange(rep) + np.random.default_rng([2026122487, int(sid)]).random(rep)) / rep
    np.random.default_rng([2026122488, int(sid)]).shuffle(u)
    old = sample_quantiles(p, w, u)
    new = old
    rows = []
    visit = {}
    for spec, floor in FLOORS.items():
        add = spec == "keep_all"
        mask = np.ones(len(days), bool) if add else rv.keep.to_numpy(dtype=bool)
        group = int(mask.sum())
        if group and (add not in visit):
            visit[add] = combine(
                days[mask],
                rv.radial_velocity.to_numpy()[mask],
                rv.radial_velocity_error.to_numpy()[mask],
                vel[:, mask],
            )
        size = len(visit[add][0]) if group else 0
        row = dict(
            **meta0,
            setting=spec,
            floor=floor,
            used=group,
            visits=size,
            tested=size >= MIN_VISITS,
            discrepant=False,
            stable=False,
            update=False
        )
        if size >= MIN_VISITS:
            y, var, signal = visit[add]
            logl, stats = compare(y, var, signal, floor)
            r = logl[j]
            update = weights(logw + r)
            ess, maximum = distinct(j, update)
            gap = np.ptp(logsumexp(r.reshape(PARTS, -1), axis=1))
            good = ess >= 100 and maximum < 0.05 and gap <= 0.2
            apply = good and not stats["discrepant"] and not keys["double"]
            gain = logsumexp(logw + r) + 0.5 * stats["q_const"]
            row.update(stats)
            row.update(
                ess=ess,
                maximum=maximum,
                replica_gap=gap,
                stable=good,
                update=apply,
                log_gain=gain,
                updated_days=quantiles(p, update)[1],
            )
            if spec == "reference" and apply:
                new = sample_quantiles(p, update, u)
        rows.append(row)
    return rows, np.stack([old, new])


def trends(d, case, rep, draws, changed, seed):
    rng = np.random.default_rng(seed)
    values = []
    for g in GROUPS:
        idx = np.flatnonzero(d.group.eq(g))
        j = rng.choice(idx, (rep, len(idx)))
        values.append(np.stack([multiple_modes(q[j, np.arange(rep)[:, None]]) for q in draws]))
    ratio = values[-1] / values[0]
    stats = []
    for i, name in enumerate(["astrometry", "include_rvs"]):
        row = dict(
            case=case, method=name, stars=len(d), replicates=rep, updated=changed if i else 0
        )
        for k, x in zip((*GROUPS, "ratio", "change"), values + [ratio, ratio - ratio[0]]):
            row[k + "_lo"], row[k], row[k + "_hi"] = np.quantile(x[i], [0.025, 0.5, 0.975])
        stats.append(row)
    return stats


def summarise(z):
    out = []
    for (case, setting), frame in z.groupby(["case", "setting"], sort=False):
        for g in ("all", *GROUPS):
            a = frame if g == "all" else frame.loc[frame.group == g]
            use = a[a.tested & ~a.double]
            agree = use[use.stable & ~use.discrepant]
            out.append(
                dict(
                    case=case,
                    setting=setting,
                    group=g,
                    stars=len(a),
                    double=a.double.sum(),
                    measured=a.used.gt(0).sum(),
                    enough=a.tested.sum(),
                    tested_single=len(use),
                    corrected=a.corrected.sum(),
                    discrepant=use.discrepant.sum(),
                    joint_cut=(a.double | a.discrepant).sum(),
                    updated=a["update"].sum(),
                    median_visits=use.visits.median(),
                    median_semi=use.semi.median(),
                    median_error=use.median_error.median(),
                    above=(use.semi > use.median_error).sum(),
                    median_gain=agree.log_gain.median(),
                    positive=(agree.log_gain > np.log(10.0)).sum(),
                    negative=(agree.log_gain < -np.log(10.0)).sum(),
                )
            )
    return out


def remove(d, z, rep, rng):
    rows = []
    a = z[z.setting == "reference"]
    np.testing.assert_array_equal(d.source_id, a.source_id)

    def store(tag, mask):
        row = scaling(d.loc[np.asarray(mask)].copy(), tag, rng, rep)
        row["design"] = a.case.iloc[0]
        rows.append(row)

    store("full", np.ones(len(d), bool))
    store("no_spectral_pair", ~a.double)
    skip = a.double | a.discrepant
    store("adequate_visits", ~skip & a.tested)
    store("unadjusted_rvs", ~skip & a.tested & ~a.corrected)
    for spec, b in z.groupby("setting", sort=False):
        np.testing.assert_array_equal(d.source_id, b.source_id)
        store(spec, ~(b.double | b.discrepant))
    return rows


def followup(predictions, counts, dest):
    x = predictions[
        predictions.setting.eq("reference") & (predictions.double | predictions.discrepant)
    ].copy()
    extra = ["both_valid", "split_median", "split_min", "split_max"]
    x = x.join(counts[extra], on="source_id")
    x["reason"] = np.where(x.double, "spectral_pair", "velocity_residual")
    x["in_both_reviews"] = x.duplicated("source_id", keep=False)
    high = predictions[predictions.setting.eq("high") & predictions.discrepant]
    x["residual_at_1kms"] = pd.MultiIndex.from_frame(x[["case", "source_id"]]).isin(
        pd.MultiIndex.from_frame(high[["case", "source_id"]])
    )
    fields = (
        "source_id case reason in_both_reviews group host best_days fit_mj semi "
        "used visits median_error rms delete_tail residual_at_1kms corrected"
    ).split()
    write(x[fields + extra].sort_values(["reason", "source_id", "case"]), "velocity_review", dest)


def run(dest, rep, folder=VELOCITY):
    counts, r = coverage(dest, folder)
    velocities = r.groupby("source_id")
    rows = []
    summary = []
    omits = []
    paired = []
    for order, case in enumerate(("target", "survey")):
        d = data_frames(case)[0]
        sid, mass, raw, meta = posteriors(case)
        np.testing.assert_array_equal(sid, d.source_id)
        np.testing.assert_allclose(mass, d.host_msun, rtol=1.0e-11)
        require(raw.shape == (len(d), PARTS, 3, OUTPUT_DRAWS), "Wrong number of draws")
        with np.load(folder / (case + ".npz"), allow_pickle=False) as f:
            np.testing.assert_array_equal(f["fields"], ["phase", "C_au", "H_au"])
            np.testing.assert_array_equal(sid, f["source_id"])
            side = f["side"]
        require(side.shape == raw.shape and np.isfinite(side).all(), "Bad projection")
        a = []
        samples = np.empty((2, len(d), rep))
        for i, s in enumerate(sid):
            c = counts.loc[s]
            keys = dict(
                case=case,
                source_id=s,
                host=mass[i],
                group=d.group.iat[i],
                best_days=d.days.iat[i],
                fit_mj=d.mass_mj.iat[i],
                double=c.double,
                corrected=c.cu4 > 0,
            )
            q, samples[:, i] = sets(
                s, velocities.get_group(s), raw[i, :, 0], raw[i, :, 1], side[i], meta[i], keys, rep
            )
            a += q
        z = pd.DataFrame(a)
        np.testing.assert_array_equal(
            z.loc[z.setting == "reference", "used"], counts.loc[sid, "used"]
        )
        rows += a
        info = summarise(z)
        summary += info
        print(pd.DataFrame(info).query("group=='all'").to_string(index=False), flush=True)
        omits += remove(d, z, rep, np.random.default_rng(2026122490 + order))
        paired += trends(
            d, case, rep, samples, z[z.setting == "reference"]["update"].sum(), 2026122496 + order
        )
    followup(pd.DataFrame(rows), counts, dest)
    for data, tag in (
        (rows, "prediction"),
        (summary, "summary"),
        (omits, "omissions"),
        (paired, "trend"),
    ):
        write(data, "velocity_" + tag, dest)
    print(
        pd.DataFrame(paired)[
            ["case", "method", "stars", "updated", "ratio_lo", "ratio", "ratio_hi"]
        ].to_string(index=False),
        flush=True,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--folder", type=Path, default=VELOCITY)
    p.add_argument("--rep", type=int, default=4096)
    a = p.parse_args()
    run(a.out, a.rep, a.folder)
