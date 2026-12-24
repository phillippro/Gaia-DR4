"""Compare the public DR4 spurious_signal diagnostic to the retained epochs.

Only the released diagnostic is a Gaia pipeline product. Here we fit our
own median transits, with equal weights. The circular trial has four free
coefficients and does not share constraints with the Doppler orbit.
"""
import numpy as np
from observations import b, OUT, read, TARGET, INPUT, csv_rows
from predict import design, observed
from gaia_fit import rms
from scan_bias import split, residuals
from pair_transfer import projected

FREQUENCIES = 0.00002 + 0.000025 * np.arange(4000)
PROJECTIONS = ("released", "corrected", "analytic", "empirical")
SELECTED = (
    "astro_n_obs",
    "astro_circ_freq",
    "astro_circ_freq_fap",
    "astro_circ_scanangle_freq_offset",
    "astro_circ_scanangle_freq_fap",
    "astro_scanangle_ampl35",
    "astro_scanangle_ampl3",
    "astro_scanangle_ampl5",
    "astro_scanangle_sig35",
    "astro_scanangle_f2",
)


def columns(d, pair):
    X = design(d)
    h = d["h"]
    v = projected(pair, d["t"], h)[0] / 200.0
    u = projected(pair, np.zeros_like(d["t"]), h)[0] / 200.0
    return {
        "K35": np.c_[X[:, 8:], np.sin(5 * h), np.cos(5 * h)],
        "static": np.c_[u ** 3, u ** 5],
        "moving": np.c_[v ** 3, v ** 5],
    }


def circle(d, f):
    phase = b.TAU * np.atleast_1d(f)[:, None] * (d["bjd_tcb"] - b.EPOCH)
    h = d["h"][None, :]
    return np.stack([v(h) * g(phase) for v in (np.cos, np.sin) for g in (np.cos, np.sin)], axis=-1)


def power(d, X, Y, f):
    """Fraction of the residual sum of squares absorbed by circular terms."""
    Q = np.linalg.qr(X, mode="complete")[0][:, X.shape[1] :]
    a = Q.T @ Y
    v = Q.T @ circle(d, f)
    q, r = np.linalg.qr(v)
    if np.min(np.abs(np.diagonal(r, axis1=1, axis2=2))) < 1e-11:
        raise ValueError("unidentified circular solution")
    p = (np.swapaxes(q, 1, 2) @ a) ** 2
    return p.sum(axis=1) / (a * a).sum(axis=0)


def omit_groups(d, Y, f):
    """How often does the main peak survive deletion of a whole visit group?"""
    rows = []
    A = design(d)[:, :5]
    full = np.ptp(d["bjd_tcb"])
    for tr, te in split(d, "group"):
        part = {k: d[k][tr] for k in ("bjd_tcb", "h")}
        p = power(part, A[tr], Y[tr], FREQUENCIES)
        for j, name in enumerate(PROJECTIONS):
            k = np.argmax(p[:, j])
            rows.append(
                dict(
                    group=int(d["group"][te][0]),
                    response=name,
                    peak_f=FREQUENCIES[k],
                    peak_period=1 / FREQUENCIES[k],
                    peak_power=p[k, j],
                    difference_cycles=(FREQUENCIES[k] - f) * full,
                )
            )
    b.write_table(OUT / "circular_omission.tsv", rows)


def matched_bias(d, A, f):
    """Compare amplitudes at the public catalogue frequency on our own sample.

    No amplitude, phase or light ratio is fitted to maximise agreement between
    the predicted and observed components. Project the series separately.
    """
    Y = np.c_[d["gaia"], d["empirical"], d["bias_analytic"], d["bias_empirical"]]
    e = Y - A @ np.linalg.lstsq(A, Y, rcond=None)[0]
    W = circle(d, f)[0]
    W = W - A @ np.linalg.lstsq(A, W, rcond=None)[0]
    delta = W @ np.linalg.lstsq(W, e, rcond=None)[0]
    v = {}
    for j, k in enumerate(PROJECTIONS):
        v["component_" + k] = rms(delta[:, j])
        v["five_rms_" + k] = rms(e[:, j])
        if j >= 2:
            v["bias_error_" + k] = rms(e[:, j] - e[:, 0])
            v["component_error_" + k] = rms(delta[:, j] - delta[:, 0])
            v["component_cosine_" + k] = (delta[:, j] @ delta[:, 0]) / (
                np.linalg.norm(delta[:, j]) * np.linalg.norm(delta[:, 0])
            )
    return v


def tables(d, target, pair):
    r = read("blend_shifts.tsv")
    np.testing.assert_array_equal([row["transit_id"] for row in r], d["transit_id"])
    Y = np.column_stack(
        [d["gaia"], d["empirical"]]
        + [[float(row["central_" + k]) for row in r] for k in PROJECTIONS[2:]]
    )
    models = columns(d, pair)
    a = design(d)[:, :5]
    f = float(target["astro_circ_freq"])
    frequencies = np.r_[FREQUENCIES, f, 1 / 821.0, 1 / 963.0]
    omit_groups(d, Y, f)
    # Partialled-out fitted AL contributions at the catalogue frequency.
    # These are shifts on the measured scans, not 2D sky semi-axes.
    wave = circle(d, f)[0]
    e = Y - a @ np.linalg.lstsq(a, Y, rcond=None)[0]
    W = wave - a @ np.linalg.lstsq(a, wave, rcond=None)[0]
    delta = W @ np.linalg.lstsq(W, e, rcond=None)[0]
    point = []
    for j, tid in enumerate(d["transit_id"]):
        row = dict(transit_id=tid, group=d["group"][j])
        for k, label in enumerate(PROJECTIONS):
            row[label + "_residual"] = e[j, k]
            row[label + "_signal"] = delta[j, k]
        point.append(row)
    b.write_table(OUT / "circular_fit.tsv", point)
    records = []
    spectra = []
    for label, X in [
        ("five", a),
        ("K35", np.c_[a, models["K35"]]),
        ("separation", np.c_[a, models["moving"]]),
    ]:
        p = power(d, X, Y, frequencies)
        r = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
        for j, name in enumerate(PROJECTIONS):
            imax = np.argmax(p[:-3, j])
            records.append(
                dict(
                    basis=label,
                    response=name,
                    base_rms=rms(r[:, j]),
                    peak_period=1 / frequencies[imax],
                    peak_power=p[imax, j],
                    catalogue_period=1 / f,
                    catalogue_power=p[-3, j],
                    catalogue_fitted_rms=rms(r[:, j]) * np.sqrt(p[-3, j]),
                    power821=p[-2, j],
                    power963=p[-1, j],
                )
            )
        spectra.extend(
            dict(basis=label, frequency=v, **dict(zip(PROJECTIONS, x)))
            for v, x in zip(FREQUENCIES, p[:-3])
        )
    b.write_table(OUT / "circular_scans.tsv", spectra)
    b.write_table(OUT / "circular_summary.tsv", records)
    for r in records:
        print(
            r["basis"],
            r["response"],
            np.round(
                [
                    r[k]
                    for k in (
                        "peak_period",
                        "peak_power",
                        "catalogue_power",
                        "power821",
                        "power963",
                    )
                ],
                4,
            ),
            flush=True,
        )


def checkpoint(d, entry, catalogue):
    pair = {k: float(entry[k]) for k in ("east_mas", "north_mas", "east_rate", "north_rate")}
    X = design(d)
    A = X[:, :5]
    extra = columns(d, pair)
    h = extra["K35"]
    y = np.column_stack([d["gaia"], d["empirical"]])
    z = np.c_[A, h]
    co = np.linalg.lstsq(z, y, rcond=None)[0][-4:]
    out = dict(
        n=len(y),
        k35_amplitudes_released=np.linalg.norm(co[:, 0]),
        k35_amplitudes_corrected=np.linalg.norm(co[:, 1]),
    )
    if catalogue["astro_circ_freq"]:
        f = float(catalogue["astro_circ_freq"])
        out["period_d"] = 1 / f
        out.update(matched_bias(d, A, f))
        for k, u in (("five", A), ("K35", z), ("separation", np.c_[A, extra["moving"]])):
            q = power(d, u, y, f)[0]
            out[k + "_power_released"], out[k + "_power_corrected"] = q
    for k, v in extra.items():
        Xk = np.c_[X[:, :8], v]
        e, _ = residuals(Xk, y, split(d, "group"))
        out[k + "_held_released"] = rms(e[:, 0])
        out[k + "_held_corrected"] = rms(e[:, 1])
    return out


def run():
    c = {row["source_id"]: row for row in csv_rows(INPUT / "spurious_signal.csv")}
    pairs = read("pair_selection.tsv") + read("north_pair_selection.tsv")
    ids = {r["primary_id"] for r in pairs} | {TARGET}
    if ids != set(c):
        raise ValueError("incomplete spurious_signal results")
    g = read("pair_target.tsv")[0]
    p = {k: float(g[k]) for k in ("east_mas", "north_mas", "east_rate", "north_rate")}
    d = observed()
    tables(d, c[TARGET], p)
    for k in ("analytic", "empirical"):
        d["bias_" + k] = np.array([float(v["central_" + k]) for v in read("blend_shifts.tsv")])
    tab = []
    for name, prefix in (("HD41004", None), ("south", ""), ("north", "north_")):
        base = [g] if prefix is None else read(prefix + "pair_selection.tsv")
        obs = [] if prefix is None else read(prefix + "pair_transits.tsv")
        for j, r in enumerate(base, int(prefix is not None)):
            i = r["primary_id"]
            item = dict(sample=name, rank=j, primary_id=i, **{k: c[i][k] for k in SELECTED})
            if prefix is not None:
                u = [x for x in obs if x["primary_id"] == i]
                if not u:
                    tab.append(item)
                    continue
                d = {
                    k: np.array([float(x[k]) for x in u])
                    for k in u[0]
                    if k not in ("primary_id", "transit_id")
                }
            item.update(checkpoint(d, r, c[i]))
            tab.append(item)
    tab = [{k: r.get(k, "") for k in tab[0]} for r in tab]
    b.write_table(OUT / "scan_catalogue.tsv", tab)
    print("HD41004", tab[0])


if __name__ == "__main__":
    run()
