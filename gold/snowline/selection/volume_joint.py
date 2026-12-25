"""Joint model for unselected stars and noisy selected period, mass and eccentricity.

Each survey contains the actual number of eligible Gaia sources in each of twelve
survey cells. Templates are estimated from held-out, source-weighted orbit fits.
"""
import argparse
from dataclasses import dataclass, replace
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import xlogy, ndtr

from audit import GROUPS, P0, OUTPUT, require, write
from joint import codes, masks, NBIN
from model import A1400, BASELINES, NULL_LAWS, LAW, SLOPES, NAMES, Law, Response
from power import quantile95, limits, KEYS
from volume import VOLUME, PARTS, N_PER_CELL, sample
from volume_catalogue import sample_frame
from volume_power import trials
from volume_rates import normalization, LOG_P

K = 1 + NBIN
TWINS = np.array([0.0, 0.001, 0.005])
FGRID = np.r_[0.0, np.exp2(np.arange(-12.0, 0.01, 0.25))]
ALTERNATIVES = tuple(LAW[k] for k in ("linear_x2", "linear_x5", "quadratic_x5", "linear_peak_only"))


def templates():
    for prior in ("standard", "joint"):
        for trend in BASELINES:
            yield Law(trend, trend=trend, prior=prior)
        for family in SLOPES:
            for radius in (A1400, 2.70, 3.05):
                for width in (0.075, 0.12):
                    for b in (1.0, 4.0):
                        yield Law(family, family, radius, width, b, prior=prior)


LAWS = tuple(templates())


def integral(host, law):
    """Population integral over ln P and ln m. The eccentricity factor integrates to unity."""
    # The truncated eccentricity mixture is separately normalized at every m.
    adjusted = replace(law, prior="knee") if law.prior == "joint" else law
    if law.trend == "flat":
        return normalization(host, adjusted)
    require(law.family == "smooth", "The joint search uses a flat background under a peak")
    if law.trend == "turnover":
        sig = 0.45 * np.log(10.0)
        area = (
            np.sqrt(2 * np.pi)
            * sig
            * (ndtr(np.log(8000 / 1400.0) / sig) - ndtr(np.log(100 / 1400.0) / sig))
        )
    else:
        slope = {"rising": 0.6, "falling": -0.6}[law.trend]
        area = ((8000.0 / P0) ** slope - (100.0 / P0) ** slope) / slope
    return np.full(len(host), area * np.log(25.0))


def counts(a):
    """The first entry in each row represents every outcome outside the fitted selection."""
    h = a[a.eligible]
    h0 = h.groupby("stratum").size().reindex(range(PARTS)).to_numpy()
    kept = h.loc[h.selected, ["stratum", "period_days", "mass_mj", "eccentricity"]].rename(
        columns={"mass_mj": "fit_mj"}
    )
    chosen = (kept.stratum.to_numpy() * NBIN + codes(kept)).astype(int)
    y = np.bincount(chosen, minlength=PARTS * NBIN).reshape(PARTS, NBIN)
    y = np.column_stack([h0 - y.sum(axis=1), y]).astype(np.int64)
    require(y.min() >= 0 and y.sum() == len(h) and y[:, 1:].sum() == len(kept), "Bad parent counts")
    return y


def selected_response(index, weights, denom):
    """Smooth the conditional distribution, leaving each absolute detection rate intact."""
    require(len(index) == len(weights) and np.all(weights >= 0) and denom > 0, "Invalid quadrature")
    a = np.bincount(index, weights, minlength=PARTS * NBIN).reshape(PARTS, NBIN)
    w2 = np.bincount(index // NBIN, weights * weights, minlength=PARTS)
    total = a.sum(1)
    eff = np.divide(total ** 2, w2, out=np.zeros(PARTS), where=w2 > 0)
    shape = np.divide(
        a, total[:, None], out=np.zeros_like(a, dtype=float), where=total[:, None] > 0
    )
    shape = (eff[:, None] * shape + 0.5) / (eff[:, None] + 0.5 * NBIN)
    q = shape * (total / denom)[:, None]
    np.testing.assert_allclose(q.sum(1), total / denom, rtol=1.0e-12, atol=1.0e-14)
    require(np.all((total >= 0) & (total < denom)), "Invalid selected probability")
    return q, eff


def empty_trials(folder):
    cols = ["star", "block", "noise", "injected", "bits", "period_days", "fit_mj", "eccentricity"]
    pieces = []
    for name in ("field", "twins"):
        z = pd.read_parquet(folder / (name + ".parquet"), columns=cols)
        keep = ~z.injected & z.bits.eq(0) & z.fit_mj.ge(5) & z.fit_mj.lt(20)
        pieces.append(z[keep])
    z = pd.concat(pieces, ignore_index=True)
    return z.merge(
        sample(folder)[["star", "stratum"]], on="star", how="left", validate="many_to_one"
    )


def bins(x):
    return x.stratum.to_numpy(dtype=int) * NBIN + codes(x)


def card(z):
    """Use one trial-star vote within each cell, with equal block and period-area weights."""
    n = z.block.nunique() * N_PER_CELL
    require(
        z.groupby("stratum").star.nunique().eq(N_PER_CELL).all()
        and z.stratum.nunique() == PARTS
        and z.groupby("stratum").size().nunique() == 1,
        "Changed survey exposure",
    )
    return n


@dataclass
class Components:
    s: np.ndarray
    b: np.ndarray
    t: np.ndarray
    ess: np.ndarray

    def rate(self, k, f, u):
        """Return one response per cell and possible outcome, including non-selection."""
        f = np.repeat(np.broadcast_to(f, 3), 4)[:, None]
        require(
            np.min(f) >= 0 and np.max(f) + u <= 1.0 + 1.0e-10 and u >= 0,
            "Invalid population fractions",
        )
        q = self.b * (1.0 - u - f) + self.t * u + self.s[k] * f
        q = np.column_stack([1.0 - q.sum(1), q])
        require(q.min() >= -1.0e-14 and np.allclose(q.sum(1), 1.0), "Unnormalized model")
        return np.maximum(0.0, q)

    def match(self, k, y, u):
        """Use the training response to set generating fractions for the power diagnostic."""
        n = y.sum(1)
        base = (1.0 - u) * self.b.sum(1) + u * self.t.sum(1)
        change = self.s[k].sum(1) - self.b.sum(1)

        def total(a):
            return a.reshape(3, 4).sum(1)

        signal = total(n * change)
        excess = total(y[:, 1:].sum(1) - base * n)
        return np.clip(np.divide(excess, signal, out=np.zeros(3), where=signal > 0), 0.0, 1.0 - u)


def components(data, noise, blocks, laws=LAWS):
    x, t, controls = [d.loc[d.noise.eq(noise) & d.block.isin(blocks)] for d in data]
    n = card(x)
    require(n == card(t) == len(blocks) * N_PER_CELL, "Wrong paired population")
    require(x.control.sum() + t.control.sum() == len(controls), "Lost selected empty controls")
    b, eb = selected_response(bins(controls), np.ones(len(controls)), 28 * n)
    z = t[t.selected]
    binary, et = selected_response(bins(z), (z.area / z.weight).to_numpy() / LOG_P, n)
    z = x[x.selected].copy()
    z["area"] = z.area / z.weight
    pop = Response(z, PARTS)
    ix = bins(z)
    values, key = np.unique(pop.host, return_inverse=True)
    signals, sizes = [], []
    pre = {}
    for law in laws:
        # The integral is invariant to the name of this model and to the e prior.
        code = (law.family, law.centre, law.width, law.trend, law.prior)
        if law.trend == "flat" and law.family != "smooth" and np.isfinite(law.strength):
            if code not in pre:
                pre[code] = integral(values, replace(law, strength=np.inf))
            norm = LOG_P * np.log(25.0) + law.strength * pre[code]
        else:
            norm = integral(values, law)
        w = pop.weight(law) / norm[key]
        s, es = selected_response(ix, w, n)
        signals.append(s)
        sizes.append(es)
    return Components(np.stack(signals), b, binary, np.vstack([sizes, eb, et]))


def sat(y):
    return np.sum(xlogy(y, y / y.sum(axis=-1, keepdims=True)), axis=(-1, -2))


class Bank:
    """Profile the companion fraction separately for each mass group at fixed twin fraction."""

    def __init__(self, comp, laws=LAWS, u=TWINS, grid=FGRID):
        self.meta = pd.DataFrame([vars(law) for law in laws])
        self.idx = masks(self.meta)
        self.c = comp
        self.u = np.asarray(u)
        self.grid = np.asarray(grid)
        self.f = (1.0 - self.u[:, None]) * self.grid[None, :]
        self.dim = (len(laws), len(u), len(grid))
        # Per-group vectors avoid materializing large trial x model x outcome products.
        self.pieces = []
        for g in range(3):
            sl = slice(4 * g, 4 * g + 4)
            z = self.u[None, :, None, None, None]
            f = self.f[None, :, :, None, None]
            q = comp.s[:, None, None, sl, :] * f + (1.0 - f - z) * comp.b[sl] + z * comp.t[sl]
            p = np.concatenate([1.0 - q.sum(-1, keepdims=True), q], axis=-1)
            require(
                np.all(p >= -1.0e-14) and np.allclose(p.sum(-1), 1.0), "Bad template probability"
            )
            self.pieces.append(np.log(np.maximum(1.0e-300, p)).reshape(-1, 4 * K))

    def profile(self, y, common=False):
        # For mass holdout, constrain f to be shared across all three groups.
        a = np.asarray(y, dtype=float).reshape(-1, 3, 4 * K)
        n = len(a)
        score = 0.0
        js = []
        for g, logp in enumerate(self.pieces):
            ll = (np.ascontiguousarray(a[:, g]) @ logp.T).reshape(n, *self.dim)
            if common:
                score = score + ll
            else:
                score = score + ll.max(axis=3)
                if n == 1:
                    js.append(ll[0].argmax(axis=2))
        if common:
            if n == 1:
                js = [score[0].argmax(axis=2)] * 3
            score = score.max(axis=3)
        if n == 1:
            u = score[0].argmax(axis=1)
            f = np.stack(js, axis=-1)[np.arange(len(u)), u]
            return score.max(axis=2)[0], u, f
        return score.max(axis=2), None, None

    def selections(self, y, common=False):
        ll, iu, jf = self.profile(y, common)
        models = {}
        for tag, ids in self.idx.items():
            i = ids[ll[ids].argmax()]
            u = self.u[iu[i]]
            f = self.f[iu[i], jf[i]]
            r = self.meta.iloc[i].to_dict()
            q = self.c.rate(i, f, u)
            np.testing.assert_allclose(
                ll[i], np.sum(y * np.log(np.maximum(q, 1.0e-300))), rtol=1.0e-10
            )
            r.update(
                comparison=tag,
                index=int(i),
                twin_fraction=u,
                f_low=f[0],
                f_mid=f[1],
                f_high=f[2],
                logp=ll[i],
                delta=2 * (ll.max() - ll[i]),
            )
            models[tag] = (r, q)
        return models

    def score(self, yy):
        y = np.asarray(yy).reshape(-1, PARTS, K)
        parts = []
        for j in range(0, len(y), 64):
            ll = self.profile(y[j : j + 64])[0]
            parts.append(np.atleast_2d(ll))
        s = np.vstack(parts)
        vals = {k: s[:, v].max(1) for k, v in self.idx.items()}
        return dict(
            feature=np.maximum(0.0, 2.0 * (vals["any"] - vals["smooth"])),
            linear=np.maximum(0.0, 2.0 * (vals["linear"] - vals["static"])),
            moving=np.maximum(0.0, 2.0 * (vals["moving"] - vals["static"])),
            deviance=2.0 * (sat(y) - vals["any"]),
            best=s.argmax(axis=1),
        )


def replicate(rng, y, q, nrep):
    return np.stack([rng.multinomial(int(n), p, size=nrep) for n, p in zip(y.sum(1), q)], axis=1)


def adequacy(bank, test, y, rep, seed):
    result = []
    rows = []
    observed = bank.score(y)
    best = bank.selections(y)
    for r, _ in best.values():
        r = r.copy()
        r["deviance"] = 2.0 * (sat(y) - r["logp"])
        rows.append(r)
    model, internal = best["any"]
    f = np.array([model["f_" + g] for g in GROUPS])
    check = test.rate(model["index"], f, model["twin_fraction"])
    for j, (label, q) in enumerate((("internal", internal), ("validation", check))):
        ys = replicate(np.random.default_rng([seed, 3, j]), y, q, rep)
        simulated = bank.score(ys)["deviance"]
        v = observed["deviance"][0]
        n = int((simulated >= v).sum())
        row = dict(
            sample=label,
            best=model["family"],
            observed_selected=y[:, 1:].sum(),
            predicted_selected=(y.sum(1) * (1.0 - q[:, 0])).sum(),
            deviance=v,
            mc_median=np.median(simulated),
            mc_p95=np.percentile(simulated, 95),
            exceed=n,
            replicates=rep,
            tail=(1 + n) / (1 + rep),
        )
        for k in KEYS:
            row[k] = observed[k][0]
        result.append(row)
    return rows, result


def calibration(data, noise, y, rep, seed):
    gen = []
    for prior, u in (("standard", 0.0), ("joint", 0.005)):
        for law in (*NULL_LAWS, *ALTERNATIVES):
            gen.append((replace(law, prior=prior), u, law.name in {x.name for x in NULL_LAWS}))
    pop = LAWS + tuple(law for law, _, _ in gen)
    train = components(data, noise, [0], pop)
    cal = components(data, noise, [1], pop)
    val = components(data, noise, [2], pop)
    # The generating positive control can lie outside the finite template search.
    bank = Bank(Components(train.s[: len(LAWS)], train.b, train.t, train.ess))
    fits, diag = adequacy(bank, val, y, rep, seed)
    cuts = {k: 0.0 for k in KEYS}
    critical = []
    power = []
    sim_results = []
    for j, (law, u, null) in enumerate(gen):
        k = len(LAWS) + j
        f = train.match(k, y, u)
        common = dict(
            truth=law.name,
            family=law.family,
            prior=law.prior,
            twins=u,
            f_low=f[0],
            f_mid=f[1],
            f_high=f[2],
            replicates=rep,
        )
        for part, d in enumerate((cal, val)):
            if part == 0 and not null:
                continue
            q = d.rate(k, f, u)
            rng = np.random.default_rng([seed, part + 1, j])
            sim = replicate(rng, y, q, rep)
            stats = bank.score(sim)
            if part == 0:
                for key in KEYS:
                    if key == "feature" and law.family != "smooth":
                        continue
                    z = float(quantile95(stats[key]))
                    critical.append(dict(**common, test=key, p95=z))
                    cuts[key] = max(cuts[key], z)
            else:
                winner = bank.meta.iloc[stats["best"]].family.to_numpy()
                predicted = (y.sum(1) * (1.0 - q[:, 0])).sum()
                row = dict(
                    **common,
                    is_null=null,
                    predicted_selected=predicted,
                    simulated_selected=sim[:, :, 1:].sum((1, 2)).mean(),
                    correct_family=np.mean(winner == law.family)
                )
                for name in NAMES:
                    row["wins_" + name] = np.mean(winner == name)
                sim_results.append((row, stats))
    for row in critical:
        row["critical"] = cuts[row["test"]]
    for info in diag:
        for k in KEYS:
            info[k + "_cut"] = cuts[k]
    for row, stats in sim_results:
        for k in KEYS:
            rate = np.mean(stats[k] > cuts[k])
            row[k + "_rate"] = rate
            row[k + "_lo"], row[k + "_hi"] = limits(rate, rep)
        power.append(row)
    return dict(fit=fits, adequacy=diag, critical=critical, power=power)


def holdouts(comp, y):
    bank = Bank(comp)
    records = []
    code = np.arange(PARTS)
    for axis, fold in [("sky", code % 2), ("mass", code // 4)]:
        for i in np.unique(fold):
            held = fold == i
            train = y.copy()
            train[held] = 0
            models = bank.selections(train, common=(axis == "mass"))
            mask = y[held]
            count = mask.sum(1)
            for label, (row, q) in models.items():
                p = q[held]
                s = np.sum(mask * np.log(np.maximum(1.0e-300, p)))
                pred = count[:, None] * p
                records.append(
                    dict(
                        axis=axis,
                        fold=i,
                        **row,
                        stars=count.sum(),
                        selected=mask[:, 1:].sum(),
                        predicted=pred[:, 1:].sum(),
                        measured_heavy=mask[:, 1:].reshape(-1, 7, 2, 2)[:, :, 1].sum(),
                        predicted_heavy=pred[:, 1:].reshape(-1, 7, 2, 2)[:, :, 1].sum(),
                        test_logp=s,
                        test_deviance=2.0 * (sat(mask) - s)
                    )
                )
    return records


def run(folder, dest, rep):
    a = sample_frame(folder)[0]
    y = counts(a)
    del a
    data = trials(folder), trials(folder, "twins"), empty_trials(folder)
    tables = {}
    for j, noise in enumerate(("synthetic", "residual")):
        print(
            noise, "joint survey with", y.sum(), "stars and", y[:, 1:].sum(), "selected", flush=True
        )
        z = calibration(data, noise, y, rep, 261223970 + j)
        combined = components(data, noise, [0, 1, 2])
        z["holdouts"] = holdouts(combined, y)
        p = []
        for i, label in enumerate([*range(len(LAWS)), "empty", "twins"]):
            response = (
                combined.s[i] if i < len(LAWS) else (combined.b if label == "empty" else combined.t)
            )
            for k in range(PARTS):
                detail = vars(LAWS[i]) if i < len(LAWS) else dict(name=label)
                p.append(
                    dict(
                        model=label,
                        stratum=k,
                        stars=y[k].sum(),
                        observed=y[k, 1:].sum(),
                        probability=response[k].sum(),
                        effective=combined.ess[i, k],
                        **detail
                    )
                )
        z["response"] = p
        print(noise, z["adequacy"][1], flush=True)
        for key, rows in z.items():
            tables.setdefault(key, []).extend([dict(noise=noise, **r) for r in rows])
    for key, rows in tables.items():
        write(rows, "volume_joint_" + key, dest)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=VOLUME)
    p.add_argument("--out", type=Path, default=OUTPUT)
    p.add_argument("--rep", type=int, default=1024)
    args = p.parse_args()
    run(args.folder, args.out, args.rep)
