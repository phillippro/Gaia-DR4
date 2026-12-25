"""Check the fixed-waveform size diagnostics against the measured differences.

Reconstruct the orbit independently using bisection. At a positive limit the
gradient is a supporting plane for both the feasible amplitudes and the loss
ellipsoid. Check that the supplied coefficients attain both bounds.
"""
import numpy as np
from scipy.stats import f

import resolved
from epochs import blocks
from explorer import keyed, read
from search import reflex
from survey import N_NULL, SEED


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def close(x, y, tol=1.0e-7):
    np.testing.assert_allclose(x, y, rtol=tol, atol=tol)


def norm(coef):
    return np.linalg.norm(coef.reshape(2, 2), ord=2)


def sign_cut(x, y, groups, sid):
    """Use direct visit resampling and separate unrestricted and baseline fits."""
    q = np.linalg.qr(x)[0]
    q0 = np.linalg.qr(x[:, :-4])[0]
    err = (y - q @ (q.T @ y)) / np.sqrt(1.0 - np.diag(q @ q.T))
    rng = np.random.default_rng([SEED, 930, int(sid)])
    signs = rng.integers(2, size=(N_NULL, int(groups.max()) + 1), dtype=np.int8)
    values = []
    for part in np.array_split(signs, 10):
        draw = (2.0 * part[:, groups].T - 1.0) * err[:, None]
        rss = np.sum((draw - q @ (q.T @ draw)) ** 2, axis=0)
        base = np.sum((draw - q0 @ (q0.T @ draw)) ** 2, axis=0)
        values.extend((base / rss - 1.0) * (len(y) - x.shape[1]) / 4)
    return sorted(values)[9499]


class Sizes:
    def __init__(self, out):
        self.rows = keyed(out, "pair_size")
        peaks = keyed(out, "relative_shapes", winner="True")
        refit = keyed(out, "pair_transfer", origin="relative", view="difference")
        check(
            len(read(out, "pair_size")) == len(peaks)
            and set(self.rows) == set(peaks) == set(refit),
            "Missing conditional size fits",
        )
        self.count = 0
        for sid, row in self.rows.items():
            peak = peaks[sid]
            check(
                all(
                    row[k] == peak[k]
                    for k in ["name", "formal_pair", "companion_id", "matched", "groups"]
                ),
                "Unmatched size diagnostic",
            )
            p, h, par, a = [
                float(row[k]) for k in ["grid_day", "host_mj", "parallax_mas", "free_mas"]
            ]
            for k in ["grid_day", "ecc", "phase", "parallax_mas", "host_mj"]:
                close(float(row[k]), float(peak[k]))
            close(float(row["nominal_limit_mas"]), float(peak["limit_mas"]))
            close(a, float(refit[sid]["free_mas"]))
            close(reflex(p, float(row["free_dark_mj"]), h, par), a)
            cap = float(row["envelope_mas"])
            close(reflex(p, 13.0, 13.0 / 0.30, par), cap)
            close(reflex(p, 13.0, 13.0 / 0.30, float(row["required_parallax_mas"])), a)
            if row["host_max_at_13_mj"]:
                hmax = float(row["host_max_at_13_mj"])
                check(hmax > 0, "Invalid host maximum")
                close(reflex(p, 13.0, hmax, par), a)
                close(13.0 / hmax, float(row["ratio_min_at_13"]))
            else:
                check(
                    a >= reflex(p, 13.0, 0.0, par) and not row["ratio_min_at_13"],
                    "Missing mass solution",
                )
            df = int(row["df"])
            check(
                int(row["n_sign"]) == N_NULL and df == int(peak["diff_dof"]) - 4, "Size calibration"
            )
            rss = float(row["free_chi2"])
            close(float(peak["chi2"]) - float(refit[sid]["free_gain"]), rss, 1.0e-6)
            close(float(row["envelope_f"]), df * float(row["envelope_loss"]) / (4 * rss))
            close(float(row["gaussian_f95"]), f.isf(0.05, 4, df))
            check(
                0 <= int(row["deletion_above"]) <= int(row["deletion_n"]) <= int(row["groups"]),
                "Missing group",
            )
            for law in ("gaussian", "wild"):
                lb = float(row[law + "_lower_mas"])
                check(
                    0.0 <= lb <= a + 1.0e-7
                    and (lb > cap)
                    == (row[law + "_over"] == "True")
                    == (float(row["envelope_f"]) > float(row[law + "_f95"])),
                    "Size ellipsoid does not match threshold",
                )

    def stats(self):
        rows = list(self.rows.values())
        return dict(
            pairs=len(rows),
            sign_trials=len(rows) * N_NULL,
            group_deletions=sum(int(r["deletion_n"]) for r in rows),
            raw_refits=self.count,
        )

    def raw(self, sid, s):
        row = self.rows[sid]
        p, e, ph = [float(row[k]) for k in ("grid_day", "ecc", "phase")]
        m = resolved.shape(s.data, (p, e, -ph * p)) / s.sigma[:, None]
        x = np.column_stack([s.w, m])
        y = s.data.y.to_numpy() / s.sigma
        groups = blocks(s.t)
        beta = np.linalg.lstsq(x, y, rcond=None)[0]
        covariates = m - s.q @ (s.q.T @ m)
        best = beta[-4:]
        close(norm(best), float(row["free_mas"]))
        close((y - x @ beta) @ (y - x @ beta), float(row["free_chi2"]))
        close(sign_cut(x, y, groups, sid), float(row["wild_f95"]), 1.0e-6)
        cap = float(row["envelope_mas"])
        for k in ("gaussian", "wild", "envelope"):
            c = np.array([float(row[k + "_" + j]) for j in "AFBG"])
            a = norm(c)
            delta = covariates @ (best - c)
            loss = delta @ delta
            if k == "envelope":
                close(a, min(norm(best), cap))
                close(loss, float(row["envelope_loss"]))
            else:
                close(a, float(row[k + "_lower_mas"]))
                radius = float(row[k + "_f95"]) * 4 * float(row["free_chi2"]) / int(row["df"])
                if a == 0.0:
                    check(loss <= radius + 1.0e-8, "Origin outside confidence set")
                else:
                    close(loss, radius)
            # Concavity gives a bound on all missing improvement.
            grad = covariates.T @ delta
            dual = np.linalg.norm(grad.reshape(2, 2), ord="nuc")
            gap = 2 * (a * dual - grad @ c)
            check(abs(gap) <= 2.0e-6 * (1 + s.chi), "Inaccurate constrained coefficients")
        values = []
        for g in np.unique(groups):
            keep = groups != g
            if int(keep.sum()) > x.shape[1] and np.linalg.matrix_rank(x[keep]) == x.shape[1]:
                values.append(norm((np.linalg.pinv(x[keep]) @ y[keep])[-4:]))
        check(
            len(values) == int(row["deletion_n"])
            and sum(v > cap for v in values) == int(row["deletion_above"]),
            "Conditional group check",
        )
        close(
            [min(values), max(values)],
            [float(row["deletion_min_mas"]), float(row["deletion_max_mas"])],
        )
        self.count += 1


class Forecasts:
    """Recompute held-out costs from matched visits at the selected training periods."""

    models = ("null", "one", "nominal", "envelope", "free")
    focus = {"1566378730380179712", "4111704752338441856", "6659099681507716736"}

    def __init__(self, out):
        self.by_fit = {}
        rows = read(out, "size_predictions")
        self.refits = 0
        for row in rows:
            key = (row["source_id"], int(row["order"]), row["method"], int(row["fold"]))
            batch = self.by_fit.setdefault(key, {})
            check(row["model"] not in batch, "Repeated forecast")
            batch[row["model"]] = row
        summaries = read(out, "size_forecast")
        seen = set()
        peaks = keyed(out, "relative_shapes", winner="True")
        for row in summaries:
            sid, order, method = row["source_id"], int(row["order"]), row["method"]
            check(
                sid in self.focus
                and order in (1, 2)
                and row["companion_id"] == peaks[sid]["companion_id"],
                "Prediction identity",
            )
            number = {"all": 1, "groups": int(peaks[sid]["groups"]), "intervals": 5}[method]
            check(int(row["folds"]) == number, "Incorrect number of forecasts")
            keys = [(sid, order, method, k) for k in range(number)]
            check(not (seen & set(keys)), "Duplicated prediction summary")
            seen.update(keys)
            cases = [self.by_fit[k] for k in keys]
            for fit in cases:
                check(set(fit) == set(self.models), "Missing comparison model")
                costs = [float(fit[k]["train_chi2"]) for k in self.models]
                check(max(np.diff(costs)) < 1.0e-6, "Nesting violation")
            loss = {k: np.array([float(r[k]["test_chi2"]) for r in cases]) for k in self.models}
            for name, v in loss.items():
                close(v.sum(), float(row[name + "_loss"]))
            diff = loss["envelope"] - loss["free"]
            close(diff.sum(), float(row["free_gain"]))
            check(
                np.sum(diff > 1.0e-7) == int(row["free_wins"])
                and np.sum(diff < -1.0e-7) == int(row["envelope_wins"]),
                "Prediction comparison",
            )
            for k, j in [("free", "edge"), ("envelope", "at_cap")]:
                check(
                    sum(r[k][j] == "True" for r in cases)
                    == int(row[k + ("_at_edge" if j == "edge" else "_at_cap")]),
                    "Count of boundary fits",
                )
            if order == 2 and method == "all":
                nominal = cases[0]["nominal"]
                peak = peaks[sid]
                for k in ["grid_day", "ecc", "phase", "axis_mas"]:
                    close(float(nominal[k]), float(peak[k]))
                close(float(nominal["train_chi2"]), float(peak["chi2"]) - float(peak["gain"]))
        check(set(self.by_fit) == seen and len(summaries) == 18, "Prediction coverage")

    def raw(self, job, s, a, b):
        from epochs import design

        (_, meta, frames, options, _), _ = job
        sid = meta["source_id"]
        if sid not in self.focus:
            return
        ref = meta["companion_id"]
        par = meta["parallax_mas"]
        other = frames[ref]
        w = resolved.motion(other, *options[ref]) / other.sigma.to_numpy()[:, None]
        other_y = (other.y / other.sigma).to_numpy()
        ncol = 2 * options[ref][0] + 3
        correction = (design(b, 2) - design(a, 2))[:, :ncol]
        group = blocks(s.t)
        span = np.ptp(s.t)
        nf = int(np.ceil(40.0 * span * (1 / 300.0 - 1 / span))) + 1
        for method, parts in [
            ("all", [[]]),
            ("groups", [[g] for g in np.unique(group)]),
            ("intervals", np.array_split(np.unique(group), 5)),
        ]:
            for fold, part in enumerate(parts):
                test = np.isin(group, part) if len(part) else np.ones(len(a), bool)
                train = ~test if len(part) else test
                take = np.ones(len(other), bool)
                if len(part):
                    take = (other.day.to_numpy() < b.day.to_numpy()[test].min() - 7) | (
                        other.day.to_numpy() > b.day.to_numpy()[test].max() + 7
                    )
                est = np.linalg.pinv(w[take]) @ other_y[take]
                y = ((a.y - b.y).to_numpy() + correction @ est[:ncol]) / s.sigma
                for order in [1, 2]:
                    x = np.column_stack([design(a, order), b.colour])
                    for star, data in [(sid, a), (ref, b)]:
                        if options[star][1] is not None:
                            x = np.column_stack([x, resolved.shape(data, options[star][1])])
                    x = x / s.sigma[:, None]
                    for name, row in self.by_fit[sid, order, method, fold].items():
                        check(
                            int(row["n_ref"]) == int(take.sum())
                            and int(row["n_test"]) == int(test.sum())
                            and int(row["n_train"]) == int(train.sum())
                            and int(row["start_group"]) == min(group[test])
                            and int(row["end_group"]) == max(group[test]),
                            "Prediction split",
                        )
                        c = np.array([float(row[k]) for k in "AFBG"])
                        close(norm(c), float(row["axis_mas"]))
                        if name == "null":
                            check(
                                norm(c) == 0.0
                                and int(row["trial_count"]) == 0
                                and not row["grid_day"],
                                "Baseline orbit",
                            )
                            resid = y.copy()
                        else:
                            p, e, ph = [float(row[k]) for k in ("grid_day", "ecc", "phase")]
                            grid = np.linspace(1 / span, 1 / 300.0, nf)
                            near = int(np.argmin(abs(grid - 1 / p)))
                            close(p, 1 / grid[near])
                            check(
                                int(row["trial_count"]) == 13 * nf
                                and (row["edge"] == "True") == (near in (0, nf - 1)),
                                "Forecast grid",
                            )
                            mat = resolved.shape(a, (p, e, -ph * p)) / s.sigma[:, None]
                            resid = y - mat @ c
                        coeff = np.linalg.lstsq(x[train], resid[train], rcond=None)[0]
                        err = resid - x @ coeff
                        close(np.sum(err[train] ** 2), float(row["train_chi2"]), 1.0e-6)
                        close(np.sum(err[test] ** 2), float(row["test_chi2"]), 1.0e-6)
                        if name != "null":
                            grad = mat[train].T @ err[train]
                            if name == "free":
                                check(np.linalg.norm(grad) < 1.0e-5, "Unrestricted training fit")
                            else:
                                mass, host = {
                                    "envelope": (13.0, 13.0 / 0.30),
                                    "nominal": (13.0, 50.0),
                                    "one": (1.0, 50.0),
                                }[name]
                                cap = reflex(p, mass, host, par)
                                close(float(row["limit_mas"]), cap)
                                check(
                                    norm(c) <= cap + 1.0e-7
                                    and (row["at_cap"] == "True")
                                    == (norm(c) >= cap * (1.0 - 1.0e-7)),
                                    "Forecast ceiling",
                                )
                                gap = cap * np.linalg.norm(grad.reshape(2, 2), ord="nuc") - grad @ c
                                check(abs(gap) < 1.0e-4, "Forecast stationarity")
                        self.refits += 1

    def stats(self):
        return dict(
            pairs=len(self.focus), fits=5 * len(self.by_fit), verified_from_visits=self.refits
        )
