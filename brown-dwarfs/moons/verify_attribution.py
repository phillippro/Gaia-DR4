"""Independently refit component forecasts at their reported trial parameters."""
from itertools import product

import numpy as np

import resolved
from epochs import blocks
from explorer import keyed, read
from search import score


def require(valid, reason):
    if not valid:
        raise ValueError(reason)


def groups(rows, keys):
    table = {}
    for row in rows:
        key = tuple(row[k] for k in keys)
        table.setdefault(key, []).append(row)
    return table


def vec(rows, k):
    return np.array([float(row[k]) for row in rows])


def fit(d, x, mask):
    sig = d.sigma.to_numpy()
    y = d.y.to_numpy()
    w = x / sig[:, None]
    a, _, rank, _ = np.linalg.lstsq(w[mask], (y / sig)[mask], rcond=None)
    require(rank == x.shape[1], "Singular training design")
    resid = y - x @ a
    return a, resid, np.sum((resid[mask] / sig[mask]) ** 2)


class Attributions:
    def __init__(self, out, visits):
        self.visits = visits
        stems = ["source_id", "order", "method"]
        self.summary = groups(read(out, "attribution"), stems)
        self.results = groups(read(out, "attribution_visits"), stems)
        self.models = groups(read(out, "attribution_fits"), stems)
        self.peaks = keyed(out, "relative_shapes", winner="True")
        self.focus = {"1566378730380179712", "4111704752338441856", "6659099681507716736"}
        for sid, p in self.peaks.items():
            if float(p["score"]) >= 6.0 and float(p["grid_day"]) >= 300.0:
                self.focus.add(sid)
        expected = set(product(self.focus, ("1", "2"), ("all", "groups", "intervals")))
        require(
            set(self.summary) == set(self.results) == set(self.models) == expected,
            "Unexpected attribution cases",
        )
        for key in expected:
            self.reconcile(key)

    def reconcile(self, key):
        sid, order, method = key
        peak = self.peaks[sid]
        data, models, reports = self.results[key], self.models[key], self.summary[key]
        actual = self.visits[
            sid,
        ]
        for k in ("transit_id", "reference_transit_id"):
            require([r[k] for r in data] == [r[k] for r in actual], "Unlinked prediction")
        require(
            all(r["companion_id"] == peak["companion_id"] for r in data + models + reports),
            "Wrong attribution reference",
        )
        sig = vec(data, "sigma_mas")
        np.testing.assert_allclose(sig, vec(actual, "sigma_mas"), rtol=1.0e-12)
        folds = vec(data, "fold").astype(int)
        g = vec(data, "group").astype(int)
        levels = np.unique(g)
        require((np.diff(g) >= 0).all(), "Reordered group")
        expected = {"groups": len(levels), "intervals": 5, "all": 1}[method]
        parts = np.array_split(levels, expected)
        for i, part in enumerate(parts):
            np.testing.assert_array_equal(folds == i, np.isin(g, part))
        require(
            len(models) == 2 * expected
            and {(r["component"], int(r["fold"])) for r in models}
            == set(product(("target", "reference"), range(expected))),
            "Missing component fit",
        )
        for r in models:
            idx = folds == int(r["fold"])
            require(idx.sum() == int(r["n_test"]), "Wrong test count")
            require(0 <= float(r["chi_fit"]) <= float(r["chi_null"]), "Training loss")
            require(
                0 <= float(r["phase"]) < 1 and float(r["ecc"]) in {0.0, 0.3, 0.6},
                "Unexpected attribution template",
            )
            axis = np.linalg.norm(np.array([float(r[k]) for k in "AFBG"]).reshape(2, 2), ord=2)
            np.testing.assert_allclose(float(r["axis_mas"]), axis, rtol=1.0e-9, atol=1.0e-9)
        require(
            len(reports) == 4
            and {r["model"] for r in reports} == {"null", "target", "reference", "both"},
            "Missing relative forecasts",
        )
        null = np.sum(((vec(data, "target_null") - vec(data, "reference_null")) / sig) ** 2)
        for row in reports:
            require(
                len(data) == int(row["n"]) and expected == int(row["folds"]),
                "Inconsistent prediction size",
            )
            np.testing.assert_allclose(
                [float(row[k]) for k in ("original_day", "original_ecc", "original_phase")],
                [float(peak[k]) for k in ("grid_day", "ecc", "phase")],
                rtol=1.0e-9,
            )
            a = "target_fit" if row["model"] in ("target", "both") else "target_null"
            b = "reference_fit" if row["model"] in ("reference", "both") else "reference_null"
            loss = np.sum(((vec(data, a) - vec(data, b)) / sig) ** 2)
            np.testing.assert_allclose(
                [loss, 1 - loss / null],
                [float(row["error"]), float(row["improvement"])],
                rtol=1.0e-9,
                atol=1.0e-9,
            )
            if row["model"] == "null":
                np.testing.assert_allclose(float(row["chi_null"]), float(peak["chi2"]), rtol=1.0e-7)

    def stats(self):
        return dict(
            pairs=len(self.focus),
            predictions=sum(len(v) for v in self.results.values()),
            regressions=sum(len(v) for v in self.models.values()),
        )

    def raw(self, job, scan, a, b):
        (_, meta, frames, options, _), _ = job
        sid, ref = meta["source_id"], meta["companion_id"]
        if sid not in self.focus:
            return
        w = np.concatenate((frames[sid].day.to_numpy(), frames[ref].day.to_numpy()))
        ids = np.argsort(w)
        g = blocks(w[ids])[np.argsort(ids)]
        side = {
            "target": (sid, g[: len(frames[sid])], a),
            "reference": (ref, g[len(frames[sid]) :], b),
        }
        nf = int(np.ceil(40 * (np.ptp(w) / 300.0 - 0.5))) + 1
        periods = 1.0 / np.linspace(0.5 / np.ptp(w), 1.0 / 300.0, nf)
        for index in sorted(self.models):
            if index[0] != sid:
                continue
            _, order, method = index
            data = self.results[index]
            for model in self.models[index]:
                comp = model["component"]
                k, labels, sub = side[comp]
                d = frames[k]
                lookup = {t: i for i, t in enumerate(d.transit_id)}
                pos = np.array([lookup[t] for t in sub.transit_id])
                np.testing.assert_array_equal(labels[pos], vec(data, "group"))
                take = vec(data, "fold") == int(model["fold"])
                use = pos[take]
                train = np.ones(len(d), bool)
                if method != "all":
                    train = (labels < labels[use].min()) | (labels > labels[use].max())
                    require(
                        np.min(np.abs(d.day.to_numpy()[train, None] - d.day.to_numpy()[use])) > 7,
                        "Test group leaked into training",
                    )
                require(train.sum() == int(model["n_train"]), "Training inclusion")
                x = resolved.motion(d, int(order), options[k][1])
                p, e, ph = (float(model[j]) for j in ("grid_day", "ecc", "phase"))
                near = np.argmin(abs(periods - p))
                require(
                    int(model["n_grid"]) == 13 * nf
                    and abs(p - periods[near]) < 1.0e-7
                    and (model["edge"] == "True") == (near in (0, nf - 1)),
                    "Prediction period grid",
                )
                shape = resolved.shape(d, (periods[near], e, -ph * periods[near]))
                _, r0, c0 = fit(d, x, train)
                coeff, r1, c1 = fit(d, np.column_stack([x, shape]), train)
                np.testing.assert_allclose(
                    [c0, c1],
                    [float(model[k]) for k in ("chi_null", "chi_fit")],
                    rtol=1.0e-7,
                    atol=1.0e-7,
                )
                np.testing.assert_allclose(
                    coeff[-4:], [float(model[k]) for k in "AFBG"], rtol=1.0e-6, atol=2.0e-6
                )
                for r, label in [(r0, "null"), (r1, "fit")]:
                    np.testing.assert_allclose(
                        r[use], vec(data, comp + "_" + label)[take], rtol=1.0e-6, atol=2.0e-6
                    )
            for row in self.summary[index]:
                y = scan.data.y.to_numpy().copy()
                if row["model"] in ("target", "both"):
                    y -= vec(data, "target_null") - vec(data, "target_fit")
                if row["model"] in ("reference", "both"):
                    y += vec(data, "reference_null") - vec(data, "reference_fit")
                p, e, ph = (float(row["original_" + k]) for k in ("day", "ecc", "phase"))
                m = resolved.shape(scan.data, (p, e, -ph * p))
                dt = scan.data.assign(y=y)
                mask = np.ones(len(dt), bool)
                _, _, c0 = fit(dt, scan.x, mask)
                beta, _, c1 = fit(dt, np.column_stack([scan.x, m]), mask)
                check = [
                    c0,
                    c0 - c1,
                    score(1 - c1 / c0, scan.df0),
                    np.linalg.norm(beta[-4:].reshape(2, 2), ord=2),
                ]
                np.testing.assert_allclose(
                    check,
                    [float(row[k]) for k in ("chi_null", "free_gain", "score", "axis_mas")],
                    rtol=1.0e-6,
                    atol=1.0e-7,
                )
