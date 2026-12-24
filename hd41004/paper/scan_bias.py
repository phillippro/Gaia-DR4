"""Retrospective centroid-only alternatives to pixel fitting in HD 41004.

The catalogue relative trajectory is common to both reduction strategies.
The position, motion, parallax, colour and acceleration columns are always
the same. d is the signed A-B separation projected onto AL. The linear term
in d already lies in the position and motion subspace for a linear track.
Only the training transits determine the fitted odd-polynomial coefficients.
"""
import numpy as np
from observations import OUT, b
from predict import observed, design
from reduce import geometry
from gaia_fit import export_table, rms


def separation(d, track="catalogue"):
    east, north = geometry(d["t"], track)
    return east * np.sin(d["h"]) + north * np.cos(d["h"])


def designs(d):
    h = d["h"]
    u = separation(d) / 200
    core = design(d)[:, :8]
    yield "base", core
    for harmonic in (3, 5, 7):
        terms = [f(k * h) for k in range(3, harmonic + 1, 2) for f in (np.sin, np.cos)]
        yield f"harmonic{harmonic}", np.column_stack([core] + terms)
    for degree in (3, 5, 7):
        yield f"separation{degree}", np.column_stack(
            [core] + [u ** k for k in range(3, degree + 1, 2)]
        )
    for track in ("speckle", "no2014"):
        v = separation(d, track) / 200
        yield f"separation5_{track}", np.c_[core, v ** 3, v ** 5]
    # Overlap of Gaussians at two representative angular scales. Fixed
    # scales serve as an alternative smooth basis for centroid shifts.
    x = u * 200
    yield "overlap", np.c_[
        core, x * np.exp(-0.25 * (x / 40) ** 2), x * np.exp(-0.25 * (x / 80) ** 2)
    ]


def split(d, mode, keep=None):
    """Predict every retained transit once. No four-day group straddles a fold."""
    g = d["group"]
    if keep is None:
        keep = np.ones(len(g), bool)
    block = g.copy()
    if mode == "year":
        for k in np.unique(g):
            j = g == k
            block[j] = int(np.floor(np.mean(d["t"][j]) + 2017.5))
    for k in np.unique(block[keep]):
        test = keep & (block == k)
        train = keep & ~test
        if mode.startswith("gap"):
            # Directions differing by 180 degrees probe the same blend axis.
            limit = float(mode[3:])
            angle = d["h"][:, None] - d["h"][test]
            near = np.any(abs(np.sin(angle)) <= np.sin(np.deg2rad(limit)), axis=1)
            train &= ~np.isin(g, g[near & keep])
        elif mode not in ("year", "group"):
            raise ValueError(mode)
        if set(g[train]) & set(g[test]):
            raise ValueError("train and test overlap")
        yield train, test


def residuals(X, Y, folds):
    r = np.full_like(Y, np.nan)
    nt = np.zeros(len(Y), dtype=int)
    for train, test in folds:
        coef, _, rank, _ = np.linalg.lstsq(X[train], Y[train], rcond=None)
        if rank != X.shape[1] or np.any(nt[test]):
            raise ValueError("rank loss or repeated visit")
        r[test] = Y[test] - X[test] @ coef
        nt[test] = sum(train)
    return r, nt


def acceleration(X, Y, g):
    # The coefficients of t^2 in design() are half the acceleration.
    pin = np.linalg.pinv(X)
    u = np.array([104.382, -252.513])
    u /= np.linalg.norm(u)
    factor = 2 * (u @ pin[6:8])
    acc = factor @ Y
    r = Y - X @ (pin @ Y)
    groups = np.unique(g)
    influence = np.array([factor[g == k] @ r[g == k] for k in groups])
    cr1 = len(groups) / (len(groups) - 1) * (len(g) - 1) / (len(g) - X.shape[1])
    se = np.sqrt(np.sum(influence ** 2, axis=0) * cr1)
    return acc, se


def compare_errors(e0, e1, G):
    groups = np.unique(G)
    m0 = np.array([np.mean(e0[G == k] ** 2) for k in groups])
    m1 = np.array([np.mean(e1[G == k] ** 2) for k in groups])
    return dict(
        groups_improved=int(sum(m0 > m1)),
        rms_gain=rms(e0) - rms(e1),
        equal_group_rms_gain=float(np.sqrt(np.mean(m0)) - np.sqrt(np.mean(m1))),
        mae_gain=float(np.mean(abs(e0)) - np.mean(abs(e1))),
        median_abs_gain=float(np.median(abs(e0)) - np.median(abs(e1))),
    )


def run():
    d = observed()
    g = d["group"]
    models = dict(designs(d))
    series = ("gaia", "empirical")
    Y = np.column_stack([d[k] for k in series])
    out = []
    visits = dict(transit_id=d["transit_id"], group=g, separation_al_mas=separation(d))
    paired = []
    for mode in ("group", "year", "gap5", "gap10", "gap15"):
        folds = list(split(d, mode))
        cache = {}
        for name, X in models.items():
            residual, ntrain = residuals(X, Y, folds)
            if not np.all(np.isfinite(residual)):
                raise ValueError("incomplete folds")
            a, se = acceleration(X, Y, g)
            fit = Y - X @ np.linalg.lstsq(X, Y, rcond=None)[0]
            for i, which in enumerate(series):
                r = residual[:, i]
                cache[which, name] = r
                if mode == "group":
                    visits[f"{which}_{name}_held_oc"] = r
                out.append(
                    dict(
                        mode=mode,
                        response=which,
                        basis=name,
                        parameters=X.shape[1],
                        folds=len(folds),
                        min_training=int(min(ntrain)),
                        max_training=int(max(ntrain)),
                        fit_rms=rms(fit[:, i]),
                        held_rms=rms(r),
                        held_mae=float(np.mean(abs(r))),
                        held_median_abs=float(np.median(abs(r))),
                        acc_toward_masyr2=a[i],
                        acc_cr1_se=se[i],
                    )
                )
        for before, after in [
            ("harmonic3", "harmonic3"),
            ("separation5", "harmonic3"),
            ("separation5", "separation5"),
            ("separation5", "base"),
        ]:
            paired.append(
                dict(
                    mode=mode,
                    released_basis=before,
                    corrected_basis=after,
                    **compare_errors(cache["gaia", before], cache["empirical", after], g),
                )
            )
    # Delete one group from the entire CV calculation including each training set.
    # This reports influence, not an independent-fold standard error.
    deletion = []
    for group in np.unique(g):
        keep = g != group
        folds = list(split(d, "group", keep))
        x0 = models["separation5"]
        x1 = models["harmonic3"]
        r0 = residuals(x0, Y, folds)[0][keep, 0]
        r1 = residuals(x1, Y, folds)[0][keep, 1]
        a0 = acceleration(x0[keep], Y[keep], g[keep])[0]
        a1 = acceleration(x1[keep], Y[keep], g[keep])[0]
        deletion.append(
            dict(
                omitted_group=int(group),
                released_sep_rms=rms(r0),
                corrected_harm_rms=rms(r1),
                released_harm_acc=a1[0],
                released_sep_acc=a0[0],
                corrected_harm_acc=a1[1],
                **compare_errors(r0, r1, g[keep]),
            )
        )
    b.write_table(OUT / "scan_models.tsv", out)
    b.write_table(OUT / "scan_pairs.tsv", paired)
    b.write_table(OUT / "scan_deletions.tsv", deletion)
    export_table("scan_residuals.tsv", visits)
    for row in out:
        if row["mode"] == "group":
            print(
                row["basis"],
                row["response"],
                *[round(row[k], 4) for k in ("held_rms", "acc_toward_masyr2", "acc_cr1_se")],
            )
    print("Deletion range", *[f(row["rms_gain"] for row in deletion) for f in (min, max)])


if __name__ == "__main__":
    run()
