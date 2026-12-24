"""Follow-up checks on the fixed multiple-peak rule. No change to sample or rule."""
import itertools
import math
import numpy as np
from observations import b, OUT, read
from predict import design
from pair_transfer import projected
from scan_bias import split
from gaia_fit import rms

N = 4096


def operator(X, g, keep=None):
    """Group-deletion prediction residual operator, test and train both restricted."""
    if keep is None:
        keep = np.ones(len(X), dtype=bool)
    h = np.eye(len(X))
    scored = np.zeros(len(X), dtype=bool)
    for train, test in split({"group": g}, "group", keep):
        if np.linalg.matrix_rank(X[train]) != X.shape[1]:
            raise ValueError("rank loss after deletion")
        h[np.ix_(test, train)] = -X[test] @ np.linalg.pinv(X[train])
        scored[test] = True
    np.testing.assert_array_equal(keep, scored)
    return h[keep]


def matched(ix, chosen, rng, limit=N):
    """Exhaust small assignment spaces. Otherwise draw uniformly within each bin."""
    counts = [int(chosen[j].sum()) for j in ix]
    possibilities = math.prod(math.comb(len(j), c) for j, c in zip(ix, counts))
    exact = possibilities <= limit
    masks = np.zeros((min(limit, possibilities), len(chosen)), dtype=bool)
    if exact:
        local = [list(itertools.combinations(j, c)) for j, c in zip(ix, counts)]
        for i, assignment in enumerate(itertools.product(*local)):
            masks[i, list(itertools.chain.from_iterable(assignment))] = True
    else:
        for j, c in zip(ix, counts):
            if c == 0:
                continue
            order = np.argsort(rng.random((limit, len(j))), axis=1)
            masks[np.arange(limit)[:, None], j[order[:, :c]]] = True
    for j, c in zip(ix, counts):
        if not np.all(masks[:, j].sum(axis=1) == c):
            raise ValueError("invalid matching")
    return masks, exact


def diagnostics(d, group, ref, pair):
    i = ref["primary_id"]
    g = d["group"]
    chosen = np.array([int(r["multipeak"]) == 0 for r in group])
    if not 0 < chosen.sum() < len(g):
        raise ValueError("expected mixed pair")
    h = operator(design(d), g)
    raw = d["gaia"]
    change = d["empirical"] - raw
    corrected = raw + change * chosen
    r0 = rms(h @ raw)
    flag = rms(h @ corrected)
    np.testing.assert_allclose(
        [r0, flag], [float(ref[k]) for k in ("released", "flag_rule")], rtol=1e-8, atol=1e-9
    )
    pos = {k: float(pair[k]) for k in ("east_mas", "north_mas", "east_rate", "north_rate")}
    z = projected(pos, d["t"], d["h"])[0]
    order = np.argsort(abs(z), kind="stable")
    select = order[: sum(chosen)]
    sep = np.zeros_like(chosen)
    sep[select] = True
    val = rms(h @ (raw + change * sep))
    tags = dict(sample=ref["sample"], rank=ref["rank"], primary_id=i)
    out = dict(
        **tags,
        n=len(g),
        k=sum(chosen),
        released=r0,
        flag_rule=flag,
        smallest_al=val,
        same_count_overlap=sum(sep & chosen)
    )
    rng = np.random.default_rng(410042 + int(i))
    for label, bins in (("any", [order]), ("quartile", np.array_split(order, 4))):
        masks, exact = matched(bins, chosen, rng)
        err = (raw + masks * change) @ h.T
        err = np.sqrt(np.mean(err * err, axis=1))
        for name, value in [
            ("n", len(err)),
            ("exhaustive", int(exact)),
            ("p05", np.percentile(err, 5)),
            ("p50", np.median(err)),
            ("p95", np.percentile(err, 95)),
            ("at_least_as_good", sum(err <= flag + 1.0e-10)),
            ("matched", sum(np.all(masks == chosen, axis=1))),
        ]:
            out[label + "_" + name] = value
    rows = []
    for omit in np.unique(g):
        mat = operator(design(d), g, g != omit)
        er, ef, ec = [rms(mat @ y) for y in (raw, corrected, d["empirical"])]
        rows.append(
            dict(
                **tags,
                omit=int(omit),
                released=er,
                flag_rule=ef,
                images=ec,
                ratio=ef / er,
                ratio_to_images=ef / ec
            )
        )
    ratios = np.array([r["ratio"] for r in rows])
    out.update(
        omit_min=min(ratios),
        omit_max=max(ratios),
        omit_beats_released=sum(ratios < 1 - 1.0e-9),
        omit_beats_images=sum(r["ratio_to_images"] < 1 - 1.0e-9 for r in rows),
        groups=len(ratios),
    )
    return out, rows


def run():
    flags = read("peak_flags.tsv")
    stats = read("peak_results.tsv")
    result = []
    deletions = []
    for label, prefix in (("south", ""), ("north", "north_")):
        visits = read(prefix + "pair_transits.tsv")
        pairs = {r["primary_id"]: r for r in read(prefix + "pair_selection.tsv")}
        for ref in stats:
            if ref["sample"] != label or ref["stratum"] != "mixed":
                continue
            i = ref["primary_id"]
            rows = [r for r in visits if r["primary_id"] == i]
            d = {
                k: np.array([float(r[k]) for r in rows])
                for k in rows[0]
                if k not in ("primary_id", "transit_id")
            }
            f = [r for r in flags if r["primary_id"] == i]
            np.testing.assert_array_equal(
                [r["transit_id"] for r in rows], [r["transit_id"] for r in f]
            )
            tab, checks = diagnostics(d, f, ref, pairs[i])
            result.append(tab)
            deletions.extend(checks)
            print(
                label,
                ref["rank"],
                np.round(
                    [
                        tab[k]
                        for k in (
                            "flag_rule",
                            "smallest_al",
                            "any_p50",
                            "quartile_p50",
                            "omit_min",
                            "omit_max",
                        )
                    ],
                    3,
                ),
                flush=True,
            )
    b.write_table(OUT / "flag_controls.tsv", result)
    b.write_table(OUT / "flag_omissions.tsv", deletions)


if __name__ == "__main__":
    run()
