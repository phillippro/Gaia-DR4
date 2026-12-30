"""Post hoc, tail-sensitive width test. All stars and central injections are paired."""
import paired as p
import argparse
import math
import numpy as np
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor

TAGS = ("tail", "tail_zero", "free")
Z = 1.96


def widths(stars):
    ans = {}
    for b in p.LABELS:
        group = [
            (int(v["region"]), float(v["offset"])) for v in stars.values() if v["band"] == b
        ]
        reg, offset = np.array(group).T
        for a in range(12):
            for k in range(a, 12):
                t = offset[(reg != a) & (reg != k)]
                m = float(np.median(t))
                width = float(np.sort(abs(t - m))[math.ceil(0.95 * (len(t) + 1)) - 1] / Z)
                ans[b, a, k] = [(m, width), (0.0, width), (0.0, np.inf)]
    return ans


def unmodified(task):
    sid, d, pred = task
    grid = p.Scan(d)
    comp = grid.components(d.y)
    scores = np.array([[grid.score(comp, m, w)[0].item() for m, w in row] for row in pred])
    return sid, scores


def inject(task):
    sid, d, models, cuts = task
    grid = p.Scan(d)
    period, amplitude, series = p.injections(sid, d, grid.scale)
    keep = p.annual(period)
    assert keep.sum() == p.NS
    comp = grid.components(series[:, keep])
    records = []
    for j, (m, w) in enumerate(models):
        score, peak = grid.score(comp, m, w)
        near = abs(peak / period[keep] - 1.0) <= 0.05
        records.append([int(sum(near & (score > cut[j]))) for cut in cuts])
    return sid, records


def run(jobs):
    assert (
        p.digest(p.HERE / "Width_check.md")
        == (p.HERE / "Width_check.sha256").read_text().split()[0]
    )
    stars, series = p.read_fields()
    fits = widths(stars)
    obs = {(r["source_id"], r["method"]): r for r in p.read(p.TARGET / "observed.tsv")}
    rec = {(r["source_id"], r["method"]): r for r in p.read(p.TARGET / "recovered.tsv")}

    def key(sid):
        r = stars[sid]
        return r["band"], int(r["region"])

    def setups():
        for sid, d in series.items():
            b, k = key(sid)
            yield sid, d, [fits[b, min(k, j), max(k, j)] for j in range(12)]

    scores = {}
    train = defaultdict(list)
    with ProcessPoolExecutor(max_workers=jobs) as pool:
        for sid, sc in pool.map(unmodified, setups(), chunksize=12):
            b, k = key(sid)
            scores[sid] = sc[k]
            for j in range(12):
                if k != j:
                    train[b, j].append(sc[j])
        cuts = {k: p.cuts(np.array(v)) for k, v in train.items()}
        print("Completed nested holdout scoring.", flush=True)

        def tasks():
            for sid, d in series.items():
                b, k = key(sid)
                yield sid, d, fits[b, k, k], cuts[b, k]

        out = []
        for i, (sid, counts) in enumerate(pool.map(inject, tasks(), chunksize=6), 1):
            if i % 200 == 0:
                print("Tested width", i, flush=True)
            b, k = key(sid)
            offset = float(stars[sid]["offset"])
            pred = fits[b, k, k]
            recorded = rec[sid, "free"]
            assert counts[-1] == [int(recorded[t]) for t in ("year", "year01", "year10")]
            assert abs(scores[sid][-1] - float(obs[sid, "free"]["score"])) < 1.0e-8
            for l, tag in enumerate(("05", "01", "10")):
                assert abs(cuts[b, k][l][-1] - float(obs[sid, "free"]["cut" + tag])) < 1.0e-8
            for j, tag in enumerate(TAGS[:2]):
                m, w = pred[j]
                v = obs[sid, ("calibrated", "zero")[j]]
                assert abs(float(v["m"]) - m) < 1.0e-8
                sd = float(v["sd"])
                out.append(
                    dict(
                        source_id=sid,
                        group=b,
                        G=v["G"],
                        region=k,
                        method=tag,
                        offset=offset,
                        mean=m,
                        width_MAD=sd,
                        width_tail=w,
                        ratio=w / sd,
                        inside_MAD=int(abs(offset - m) <= Z * sd),
                        inside_tail=int(abs(offset - m) <= Z * w),
                        score=scores[sid][j],
                        cut=cuts[b, k][0][j],
                        trigger=int(scores[sid][j] > cuts[b, k][0][j]),
                        year=counts[j][0],
                        year01=counts[j][1],
                        year10=counts[j][2],
                        free=counts[2][0],
                        primary=int(rec[sid, v["method"]]["year"]),
                    )
                )
    assert len(out) == 2 * len(stars)
    p.save(p.TARGET / "tail_stars.tsv", out)
    summary = []
    for group in p.LABELS + ["<4", "5+", "all"]:
        for tag in TAGS[:2]:
            selected = [
                x
                for x in out
                if x["method"] == tag
                and (
                    x["group"] == group
                    or group == "all"
                    or (group == "<4" and float(x["G"]) < 4)
                    or (group == "5+" and float(x["G"]) >= 5)
                )
            ]

            def col(t):
                return np.array([r[t] for r in selected])

            n = len(selected)
            d = (col("year") - col("free")) * 100 / p.NS
            omit = [float(d[col("region") != k].mean()) for k in range(12)]
            r = dict(
                group=group,
                method=tag,
                n=n,
                n_MAD=sum(col("inside_MAD")),
                n_tail=sum(col("inside_tail")),
                median_ratio=np.median(col("ratio")),
                mad_within_pct=100 * col("inside_MAD").mean(),
                tail_within_pct=100 * col("inside_tail").mean(),
                triggers=sum(col("trigger")),
                delete_min=min(omit),
                delete_max=max(omit),
                delta_pp=d.mean(),
            )
            for name in ["year", "year01", "year10", "free", "primary"]:
                r[name] = 100 * col(name).mean() / p.NS
            summary.append(r)
            if group == "<4":
                print(r)
    p.save(p.TARGET / "tail_summary.tsv", summary)


if __name__ == "__main__":
    arg = argparse.ArgumentParser(description=__doc__)
    arg.add_argument("--jobs", type=int, choices=range(1, 9), default=2)
    run(arg.parse_args().jobs)
