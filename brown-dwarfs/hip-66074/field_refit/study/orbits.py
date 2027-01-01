"""Physical posterior quantiles and retrospective predictions with all images withheld."""
from pathlib import Path
import numpy as np
from scipy.special import softmax
from core import rows, save, key, LAWS, PHASES, MODELS, WEIGHTS, ROOT, logmean
from validation import FREE, TestBlock, allowed
from bridge import jackknife
from sample import quant
from observations import pair

UNITS = (
    "M_Jup",
    "M_Jup",
    "M_Jup",
    "fraction",
    "days",
    "unitless",
    "degrees",
    "mas",
    "fraction",
    "au",
    "au",
    "days",
    "M_Jup",
    "mas",
    "mas",
    "au",
    "unitless",
    "au",
    "au",
    "fraction",
    "pc",
)
assert len(UNITS) == len(FREE)
BINARY_ONLY = ("m2B", "qB", "PB", "eB", "incB", "photoB", "beta", "arelB", "a1B")
SUMMARY = ("q05", "q16", "q50", "q84", "q95")


def retained(row, full):
    seed = int(row["seed"])
    item = ROOT / "tmp" / "retained" / (str(seed) + ".npz")
    with np.load(item) as a:
        parts = {k: a[k] for k in FREE}
        w = a["w"]
        grid = a["grid0"]
        if row["phase"] == "full":
            grid += a["held"]
        idx = allowed(row["law"])
        prob = np.zeros(16)
        prob[idx] = w @ softmax(grid[:, idx], axis=1)
        assert abs(prob.sum() - 1.0) < 1.0e-9
        scan = np.stack([a["first"], a["second"]])
    with np.load(ROOT / "results" / row["name"] / f"gravity_{seed}.npz") as g:
        field = g["field"]
    resid = full.d["observations"][-56:, -1] - field
    assert resid.shape == (len(w), 56)
    mu = w @ resid
    second = (resid.T * w) @ resid + full.d["covariance"][0][-56:, -56:]
    return dict(
        seed=seed,
        w=w,
        logW=float(row["logW"]),
        scan=scan,
        prob=prob,
        mean=mu,
        second=second,
        parts=parts,
    )


def getmix(group, kind, omit=None):
    bands = ("short", "long") if kind == "combined" else (kind,)
    logz = []
    active = {}
    for band in bands:
        active[band] = [r for r in group[band] if r["seed"] != omit]
        logz.append(logmean([x["logW"] for x in active[band]]))
    weights = softmax(np.log(WEIGHTS) + logz) if len(bands) > 1 else np.ones(1)
    out = [(share / len(active[k]), r) for k, share in zip(bands, weights) for r in active[k]]
    assert abs(sum(a for a, r in out) - 1.0) < 1.0e-9
    return out


def expectation(mix, field):
    return sum(share * v[field] for share, v in mix)


def quantiles(tag, mix):
    w = np.concatenate([share * v["w"] for share, v in mix])
    assert abs(w.sum() - 1.0) < 1.0e-8
    for k, u in zip(FREE, UNITS):
        if tag["model"] == "single" and k in BINARY_ONLY:
            continue
        x = np.concatenate([v["parts"][k] for share, v in mix])
        out = quant(x, w)
        assert np.isfinite(out).all() and (np.diff(out) >= 0).all()
        yield dict(**tag, parameter=k, unit=u, **dict(zip(SUMMARY, out)))


def rms(a):
    return np.sqrt(np.mean(a * a))


def gaia(block, law, group, kind):
    tag = dict(law=law, model=kind)
    data = block.full.d
    obs = data["observations"][block.j]
    ids = np.asarray(data["ids"])[block.j]
    mix = getmix(group, kind)
    mu, second = expectation(mix, "scan")
    sigma = np.sqrt(second - mu ** 2)
    assert (sigma > 0.0).all()
    err = []
    for i, (x, tid, v, s) in enumerate(zip(obs, ids, mu, sigma)):
        err.append(
            dict(
                **tag,
                scan=i + 1,
                tid=tid,
                jd=data["ref"] + 365.25 * x[1],
                y=x[-1],
                predicted=x[-1] - v,
                residual=v,
                sd=s,
            )
        )
    tests = []
    for band in ("short", "long") if kind == "combined" else (kind,):
        trials = []
        for row in group[band]:
            z = getmix(group, kind, row["seed"])
            trials.append(rms(expectation(z, "scan")[0]))
        tests.append(trials)
    diag = dict(
        **tag,
        n=len(mu),
        rms=rms(mu),
        median_abs=np.median(abs(mu)),
        max_abs=np.max(abs(mu)),
        predictive_rms_width=rms(sigma),
        scale=jackknife(tests),
        delete_min=np.min(tests),
        delete_max=np.max(tests),
    )
    return err, diag


def images(tag, mix, full):
    """2D posterior predictive moments per field position. No independence assumed."""
    d = full.d
    mu = expectation(mix, "mean")
    cov = expectation(mix, "second") - np.outer(mu, mu)
    assert np.linalg.eigvalsh(cov).min() > 0.0
    a = d["observations"][-56:]
    for k in range(28):
        i = 2 * k
        sub = slice(i, i + 2)
        C = cov[sub, sub]
        r = mu[sub]
        sx, sy = np.sqrt(C.diagonal())
        norm = np.sqrt(r @ np.linalg.solve(C, r))
        t = d["tags"][i - 56]
        ident = d["ids"][i - 56][:-1]
        assert t == d["tags"][i + 1 - 56] and ident == d["ids"][i + 1 - 56][:-1]
        assert a[i, 1] == a[i + 1, 1]
        yield dict(
            **tag,
            image=k + 1,
            source=t,
            identifier=ident,
            jd=d["ref"] + 365.25 * a[i, 1],
            measured_e=a[i, -1],
            measured_n=a[i + 1, -1],
            predicted_e=a[i, -1] - r[0],
            predicted_n=a[i + 1, -1] - r[1],
            residual_e=r[0],
            residual_n=r[1],
            sd_e=sx,
            sd_n=sy,
            corr=C[0, 1] / (sx * sy),
            scaled_length=norm,
        )


def main():
    table = rows("fits")
    block = TestBlock()
    full = pair(block.full, False)
    q = []
    noise = []
    res = []
    diagnostic = []
    predict = []
    for law in LAWS:
        for phase in PHASES:
            data = {m: [retained(r, full) for r in table if key(r) == (law, phase, m)] for m in MODELS}
            assert all(len(t) == 4 for t in data.values())
            for m in MODELS + ("combined",):
                tag = dict(law=law, phase=phase, model=m)
                mix = getmix(data, m)
                q.extend(quantiles(tag, mix))
                rate = expectation(mix, "prob")
                noise.append(
                    dict(
                        **tag,
                        p_slow=rate[[9, 12, 15]].sum(),
                        **{f"p{k}": p for k, p in enumerate(rate)},
                    )
                )
                if phase == "training":
                    v, u = gaia(block, law, data, m)
                    res.extend(v)
                    diagnostic.append(u)
                else:
                    predict.extend(images(dict(law=law, model=m), mix, full))
            print("summarized", law, phase, flush=True)
    assert (
        len(q) == 300
        and len(noise) == 16
        and len(res) == 216
        and len(diagnostic) == 8
        and len(predict) == 224
    )
    for k, data in (
        ("orbits", q),
        ("error_weights", noise),
        ("scans", res),
        ("prediction", diagnostic),
        ("images", predict),
    ):
        save(k, data)


if __name__ == "__main__":
    main()
