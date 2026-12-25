"""Importance integrals for the five outer-orbit fits, from independently trained proposals."""
import argparse
from five_model import ADDED, NIGHTLY
from pathlib import Path
import time
import numpy as np
from scipy.special import logsumexp
from scipy.stats import genpareto
from five_model import INPUT, HD, HOST, MODES, System, TAU, derive
from search import center_on
from posterior import quant, write, read
from importance import em, mixture_draw, systematic
from orbit_checks import sensitivity


def proposal(s, q, seed, k):
    rng = np.random.default_rng(seed)
    x = q[:, :, :-1].reshape(-1, s.n).copy()
    mid = np.zeros(s.n)
    mid[s.angles] = np.angle(np.mean(np.exp(1j * x[:, s.angles]), axis=0))
    center_on(x, mid, s.angles)
    inds = rng.choice(len(x), size=min(14336, len(x)), replace=False)
    return mid, em(x[inds], k, rng)


def summation(s, tag, run, n, setup, seed):
    rng = np.random.default_rng(seed)
    mid, mix = setup
    pieces = []
    logs = []
    # Limit scratch memory while resolving long-period, non-Gaussian tails.
    limit = 65536 if n > 131072 else n
    for first in range(0, n, limit):
        x, logq = mixture_draw(mix, min(limit, n - first), rng)
        ok = (abs(x[:, s.angles] - mid[s.angles]) < np.pi).all(axis=1)
        with np.errstate(over="ignore", under="ignore"):
            val = s.density(x[ok])
        logw = val - logq[ok]
        keep = np.isfinite(logw)
        pieces.append(s.decode(x[ok][keep])[0])
        logs.append(logw[keep])
    p = np.vstack(pieces)
    logw = np.concatenate(logs)
    del pieces, logs, x
    norm = logsumexp(logw)
    w = np.exp(logw - norm)
    prior = HOST[s.hd]
    host = rng.normal(*prior, len(p))
    assert np.min(host) > 0.05
    v = derive(p, host)
    v["e"] = p[:, 1]
    ordered = np.sort(w)
    m = int(min(0.2 * len(w), 3.0 * np.sqrt(len(w))))
    if not ordered[-m - 1] > 0.0:
        raise ValueError("Check weight tails")
    excess = ordered[-m:] / ordered[-m - 1] - 1.0
    shape = genpareto.fit(excess, floc=0.0)[0]
    head = dict(
        hd=s.hd,
        mode=tag,
        run=run,
        n=n,
        valid=len(p),
        ess=1.0 / (w @ w),
        shape=shape,
        log_int=norm - np.log(n),
        components=len(mix[0]),
    )
    row = sensitivity(p, v, w, "reference", head)
    return row, p, w


def run(args):
    a = []
    now = time.monotonic()
    args.out.mkdir(exist_ok=True, parents=True)
    for tag in args.modes:
        for hd in args.hd:
            if tag in ("no_binary", "slow_binary", "fast_binary") and hd != 142:
                continue
            if tag == "gaps" and hd != 72659:
                continue
            if tag == "nightly" and hd not in NIGHTLY:
                continue
            if tag == "no_short" and hd not in (142, 204313):
                continue
            s = System(hd, args.lib, **MODES[tag])
            q, _ = read(args.folder, tag, hd)
            data = {}
            for ix, x in enumerate(q):
                mode_id = list(MODES).index(tag)
                k = args.k or (36 if hd in (204313, 72659) else 12)
                n = args.n or (524288 if hd in (204313, 72659) else 65536)
                setup = proposal(s, x, [2026122422, hd, mode_id, ix], k)
                row, p, w = summation(s, tag, ix, n, setup, [2026122423, hd, mode_id, ix])
                rng = np.random.default_rng([2026122424, hd, ix])
                idx = systematic(w, 8192, rng)
                data["s" + str(ix)] = p[rng.permutation(idx)]
                a.append(row)
                print(
                    tag,
                    hd,
                    ix,
                    "ESS max wt, shape, log integral, years, e, m, box",
                    np.round(
                        [
                            row[z]
                            for z in [
                                "ess",
                                "largest",
                                "shape",
                                "log_int",
                                "period_yr_p50",
                                "e_p50",
                                "mj_p50",
                                "in_both",
                            ]
                        ],
                        5,
                    ),
                    "elapsed",
                    round(time.monotonic() - now, 1),
                    flush=True,
                )
            np.savez_compressed(args.out / ("draws_" + tag + "_" + str(hd) + ".npz"), **data)
            write(a, "importance", args.out)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--folder", type=Path, default=INPUT / "chains")
    p.add_argument("--hd", type=int, choices=HD + ADDED, nargs="+", default=HD)
    p.add_argument("--modes", nargs="+", default=["joint"], choices=MODES)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--k", type=int)
    p.add_argument("--n", type=int)
    run(p.parse_args())
