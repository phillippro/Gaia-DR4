"""Split-ensemble differential-evolution Metropolis sampling of the three conditional orbits."""
import argparse
import json
from pathlib import Path
import time
import numpy as np

from kepler_fit import Target, physical, transform, HD, TAU, TP0, TINNER, DAYS
from explore import spread, wrap

# Fixed synthetic choices for sensitivity fits. Use the same outer orbital priors.
MODES = {
    "joint": {},
    "gaia": dict(mode="gaia"),
    "rv": dict(mode="rv"),
    "nightly": dict(nightly=True),
    "wide_frame": dict(frame=0.1),
    "tight_frame": dict(frame=0.0),
    "no_field": dict(field=False),
    "no_activity": dict(activity=None),
    "secular": dict(secular=True),
    "updated": dict(hires="full"),
    "early": dict(hires="early"),
    "updated_rv": dict(hires="full", mode="rv"),
    "updated_gaia": dict(hires="full", mode="gaia"),
    "updated_nightly": dict(hires="full", nightly=True),
    "uncorrected": dict(hires="raw"),
    "updated_no_activity": dict(hires="full", activity=None),
    "broad_visit": dict(hires="full", extra=75.0),
    "broad_nightly": dict(hires="full", extra=75.0, nightly=True),
    "wide_orbit": dict(hires="full", frame=0.1),
    "bare_field": dict(hires="full", field=False),
    "small_frame": dict(hires="full", frame=0.0),
}


def initialize(t, rng, start, count):
    # Use a dispersed region around a previously located solution.
    d = spread(t)
    anchors = []
    for attempt in range(20):
        q = rng.normal(size=(count * 4, t.n)) * d * rng.uniform(0.08, 0.60, (count * 4, 1))
        if t.hd == 33636:
            q[:, 0] = 1.5 * q[:, 1] + 0.18 * q[:, 0]
        x = start + q
        y = t.density(x)
        good = y > t.density(start[None, :])[0] - 60.0
        anchors.extend(x[good])
        if len(anchors) >= count:
            return np.array(anchors[:count])
    raise RuntimeError("Failed to seed the ensemble")


def kernel(t, start, seed, n, burn, steps, thin):
    """Only draw differences from the complementary half of the ensemble.
    Each proposal conditional on that half has an equally likely reverse.
    The returned samples follow an untempered burn-in.
    """
    if n % 2 or n < 2 * (t.n + 1) or steps % thin:
        raise ValueError("Ensemble size/thinning")
    rng = np.random.default_rng(seed)
    x = initialize(t, rng, start, n)
    y = t.density(x)
    chain = np.empty((steps // thin, n, t.n + 1))
    k = n // 2
    angles = [2, 6] + ([13] if t.inner else [])
    indices = np.arange(n)
    stats = [0, 0]
    accepted = [0, 0]
    eps = 0.0008 * spread(t)
    for step in range(-burn, steps):
        rng.shuffle(indices)
        for half in (0, 1):
            draw = indices[half::2]
            other = x[indices[1 - half :: 2]]
            i = rng.integers(k, size=k)
            j = (i + rng.integers(1, k, size=k)) % k
            delta = other[i] - other[j]
            delta[:, angles] = (delta[:, angles] + np.pi) % TAU - np.pi
            # Full, orbit-only, or nuisance-only moves, all symmetric.
            blocks = rng.random(k)
            use = np.ones((k, t.n), bool)
            use[blocks < 0.2, 7:] = False
            use[(blocks >= 0.2) & (blocks < 0.38), :7] = False
            if t.inner:
                pick = (blocks >= 0.38) & (blocks < 0.50)
                use[pick, :11] = False
            scale = 2.38 / np.sqrt(2.0 * use.sum(1))
            mult = rng.random(k)
            scale[mult < 0.08] = 1.0
            scale[(mult >= 0.08) & (mult < 0.32)] *= 0.46
            jump = scale[:, None] * delta + rng.normal(size=delta.shape) * eps
            v = x[draw] + use * jump
            for a in angles:
                wrap(v, a, t.start[a])
            l = t.density(v)
            win = np.log(rng.random(k)) < l - y[draw]
            dst = draw[win]
            x[dst] = v[win]
            y[dst] = l[win]
            h = int(step >= 0)
            accepted[h] += len(dst)
            stats[h] += k
        if step >= 0 and (step + 1) % thin == 0:
            chain[step // thin, :, :-1] = x
            chain[step // thin, :, -1] = y
    return chain, np.divide(accepted, stats)


def sample(args):
    path = args.out
    path.mkdir(exist_ok=True, parents=True)
    initial = json.loads(args.starts.read_text())
    now = time.monotonic()
    for mode in args.modes:
        for hd in args.hd:
            if mode.endswith("no_activity") and hd != 68988:
                continue
            if mode.startswith("broad_") and hd != 26161:
                continue
            t = Target(hd, args.lib, **MODES[mode])
            # Three independent searches with both inclination signs allowed.
            seeds = sorted(
                [r for r in initial if r["hd"] == hd and r["side"] >= 0], key=lambda r: -r["l"]
            )
            if len(seeds) < 3:
                raise RuntimeError("Missing search results")
            for ix in range(args.offset, args.offset + args.reps):
                file = path / f"{mode}_{hd}_{ix}.npz"
                if file.exists():
                    raise FileExistsError(file)
                start = np.array(seeds[ix % len(seeds)]["x"])
                seed = [2026122406, hd, list(MODES).index(mode), ix]
                chain, accept = kernel(
                    t, start, seed, args.walkers, args.burn, args.steps, args.thin
                )
                tmp = file.with_suffix(".tmp.npz")
                np.savez(
                    tmp,
                    chain=chain,
                    accept=accept,
                    start=start,
                    seed=np.array(seed),
                    settings=[args.walkers, args.burn, args.steps, args.thin],
                )
                tmp.replace(file)
                p = physical(chain[:, :, :-1].reshape(-1, t.n))
                print(
                    mode,
                    hd,
                    ix,
                    "accept",
                    accept.round(3),
                    "max",
                    round(chain[:, :, -1].max(), 2),
                    "elapsed",
                    round(time.monotonic() - now, 1),
                    "days,e,K,cosi",
                    flush=True,
                )
                print(np.percentile(p[:, [0, 1, 4, 5]], [16, 50, 84], axis=0).round(4), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--hd", nargs="+", type=int, choices=HD, default=list(HD))
    p.add_argument("--lib", type=Path, required=True)
    p.add_argument("--modes", nargs="+", choices=list(MODES), default=["joint"])
    p.add_argument("--starts", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    for k, n in (
        ("offset", 0),
        ("reps", 3),
        ("walkers", 48),
        ("burn", 1200),
        ("steps", 3600),
        ("thin", 6),
    ):
        p.add_argument("--" + k, type=int, default=n)
    sample(p.parse_args())
