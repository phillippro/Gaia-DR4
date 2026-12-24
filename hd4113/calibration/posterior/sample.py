"""Independent red/blue differential evolution ensembles, including circular proposals."""
import argparse
import json
import time
from pathlib import Path

import numpy as np

from model import DIR, Model, data, seed, NAMES

STEP = np.array(
    [
        0.04,
        0.18,
        0.003,
        0.026,
        2.0,
        0.17,
        0.40,
        0.15,
        0.007,
        1.0,
        0.07,
        0.10,
        0.10,
        3,
        0.048,
        0.6,
        2.0,
        1.8,
        1.0,
        0.4,
        0.35,
        0.5,
        0.45,
        5.0,
    ]
)
BLOCKS = [
    np.arange(24),
    np.arange(7),
    np.arange(7, 15),
    np.arange(15, 24),
    np.arange(5, 7),
    np.arange(5),
    np.arange(7, 14),
    np.arange(5, 15),
]
PROB = [0.34, 0.1, 0.18, 0.11, 0.09, 0.06, 0.05, 0.07]


def wrap(p):
    p[:, [3, 6, 8]] = (p[:, [3, 6, 8]] + np.pi) % (2 * np.pi) - np.pi
    p[:, 15:] = abs(p[:, 15:])
    p[:, 5] = 1 - abs((p[:, 5] + 1) % 4 - 2)
    return p


def start(model, rng, n, index):
    ref = seed()
    x = np.tile(ref, (n, 1))
    x += rng.normal(size=x.shape) * STEP * 0.35
    # Include broad inner orientations, both poles and a range of outer energies.
    x[:, 5] = rng.uniform(-0.95, 0.95, n)
    x[:, 6] = rng.normal(0, 0.7, n)
    x[: n // 5, 6] += np.pi
    x[:, 11] += rng.normal(0, 0.09, n)
    x[:, 10] -= 0.13 * (index % 4) / 3
    x[:, 12] += rng.normal(0, 0.08, n)
    x = wrap(x)
    bad = ~np.isfinite(model(x))
    while bad.any():
        x[bad] = wrap(ref + rng.normal(size=(bad.sum(), len(ref))) * STEP * 0.25)
        bad = ~np.isfinite(model(x))
    return x


def proposal(x, others, rng):
    n, dim = x.shape
    a = rng.integers(n, size=n)
    b = (a + rng.integers(1, n, size=n)) % n
    step = others[a] - others[b]
    # Shortest angular difference. The ordered pair is equally likely in reverse.
    step[:, [3, 6, 8]] = (step[:, [3, 6, 8]] + np.pi) % (2 * np.pi) - np.pi
    mask = np.zeros_like(x, dtype=bool)
    choice = rng.choice(len(BLOCKS), size=n, p=PROB)
    blocks = BLOCKS if dim == 24 else [np.arange(dim), BLOCKS[1], BLOCKS[2], np.arange(15,dim), *BLOCKS[4:]]
    for k, block in enumerate(blocks):
        mask[np.ix_(choice == k, block)] = True
    gamma = 2.38 / np.sqrt(2 * mask.sum(axis=1))
    gamma[rng.random(n) < 0.12] = 1.0
    step *= gamma[:, None] * rng.uniform(0.8, 1.2, (n, 1))
    scale = STEP if dim == 24 else np.r_[STEP[:15],np.ones(dim-18),.45,5.,6.]
    step += rng.normal(size=x.shape) * scale * 0.002
    y = x + step * mask
    # Reflection of an individual coordinate would break symmetry for a
    # correlated proposal. Reject nonperiodic boundary crossings instead.
    y[:, [3, 6, 8]] = (y[:, [3, 6, 8]] + np.pi) % (2 * np.pi) - np.pi
    move = rng.random(n)
    flip = move < 0.025
    y[flip] = x[flip]
    y[flip, 5] *= -1
    jump = (move >= 0.025) & (move < 0.045)
    y[jump] = x[jump]
    y[jump, 6] = (y[jump, 6] % (2 * np.pi)) - np.pi
    return y


def run(model, folder, index, n=48, chunks=12, size=1000, thin=5, initialize=start):
    rng = np.random.default_rng(411300 + index)
    folder.mkdir(exist_ok=True, parents=True)
    path = folder / f"chain{index}"
    path.mkdir(exist_ok=True)
    t = time.monotonic()
    for chunk in range(chunks):
        filename = path / f"{chunk:03d}.npz"
        if filename.exists():
            with np.load(filename) as z:
                x = z["p"][-1].copy()
                lp = z["lp"][-1].copy()
                rng.bit_generator.state = json.loads(str(z["state"]))
            continue
        if chunk == 0:
            x = initialize(model, rng, n, index)
            lp = model(x)
        dim=18+model.nr+2*getattr(model,"rv_gp",False) if getattr(model,"variable_rv",False) else 24
        if getattr(model,"rv_df",None) is not None:dim+=model.nr
        assert x.shape == (n, dim) and np.isfinite(lp).all()
        if size % thin or n % 2:
            raise ValueError("Require an even population and integer saved steps")
        chain = []
        scores = []
        accepted = 0
        for iteration in range(size):
            halves = rng.permutation(n).reshape(2, -1)
            for ind, other in (halves, halves[::-1]):
                cand = proposal(x[ind], x[other], rng)
                v = model(cand)
                use = np.log(rng.random(len(v))) < v - lp[ind]
                x[ind[use]] = cand[use]
                lp[ind[use]] = v[use]
                accepted += use.sum()
            if (iteration + 1) % thin == 0:
                chain.append(x.copy())
                scores.append(lp.copy())
        temp = path / "partial.npz"
        np.savez(
            temp,
            p=chain,
            lp=scores,
            state=json.dumps(rng.bit_generator.state),
            accept=accepted / (size * n),
        )
        temp.replace(filename)
        print(
            index,
            chunk,
            round(time.monotonic() - t, 1),
            round(accepted / (size * n), 3),
            np.percentile(lp, [0, 50, 100]).round(2),
            np.median(x, axis=0)[[5, 9, 10, 13, 14, -2, -1]].round(3),
            flush=True,
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("index", type=int)
    parser.add_argument(
        "--case", choices=["shared", "independent", "raw", "nohip", "wide"], default="shared"
    )
    parser.add_argument("--chunks", type=int, default=12)
    parser.add_argument("--folder", type=Path, default=DIR)
    args = parser.parse_args()
    folder = args.folder / args.case
    folder.mkdir(exist_ok=True, parents=True)
    model = Model(
        data(frame="raw" if args.case == "raw" else "local"),
        shared=args.case != "independent",
        hip=args.case != "nohip",
        inflate=4 if args.case == "wide" else 1,
    )
    metadata = dict(case=args.case, names=NAMES, data=model.meta)
    record = folder / f"input{args.index}.json"
    if record.exists() and json.loads(record.read_text()) != metadata:
        raise ValueError("Data or configuration changed. Use a fresh folder.")
    record.write_text(json.dumps(metadata, indent=2) + "\n")
    run(model, folder, args.index, chunks=args.chunks)
