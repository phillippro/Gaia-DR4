"""Two-sided comparisons for adding images, late Gaia scans and changing the error prior."""
import itertools, math
import numpy as np
from scipy.special import logsumexp
from core import ROOT, CONSTANT, KEYS, LAWS, PHASES, MODELS, CASES, rows, key, save, frozen_path
from bridge import infer, Run

HALF = 0.5 * math.log(2.0 * math.pi)


def comparisons():
    for k in KEYS:
        yield "field", k, k, CONSTANT
    for law, m in itertools.product(LAWS, MODELS):
        yield "late", (law, "training", m), (law, "full", m), 27 * HALF
    for ph, m in itertools.product(PHASES, MODELS):
        yield "error", ("U", ph, m), ("S", ph, m), 0.0


def edge_id(label, a, b):
    assert a[2] == b[2]
    return dict(
        edge=label,
        law=a[0] if a[0] == b[0] else "both",
        phase=a[1] if a[1] == b[1] else "both",
        model=a[2],
    )


def marginal(grid, law):
    if law == "S":
        grid = grid[:, [9, 12, 15]]
    else:
        assert law == "U"
    return logsumexp(grid, axis=1) - math.log(grid.shape[1])


def load(data, selected, kind, original=False):
    runs = []
    for r in data:
        if key(r) != selected:
            continue
        seed = int(r["seed"])
        f = frozen_path(r) if original else ROOT / "tmp" / "retained" / f"{seed}.npz"
        with np.load(f) as a:
            w = a["w"]
            parent = a["parent"]
            assert len(w) == int(r["count" if original else "n_used"])
            if kind == "field":
                val = a["value"]
                bnd = a["bound"] if original else np.zeros_like(val)
                assert val.shape == (len(w), 7) and not val[:, -1].any()
            else:
                assert not original
                g = a["grid0"]
                h = a["held"]
                assert g.shape == h.shape == (len(w), 16)
                if kind == "late":
                    v = marginal(g + h, r["law"]) - marginal(g, r["law"])
                else:
                    assert kind == "error"
                    grid = g + h if r["phase"] == "full" else g
                    v = marginal(grid, "S") - marginal(grid, "U")
                    assert max(v) <= math.log(16.0 / 3.0) + 1.0e-8
                val = v[:, None]
                bnd = np.zeros_like(val)
            runs.append(Run(seed, float(r["logW"]), w, parent, val, bnd))
    assert len(runs) == (3 if original and selected == ("U", "full", "single") else 4)
    return runs


def project(z):
    return {k: z[k] for k in ("za", "zb", "direct", "bridge", "difference", "forward", "backward")}


def main():
    prev = rows("original")
    data = rows("fits")
    assert len(prev) == 47 and len(data) == 48 and len(set(int(r["seed"]) for r in prev + data)) == 95
    edges = []
    targets = []
    drops = []
    pairs = []
    changes = []
    tests = []
    for label, a, b, constant in comparisons():
        tag = edge_id(label, a, b)
        field = label == "field"
        A = load(data, a, label)
        B = load(prev if field else data, b, label, field)
        z, t, del_rows, pair_rows = infer(A, B, constant, field)
        edges.append(dict(**tag, na=len(A), nb=len(B), constant=constant, **z))
        for case, item in t.items():
            targets.append(dict(**tag, case=case, **item))
        for i, s, v, m in del_rows:
            drops.append(dict(**tag, removed="A" if i == 0 else "B", seed=s, **project(v)))
            for case, item in m.items():
                changes.append(
                    dict(**tag, case=case, seed=s, ratio=item["ratio"], change=item["change"])
                )
        for s, h, v, m in pair_rows:
            pairs.append(dict(**tag, seed_a=s, seed_b=h, **v))
            for case, item in m.items():
                tests.append(dict(**tag, case=case, seed_a=s, seed_b=h, **item))
        print(
            label,
            *a,
            round(z["direct"], 4),
            round(z["bridge"], 4),
            round(z["min_ess"], 1),
            round(z["max_peak"], 4),
            z["support"],
            flush=True,
        )
    assert len(edges) == 24 and len(targets) == 84 and len(pairs) == 380 and len(drops) == 191
    assert len(tests) == 188 * 7 and len(changes) == 95 * 7
    for name, values in (
        ("bridges", edges),
        ("ratios", targets),
        ("bridge_pairs", pairs),
        ("ratio_pairs", tests),
        ("bridge_deletions", drops),
        ("ratio_deletions", changes),
    ):
        save(name, values)


if __name__ == "__main__":
    main()
