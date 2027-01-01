"""Recover the 47 endpoints that use all fields from the two pinned scientific archives."""
import argparse, hashlib, tempfile, zipfile
from pathlib import Path
import numpy as np
from scipy.special import logsumexp
from core import (
    CASES,
    ROOT,
    REFERENCE,
    check_inputs,
    previous,
    key,
    save,
    read,
    setup,
    sha,
    save_npz,
    frozen_path,
)
from observations import density
from direct import proposal_predictions, predict
from posterior import Draws

ARCHIVES = {
    "U": ("Gaia_BD_period_check", "cf2b2fc121b09630c31582084585645c3107071afb257e68184deb83ecc81268"),
    "S": (
        "Gaia_BD_calibration_check",
        "abaaedc2cb04b05ea7fffa85d5de67b9c85331e0aa3d724cea81ffcfb5b1d9dc",
    ),
}


def extract(src, dest):
    for law, (name, h) in ARCHIVES.items():
        f = src / (name + ".zip")
        assert sha(f) == h
        with zipfile.ZipFile(f) as z:
            ledger = {
                k: s
                for s, k in (
                    r.split("  ", 1) for r in z.read(name + "/MANIFEST.sha256").decode().splitlines()
                )
            }
            if law == "S":
                for r in read(REFERENCE / "inputs.csv"):
                    assert r["archive"] == f.name and ledger[r["member"]] == r["original_sha256"]
            for row in previous():
                if row["law"] != law:
                    continue
                for label in ("posterior", "gravity"):
                    k = "results/" + row["name"] + "/" + label + "_" + str(row["seed"]) + ".npz"
                    buf = z.read(name + "/" + k)
                    assert hashlib.sha256(buf).hexdigest() == ledger[k]
                    path = dest / k
                    path.parent.mkdir(exist_ok=True, parents=True)
                    path.write_bytes(buf)


def recover(row, folder, threads, ref):
    seed = row["seed"]
    path = folder / "results" / row["name"] / f"posterior_{seed}.npz"
    d = Draws(path, threads)
    assert d.name == row["name"] and d.seed == seed
    default = dict(early_b=False, inner="AB", slow_only=False, bsearch="wide", omit_field=False)
    cfg = {**default, **{k: v for k, v in d.opt.items() if k != "threads"}}
    assert cfg == dict(setup(key(row)), omit_field=False), cfg
    idx, stat, stored, err = d.direct()
    dz, w, neff = d.weight(idx, stat)
    assert abs(d.info["logZ"] + dz - row["logW"]) < 1.0e-8 and len(w) == row["count"]
    assert (w > 0).all()
    mod, p, r, _ = d.get(idx)
    assert mod.n == mod.d["gaian"] + 56 and mod.nr == 136
    assert np.array_equal(p[:, 19], p[:, 28])
    b = r[:, 47:58].copy()
    pred = proposal_predictions(mod, p, b)[:, : mod.n]
    eps = stat[:, 1] + 1.0e-7
    assert (eps >= 1.0e-7).all()
    val, bound = density(mod, pred[:, -56:], eps)
    with np.load(d.directfile) as a:
        assert float(a["tol"]) == 1.0e-7
        sel = a["check_rows"]
    y, _ = predict(mod, p[sel], b[sel], 1.0e-7)
    np.testing.assert_allclose(y, stored, rtol=0.0, atol=1.0e-6)
    direct_e = np.abs(y[:, : mod.n] - pred[sel]).max(axis=1)
    np.testing.assert_allclose(direct_e, stat[sel, 1], rtol=0.0, atol=1.0e-7)
    ex, _ = density(mod, y[:, : mod.n][:, -56:])
    ed = np.abs(ex - val[sel])
    assert (ed <= bound[sel]).all()
    parent = idx // d.r
    diff = []
    for j, case in enumerate(CASES):
        r0 = ref[seed, case]
        assert r0["name"] == row["name"] and r0["law"] == row["law"] and int(r0["n"]) == len(w)
        score = np.log(w) + val[:, j] - val[:, 0]
        log = logsumexp(score)
        v = np.bincount(parent, weights=np.exp(score - log))
        diff.append(abs(log - float(r0["value"])))
        np.testing.assert_allclose(
            [1.0 / (v @ v), v.max()], [float(r0["ess"]), float(r0["peak"])], rtol=1.0e-9, atol=1.0e-10
        )
    assert max(diff) < 1.0e-8
    save_npz(frozen_path(row), w=w, parent=parent, value=val, bound=bound)
    return dict(
        **row,
        posterior=sha(d.file),
        gravity=sha(d.directfile),
        n_checked=len(sel),
        max_ln_error=ed.max(),
        max_ln_bound=bound.max(),
        vs_previous=max(diff),
    )


def references():
    f = REFERENCE / "field_runs.csv"
    assert sha(f) == "33f3af1e76750321f849843d9e6ca247ce6c3bf885f348362517467d4ad02541"
    ref = {(int(x["seed"]), x["case"]): x for x in read(f)}
    assert len(ref) == 329
    return ref


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("source", type=Path)
    ap.add_argument("--threads", type=int, default=1)
    args = ap.parse_args()
    check_inputs()
    ref = references()
    seen = []
    with tempfile.TemporaryDirectory(dir=ROOT / "tmp") as tmp:
        extract(args.source, Path(tmp))
        for r in previous():
            info = recover(r, Path(tmp), args.threads, ref)
            seen.append(info)
            print(
                "checked original", len(seen), r["name"], r["seed"], info["max_ln_bound"], flush=True
            )
    save("original", seen)
    print("Recovered", len(seen), sum(v["count"] for v in seen), "states")


if __name__ == "__main__":
    main()
