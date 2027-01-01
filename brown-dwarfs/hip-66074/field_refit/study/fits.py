"""Fit each no-field model and integrate every retained state with mutual gravity."""
import argparse, contextlib, json, time, sys
from pathlib import Path
import numpy as np
from core import ROOT, check_inputs, jobs, key, setup, save_npz, save, ess
from observations import pair, calendar, split_prediction, ratio_test, isolation, schedule
from posterior import Draws, getfile
from direct import predict, proposal_predictions
import sample

TOL = 1.0e-7


def specification(job):
    return {k: job[k] for k in ("name", "seed", "n", "sweeps", "reps", "eff")}


def check_draws(d, job):
    assert all(d.info[k] == v for k, v in specification(job).items())
    assert {k: v for k, v in d.opt.items() if k != "threads"} == setup(key(job))
    assert d.n * d.r == len(d.w) and d.u.shape == (d.n, d.post.ndim)
    assert d.post.light == "free" and d.post.bmass == "standard" and d.post.masscap == 999.0
    assert (
        d.post.slow_only == (job["law"] == "S")
        and d.post.na
        and bool(d.post.nb) == (job["model"] != "single")
    )
    assert d.post.mod.n == d.post.mod.d["gaian"] == (138 if job["phase"] == "training" else 165)
    assert np.isfinite(d.u).all() and np.min(d.w) >= 0 and abs(d.w.sum() - 1) < 1.0e-8
    assert np.isfinite(d.info["logZ"])


def prepared(d):
    idx = d.indices[d.w > 0]
    mod, p, r, w = d.get(idx)
    b = r[:, 47:58].copy()
    base = r[:, 0] - r[:, 5]
    assert np.all((p[:, 1] >= 45.0) & (p[:, 1] <= 90.0))
    assert np.all(p[:, 19] == p[:, 28])
    if d.post.slow_only:
        assert np.isin(p[:, 27], [9, 12, 15]).all()
    if d.post.nb:
        low, high = (500.0, 2000.0) if d.post.bsearch == "gshort" else (2000.0, 7000.0)
        assert ((p[:, 12] >= low) & (p[:, 12] <= high)).all()
        assert np.all(p[:, 18] >= 0.02 * p[:, 1]) and np.all(p[:, 18] <= p[:, 1])
        assert np.all(p[:, 19] >= 0) and np.all(p[:, 19] <= p[:, 18] / (p[:, 1] + p[:, 18]))
    else:
        assert np.all(p[:, 18] == 0.0)
    return idx, mod, p, r, b, base


def controls(m, full, p, b, pred, field, late, timing):
    complete, use, held = timing
    a = np.c_[pred[:, : m.n], field, pred[:, m.n :]]
    ll = m.run(p, b, 3, over=pred)
    metrics = {}
    for label, mod, eps in (
        ("native", complete, TOL),
        ("removed", m, TOL),
        ("tight", calendar(complete), TOL * 0.01),
    ):
        y, _ = predict(mod, p, b, eps)
        if label != "removed":
            v, f = split_prediction(m, full, y[:, use])
            metrics[label + "_late_mas"] = np.max(abs(y[:, held] - late), initial=0.0)
            metrics[label + "_field_mas"] = np.max(abs(f - field))
        else:
            v = y
        metrics[label + "_gaia_mas"] = np.max(abs(v[:, : m.n] - pred[:, : m.n]))
        metrics[label + "_rv_ms"] = np.max(abs(v[:, m.n :] - pred[:, m.n :]))
        metrics[label + "_ln"] = np.max(abs(m.run(p, b, 3, over=v) - ll))
        assert metrics[label + "_ln"] < 0.01 and metrics[label + "_gaia_mas"] < 0.001, metrics
        if label == "native":
            np.testing.assert_allclose(y[:, use], a, atol=1.0e-7, rtol=0.0)
            np.testing.assert_allclose(y[:, held], late, atol=1.0e-7, rtol=0.0)
    metrics["density_ln"] = ratio_test(m, full, p, b, a)
    return metrics


def integrate(d, chunk=256):
    t = time.monotonic()
    idx, m, p, r, b, base = prepared(d)
    ref = proposal_predictions(m, p, b)
    np.testing.assert_allclose(m.run(p, b, 2), base, rtol=1.0e-10, atol=1.0e-7)
    np.testing.assert_allclose(m.run(p, b, 3, over=ref), base, rtol=1.0e-10, atol=1.0e-7)
    full = pair(m, d.opt["early_b"])
    timing = schedule(full)
    complete, use, held = timing
    cal = calendar(complete)
    predictions = []
    errors = []
    for i in range(0, len(idx), chunk):
        y, e = predict(cal, p[i : i + chunk], b[i : i + chunk], TOL)
        errors.append(e)
        predictions.append(y)
        print(
            "integrated",
            min(i + chunk, len(idx)),
            len(idx),
            round(time.monotonic() - t, 2),
            "s",
            flush=True,
        )
    err = np.vstack(errors)
    y = np.vstack(predictions)
    pred, field = split_prediction(m, full, y[:, use])
    late = y[:, held]
    l, v, _ = m.run(p, b, 3, aux=True, over=pred)
    delta = l - base
    diff = abs(ref - pred)
    stat = np.c_[
        delta, diff[:, : m.n].max(1), diff[:, m.n :].max(1), v[:, 2] - r[:, 2], v[:, 3] - r[:, 3]
    ]
    np.testing.assert_allclose(stat[:, 0], stat[:, 3] + stat[:, 4], rtol=0.0, atol=2.0e-8)
    dz, w, neff = d.weight(idx, stat)
    sel = np.unique(np.r_[0, 1, 2, np.argmax(abs(stat), axis=0), np.argmax(err, axis=0), np.argmax(w)])
    met = controls(m, full, p[sel], b[sel], pred[sel], field[sel], late[sel], timing)
    difference = pred - ref
    # Store lossless corrections to the independently reproducible reference.
    exceptional = np.flatnonzero((ref + difference) != pred)
    corrected = pred.ravel()[exceptional]
    print("independent checks", met, flush=True)
    print("logZ", d.info["logZ"] + dz, "shift", dz, "ESS", neff, flush=True)
    save_npz(
        d.directfile,
        idx=idx,
        stat=stat,
        pred=pred[sel],
        check_rows=sel,
        error=err,
        tol=TOL,
        field=field,
        late=late,
        difference=difference,
        exceptional=exceptional,
        corrected=corrected,
    )


def status(d):
    with np.load(d.directfile) as a:
        j = a["idx"]
        stat = a["stat"]
        e = a["error"]
        sel = a["check_rows"]
        pr = a["pred"]
        field = a["field"]
        late = a["late"]
        difference = a["difference"]
        ex = a["exceptional"]
        corrected = a["corrected"]
        assert late.shape == (len(j), 165 - d.post.mod.n) and difference.shape == (
            len(j),
            d.post.mod.n + 136,
        )
        assert (
            ex.shape == corrected.shape
            and np.isfinite(late).all()
            and np.isfinite(difference).all()
            and np.isfinite(corrected).all()
        )
        assert float(a["tol"]) == TOL and np.all(e[:, 0] >= 0.0)
    assert (
        np.isfinite(stat).all()
        and np.isfinite(e).all()
        and np.isfinite(pr).all()
        and np.isfinite(field).all()
    )
    assert stat.shape == (len(j), 5) and e.shape == (len(j), 4) and field.shape == (len(j), 56)
    assert pr.shape == (len(sel), d.post.mod.n + 136)
    dz, w, neff = d.weight(j, stat)
    expect = np.unique(
        np.r_[0, 1, 2, np.argmax(abs(stat), axis=0), np.argmax(e, axis=0), np.argmax(w)]
    )
    np.testing.assert_array_equal(sel, expect)
    assert np.all(w > 0.0) and np.isfinite(dz)
    parent_ess, peak = ess(j // d.r, w)
    with np.load(d.file) as a:
        parent = a["roots"][j // d.r]
        assert min(parent) >= 0 and max(parent) < d.n
    root_ess, peak_root = ess(parent, w)
    return dict(
        n_used=len(w),
        logW=d.info["logZ"] + dz,
        log_correction=dz,
        draw_ess=neff,
        parent_ess=parent_ess,
        peak=peak,
        root_ess=root_ess,
        peak_root=peak_root,
    )


def execute(job, threads):
    name = job["name"]
    seed = job["seed"]
    file = getfile(name, seed)
    print("starting", name, seed, flush=True)
    if not file.exists():
        assert not file.with_name(f"gravity_{seed}.npz").exists()
    log = ROOT / "logs" / f"{name}_{seed}.log"
    log.parent.mkdir(parents=True, exist_ok=True)
    with log.open("a") as stream, contextlib.redirect_stdout(stream):
        if not file.exists():
            sample.run(**specification(job), threads=threads, **setup(key(job)))
        d = Draws(file, threads)
        check_draws(d, job)
        if not d.directfile.exists():
            integrate(d)
        info = status(d)
    print(
        "verified complete",
        name,
        seed,
        info["n_used"],
        round(info["logW"], 6),
        round(info["parent_ess"], 2),
        flush=True,
    )
    return info


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--threads", type=int, default=4)
    ap.add_argument("--seeds", type=int, nargs="+")
    ap.add_argument("--isolation", action="store_true")
    args = ap.parse_args()
    assert args.threads > 0
    check_inputs()
    seq = list(jobs())
    assert len({job["seed"] for job in seq}) == 48 and len({job["name"] for job in seq}) == 12
    if args.isolation:
        info = list(isolation())
        assert len(info) == 32
        save("isolation", info)
        print("No field reads in 12 models, checked 32 Gaia-only coordinate maps")
        return
    if args.seeds:
        assert set(args.seeds) <= {job["seed"] for job in seq}
        seq = [j for j in seq if j["seed"] in args.seeds]
    counts = [execute(job, args.threads) for job in seq]
    print("Complete", len(counts), "retained", sum(r["n_used"] for r in counts))


if __name__ == "__main__":
    main()
