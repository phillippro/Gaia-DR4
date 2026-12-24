"""Independent orbit-resolving checks of selected and random trajectories."""
from concurrent.futures import ThreadPoolExecutor
import argparse
import json
import time
import numpy as np
import rebound
from secular import OUT, load, parameters, take, subset, integrate
from orbits import simulate, add_pn, check_conversion


def examples(case):
    d = load(case)
    with np.load(OUT / (case + "_past.npz")) as r:
        # Select one early, nearly circular ancestor, a typical draw in
        # today's geometry, and a rapid close passage. No definition uses
        # the direct calculation, and these are not a random sample.
        idx = r["idx"]
        cold = idx[(r["t05"] > 0) & (r["t05"] < 120000) & (r["duration"] > 9999999)]
        close = idx[(r["duration"] < 130000) & (r["duration"] > 35000)]
        typical = idx[r["duration"] > 9999999]

    def score(candidates):
        return sum(
            ((d[k][candidates] - np.median(d[k])) / np.std(d[k])) ** 2
            for k in ["P_C", "e_C", "mutual", "i_b", "m_C", "i_C", "star", "omega_b"]
        )

    return {
        k: int(v[np.argmin(score(v))])
        for k, v in [("cold", cold), ("typical", typical), ("close", close)]
    }


def mutual(o):
    a, b = o
    x = np.cos(a.inc) * np.cos(b.inc) + np.sin(a.inc) * np.sin(b.inc) * np.cos(a.Omega - b.Omega)
    return np.rad2deg(np.arccos(np.clip(x, -1, 1)))


def direct(d, years, step, dt=None):
    # IAS15 with an inner relativistic correction, or Newtonian WHFast.
    sim = simulate(d, integrator="ias15" if dt is None else "whfast", dt=dt)
    if dt is None:
        add_pn(sim)
    table = []
    eng = sim.energy()
    for epoch in np.arange(0.0, years + step / 2, step):
        if epoch > 0:
            sim.integrate(-epoch, exact_finish_time=int(dt is None))
            sim.synchronize()
        o = sim.orbits()
        a, b = o
        table.append([-sim.t, a.e, mutual(o), a.a * (1 - a.e), a.a, b.a, sim.energy() / eng - 1])
        if a.a * (1 - a.e) <= 0.03:
            break
    return np.array(table)


def compare(args):
    case, label, i, d, dt, years, step = args
    start = time.monotonic()
    p = parameters(d, gr=dt is None)
    sec = integrate(p, -years, samples=int(years // step) + 1, tol=2.0e-12)
    tr = sec["track"][0]
    ecc = np.linalg.norm(tr[:, 3:6], axis=1)
    j, k = tr[:, :3], tr[:, 6:9]
    angle = np.rad2deg(
        np.arccos(
            np.clip(
                np.sum(j * k, axis=1) / (np.linalg.norm(j, axis=1) * np.linalg.norm(k, axis=1)),
                -1,
                1,
            )
        )
    )
    direct_result = direct(d, years, step, dt)
    n = min(len(direct_result), int(sec["samples"][0]))
    assert n > 1
    t, e, m, q, a, A, err = direct_result.T
    summary = dict(
        case=case,
        label=label,
        index=int(i),
        dt=dt,
        n=n,
        secular_min=float(sec["emin"][0]),
        secular_max=float(sec["emax"][0]),
        direct_min=float(e.min()),
        direct_max=float(e.max()),
        min_q=float(q.min()),
        planned=years,
        direct_end=float(t[-1]),
        secular_end=float(sec["duration"][0]),
        max_abs_de=float(max(abs(e[:n] - ecc[:n]))),
        rms_de=float(np.sqrt(np.mean((e[:n] - ecc[:n]) ** 2))),
        max_abs_di=float(max(abs(m[:n] - angle[:n]))),
        max_abs_da=float(max(abs(a / a[0] - 1))),
        max_abs_dE_newton=float(max(abs(err))),
        seconds=time.monotonic() - start,
    )
    if dt is None:
        np.savez_compressed(
            OUT / f"ias15_{case}_{label}.npz",
            secular_e=ecc,
            secular_i=angle,
            direct=direct_result,
            step=step,
            idx=i,
        )
        print(case, label, i, summary, flush=True)
    return summary


def main(method, workers):
    cache = {c: load(c) for c in ["global", "nohip"]}
    jobs = []
    results = dict(rebound=rebound.__version__, state_checks={})
    for case, d in cache.items():
        results["state_checks"][case] = check_conversion(d)
        if method == "ias15":
            for label, i in examples(case).items():
                jobs.append((case, label, i, take(d, i), None, 200000, 200.0))
        else:
            for i in subset(d, 24, seed=143):
                for dt in [-0.008, -0.004]:
                    jobs.append((case, "random", i, take(d, i), dt, 125000, 250.0))
    with ThreadPoolExecutor(max_workers=workers) as pool:
        records = []
        for i, record in enumerate(pool.map(compare, jobs)):
            records.append(record)
            if (i + 1) % 8 == 0:
                print(i + 1, "of", len(jobs), "runs complete", flush=True)
    results["individual"] = records
    if method == "whfast":
        good = [x for x in records if x["dt"] == -0.004]
        results["percentiles_50_90_100"] = {
            k: np.percentile([x[k] for x in good], [50, 90, 100]).tolist()
            for k in ["max_abs_de", "max_abs_di", "rms_de", "max_abs_dE_newton", "max_abs_da"]
        }
        for metric in ["direct_min", "direct_max", "direct_end"]:
            delta = [abs(r[metric] - s[metric]) for r, s in zip(records[::2], records[1::2])]
            results["step_diff_" + metric] = np.percentile(delta, [50, 90, 100]).tolist()
        print({k: v for k, v in results.items() if k != "individual"})
    (OUT / (method + ".json")).write_text(json.dumps(results, allow_nan=False, indent=2) + "\n")


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("method", choices=["ias15", "whfast"])
    ap.add_argument("--workers", type=int, default=2)
    main(**vars(ap.parse_args()))
