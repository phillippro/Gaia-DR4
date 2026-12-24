"""Summarize the dynamics and pair sensitivity checks by exact posterior index."""
import csv
import json
import numpy as np
from secular import OUT, BASE, sha, take, parameters, scales, subset
from variants import draws
from fourth import fourth_parameters, fourth_lib

FITS = ("global", "nohip", "nosp")
MODES = (
    "fourth",
    "cold4",
    "q02_4",
    "q05_4",
    "random4",
    "long4",
    "past",
    "cold",
    "newton",
    "quad",
    "future",
    "q02",
    "q05",
    "50Myr",
)


def pct(x):
    return np.percentile(x, [2.5, 16, 50, 84, 97.5], axis=0).tolist() if len(x) else None


def fraction(flag, chain):
    p = np.mean(flag)
    count = np.bincount(chain, minlength=24)
    assert len(count) == 24 and np.all(count == count[0]) and np.all(count > 0)
    by_chain = np.bincount(chain, weights=flag, minlength=24) / count
    return dict(
        n=int(flag.sum()),
        fraction=float(p),
        chain_mcse=float(np.std(by_chain, ddof=1) / np.sqrt(24)),
        rate_range=[float(by_chain.min()), float(by_chain.max())],
    )


def archive(case, mode):
    with np.load(OUT / (case + "_" + mode + ".npz")) as z:
        r = {k: z[k] for k in z.files}
    meta = json.loads(str(r.pop("meta")))
    source = (OUT if case == "nosp" else BASE) / case / "joint_draws.npz"
    assert meta["source_sha256"] == sha(source)
    assert len(np.unique(r["idx"])) == len(r["idx"]) == meta["count"]
    assert case == meta["case"]
    return r, meta


def report(d, r, meta):
    time = abs(meta["years"])
    e0 = np.full(len(d["e_b"]), 0.01) if meta["mode"] in ("cold", "cold4", "random4") else d["e_b"]
    assert np.all(r["emin"] <= e0 + 1e-11) and np.all(r["emax"] >= e0 - 1e-11)
    assert np.all(r["duration"] <= time + 1.0e-4) and np.all(r["duration"] > 0)
    assert np.all((r["duty90"] >= -1.0e-9) & (r["duty90"] <= 1.00000001))
    close = r["duration"] < time - 0.001
    qmin = d["a_b"] * (1 - r["emax"])
    cutoff = meta["qstop_au"]
    np.testing.assert_allclose(qmin[close], cutoff, atol=1.0e-8, rtol=0)
    assert np.all(qmin >= cutoff - 1.0e-8)
    low = r["emin"] < 0.1
    high = r["emax"] >= 0.90
    complete = ~close
    if meta["mode"] not in ("cold", "cold4", "random4"):
        assert np.all((r["t10"] > 0) == low)
    else:
        assert np.all((r["t90"] > 0) == high)
    events = {
        "e_lt_05": r["emin"] < 0.05,
        "e_lt_10": low,
        "e_lt_20": r["emin"] < 0.20,
        "e_lt_30": r["emin"] < 0.30,
        "e_lt_50": r["emin"] < 0.50,
        "e_ge_90": high,
        "e_ge_observed_draw": r["emax"] >= d["e_b"],
        "low_and_complete": low & complete,
        "high_and_complete": high & complete,
        "cutoff": close,
        "two_peaks": r["peaks"] >= 2,
    }
    stats = {k: fraction(v, d["chain"]) for k, v in events.items()}
    dist = {
        "emin": pct(r["emin"]),
        "emax": pct(r["emax"]),
        "qmin_au": pct(qmin),
        "gap_with_two_peaks": pct(r["peak_gap"][r["peaks"] >= 2]),
        "gap_complete": pct(r["peak_gap"][complete & (r["peaks"] >= 2)]),
        "duty_high_complete": pct(r["duty90"][complete]),
        "mutual_when_low_accessible_now": pct(d["mutual"][low]),
        "mutual_when_low_and_complete_now": pct(d["mutual"][low & complete]),
        "mutual_when_high_accessible_now": pct(d["mutual"][high]),
        "time_to_cutoff": pct(r["duration"][close]),
        "first_to_10": pct(r["t10"][r["t10"] >= 0]),
        "first_to_90": pct(r["t90"][r["t90"] >= 0]),
    }
    maxerr = {k: float(np.max(r[k])) for k in ["max_constraint", "max_dH", "max_dL"]}
    assert (
        maxerr["max_dH"] < 1.0e-6
        and maxerr["max_constraint"] < 1.0e-6
        and maxerr["max_dL"] < 1.0e-10
    )
    timing = {}
    first = r["t90"] if meta["mode"] in ("cold", "cold4", "random4") else r["t10"]
    for t in [1.0e5, 2.5e5, 5.0e5, 1.0e6, 2.0e6, 5.0e6, 1.0e7, 5.0e7]:
        if t <= time:
            timing[str(int(t))] = float(np.mean((first > 0) & (first <= t)))
    return dict(
        n=len(e0),
        cutoff_au=cutoff,
        years=meta["years"],
        events=stats,
        distributions=dist,
        max_error=maxerr,
        cumulative=timing,
    )


def geometry_at_low(d, r):
    # Re-integrate each trajectory to its interpolated first near-circular crossing.
    mask = r["t10"] > 0
    states = fourth_parameters(take(d, mask))
    targets = r["t10"][mask]
    answers = np.zeros((len(states), 34))
    so = fourth_lib()
    for j, t in enumerate(targets):
        rc = so.batch(1, states[j].ctypes.data, -t, 0.03, 2.0e-11, answers[j].ctypes.data, 0, None)
        if rc:
            raise ArithmeticError(rc)
    final = answers[:, -12:]
    j, k = final[:, :3], final[:, 6:9]
    angle = np.rad2deg(
        np.arccos(
            np.clip(
                np.sum(j * k, axis=1) / (np.linalg.norm(j, axis=1) * np.linalg.norm(k, axis=1)),
                -1.0,
                1.0,
            )
        )
    )
    ecc = np.linalg.norm(final[:, 3:6], axis=1)
    assert np.max(abs(ecc - 0.10)) < 0.0002
    return dict(
        n=len(ecc),
        angle=pct(angle),
        eccentricity=pct(ecc),
        max_crossing_error=float(max(abs(ecc - 0.10))),
        current_angle=pct(d["mutual"][mask]),
    )


def paired(ref, alt, cold=False):
    x = np.argsort(ref["idx"])[alt["idx"]]
    assert np.array_equal(ref["idx"][x], alt["idx"])

    def discord(a, b):
        return dict(
            reference=float(np.mean(a)),
            alternative=float(np.mean(b)),
            discordant=float(np.mean(a != b)),
            both=int(np.sum(a & b)),
        )

    return dict(
        event=discord(ref["emax"][x] >= 0.9, alt["emax"] >= 0.9)
        if cold
        else discord(ref["emin"][x] < 0.1, alt["emin"] < 0.1),
        moderate=discord(ref["emin"][x] < 0.5, alt["emin"] < 0.5),
    )


def main():
    summary = {}
    table = []
    for case in FITS:
        full = draws(case)
        scales1 = scales(parameters(full))
        scales1["ratio_peri_apo"] = (
            full["a_C"] * (1 - full["e_C"]) / (full["a_b"] * (1 + full["e_b"]))
        )
        scales1["q_today"] = full["a_b"] * (1 - full["e_b"])
        summary[case] = dict(scales={k: pct(v) for k, v in scales1.items()}, models={})
        refs = {}
        for mode in MODES:
            if case == "nosp" and mode not in MODES[:8]:
                continue
            r, meta = archive(case, mode)
            assert np.array_equal(subset(full, len(r["idx"])), r["idx"])
            d = take(full, r["idx"])
            info = report(d, r, meta)
            if mode in ("fourth", "cold4"):
                refs[mode] = r
                if mode == "fourth":
                    info["at_first_10"] = geometry_at_low(d, r)
            else:
                cold = mode in ("cold", "random4")
                if mode != "future":
                    info["paired"] = paired(refs["cold4" if cold else "fourth"], r, cold)
            summary[case]["models"][mode] = info
            metric = "e_ge_90" if mode in ("cold", "cold4", "random4") else "e_lt_10"
            f = info["events"]
            table.append(
                dict(
                    fit=case,
                    model=mode,
                    years=info["years"],
                    q_stop_au=info["cutoff_au"],
                    n=info["n"],
                    event=metric,
                    count=f[metric]["n"],
                    fraction=f[metric]["fraction"],
                    chain_mcse=f[metric]["chain_mcse"],
                    cutoff=f["cutoff"]["fraction"],
                    **{k: v["fraction"] for k, v in f.items() if k != "cutoff"}
                )
            )
            if mode in ("fourth", "cold4"):
                print(
                    case,
                    mode,
                    info["n"],
                    metric,
                    f[metric]["n"],
                    f[metric]["fraction"],
                    "stop",
                    f["cutoff"]["fraction"],
                    flush=True,
                )
    (OUT / "summary.json").write_text(json.dumps(summary, indent=2, allow_nan=False) + "\n")
    with (OUT / "experiments.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=table[0].keys())
        w.writeheader()
        w.writerows(table)


if __name__ == "__main__":
    main()
