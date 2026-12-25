"""Secular histories of the four public HD 4113 fits. No prior on formation is assumed."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import time
import numpy as np

from projection import ROOT, FITS, load_draws, inputs, tilt
ENGINE = ROOT.parent / "calibration/dynamics"
sys.path.insert(0, str(ENGINE))
from secular import JD, MJ, scales, take
from fourth import fourth_parameters, integrate4
from apsides import angle, labels, CATEGORIES
from statistics_report import fraction

CACHE = ROOT / "work/kozai"
WINDOW = 1_000_000
STEP = 200
BOUNDARY = 0.03
TOL = 2.e-11
CHAINS = 24
PER_CHAIN = 800
FIELDS = ("star", "m_b", "m_C", "a_b", "a_C", "e_b", "e_C", "i_b", "i_C",
          "node_b", "node_C", "omega_b", "omega_C", "P_b", "mutual")
OUTPUT = ("duration", "emin", "emax", "tmin", "tmax", "t10", "t50", "peak_gap",
          "peaks", "max_dH", "max_constraint", "max_dL")
SOURCES = ("secular.py", "secular.cpp", "fourth.py", "fourth.hpp", "apsides.py")


def fingerprint(d):
    h = hashlib.sha256()
    for key in FIELDS:
        h.update(np.asarray(d[key], dtype="<f8").tobytes())
    return h.hexdigest()


def sample(case):
    """Require the joint per-draw orientations. Marginal medians cannot replace them."""
    meta = inputs(case)
    assert meta["reference_jd"] == JD and meta["rv_source"] == "public_esa"
    assert sum(meta["n_rv"].values()) == 459
    d = load_draws(case)
    for name in FIELDS:
        assert d[name].shape == (CHAINS*PER_CHAIN,) and np.isfinite(d[name]).all()
    np.testing.assert_allclose(tilt(d), d["mutual"], atol=1.e-9, rtol=0)
    return d


def basic(d):
    """Torque time (not cycle period), octupole strength and 1PN angle in a torque time."""
    p = fourth_parameters(d)
    s = scales(p)
    mass = d["star"] + d["m_b"]/MJ
    t = (d["P_b"]/(365.25*2*np.pi) * mass/(d["m_C"]/MJ)
         * (d["a_C"]/d["a_b"])**3 * (1-d["e_C"]**2)**1.5)
    np.testing.assert_allclose(t, s["t_lk"], rtol=1.e-10)
    return p, dict(t_kl_yr=t, eps_oct=s["eps_oct"],
                   gr_rad=s["eps_gr"]/(1.-d["e_b"]**2), q_now_au=d["a_b"]*(1.-d["e_b"]))


def evolve(params, workers, window=WINDOW, step=STEP, qstop=BOUNDARY, tol=TOL):
    """Integrate backwards. Keep statistics and discard the dense trajectory arrays."""
    assert window % (2*step) == 0
    n = len(params)
    data = {key: np.zeros(n) for key in OUTPUT}
    data.update(code=np.zeros(n, dtype="u1"), coarse=np.zeros(n, dtype="u1"))
    for start in range(0, n, 64):
        sl = slice(start, min(n, start+64))
        out = integrate4(params[sl], years=-window, workers=workers, tol=tol,
                         qstop=qstop, samples=1+window//step)
        for key in OUTPUT:
            data[key][sl] = out[key]
        full = out["duration"] >= window-1.e-5
        assert np.all(out["samples"][full] == 1+window//step)
        # Do not classify an orbit after it reaches the small-periapse boundary.
        w, e, sine = angle(out["track"])
        for key, stride in [("code",1), ("coarse",2)]:
            data[key][sl] = labels(w[:,::stride], e[:,::stride], sine[:,::stride], full)
        if n > 1000 and (start+64) % 3200 == 0:
            print("  integrated", min(n, start+64), "of", n, flush=True)
    assert np.all((data["t10"] >= 0) == (data["emin"] < .1))
    assert np.all((data["t50"] >= 0) == (data["emin"] < .5))
    assert max(data["max_dH"]) < 1.e-7 and max(data["max_constraint"]) < 1.e-7
    assert max(data["max_dL"]) < 1.e-10
    return data


def histories(case, d, p, workers):
    """Cache by inputs, solver and settings so an older fit cannot be silently reused."""
    CACHE.mkdir(exist_ok=True, parents=True)
    path = CACHE/(case+".npz")
    meta = dict(draws=fingerprint(d), years=WINDOW, step=STEP, boundary=BOUNDARY, tol=TOL,
                engine={f:hashlib.sha256((ENGINE/f).read_bytes()).hexdigest() for f in SOURCES},
                classifier=hashlib.sha256(Path(__file__).read_bytes().split(b"def summarize(")[0]).hexdigest())
    if path.exists():
        with np.load(path, allow_pickle=False) as saved:
            if json.loads(str(saved["meta"])) != meta:
                raise ValueError(f"Inputs or solver changed. Move {path} aside before recomputing.")
            return {k:saved[k] for k in saved.files if k!="meta"}
    values = evolve(p, workers)
    temp = path.with_suffix(".partial.npz")
    np.savez_compressed(temp, meta=json.dumps(meta), **values)
    temp.replace(path)
    return values


def summarize(case, d, s, a):
    n = len(a["code"])
    chain = np.repeat(np.arange(CHAINS), n//CHAINS)
    code, coarser = a["code"], a["coarse"]
    lib = np.isin(code, (2,3))
    low = a["emin"] < .10
    groups = {name: code==i for i, name in enumerate(CATEGORIES)}
    assert sum(int(v.sum()) for v in groups.values()) == n
    groups.update(libration=lib, low=low, low_and_librating=low & lib,
                  low_and_complete=low & (code!=0), low_half=a["emin"]<.5,
                  large_range=(a["emax"]-a["emin"])>.3,
                  class_change=code!=coarser, libration_change=lib!=np.isin(coarser,(2,3)))
    for key in ("stopped", "libration", "circulation", "unresolved", "other"):
        print(key, int(groups[key].sum()), end="  ")
    print("e < 0.1", int(low.sum()), flush=True)
    stats = {key:np.percentile(x,[16,50,84]).tolist() for key,x in s.items()}
    gaps = a["peak_gap"][(code!=0) & (a["peaks"]>=2)]
    stats["mean_peak_gap_yr"] = np.percentile(gaps,[16,50,84]).tolist()
    if lib.any():
        stats["range_in_libration"] = np.percentile((a["emax"]-a["emin"])[lib],[16,50,84]).tolist()
    return dict(n=n, input_matrix=inputs(case)["matrix_sha256"], state_sha256=fingerprint(d),
                quantiles=stats, events={k:fraction(x,chain) for k,x in groups.items()},
                errors={k:float(max(a[k])) for k in ("max_dH", "max_constraint", "max_dL")})


def tilt_counts(case, d, a):
    """Bin present-day mutual tilt. Only aggregate class counts leave the cache."""
    code, mutual = a["code"], d["mutual"]
    lib, low = np.isin(code, (2,3)), a["emin"] < .1
    # The circular, test-particle quadrupole criterion is a geometric comparison only.
    window = np.abs(np.cos(np.radians(mutual))) < np.sqrt(3./5.)
    idx = np.minimum(35, (mutual/5.).astype(int))
    assert len(idx) == len(code) and np.all((mutual >= 0.) & (mutual <= 180.))
    groups = dict(n=np.ones(len(idx),bool), libration=lib, circulation=code==4, stopped=code==0,
                  unclassified=np.isin(code, (1,5)), low=low, low_and_librating=low & lib,
                  geometric_window=window, window_and_librating=window & lib)
    for i in range(36):
        yield dict(fit=case, left_deg=i*5, right_deg=(i+1)*5,
                   **{name:int(np.sum((idx==i) & flag)) for name,flag in groups.items()})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4, choices=range(1,5))
    parser.add_argument("--quick", action="store_true", help="one state per chain, no outputs written")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Leave assertions enabled.")
    results = dict(epoch_jd=JD, years=WINDOW, step_yr=STEP, qstop_au=BOUNDARY, tolerance=TOL,
                   quantile_levels=[.16,.5,.84], chains=CHAINS, per_chain=PER_CHAIN, fits={})
    rows = []
    for case in FITS:
        start = time.monotonic()
        d = sample(case)
        if args.quick:
            d = take(d, np.arange(0, len(d["star"]), PER_CHAIN))
        print(case, len(d["star"]), "states", flush=True)
        p, s = basic(d)
        a = evolve(p, args.workers) if args.quick else histories(case, d, p, args.workers)
        results["fits"][case] = summarize(case, d, s, a)
        if not args.quick:
            rows.extend(tilt_counts(case,d,a))
        print(case, round(time.monotonic()-start,1), "seconds", flush=True)
    if not args.quick:
        dest = ROOT/"results/kozai.json"
        dest.write_text(json.dumps(results, indent=2, allow_nan=False)+"\n")
        import csv
        with (dest.parent/"tilt_bins.tsv").open("w",newline="") as stream:
            writer = csv.DictWriter(stream,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print("Wrote", dest, "and tilt_bins.tsv")


if __name__ == "__main__":
    main()
