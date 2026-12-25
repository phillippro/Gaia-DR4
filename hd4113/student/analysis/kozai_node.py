"""Diagnostic perturbation of the inner sky node. No new likelihood is evaluated."""
import argparse
import json
import numpy as np
from kozai import (ROOT, CACHE, CHAINS, PER_CHAIN, WINDOW, STEP, BOUNDARY, TOL,
                   sample, fingerprint, tilt, basic, evolve, fraction)

SEEDS = dict(H=411301, L=411302)


def control(case, workers):
    d = sample(case)
    joint = fingerprint(d)
    n = CHAINS*PER_CHAIN
    group = np.repeat(np.arange(CHAINS), PER_CHAIN)
    with np.load(CACHE/f"{case}.npz", allow_pickle=False) as a:
        info = json.loads(str(a["meta"]))
        assert info["draws"] == joint
        assert (info["years"], info["step"], info["boundary"], info["tol"]) == (WINDOW, STEP, BOUNDARY, TOL)
        original = np.isin(a["code"], (2,3))
    # Rotate the planet's orbital plane about the sightline, preserving the RV model.
    # A new node also implies a new mutual inclination and a different g_b.
    node = np.random.default_rng(SEEDS[case]).uniform(0., 360., n)
    rotated = dict(d, node_b=node, node_b_360=node)
    rotated["mutual"] = tilt(rotated)
    before, _ = basic(d)
    after, _ = basic(rotated)
    np.testing.assert_array_equal(before[:, 6:], after[:, 6:])
    np.testing.assert_allclose(before[:, [2,5]], after[:, [2,5]], rtol=0, atol=1.e-14)
    a = evolve(after, workers)
    code = a["code"]
    lib = np.isin(code, (2,3))
    events = dict(libration=lib, stopped=code==0, circulation=code==4, other=np.isin(code,(1,5)),
                  low=a["emin"] < 0.1, both=original & lib, fitted_only=original & ~lib,
                  rotated_only=~original & lib, neither=~original & ~lib)
    delta = (original.astype(float)-lib.astype(float)).reshape(CHAINS,PER_CHAIN).mean(axis=1)
    print(case, "fit", int(original.sum()), "random node", int(lib.sum()), "of", n, flush=True)
    return dict(state_sha256=joint, rotated_sha256=fingerprint(rotated), seed=SEEDS[case],
                events={key:fraction(v,group) for key,v in events.items()},
                difference=float(delta.mean()), paired_mcse=float(delta.std(ddof=1)/np.sqrt(CHAINS)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=range(1,5),default=4)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Run with assertions enabled.")
    result = dict(n=CHAINS*PER_CHAIN, years=WINDOW, step_yr=STEP, qstop_au=BOUNDARY,
                  fits={k:control(k,args.workers) for k in SEEDS})
    (ROOT/"results/kozai_node.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
