"""Targeted orbit-resolving tests of two secular examples. Run after kozai.py."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
import json
import numpy as np
from kozai import (ROOT, CACHE, BOUNDARY, TOL, WINDOW, STEP, sample, fingerprint, angle, labels,
                   take, fourth_parameters, integrate4)
from orbits import simulate, add_pn

YEARS = 200000
STRIDE = 200


def direct_fingerprint(one):
    """Include the phase information used by the direct integrations."""
    import hashlib
    h = hashlib.sha256(fingerprint(one).encode("ascii"))
    for name in ("P_C","Tp_b","Tp_C"):
        h.update(np.asarray(one[name],dtype="<f8").tobytes())
    return h.hexdigest()


def selected(a):
    """One example of accessibility, chosen solely by the averaged integrations."""
    mask = (np.isin(a["code"], [2,3]) & (a["coarse"] == a["code"])
            & (a["t10"] >= 0) & (a["t10"] < YEARS))
    candidates = np.flatnonzero(mask)
    if not len(candidates):
        raise ValueError("No qualifying early low-e librator. Revisit the example discussion.")
    return int(candidates[0]), int(len(candidates))


def direct_state(sim):
    """Recover the two Jacobi vectors and evaluate the angle directly from r and v."""
    a, b, c = sim.particles
    inner = np.array([b.xyz,b.vxyz])-np.array([a.xyz,a.vxyz])
    center = (a.m*np.array([a.xyz,a.vxyz])+b.m*np.array([b.xyz,b.vxyz]))/(a.m+b.m)
    outer = np.array([c.xyz,c.vxyz])-center
    r, v = inner
    h = np.cross(r, v)
    H = np.cross(*outer)
    e = np.cross(v, h)/(sim.G*(a.m+b.m))-r/np.linalg.norm(r)
    h /= np.linalg.norm(h)
    H /= np.linalg.norm(H)
    node = np.cross(H,h)
    omega = np.arctan2(e @ np.cross(h,node), e @ node)
    radius = np.linalg.norm(r)
    sma = 1./(2./radius-v@v/(sim.G*(a.m+b.m)))
    return np.linalg.norm(e), np.rad2deg(np.arccos(h@H)), np.rad2deg(omega), sma


def secular_track(case, one):
    """The plotted history uses 1000-year spacing. Classification uses the full series."""
    r = integrate4(fourth_parameters(one), years=-WINDOW, samples=1+WINDOW//STEP,
                   tol=TOL, workers=1, qstop=BOUNDARY)
    w, e, sine = angle(r["track"])
    assert labels(w,e,sine,r["duration"]>=WINDOW-1.e-5)[0] in [2,3]
    tr = r["track"][0]
    j, k = tr[:, :3], tr[:, 6:9]
    cos_i = np.einsum("ij,ij->i", j,k)/(np.linalg.norm(j,axis=1)*np.linalg.norm(k,axis=1))
    coords = np.column_stack([np.arange(len(j))*STEP, e[0], np.degrees(np.arccos(cos_i)),
                              np.degrees(w[0])])
    np.savetxt(ROOT/"results"/f"libration_{case}.tsv", coords[::5],
               fmt=["%d","%.8f","%.8f","%.8f"], delimiter="\t",
               header="lookback_yr\te_sec\tI_sec_deg\tomega_sec_deg",comments="")
    return coords


def run(case):
    d = sample(case)
    with np.load(CACHE/(case+".npz"), allow_pickle=False) as a:
        assert json.loads(str(a["meta"]))["draws"] == fingerprint(d)
        idx, n = selected(a)
    print(case, "first qualifying draw", idx, "of", n, "candidates", flush=True)
    one = take(d, idx)
    full = secular_track(case, one)
    times = np.arange(0, YEARS+1, STRIDE)
    averaged = integrate4(fourth_parameters(one), years=-YEARS, samples=len(times),
                          workers=1, tol=TOL, qstop=BOUNDARY)
    tr = averaged["track"][0]
    w, e, _ = angle(tr)
    j, k = tr[:, :3], tr[:, 6:9]
    inc = np.arccos(np.einsum("ij,ij->i", j,k)/(np.linalg.norm(j,axis=1)*np.linalg.norm(k,axis=1)))
    sec = np.column_stack([e, np.rad2deg(inc), np.rad2deg(w)])
    np.testing.assert_allclose(full[:len(times),1:], sec, atol=2.e-5, rtol=0)
    sim = simulate(one)
    add_pn(sim)
    direct = []
    for year in times:
        if year:
            sim.integrate(-float(year), exact_finish_time=1)
        state = direct_state(sim)
        direct.append(state)
        if state[3]*(1-state[0]) <= BOUNDARY:
            break
    v = np.array(direct)
    np.testing.assert_allclose(sec[0],v[0,:3],atol=1.e-8,rtol=0)
    assert np.isfinite(sec).all() and np.isfinite(v).all()
    dest = ROOT/"results"/f"example_{case}.tsv"
    with dest.open("w",newline="") as stream:
        writer = csv.writer(stream, delimiter="\t",lineterminator="\n")
        writer.writerow(["lookback_yr", "e_sec","I_sec_deg","omega_sec_deg",
                         "e_direct","I_direct_deg","omega_direct_deg"])
        for t, s, y in zip(times,sec,v):
            writer.writerow([int(t), *[f"{x:.8f}" for x in (*s,*y[:3])]])
    m = len(v)
    dw = (sec[:m,2]-v[:,2]+180.)%360.-180.
    info = dict(draw=idx, candidates=n, initial_sha256=direct_fingerprint(one), end_yr=int(times[m-1]), min_e_sec=float(e[:m].min()),
                min_e_direct=float(v[:,0].min()), max_e_sec=float(e[:m].max()),
                max_e_direct=float(v[:,0].max()), max_abs_de=float(abs(e[:m]-v[:,0]).max()),
                max_abs_dI_deg=float(abs(sec[:m,1]-v[:,1]).max()),
                max_abs_domega_deg=float(abs(dw).max()),
                max_abs_da_au=float(abs(v[:,3]-v[0,3]).max()))
    print(case, info, flush=True)
    return info


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers",type=int,choices=[1,2],default=2)
    args = parser.parse_args()
    import rebound
    result = dict(years=YEARS, step_yr=STRIDE, rebound=rebound.__version__, epsilon=1.e-10)
    with ThreadPoolExecutor(max_workers=args.workers) as pool:
        result["fits"] = dict(zip("HL",pool.map(run,"HL")))
    (ROOT/"results/examples.json").write_text(json.dumps(result,indent=2,allow_nan=False)+"\n")
