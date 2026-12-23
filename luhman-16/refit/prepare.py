"""Prepare exactly the pilot sample, preserving intra-visit timestamps for injections."""
import argparse
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from fitter import DIR, WIDTH, VAR, LL, NIT, TARGET, fit, hc2, scale

sys.path.insert(0, str(DIR.parent))
import observations as obs
import orbit


def prepare(folder, band="F814W", drift=False, independent=False, clean=False):
    ccd = obs.read_ccds(folder)
    g = obs.gaia_visits(ccd, clean)
    if band=='none':
        if drift:
            raise ValueError("HST frame drift requires HST measurements")
        sample = g
    else:
        table = obs.hst_table(folder, True)
        h = obs.hst_visits(table, band)
        sample = pd.concat([g, h], ignore_index=True)
    model = orbit.Model(sample, drift)
    pilot = orbit.fit(model)
    start = np.zeros(WIDTH)
    start[:model.npar] = pilot.p
    start[VAR] = [pilot.jitter.get(a, 0.)**2 for a in 'ABH'] + [0.]
    # Stable sort leaves HST axes in east,north order and paired Gaia in A,B.
    blocks = pd.factorize(sample.block)[0]
    host = np.array(["ABH".index(a) for a in sample.host])
    order = np.lexsort((host, blocks))
    groups = blocks[order]
    peer = np.arange(len(order))
    for b in np.unique(groups):
        ids = np.flatnonzero(groups == b)
        peer[ids] = ids[::-1]
    rows = np.column_stack((host, peer, model.t, model.u, model.v,
                            model.s, model.common))[order]
    rows[:, 1] = peer
    if len(rows) > 256 or not np.isfinite(rows).all():
        raise ValueError('Invalid sample')
    # Pack valid individual measurements. Intra-visit scatter is only used
    # inside the median/mean, never counted as independent visit evidence.
    selected = ccd.used.copy()
    if clean:
        selected &= ~(ccd.multipeak | ccd.blended)
    raw = []
    for j, i in enumerate(order):
        r = sample.iloc[i]
        if r.host == "H":
            m = table[(table.band == band) & ("H"+table.visit.astype(str) == r.block)]
            t, u, v, y = m.year, np.full(len(m), r.u), np.full(len(m), r.v), m[r.axis]
        else:
            m = ccd[selected & (ccd.host == r.host) & (ccd.transit == r.transit)]
            if len(m) != r.n:
                raise ValueError("CCD grouping changed")
            t, u, v, y = m.year, m.u, m.v, m.y
        raw.extend(zip(np.full(len(m), j), t-obs.EPOCH, u, v, y-r.y))
    d = dict(rows=rows, y=model.y[order], block=groups, start=start, raw=np.array(raw),
             drift=np.array(drift), independent=np.array(independent),
             clean=np.array(clean), band=np.array(band), order=order)
    solution, diag, _ = fit(d)
    d['solution'], d['diag'] = solution, diag
    d['hc2'], d['leverage'] = hc2(d, diag)
    return d, model, pilot


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--data', type=Path, default=DIR.parent/'observed')
    ap.add_argument('--out', type=Path, default=DIR/'work'/'joint.npz')
    ap.add_argument('--drift', action='store_true')
    ap.add_argument('--independent', action='store_true')
    ap.add_argument('--clean', action='store_true')
    ap.add_argument('--band', choices=['F606W','F814W','none'], default='F814W')
    args = ap.parse_args()
    d, model, pilot = prepare(args.data, args.band, args.drift, args.independent, args.clean)
    p = d['solution']
    print("pilot lnL", pilot.ll, "refit", p[LL], "iterations", int(p[NIT]))
    print("binary", orbit.describe(p))
    print("jitter A B HST shared", np.sqrt(p[VAR]), "mas")
    print("mass scale at target", scale(p, TARGET), "max leverage", d["leverage"].max())
    for h in range(2):
        alt, _, _ = fit(d, p, host=h)
        print("AB"[h], "2 dlnL", 2*(alt[LL]-p[LL]), "jitter", np.sqrt(alt[VAR]))
    args.out.parent.mkdir(parents=True, exist_ok=True)
    np.savez(args.out, **d)


if __name__ == "__main__":
    main()
