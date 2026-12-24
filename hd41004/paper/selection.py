"""Test extrapolation from AGIS-used transits to other scan geometries.

Keep the accepted 42-transit orbital sample frozen. For quality assessment
only, predict the remaining transits with measurable pixels and centroids.
They also supplied a light-ratio diagnostic. Do not interpret the resulting
errors as independent replication or add the rejected visits to the fit.
"""
from collections import Counter
import numpy as np
from observations import OUT, INPUT, CACHE, b, gw
from predict import design, observed
from reduce import Q, mask_size, offsets, extract, transits
from profiles import fit


def outside(d):
    im = gw.read_csv(INPUT / "images.csv", gw.AF_COLUMNS)
    ast = gw.read_csv(INPUT / "astrometry.csv", gw.AST_COLUMNS)
    kept = set(d["transit_id"])
    new = {tid: v for tid, v in im.items() if tid not in kept}
    candidates = {}
    for tid, r in ast.items():
        if tid in kept or tid not in new or new[tid]["g_class"] != "0":
            continue
        decoded = gw.decode(r, gw.AST_COLUMNS)

        # Mask only to measure image quality away from the adopted sample.
        eligible = [
            all(np.isfinite(decoded[k][j]) for k in ("centroid_pos_al", "colour_factor_al"))
            for j in range(10)
        ]
        candidates[tid] = dict(
            r, used_by_agis_al="(" + ",".join(str(v).lower() for v in eligible) + ")"
        )
    selected, _, _ = gw.select(new, candidates)
    mask = {(r["transit_id"], r["af"]) for r in selected}
    if any(gw.decode(ast[tid], gw.AST_COLUMNS)["used_by_agis_al"][j] for tid, j in mask):
        raise ValueError("a retained CCD also appears in outside diagnostic")
    parts = [w for tid, r in new.items() for w in extract(r, candidates.get(tid), True, mask)]
    if len(parts) != len(mask):
        raise ValueError("quality selection changed")
    data = {key: np.array([w[key] for w in parts]) for key in parts[0]}
    return data, ast


def run():
    d = observed()
    a, ast = outside(d)
    nt = len(a["u"])
    out = dict(gaia=a["u"].copy(), direct=np.zeros(nt), empirical=np.zeros(nt), single=np.zeros(nt))
    sep = np.zeros(nt)
    template = np.load(CACHE / "templates.npz")
    for m in (6, 12):
        sel = mask_size(a, m)
        ps = template[f"train{m}"]
        dx, dy = offsets(a, sel, m, "catalogue")
        sep[sel] = dx * a["w"][sel]
        z = a["Z"][sel, :, :m]
        args = (z, a["cx"][sel], dx, dy, ps)
        one, two = [fit(*args, q)[0][:, 0] for q in (0.0, Q)]
        out["empirical"][sel] = a["u"][sel] + a["w"][sel] * (two - one)
        out["direct"][sel] = a["x0"][sel] + a["w"][sel] * two
        out["single"][sel] = a["x0"][sel] + a["w"][sel] * one
    keys = ("gaia", "empirical", "direct", "single")
    rows = []
    for tid in transits(a):
        sel = a["tid"] == tid
        r = ast[tid]
        info = dict(
            transit_id=tid,
            windows=int(sum(sel)),
            multipeak=r["multipeak"],
            blended=r["blended"],
            separation_al_mas=np.median(sep[sel]),
        )
        info.update({k: np.median(a[k][sel]) for k in ("t", "h", "p", "c")})
        info["nearest_accepted_days"] = min(abs(info["t"] - d["t"])) * b.YEAR
        info.update({k: np.median(out[k][sel]) for k in keys})
        rows.append(info)
    X = design(d)
    other = {k: np.array([r[k] for r in rows]) for k in ("t", "h", "p", "c")}
    Xa = design(other)
    summary = []
    for k in keys:
        solution = np.linalg.lstsq(X, d[k if k != "single" else "emp_single"], rcond=None)[0]
        err = np.array([r[k] for r in rows]) - Xa @ solution
        for r, x in zip(rows, err):
            r[k + "_err"] = x
        for name, m in (
            ("all", np.ones(len(err), bool)),
            ("beyond_4d", np.array([r["nearest_accepted_days"] > 4 for r in rows])),
        ):
            summary.append(
                dict(
                    sample=name,
                    method=k,
                    n=int(sum(m)),
                    rms_mas=np.sqrt(np.mean(err[m] ** 2)),
                    median_abs_mas=np.median(abs(err[m])),
                    p90_abs_mas=np.percentile(abs(err[m]), 90),
                )
            )
    b.write_table(OUT / "extrapolation.tsv", rows)
    b.write_table(OUT / "extrapolation_summary.tsv", summary)
    gates = []
    for group, counts in [
        ("target", Counter(a["gate"])),
        ("selected", Counter(np.load(CACHE / "windows.npz")["gate"])),
    ]:
        for code, n in sorted(counts.items()):
            gates.append(
                dict(
                    sample="outside" if group == "target" else group,
                    code=code,
                    n=n,
                    gate_number=code & 15,
                    release=(code >> 4) & 1,
                    multiple=(code >> 5) & 1,
                    different_from_CDB=(code >> 6) & 1,
                    reconstructed=(code >> 7) & 1,
                )
            )
    b.write_table(OUT / "gate_codes.tsv", gates)
    for name, ids in (("used", d["transit_id"]), ("outside", transits(a))):
        print(name, Counter((ast[t]["blended"], ast[t]["multipeak"]) for t in ids))
    print(nt, len(rows), summary[:4])


if __name__ == "__main__":
    run()
