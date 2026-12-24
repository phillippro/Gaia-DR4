"""Can a static blend mimic an RV-period preference on the HD 41004 scans?

This is a conditional mechanism test. The target orbit data do not enter
the baseline simulated image intensities. Compute the differential shift
of a one-star fit to A+B and A alone at the same position. The shifts
are proxies for a centroid response that we do not know exactly.
"""
import numpy as np
from observations import b, OUT, CACHE
from profiles import profile, fit, center
from reduce import Q, offsets, mask_size, transits
from predict import observed, orbits, SEEDS, PERIODS, scores, pool
from gaia_fit import export_table, rms
from scan_bias import designs


def make_shifts(
    w,
    templates,
    q,
    use_center=False,
    track="catalogue",
    *,
    geometry=None,
    fit_q=Q,
    move_A=None,
    per_detector=False,
):
    """Synthesize pairs at recorded geometries using an independent effective PSF.

    Generate with the 8 reserved stars. A is on the fixed proper-motion and
    parallax track used to initialize the image estimator. AC is centred
    on the window unless the observed AC peak is requested explicitly.
    Optional move_A supplies one AL and AC displacement (mas) per CCD.
    B and the isolated reference stay fixed. The assumed relative track
    in the recovery step also stays fixed, exactly as in the main fit.
    """
    n = len(w["cx"])
    if move_A is not None:
        move_A = np.broadcast_to(np.asarray(move_A, dtype=float), (2, n))
        if not np.all(np.isfinite(move_A)):
            raise ValueError("non-finite input shift")
    shifts = {name: np.empty(n) for name in ("analytic", "empirical", "two")}
    for m in (6, 12):
        ind = mask_size(w, m)
        if not np.any(ind):
            continue
        if geometry is None:
            dx, dy = offsets(w, ind, m, track)
        else:
            dx, dy = geometry(w, ind, m)
        xt = w["cx"][ind]
        if use_center:
            yt = center(w["Z"][ind, :, :m])
        else:
            yt = np.full(len(xt), (m - 1) / 2)
        a = np.arange(18)[None, :, None] - xt[:, None, None]
        c = np.arange(m)[None, None, :] - yt[:, None, None]
        synth = templates[f"holdout{m}"]
        recovered = templates[f"train{m}"]

        def source(du, dv):
            # The cubic interpolation of faint wings can have small negatives.
            return np.maximum(profile(synth, a - du, c - dv), 0)

        A = source(0, 0)
        B = source(dx[:, None, None], dy[:, None, None])
        single = A / A.sum((1, 2), keepdims=True)
        if move_A is not None:
            delta_al = move_A[0, ind] / w["w"][ind]
            delta_ac = move_A[1, ind] / (176.8 * 12 / m)
            A = source(delta_al[:, None, None], delta_ac[:, None, None])
        double = (A + q * B) / (A + q * B).sum((1, 2), keepdims=True)
        for name, ps in (("analytic", None), ("empirical", recovered)):
            ref = fit(single, xt, ps=ps)[0][:, 0]
            one = fit(double, xt, ps=ps)[0][:, 0]
            shifts[name][ind] = (one - ref) * w["w"][ind]
            if name == "empirical":
                two = fit(double, xt, dx, dy, ps, fit_q)[0][:, 0]
                shifts["two"][ind] = (two - ref) * w["w"][ind]
    shifts["corrected"] = shifts["analytic"] + shifts["two"] - shifts["empirical"]
    if per_detector:
        return shifts
    # Only differential changes relative to the noiseless primary are
    # retained, with the original CCD membership and median aggregation.
    return {
        name: np.array([np.median(z[w["tid"] == t]) for t in transits(w)])
        for name, z in shifts.items()
    }


def shifts(d):
    w = dict(np.load(CACHE / "windows.npz"))
    templates = dict(np.load(CACHE / "templates.npz"))
    np.testing.assert_array_equal(transits(w), d["transit_id"])
    results = {"transit_id": d["transit_id"]}
    for case, q, ac, track in [
        ("central", Q, False, "catalogue"),
        ("measured_ac", Q, True, "catalogue"),
        ("lower", 0.05, False, "catalogue"),
        ("upper", 0.07, False, "catalogue"),
        ("speckle", Q, False, "speckle"),
    ]:
        v = make_shifts(w, templates, q, ac, track)
        print(
            case,
            "analytic, empirical, two, corrected",
            np.round([rms(y) for y in v.values()], 4),
            flush=True,
        )
        for key, u in v.items():
            results[f"{case}_{key}"] = u
    export_table("blend_shifts.tsv", results)
    return results


def evaluate(d, bias):
    """Assess period-sensitive residual structure on real and synthetic data."""
    G = d["group"]
    C = np.eye(len(G))
    signals = dict(released=d["gaia"], corrected=d["empirical"])
    signals.update({k: v for k, v in bias.items() if k != "transit_id" and not k.endswith("_two")})
    Y = np.column_stack(list(signals.values()))
    records, details = [], []
    for p in PERIODS:
        al = [orbits(d, "trend", p, seed, repeats=2)[0] for seed in SEEDS]
        for label, X in designs(d):
            if label not in ("base", "harmonic3", "separation5"):
                continue
            ev = [scores(X, C, G, Y, s) for s in al]
            info = dict(P=p, basis=label)
            result, _, checks = pool(ev, G, list(signals), info)
            records.extend(result)
            details.extend(checks)
            print(p, label, flush=True)
    b.write_table(OUT / "blend_orbits.tsv", records)
    b.write_table(OUT / "blend_checks.tsv", details)


if __name__ == "__main__":
    d = observed()
    v = shifts(d)
    evaluate(d, v)
