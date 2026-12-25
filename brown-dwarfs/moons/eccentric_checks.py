"""Out-of-sample predictions and comparison-star tests for two selected periods.

Pick the period, eccentricity, phase and orientation again inside each training
fold. Hold all those parameters fixed on the omitted block. No RV measurement
is used to select, penalise or improve any of the astrometry fits.
"""
import argparse
import hashlib
import inspect
import json
import tempfile
from pathlib import Path

import numpy as np
import pandas as pd

from calibrated import corrected
from catalog import orbit_table, table, targets
from download import ROOT
from eccentric import SHAPES, ellipse
from epochs import blocks, design
from family import MODELS
from followup import A16, B16, EB, WIDE
from harmonics import velocity_at
from orbit_limit import best_fit
from resolved import contrast_data, motion, orbit_map, stack
from robust import calibration_terms, split_ccds
from search import Scan, angular, dark_mass, reflex, score, wave
from survey import load_visits, prepare
from velocities import contrast, obs


def find_orbit(d, x, host, plx):
    """One blind, mass-limited search on the training data alone."""
    s = Scan(d, x)
    limits = reflex(s.period, min(0.3 * host, 13.0), host, plx)
    fits = []
    for e, phase in SHAPES:
        j, gain, c, _ = best_fit(s, limits, ellipse(s, e, phase))
        p = float(s.period[j])
        size = float(angular(c)[0])
        # Verify the QR gain with direct subtraction and a new baseline fit.
        signal = wave(d, p, e, -phase * p) @ c
        err = (d.y.to_numpy() - signal) / s.sigma
        err -= s.w @ np.linalg.lstsq(s.w, err, rcond=None)[0]
        np.testing.assert_allclose(s.chi - err @ err, gain, rtol=1.0e-7, atol=1.0e-8)
        fits.append(
            dict(
                day=p,
                ecc=e,
                phase=phase,
                train_score=float(score(gain / s.chi, s.df0)),
                train_gain=gain,
                train_chi2=float(s.chi),
                axis_mas=size,
                dark_mj=dark_mass(p, size, host, plx),
                at_cap=bool(size >= limits[j] * (1.0 - 1.0e-7)),
                A=c[0],
                F=c[1],
                B=c[2],
                G=c[3],
            )
        )
    return max(fits, key=lambda r: r["train_gain"])


def train(root, d, x, host, plx):
    digest = hashlib.sha256(inspect.getsource(find_orbit).encode())
    for stem in ("orbit_limit", "search", "eccentric", "epochs"):
        digest.update((ROOT / (stem + ".py")).read_bytes())
    for array in [d[["day", "y", "u", "v", "sigma"]].to_numpy(), x, [host, plx]]:
        digest.update(np.ascontiguousarray(array).tobytes())
    cache = root / "eccentric_cv"
    cache.mkdir(exist_ok=True, parents=True)
    path = cache / (digest.hexdigest()[:24] + ".json")
    if not path.exists():
        fit = find_orbit(d, x, host, plx)
        with tempfile.NamedTemporaryFile("w", dir=cache, suffix=".part", delete=False) as f:
            json.dump(fit, f, allow_nan=False)
        Path(f.name).replace(path)
    return json.loads(path.read_text())


def predict(d, x, keep, peak, plx, rv=None):
    """Freeze the complete training orbit. Refit nuisance terms on training only."""
    p, e, ph = peak["day"], peak["ecc"], peak["phase"]
    coeff = np.array([peak[k] for k in "AFBG"])
    w = wave(d, p, e, -ph * p) @ coeff
    sigma = d.sigma.to_numpy()
    mat = x / sigma[:, None]
    errors = []
    for path in (np.zeros(len(d)), w):
        y = (d.y.to_numpy() - path) / sigma
        b = np.linalg.lstsq(mat[keep], y[keep], rcond=None)[0]
        err = (y - mat @ b)[~keep]
        errors.append(err @ err)
    result = {}
    if not keep.all():
        result.update(
            null_error=errors[0],
            wave_error=errors[1],
            gain=errors[0] - errors[1],
            test_start=d.day[~keep].min(),
            test_end=d.day[~keep].max(),
        )
    if rv is not None:
        dt, y, sigma_rv = obs(rv, 0.0, 0.0)
        doppler = velocity_at(dt, p, e, -ph * p, coeff, plx)
        chis = []
        for sign in (-1, 0, 1):
            _, err = contrast(y - sign * doppler, sigma_rv)
            chis.append(err @ err)
        result.update(
            span_kms=np.ptp(doppler),
            chi_minus=chis[0],
            chi_constant=chis[1],
            chi_plus=chis[2],
            best_rv_delta=min(chis[0], chis[2]) - chis[1],
        )
    return result


def predictions(root, d, x, host, plx, period, rv=None):
    group = blocks(d.day.to_numpy())
    for fold, part in enumerate([[]] + list(np.array_split(np.unique(group), 5))):
        keep = ~np.isin(group, part)
        fit = train(root, d[keep], x[keep], host, plx)
        span = np.ptp(d.day.to_numpy()[keep])
        near = lambda p: abs(1.0 / fit["day"] - 1.0 / p) < 0.5 / span
        yield dict(
            fold=fold,
            n_train=int(keep.sum()),
            n_test=int((~keep).sum()),
            train_span=span,
            same_band=near(period),
            twice_band=near(2.0 * period),
            **fit,
            **predict(d, x, keep, fit, plx, rv)
        )


def fixed(s, peak):
    """Free refit and test of the *unchanged* signed Gaia sky displacement."""
    p, e, ph = peak.grid_day, peak.ecc, peak.phase
    c = np.array([peak.A, peak.F, peak.B, peak.G])
    wave0 = wave(s.data, p, e, -ph * p) / s.sigma[:, None]
    g = s.resid(wave0 @ c)
    response = g @ s.z / (g @ g)
    transfer = 2.0 * g @ s.z - g @ g
    estimated = s.fixed(p, e, -ph * p)
    return dict(
        n=len(s.t),
        dof=s.df0,
        chi2=s.chi,
        grid_day=p,
        ecc=e,
        phase=ph,
        free_gain=estimated["gain"],
        free_score=estimated["score"],
        free_mas=estimated["alpha_mas"],
        same_gain=transfer,
        response=response,
        scale=s.scale,
        response_sigma=s.scale / np.linalg.norm(g),
    )


def process(root, out, samples):
    baseline = table(out, "eccentric").set_index("source_id")
    orbit = orbit_map(root)
    shifts = table(out, "control_shifts")
    rv = table(ROOT, "nirspec")
    fits = []
    scores = []
    for sid, ref in [(WIDE, EB), (B16, A16)]:
        t = baseline.loc[sid]
        item = dict(name=t["name"], source_id=sid, companion_id=ref)
        d = samples[sid][0]
        field, _ = corrected(d, shifts[shifts.source_id == sid])
        scans = {}
        for variant in MODELS:
            data = field if variant.startswith("field") else d
            x = design(data)
            if "instrument" in variant:
                x = np.column_stack([x, calibration_terms(data, root)])
            scans[variant] = Scan(data, x, build=False)
            check = rv if sid == WIDE else None
            for pred in predictions(root, data, x, t.host_mj, t.parallax_mas, t.grid_day, check):
                fits.append(dict(**item, variant=variant, **pred))
                print(
                    t["name"], variant, pred["fold"], round(pred["day"], 3), pred["ecc"], flush=True
                )
        frames = {sid: d, ref: samples[ref][0]}
        options = {k: orbit.get(k, (2, None)) for k in frames}
        scans["joint"] = stack(frames, options, sid)[0]
        other = frames[ref]
        scans["reference"] = Scan(other, motion(other, *options[ref]), build=False)
        info, diff = contrast_data(frames, options, sid, ref)
        if info["diff_status"] != "test":
            raise ValueError("Missing differential test")
        scans["difference"] = diff
        for key, part in zip(["AF1-4", "AF6-9"], split_ccds(root, d)):
            scans[key] = Scan(part, design(part), build=False)
        for variant, s in scans.items():
            scores.append(dict(**item, variant=variant, **fixed(s, t)))
    data = pd.DataFrame(fits)
    data.to_csv(out / "eccentric_cv.csv", index=False, float_format="%.10g")
    pd.DataFrame(scores).to_csv(out / "eccentric_checks.csv", index=False, float_format="%.10g")
    print("Complete", len(fits), len(scores), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=ROOT / "observed")
    p.add_argument("--out", type=Path, default=ROOT / "results")
    args = p.parse_args()
    meta = targets(args.cache)
    _, samples, _ = prepare(meta, *load_visits(args.cache), orbit_table(args.cache))
    process(args.cache, args.out, samples)
