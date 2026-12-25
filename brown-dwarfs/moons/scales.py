"""Angular scales and an idealised, known-orbit test on actual Gaia visit patterns.

The statistical experiment here assumes an exactly known waveform, independent
Gaussian errors with fixed scales, and the same linear nuisance fit as in the
circular search. The real unknown-period search is more demanding.
"""
import numpy as np
import pandas as pd
from scipy.special import ndtr, ndtri

from additional import data_for
from evidence import EARTH, NEPTUNE
from search import reflex, wave
from survey import model
from survey_shapes import jobs_for

PERIODS = (1.0, 7.0, 30.0, 100.0, 300.0, 365.25, 500.0, 650.0, 800.0)
MASSES = (EARTH, NEPTUNE, 1.0, 5.0)
TAIL = 0.01


def geometry(design):
    """Return the RMS and largest projected S/N per mas over sky orientations.

    Each element of a uniform three-dimensional rotation has second moment
    1/3, with vanishing pairwise products. The physically allowed coefficient
    matrices have spectral norm one. A convex quadratic has a maximum over
    the operator norm ball on an orthogonal matrix. The two components of O(2)
    reduce to two symmetric 2 x 2 eigenvalue calculations.
    """
    h = design.T @ design
    rms = np.sqrt(np.trace(h) / 3.0)
    largest = 0.0
    for sign in (1.0, -1.0):
        basis = np.array([[1.0, 0.0], [0.0, -sign], [0.0, 1.0], [sign, 0.0]])
        largest = max(largest, np.linalg.eigvalsh(basis.T @ h @ basis)[1])
    return rms, np.sqrt(largest)


def one(t, sample, cohort):
    s = model(sample, build=False)
    sid = t["source_id"]
    host = t["mass_for_sim_mj"]
    plx = t["parallax_mas"]
    threshold = ndtri(1.0 - TAIL)
    for period in PERIODS:
        if period > s.span:
            continue
        raw = wave(s.data, period) / s.sigma[:, None]
        residual = s.resid(raw)
        before, _ = geometry(raw)
        rms, maximum = geometry(residual)
        for mass in MASSES:
            amplitude = reflex(period, mass, host, plx)
            rho = maximum * amplitude
            yield dict(
                source_id=sid,
                name=t["name"],
                cohort=cohort,
                n=len(s.t),
                span_days=s.span,
                host_mj=host,
                parallax_mas=plx,
                median_visit_mas=np.median(s.sigma),
                null_scale=s.scale,
                period_d=period,
                moon_mj=mass,
                within_cap=mass <= min(0.30 * host, 13.0),
                two_cycles=2 * period <= s.span,
                axis_uas=1000.0 * amplitude,
                retained_power=(rms / before) ** 2,
                rms_snr=rms * amplitude,
                max_snr=rho,
                ideal_max_power=ndtr(rho - threshold),
                scaled_max_snr=rho / s.scale,
                scaled_ideal_max_power=ndtr(rho / s.scale - threshold),
            )


def process(root, out, meta, samples, shared, offline):
    core = jobs_for(root, out, meta, samples, shared, offline, 1)
    _, other = data_for(root, out, 1, save=False)
    targets = [(t, series, "core") for _, t, series, *_ in core]
    targets.extend(
        (t, series, "supplement") for _, t, series, *_ in other if t["sample"] == "photometric"
    )
    if len({r["source_id"] for r, _, _ in targets}) != len(targets):
        raise ValueError("Duplicate scale estimate")
    data = pd.DataFrame(r for job in targets for r in one(*job))
    data = data.sort_values(["source_id", "period_d", "moon_mj"])
    data.to_csv(out / "scales.csv", index=False, float_format="%.10g")
    print("Known-orbit scale examples", len(targets), "sources", len(data), "rows", flush=True)
