"""Reproduce the tau Ceti example and illustrate the effect of a wrong prior.

The null cases are analytic checks of one fixed signed track under ideal
Gaussian noise. Neither is an empirical false-positive rate for Gaia. There
is no search over period, phase or inclination in these checks.
"""
from dataclasses import replace
from pathlib import Path
import json
import math

import numpy as np
from gaia_al import (
    rows,
    load_visits,
    orbital_terms,
    projected_track,
    weighted_cosine,
    six_models,
    marginal_fit,
    block_covariance,
)

BASE = Path(__file__).resolve().parent.parent / "uniform/results"


def test_one(path=BASE):
    D = load_visits(rows(BASE / "tau_visits.tsv"))
    assert D.gates == (4,)
    track = projected_track(orbital_terms(D, 385.2), *np.radians([48.0, 60.0, 311.0]), axis=590.0)
    field = [float(r["offset"]) for r in rows(path / "field.tsv") if r["band"] == "3-4"]
    b = np.median(field)
    cases = json.loads((BASE / "cases.json").read_text())
    nominal = cases["tau"]["precision"]
    info = weighted_cosine(D.X, track, sigma=D.sigma)
    result = six_models(D, track)
    fit = result["models"]
    assert fit["M2"]["rss"] == fit["M1"]["rss"]
    assert fit["M4"]["rss"] == fit["M5"]["rss"]
    full = block_covariance(D, 0.5)
    rho = weighted_cosine(D.X, track, covariance=full)
    # The scale multiplies the complete 590 microarcsecond track.
    original = fit["M3"]["orbit_coefficients"][0]
    free = fit["M4"]["orbit_coefficients"][0]
    shifted = six_models(replace(D, y=D.y - b), track)["models"]["M3"]["orbit_coefficients"][0]
    same = marginal_fit(D, track, [b], [[0.0]])
    assert np.isclose(shifted, same["orbit_coefficients"][0])
    np.testing.assert_allclose(
        [info["C"], info["diagnostic_C2"], original, free, shifted - original, rho["C"]],
        [
            nominal["C"],
            nominal["power"],
            nominal["scale"],
            nominal["free_scale"],
            b * nominal["slope"],
            cases["tau"]["rho50"]["C"],
        ],
        atol=1.0e-9,
    )
    three_offsets = {
        "nominal_track": info["equivalent_signed_offset"],
        "observations_sky_only": fit["M1"]["zero_terms_uas"][0],
        "observations_with_orbit": fit["M4"]["zero_terms_uas"][0],
    }
    np.testing.assert_allclose(
        list(three_offsets.values()),
        [nominal[key] for key in ("equivalent", "offset", "free_b")],
        atol=1.0e-8,
        rtol=1.0e-10,
    )
    equiv = three_offsets["nominal_track"]
    match_scale = six_models(replace(D, y=D.y - equiv), track)["models"]["M3"][
        "orbit_coefficients"
    ][0]
    assert abs(match_scale - original + info["common_power_loss"]) < 1.0e-9
    report = {
        "case": "Tau Ceti, K26, 385.2 d",
        "gates": list(D.gates),
        "visits": len(D.t),
        "cosine": info["C"],
        "centered_correlation": info["centered_correlation"],
        "fixed_scale_se_factor": info["fixed_scale_se_factor"],
        "offsets_uas": three_offsets,
        "delta_s_subtracting_nominal_equivalent": match_scale - original,
        "power_removed": info["common_power_loss"],
        "nested_fit_power_removed": info["diagnostic_C2"],
        "rho_half_cosine": rho["C"],
        "field_sources": len(field),
        "bin_offset_uas": b,
        "s_0": original,
        "s_intercept": free,
        "s_fixed_subtraction": shifted,
        "delta_s": shifted - original,
        "matched_gain_without_offset": fit["M3"]["delta_rss"],
        "matched_gain_with_offset": fit["M4"]["delta_rss"],
    }
    # One fixed template. Under a null, s/se(s) is N(mu,1). Propagating a
    # known zero-point distribution requires its full predictive variance.
    # The empirical Gaia scale is a sensitivity choice, never estimated anew
    # for the two hypotheses within a comparison.
    q = cases["tau"]["intercept"]["G_noise"] / np.median(D.sigma)

    def prob(mu, c=1.959963984540054):
        return 0.5 * (math.erfc((c - mu) / math.sqrt(2.0)) + math.erfc((c + mu) / math.sqrt(2.0)))

    def example(g):
        mu = g * np.sqrt(info["rss_sky"]) / q
        return {"mean_standard_score": mu, "two_sided_tail": prob(mu)}

    report["idealized_one_track_null"] = {
        "noise_multiplier": q,
        "no_shift": example(0.0),
        "subtract_b_when_true_offset_zero": example(shifted - original),
        "subtract_b_when_true_offset_b": example(0.0),
        "interpretation": "Illustration under assumed Gaussian errors for one prespecified track. No estimate of survey contamination.",
    }
    return report


if __name__ == "__main__":
    print(json.dumps(test_one(), indent=2, allow_nan=False))
