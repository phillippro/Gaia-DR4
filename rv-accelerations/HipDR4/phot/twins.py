"""Test luminous near-equal mass binaries against a fitted photocentre orbit.

Run as phot.twins.analyze(df) from the project root, or from any directory
with python path/to/twins.py fits.csv out.csv. Inputs: P [Julian yr], a0,
plx [mas], inc [degrees], e, K and eK [km/s], source_id [int64], hip.
Mass and flux ratios come from interpolated dwarf sequences. These are
diagnostics of consistency, not posterior probabilities or FAP estimates.
"""

import numpy as np
import pandas as pd
from pathlib import Path

if __package__:
    from .hosts import eem, model, color_interp
else:
    from hosts import eem, model, color_interp


def analyze(df):
    """Rows retained in original order, including multiple modes for one star."""
    h = pd.read_csv(Path(__file__).with_name("hosts.csv"), index_col="source_id")
    return _score(df, h)


def _score(df, h):
    attrs = ["a0", "plx", "P", "e", "inc", "K", "eK"]
    if pd.api.types.is_float_dtype(df.source_id):
        raise TypeError("Read source_id as an integer or string, never float")
    sid = df.source_id.astype("int64").to_numpy()
    x = h.loc[sid].reset_index()
    if not np.array_equal(x.hip, df.hip):
        raise ValueError("HIP and Gaia DR4 source_id disagree")
    a, plx, P, e, i, K, eK = df[attrs].to_numpy(dtype=float, na_value=np.nan).T
    K = np.abs(K)
    valid = (plx > 0) & (P > 0) & (e >= 0) & (e < 1) & (a > 0) & (i >= 0) & (i <= 180)
    valid &= np.isfinite(a + plx + P + e + i)
    with np.errstate(divide="ignore", invalid="ignore"):
        z = a / plx / P ** (2 / 3)  # AU / Julian year^(2/3), omitting the <0.01% unit correction
        scale = 2 * np.pi * 4.74047046 * P ** (-1 / 3) * np.sin(np.radians(i)) / np.sqrt(1 - e * e)
        Gfit = x.MG.to_numpy() + 5 * np.log10(plx / x.plx_cmd.to_numpy())
    color = x.C0.to_numpy()
    bv = x.bv0.to_numpy()
    sigbv = x.sigma_bv.to_numpy()
    sigG = x.sigma_cmd.to_numpy()
    seq = eem()

    def photo(g, b):
        return ((Gfit - g) / sigG) ** 2 + np.where(np.isfinite(bv), ((bv - b) / sigbv) ** 2, 0.0)

    gs, bs, *_ = color_interp(model(0.0, seq), color)
    single = photo(gs, bs)
    # An intentionally generous scale for the luminosity law and a partially
    # observed orbit. This is not an error propagation of the orbit posterior.
    sigz = np.hypot(0.2 * z, 0.001)
    rv = np.isfinite(K) & np.isfinite(eK) & (eK > 0)
    denom = np.where(rv, eK, 1.0)
    # Domain restricted to plausibly unevolved stars. A missing gravity or
    # overluminosity beyond the grid is not a successful twin exclusion.
    scope = (
        valid
        & x.dwarf.to_numpy()
        & x.high_g.to_numpy()
        & ~x.spec_gravity_warn.to_numpy()
        & (x.plx_snr.to_numpy() > 20)
        & (x.ext_valid.to_numpy() | (x.plx_cmd.to_numpy() > 10))
        & np.isfinite(single)
    )
    best = np.full(len(df), np.inf)
    vals = np.full((7, len(df)), np.nan)
    # Dense near q=1, with a companion mass step of ~0.0001 M1 near q=.998.
    for q in 1.0 - 0.20 * (np.arange(401) / 400.0) ** 2:
        g, b, m, rG, rRP, rB = color_interp(model(q, seq), color)
        # Effective SB1 centroid allowed anywhere from cancellation to K1.
        # K_RP is reported separately as a red-band flux-centroid proxy.
        k1 = scale * rB
        kRP = scale * rRP
        dv = np.where(rv, np.maximum(K - k1, 0.0) / denom, 0.0)
        chi = photo(g, b) + ((z - rG) / sigz) ** 2 + dv**2
        better = valid & (chi < best)
        if better.any():
            best[better] = chi[better]
            vals[0, better] = q
            for dest, v in zip(vals[1:], [m, Gfit - g, rG, k1, kRP, dv]):
                dest[better] = v[better]
    best[~np.isfinite(best)] = np.nan
    scope &= np.isfinite(best)
    delta = best - single  # positive favours the single-star track
    possible = scope & (best <= 9.0) & (delta <= 6.0)
    out = pd.DataFrame(
        {
            "source_id": sid,
            "twin_scope": scope,
            "twin_possible": possible,
            "twin_rv_used": rv & valid,
            "twin_score": best,
            "twin_delta": delta,
            "twin_q": vals[0],
            "twin_M1": vals[1],
            "twin_dG": vals[2],
            "twin_z": vals[3],
            "twin_K1": vals[4],
            "twin_KRP": vals[5],
            "twin_K_excess": vals[6],
            "fit_z": z,
        },
        index=df.index,
    )
    return out


if __name__ == "__main__":
    import sys

    analyze(pd.read_csv(sys.argv[1])).to_csv(sys.argv[2], index=False)
