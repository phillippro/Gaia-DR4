"""Offline regression tests for the independent SED terms, mixed surfaces and units."""

import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import sed


def verify():
    # Montréal H, 1.10 solar masses at 11 kK. The side-table supplies the regression test,
    # never the MCMC radius. At 10 pc, no extinction, recover the tabulated absolute magnitudes.
    rr = np.sqrt(sed.G0 * 1.10 / 10**8.80)
    _, wd = sed.evaluate(4400, 0.65, 11000, rr, 1.10, 0.0, 10.0, return_flux=True)
    absflux = (
        np.array([3631.0, 3631.0, 3228.7464752872])
        * 1e6
        * 10 ** (-0.4 * np.array([16.176, 13.856, 13.245]))
    )
    np.testing.assert_allclose(wd[[-4, -3, -1]], absflux, rtol=1e-6)
    theta = [4350, 0.65, 11557.0, 0.935 * 6371 / 695700, 1.08, 0.030, 138.16]
    p, w = sed.evaluate(*theta, return_flux=True)
    data = sed.evaluate(*theta, return_g=True)
    ll, bt, fu, nu, g, bg = data
    np.testing.assert_allclose([bt, bg], w[-2:] / (p + w)[-2:])
    assert abs(fu - 19.62) < 0.1 and abs(nu - 85.5) < 1
    err = (p + w)[:-2] - sed.obs
    np.testing.assert_allclose(-2 * ll, err @ np.linalg.solve(sed.cov, err))
    _, b, _, _, _, bg2 = sed.evaluate(*theta[:-1], theta[-1] * 2, return_g=True)
    np.testing.assert_allclose([bt, bg], [b, bg2])
    p2, w2 = sed.evaluate(*theta[:-1], theta[-1] * 2, return_flux=True)
    np.testing.assert_allclose((p2, w2), np.array([p, w]) * 0.25)
    l0 = sed.evaluate(*theta, uv="none")[0]
    np.testing.assert_allclose(
        sed.evaluate(*theta, uv="none", nuv_extra=120, fuv_extra=25)[0], l0
    )
    assert l0 > sed.evaluate(*theta, uv="fuv")[0] > ll
    obs = sed.evaluate(*theta, nuv_extra=120.0)
    np.testing.assert_allclose(obs[1:], (bt, fu, nu + 120, g))
    a, b = sed.evaluate(*theta, return_flux=True, spot_area=np.array([[0, 0.20, 1]]))
    np.testing.assert_allclose(a[0, 1], 0.8 * a[0, 0] + 0.2 * a[0, 2])
    np.testing.assert_allclose(b[0, 2], w)
    assert sed.evaluate(*theta, spot_area=0.2)[1] > bt
    np.testing.assert_allclose(
        np.array(sed.evaluate(*np.tile(theta, (4, 1)).T, return_g=True)),
        np.tile(data, (4, 1)).T,
    )
    assert np.isneginf(sed.evaluate(*theta, spot_ratio=0.5, spot_area=0.1)[0])
    print(
        "SED absolute magnitudes, interpolation, covariance, UV, spot and dilution checks passed."
    )


if __name__ == "__main__":
    verify()
