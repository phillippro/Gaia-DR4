"""Fast offline regression tests for the TIC 63082902 image/aperture diagnostics."""

from pathlib import Path
import pandas as pd
import numpy as np
from bridge import projection, pair

here = Path(__file__).resolve().parent
d = pd.read_csv(pair / "results/posterior_A4.csv.gz", nrows=1)
d["v"] = 0.14
t = d.tc.iloc[0] + np.linspace(-0.04, 0.04, 23)
exposure = 600 / 86400
w = np.ones(len(t)) / len(t)
a = projection(t, exposure, w, d)[0]
x = (t[:, None] - d.tc.iloc[0] + exposure * ((np.arange(3000) + 0.5) / 3000 - 0.5)) / (
    d.D_h.iloc[0] / 48
)
mu = np.sqrt(1 - d.b.iloc[0] ** 2)
s = 1.0 - mu * np.sqrt(np.maximum(0.0, 1.0 - x**2))
center = 1.0 - d.u.iloc[0] * (1.0 - mu) - 0.14 * (1.0 - mu) ** 2
b = np.mean(np.where(abs(x) < 1, (1 - d.u.iloc[0] * s - 0.14 * s**2) / center, 0.0))
np.testing.assert_allclose(a, b, atol=2e-5)
baseline = pd.read_csv(here / "bridge.csv")
exact = pd.read_csv(here / "bridge_finite.csv")
assert len(baseline) == len(exact) == 8
assert abs(baseline.iloc[0].measured_window_ppm - 1683.3382) < 0.01
assert np.max(abs(exact.window_50 - baseline.window_50)) < 3.0
checks = pd.read_csv(here / "controls.csv")
front, back = checks.query("case=='reference'").itertuples(index=False)
assert front.n == front.positive == 8 and back.n == back.positive == 11
assert abs(front.peak_ppm - 1544) < 1 and abs(back.peak_ppm - 3632) < 1
whitening = pd.read_csv(here / "whitening.csv")
assert np.max(abs(whitening.window_ppm - baseline.iloc[0].measured_window_ppm)) < 55
assert np.max(abs(whitening.eclipse_ppm[1:] - back.peak_ppm)) < 90
assert pd.read_csv(here / "spots.csv").iloc[-1].min_area_85 > 0.5
print(
    "Projection, image contrast, event counts, covariance and spot thresholds passed."
)
