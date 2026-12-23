"""Offline verification of the generated design tables. Run python check.py."""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import ndtr

root = Path(__file__).resolve().parent


def table(name):
    return pd.read_csv(root / (name + ".csv"))


vis = pd.read_csv(root.parent / "results/front.csv")
sel = vis[vis.priority.isin(["full", "pulse_only"])]
nights = table("nights")
assert list(sel.cycle) == list(nights.cycle)
assert np.all(nights.minutes == 5 * nights.bins)
assert np.all(nights.minutes.values <= (sel.right_min - sel.left_min).values + 1e-5)
assert (sel.priority == "full").sum() == 3
noise = table("noise")
assert np.allclose(
    noise.total**2, noise[["shot", "sky_read", "scint", "ref"]].pow(2).sum(axis=1)
)
assert np.allclose(noise.shot, 1e6 / noise.counts**0.5)

for name in ["fixed", "injections", "increments", "ideal"]:
    data = table(name)
    v = data.sigma_obs**2 + (data.sd_compact**2 + data.sd_large**2) / 2
    assert np.allclose(data.d, data.delta_ppm / np.sqrt(v))
    assert (data.power5_min <= data.power3_min).all()
    k = data.query("case == 'known'")
    assert np.allclose(k.acc_min, ndtr(k.d / 2))
    assert np.allclose(k.power3_min, ndtr(k.d - 3))
    assert np.allclose(k.power5_min, ndtr(k.d - 5))

inj = table("injections")
assert abs(inj.emp_sigma / inj.sigma_obs - 1).max() < 0.03
assert abs(inj.emp_acc_c - inj.acc_compact).max() < 0.013
assert abs(inj.emp_acc_l - inj.acc_large).max() < 0.013
p = inj.query(
    "schedule == 'seven' and not curve and red == 100 and common == 50"
).set_index("case")
assert np.allclose(
    p.sigma_obs**2, 1 / (nights.independent_peak_sigma**-2).sum() + 50**2
)
assert np.allclose(p.d, table("increments").query("n==7 and strategy=='calendar'").d)
pk = table("peaks").query("case=='known'")
assert np.isclose(pk.peak50.iat[0] - pk.peak50.iat[1], p.loc["known", "delta_ppm"])
z = table("pulse_detection")
assert np.allclose(z.amplitude / z.sigma_obs, z.mean_snr)
assert (z.detect3 >= z.detect5).all()
assert table("shape").holdout_acc_min.between(0, 1).all()
lim = table("thresholds").query("case=='known' and red==0 and common==0")
assert np.allclose(lim.max_white_d3 * 3, lim.max_white_d5 * 5)
print("Tianyu tables OK")
