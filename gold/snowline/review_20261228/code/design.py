"""Check whether this distribution of stellar masses can distinguish fixed slopes.
This conditional design experiment excludes zero-count stars from the slope calculation.
It does not estimate population rates, true masses or a true-mass population likelihood.
"""
import os
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.special import ndtr
from scipy.stats import norm
from trial_bins import window_code

ROOT = Path(__file__).resolve().parents[1]
R = Path(os.environ.get("SNOWLINE_OUT", ROOT / "results"))
D = ROOT / "data"


def read(fn, d=R):
    return pd.read_csv(d / (fn + ".csv"), dtype={"name": str}, float_precision="round_trip")


def write(x, fn):
    pd.DataFrame(x).to_csv(R / (fn + ".csv"), index=False, float_format="%.10g")


q = read("membership_719")
plan = q[q.in342][["name", "Ms3"]].merge(read("schedules", D), on="name", validate="1:1")
plan["low"] = plan.Ms3 <= 0.8
plan["joint"] = plan.n_gaia.notna()
plan["log10_contrast"] = abs((2 / 3) * np.log10(plan.Ms3))
for gamma, col in ((0, "fixed_au"), (1 / 3, "fixed_P"), (1, "linear")):
    per = 365.25 * np.sqrt((2.7 * plan.Ms3 ** gamma) ** 3 / plan.Ms3)
    plan["P_days_" + col] = per
    plan["rv_2cycles_" + col] = plan.span_yr * 365.25 >= 2 * per
    plan["gaia_1cycle_" + col] = plan.gaia_span_d >= per
plan["rv_all"] = plan.filter(like="rv_2cycles_").all(axis=1)
plan["gaia_all"] = plan.filter(like="gaia_1cycle_").all(axis=1)
plan["design_group"] = np.where(
    ~plan.joint, "RV_only", np.where(plan.pilot27, "previous_pilot", "other_joint")
)
assert len(plan) == 342 and plan.low.sum() == 92
write(plan.sort_values(["low", "design_group", "name"]), "design_342")
p = read("main_CLS52")
p["light"] = p.mass_med < 3
p["log_M"] = np.log10(p.Ms3)
print("Planning (before any science masks)")
print(plan.groupby("low")[["joint", "pilot27", "rv_all", "gaia_all", "gaia_1cycle_linear"]].sum())
print(plan.groupby(["low", "design_group"]).size())
print(
    "Actual low-mass orbits",
    p[p.Ms3 <= 0.8][["host", "mass_med", "axis_med", "Ms3"]].to_string(index=False),
)
g = plan[plan.low & plan.joint & ~plan.pilot27]
print(
    "Low, schedulable, not in original pilot:",
    len(g),
    "at least 2 periods of RV for all:",
    g.rv_all.sum(),
)
print("Statistics for all low", plan[plan.low][["Ms3", "log10_contrast"]].median())
# Migration in the measured CLS I recovery table. Out-of-domain inputs are not
# present in the compressed table and are not used to estimate contamination.
tr = pd.read_csv(D / "trial_cells.csv.gz", dtype={"name": str}).merge(
    plan[["name", "Ms3", "low"]], on="name"
)
t = tr[tr.abin.ge(0)].copy()
assert (len(t),t.recovered.sum()) == (36710,27058)
t["zone"]=np.where(t.mass_band.eq(2),"heavy","light")
t["center"]=window_code(t.b_cell,.075,.225)==1
t["keep_class"]=t.mclass & t.keep_center
cols = ["recovered", "p5", "mapped", "mclass", "keep_center", "keep_class"]
rec = []
for label, s in [
    ("all", t),
    ("low", t[t.low]),
    ("other", t[~t.low]),
    ("light", t[t.zone == "light"]),
    ("heavy", t[t.zone == "heavy"]),
]:
    for area, x in [("all", s), ("within075", s[s.center]), ("outside075", s[~s.center])]:
        rec.append(dict(group=label, area=area, ninj=len(x), **x[cols].sum().to_dict()))
write(rec, "injection_migration")
print(pd.DataFrame(rec).head(9).to_string(index=False))

# Simple analytic, complete, untruncated case. Known common width and separate intercepts.
analytic = []
for mask in ["orbits", "one_per_host"]:
    u = p if mask == "orbits" else p.sort_values(["name", "axis_med"]).drop_duplicates("name")
    centered = u.log_M - u.groupby("light").log_M.transform("mean")
    sxx = np.sum(centered ** 2)
    for sigma in (0.15, 0.25, 0.35):
        se = sigma / np.sqrt(sxx)
        for dg in (1 / 3, 2 / 3, 1, 0.138):
            power = norm.sf(norm.ppf(0.975) - dg / se) + norm.cdf(-norm.ppf(0.975) - dg / se)
            analytic.append(
                dict(
                    design=mask,
                    N=len(u),
                    sigma=sigma,
                    dgamma=dg,
                    sxx=sxx,
                    se=se,
                    choose_better=ndtr(0.5 * dg / se),
                    power=power,
                )
            )
write(analytic, "slope_ideal")
print(pd.DataFrame(analytic)[:9].round(3).to_string(index=False))

# Conditional forecast with binned injection recovery. Three stellar bins, two
# fixed projected-mass classes, ten log a bins. Use a symmetric 1/2 pseudocount
# in recovered and unrecovered cells. The case weights model y only, and are not
# presented as the joint search response. All probabilities normalized per orbital slot.
t["hostbin"] = np.searchsorted([0.8, 1.0], t.Ms3, side="left")

t["heavy"] = t.mass_band.eq(2).astype(int)
cal = t.groupby(["heavy", "hostbin", "abin"]).recovered.agg(["sum", "count"]).reset_index()
cal["C"] = (cal["sum"] + 0.5) / (cal["count"] + 1)
assert len(cal) == 60
write(cal, "design_response")
print("min cell N", cal["count"].min())
slopes = np.array([0.0, 1 / 3, 1.0, 1.138])
N = 5000
MESH = 160
x = (np.arange(MESH) + 0.5) / MESH


def simulate(design, sigma, seed, resp=True):
    rng = np.random.default_rng(seed)
    scores = np.zeros((len(slopes), N, len(slopes)))
    modelA = np.log10([2.60, 3.40])
    grids = np.linspace(-0.55, 1.5, 501)
    boundary = 0
    for heavy in (0, 1):
        r = design[design.light == (heavy == 0)].reset_index(drop=True)
        z = r.log_M.values
        bins = np.searchsorted([0.8, 1.0], r.Ms3.values, side="left")
        w = cal[cal.heavy == heavy].sort_values(["hostbin", "abin"]).C.to_numpy().reshape(3, 10)
        C = w[bins][:, (10 * x).astype(int)] if resp else np.ones((len(r), len(x)))
        # For fixed gamma, log likelihood minus constants is A*sum(x_i-gamma*z_i)/s^2
        # - N A^2/(2s^2) - sum log Z_i(A,gamma) - sum (x_i-gamma*z_i)^2/(2s^2).
        # Maximize over an intercept grid, interpolate the profile maximum.
        norms = []
        for gamma in slopes:
            m = grids[:, None, None] + gamma * z[None, :, None]
            normv = (np.exp(-0.5 * ((x[None, None, :] - m) / sigma) ** 2) * C[None, :, :]).sum(
                axis=2
            )
            norms.append(-np.log(normv).sum(axis=1) - len(r) * grids ** 2 / (2 * sigma ** 2))
        u = rng.uniform(size=(len(r), N))
        for j, gamma in enumerate(slopes):
            mu = modelA[heavy] + gamma * z
            prob = C * np.exp(-0.5 * ((x[None, :] - mu[:, None]) / sigma) ** 2)
            cdf = np.cumsum(prob / np.sum(prob, axis=1)[:, None], axis=1)
            cdf[:, -1] = 1.0
            vals = np.array([x[np.searchsorted(cdf[k], u[k])] for k in range(len(r))])
            for k, g in enumerate(slopes):
                diff = vals - g * z[:, None]
                v = diff.sum(axis=0) / sigma ** 2
                ll = grids[:, None] * v[None, :] + norms[k][:, None]
                ix = ll.argmax(axis=0)
                boundary += ((ix == 0) | (ix == len(grids) - 1)).sum()
                ix = np.clip(ix, 1, len(grids) - 2)
                ixN = np.arange(N)
                l0 = ll[ix, ixN]
                lm = ll[ix - 1, ixN]
                lp = ll[ix + 1, ixN]
                top = l0 - (lp - lm) ** 2 / (8 * (lp + lm - 2 * l0))
                scores[j, :, k] += top - (diff ** 2).sum(axis=0) / (2 * sigma ** 2)
    assert boundary == 0, ("intercept boundary", boundary)
    result = []
    for j, gamma in enumerate(slopes):
        z = scores[j]
        best = z.argmax(axis=1)
        for k, g2 in enumerate(slopes):
            delta = z[:, j] - z[:, k]
            result.append(
                dict(
                    n_orbit=len(design),
                    sigma=sigma,
                    response=resp,
                    truth=gamma,
                    alt=g2,
                    choose_truth=(delta > 0).mean() if k != j else None,
                    win4=(best == k).mean(),
                    q025=np.quantile(delta, 0.025),
                    median=np.median(delta),
                    q975=np.quantile(delta, 0.975),
                    MC=N,
                )
            )
    return result


res = []
one = p.sort_values(["name", "axis_med"]).drop_duplicates("name")
for i, (df, s0, response) in enumerate(
    ((p, 0.25, True), (one, 0.25, True), (p, 0.15, True), (p, 0.35, True), (p, 0.25, False))
):
    ans = simulate(df, s0, 20261228 + i, response)
    res += ans
    print(
        "Design",
        len(df),
        s0,
        response,
        "true Gamma=1 vs 1/3, 0, 1.138: ",
        [round(ans[8 + k]["choose_truth"], 4) for k in (1, 0, 3)],
        flush=True,
    )
write(res, "slope_forecast")


# Machine-readable planning subset only. It contains no planet labels.
assert len(g) == 81 and g.rv_all.sum() == 78
write(g.sort_values("name"), "low_mass_81")
