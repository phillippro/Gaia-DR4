"""Independent numerical review. Run python code/audit.py from package root.
Windows are descriptive. No fitting of a population occurrence model or an upper limit on the peak fraction.
"""
import os
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy.stats import fisher_exact, binom, beta
from trial_bins import window_code

D = Path(__file__).resolve().parent.parent / "data"
R = Path(os.environ.get("SNOWLINE_OUT", D.parent / "results"))
R.mkdir(exist_ok=True)
SEED = 20261228
B = 10000


def inp(fn):
    return pd.read_csv(
        D / fn, dtype={"name": str, "source_id": str}, float_precision="round_trip"
    )


def out(d, fn):
    pd.DataFrame(d).to_csv(R / (fn + ".csv"), index=False, float_format="%.10g")


def between(x, r, t):
    return (x >= r) & (x < t)


def inwin(y, h, c=0):
    return between(y, c - h, c + h)


def n3(v):
    return "/".join(str(i) for i in v)


def window(y, w=0.10, edge=None):
    if edge is None:
        edge = 3 * w
    b = np.searchsorted([-edge, -w, w, edge], y, side="right") - 1
    return np.where((b < 0) | (b > 2), -1, b)


def select_observations(s, lo, amin):
    p = signals[
        signals.status.isin(["K", "C"])
        & between(signals.mass_med, lo, 13)
        & between(signals.axis_med, amin, 10)
    ].copy()
    p = p.merge(s, on="name", validate="m:1")
    p["y"] = np.log10(p.axis_med / (2.7 * p.M))
    return p


stars = inp("stars.csv")
signals = inp("signals.csv")
signals["pl_index"] = signals.pl_index.astype(int)
tr = inp("trial_cells.csv.gz")
b3 = inp("b3.csv")
b6 = inp("b6.csv")
a = stars[stars.mass_c.between(0.6, 1.2) & (stars.logg_c > 4)].copy()
a["M"] = a.mass_c
b = b3[(b3.best == "CLS") & b3.Ms3.between(0.6, 1.2)].copy()
b["name"] = b.host.str.lower().str.replace("^hd", "", regex=True)
b = b.merge(stars, on="name", validate="1:1")
b["M"] = b.Ms3
c = b.copy()
c["M"] = c.mass_c
assert (len(a), len(b), len(set(a.name) & set(b.name))) == (505, 342, 324)
assert (sum(a.M < 0.9), sum(a.fe_c < 0), sum(b.M <= 0.8)) == (242, 205, 92)
assert len(tr) == 100296
star_mask = stars.merge(b[["name", "host", "Ms3"]], on="name", how="left", validate="1:1")
star_mask["in505"] = star_mask.name.isin(a.name)
star_mask["in342"] = star_mask.name.isin(b.name)
out(star_mask, "membership_719")
det = select_observations(a, 3, 0.5).sort_values("y")
assert len(det) == 16 and det.name.nunique() == 14
for w in (0.075, 0.095, 0.1):
    det["bin_" + str(w)] = window(det.y, w)
det["sy_mass_only"] = 2 / 3 * det.mass_err_c / det.M / np.log(10)
det["d_edge075"] = abs(abs(det.y) - 0.075)
out(det, "supp16")
pool = select_observations(b, 0.3, 1).sort_values("y")
assert len(pool) == 52 and pool.name.nunique() == 44 and sum(pool.M <= 0.8) == 1
ctrl = signals[
    signals.status.isin(["K", "C"])
    & signals.name.isin(b.name)
    & (signals.mass_med >= 13)
    & between(signals.axis_med, 1, 10)
]
assert list(ctrl.name) == ["168443"]
assert len(set(b.name) - set(ctrl.name) - set(pool.name)) == 297
anchor = np.log10(2 / 2.7)
assert sum(inwin(pool.y, 0.075, anchor)) == 13
assert sum(inwin(pool.y, 0.075)) == 6
pool["y_cls"] = np.log10(pool.axis_med / (2.7 * pool.mass_c))
# Sensitivity only, fixed membership. Scale a and minimum mass using stellar mass.
pool["a_scaled"] = pool.axis_med * (pool.M / pool.mass_c) ** (1 / 3)
pool["m_scaled"] = pool.mass_med * (pool.M / pool.mass_c) ** (2 / 3)
pool["y_scaled"] = np.log10(pool.a_scaled / 2.7 / pool.M)
pool["y_kepler"] = np.log10(((pool.per_med / 365.25) ** 2 * pool.M) ** (1 / 3) / 2.7 / pool.M)
for col in ("y", "y_cls", "y_scaled", "y_kepler"):
    pool[col + "_inner"] = inwin(pool[col], 0.075, anchor)
    pool[col + "_075"] = inwin(pool[col], 0.075)
    pool[col + "_095"] = inwin(pool[col], 0.095)
out(pool, "main_CLS52")
print("CLS 52, anchor and line at .075 | .095 line")
for col in ("y", "y_cls", "y_scaled", "y_kepler"):
    print(col, *(int(pool[col + suffix].sum()) for suffix in ("_inner", "_075", "_095")))
print(
    "Would scale outside frozen selection:",
    pool[~between(pool.m_scaled, 0.3, 13) | ~between(pool.a_scaled, 1, 10)].name.to_list(),
)

# Use entire stars as bootstrap units, with the SAME weights across widths and cuts.
def weights(n, seed=SEED):
    rng = np.random.default_rng(seed)
    return rng.multinomial(n, np.full(n, 1 / n), size=B).astype(float)


def rates(s, p, j, w, edge=None, W=None, gate="recovered"):
    if edge is None:
        edge = 3 * w
    delta = np.log(10) * np.array([edge - w, 2 * w, edge - w])
    k = len(s)

    def coo(f):
        return pd.Index(s.name).get_indexer(f.name)

    def hist(f, bins, v=1.0):
        # Rows outside the three windows accumulate in the discarded final column.
        counts = np.zeros((k, 4))
        np.add.at(counts, (coo(f), bins), v)
        return counts[:, :3]

    n = hist(p, window(p.y, w, edge))
    trial_bins = window_code(j.y, w, edge)
    trials = hist(j, trial_bins)
    hits = hist(j, trial_bins, j[gate].to_numpy(float))
    with np.errstate(invalid="ignore"):
        eff = hits / trials
    raw = n.sum(axis=0).astype(int)
    means = np.nanmean(eff, axis=0)
    total = 100 * raw / (k * delta * means)
    gap = total @ [-0.5, 1, -0.5]
    r = dict(
        w=w,
        edge=edge,
        gate=gate,
        counts=n3(raw),
        nL=raw[0],
        nC=raw[1],
        nR=raw[2],
        C_L=means[0],
        C_C=means[1],
        C_R=means[2],
        rate_L=total[0],
        rate_C=total[1],
        rate_R=total[2],
        gap=gap,
        no_trials=n3(np.isnan(eff).sum(axis=0)),
        center_trials=int(trials[:, 1].sum()),
        center_rec=int(hits[:, 1].sum()),
        upper_zero=-np.log(0.05) * 100 / (k * delta[1] * means[1]) if raw[1] == 0 else np.nan,
    )
    if W is not None:
        cols = W @ np.concatenate([n, np.nan_to_num(eff), np.isfinite(eff)], axis=1)
        g = cols[:, :3] * cols[:, 6:] / (cols[:, 3:6] * k * delta) * 100
        g = g @ np.array([-0.5, 1.0, -0.5])
        r["lo"], r["hi"] = np.quantile(g, [0.025, 0.975])
        return r, g
    return r, None


def inject(s, lo, amin, label):
    mass_band = {0.3: 0, 1: 1, 3: 2}[lo]
    first = {0.5: -1, 1: 0}[amin]
    trial = tr[tr.mass_band.ge(mass_band) & tr.abin.ge(first) & tr.name.isin(s.name)].copy()
    trial["y"] = trial.b_cell if label=="342_Bonomo" else trial.cls_cell
    return trial


rows = []
groups = []
strict = []
summary = []
for label, s in (("505_CLS", a), ("342_Bonomo", b), ("342_CLS", c)):
    W = weights(len(s))
    for lo, amin in [(3, 0.5), (1, 0.5), (0.3, 1), (3, 1)]:
        p = select_observations(s, lo, amin)
        j = inject(s, lo, amin, label)
        if label == "505_CLS" and (lo, amin) == (3, 0.5):
            assert (len(j), j.recovered.sum()) == (27245, 23215)
        if label == "342_Bonomo" and (lo, amin) == (0.3, 1):
            assert (len(j), j.recovered.sum()) == (36710, 27058)
        base = dict(
            sample=label,
            nstar=len(s),
            mass_min=lo,
            a_min=amin,
            hosts=p.name.nunique(),
            norb=len(p),
            ninj=len(j),
            nrec=j.recovered.sum(),
        )
        summary.append(
            dict(
                **base,
                inner075=inwin(p.y, 0.075, anchor).sum(),
                line075=inwin(p.y, 0.075).sum(),
                line095=inwin(p.y, 0.095).sum(),
                n_smallstars=(s.M <= 0.8).sum(),
                smallstar_orbits=(p.M <= 0.8).sum()
            )
        )
        for w in (0.075, 0.095, 0.10):
            r, _ = rates(s, p, j, w, W=W)
            rows.append(dict(**base, **r))
        if label == "505_CLS" and (lo, amin) == (3, 0.5):
            for key, mask in (
                ("M<0.9", s.M < 0.9),
                ("M>=0.9", s.M >= 0.9),
                ("Fe<0", s.fe_c < 0),
                ("Fe>=0", s.fe_c >= 0),
            ):
                st = s[mask]
                pp = p[p.name.isin(st.name)]
                jj = j[j.name.isin(st.name)]
                r, _ = rates(st, pp, jj, 0.1)
                groups.append(
                    dict(group=key, nstar=len(st), orbits=len(pp), hosts=pp.name.nunique(), **r)
                )
            for w, e in [(0.075, 0.225), (0.075, 0.3), (0.1, 0.3)]:
                for gate in ("recovered", "p5"):
                    r, _ = rates(s, p, j, w, edge=e, gate=gate, W=W)
                    strict.append(r)
            q = p[window(p.y, 0.1) >= 0]
            assert q.name.nunique() == len(q) == 9
            tab = pd.crosstab(q.M.ge(0.9), q.y.abs().lt(0.10))
            print(
                "Near-line counts (columns outside, inside; rows low, high):",
                tab.values.tolist(),
                "illustrative unweighted Fisher",
                fisher_exact(tab.values),
            )
out(rows, "widths")
out(groups, "host_groups")
out(strict, "fixed_span")
out(summary, "samples")
for k in rows[:6] + strict:
    print(
        k["counts"],
        k["w"],
        k["edge"],
        k["gate"],
        *(round(k[key], 3) for key in ("rate_C", "gap", "lo", "hi"))
    )
for k in groups:
    print(
        k["group"],
        k["counts"],
        k["orbits"],
        k["hosts"],
        round(k["rate_C"], 3),
        round(k["upper_zero"], 3),
    )

# Transparent, alternative rule, independent of any attempt to match the 113 targets.
# CLS: exact same 52 as above. Other surveys: Bonomo T3 primary, .6-1.2 M_sun;
# T6 catalogued m sin i or m, a, M*. Keep multi-survey objects once.
cls = pd.DataFrame(
    dict(
        host=pool.host,
        pl=pool.host + "#" + pool.pl_index.astype(str),
        mp=pool.mass_med,
        a=pool.axis_med,
        Ms6=pool.M,
        surveys=pool.surveys,
        best="CLS",
        true=0,
    )
)
ext = b6[
    (b6.best != "CLS") & b6.Ms3.between(0.6, 1.2) & between(b6.mp, 0.3, 13) & between(b6.a, 1, 10)
].copy()
assert ext.host.nunique() == ext.host6.nunique()
ext["host"] = ext.host6
assert set(cls.host).isdisjoint(ext.host)
fs = ["host", "pl", "mp", "a", "Ms6", "surveys", "best", "true"]
full = pd.concat([cls[fs], ext[fs]], ignore_index=True)
full["y"] = np.log10(full.a / (2.7 * full.Ms6))
full["line075"] = inwin(full.y, 0.075)
full["line095"] = inwin(full.y, 0.095)
full["inner"] = inwin(full.y, 0.075, anchor)
full["shared"] = full.surveys.str.contains("+", regex=False)
full["extra_at_095"] = full.line095 & ~full.line075
full["both"] = full.line075 & full.inner
assert full.pl.is_unique and (full.groupby("host").best.nunique() == 1).all()


def report_ext(df, rule, ref):
    return dict(
        rule=rule,
        survey=ref,
        hosts=df.host.nunique(),
        orbits=len(df),
        true=df.true.sum(),
        min_mass=len(df) - df.true.sum(),
        inner=df.inner.sum(),
        line075=df.line075.sum(),
        host075=df[df.line075].host.nunique(),
        line095=df.line095.sum(),
        host095=df[df.line095].host.nunique(),
        both=df.both.sum(),
        heavy=(df.mp >= 3).sum(),
        heavy_inner=(df.inner & (df.mp >= 3)).sum(),
    )


changes = []
for label, v in (
    ("all_primary", full),
    ("no_external_shared", full[~full.shared | (full.best == "CLS")]),
):
    for ref, q in [*v.groupby("best"), ("combined", v)]:
        changes.append(report_ext(q, label, ref))
out(changes, "survey_rules")
out(full, "alternative_rv")
print(pd.DataFrame(changes).to_string(index=False))
print("Shared external line", full[full.shared & full.line075 & (full.best != "CLS")].pl.tolist())
print("Shared external inner", full[full.shared & full.inner & (full.best != "CLS")].pl.tolist())
print("Additional 095", full[full.extra_at_095].pl.tolist())

# Stellar mass perturbations at fixed RV period. Analytic Gaussian inclusion probabilities.
# Perturb only the shared host mass. Preserve membership & all other parameters.
from scipy.special import ndtr


def prob(y0, M, sig, h):
    lo = (10 ** (1.5 * (y0 - h)) - 1) * M / sig
    hi = (10 ** (1.5 * (y0 + h)) - 1) * M / sig
    return (ndtr(hi) - ndtr(lo)) / ndtr(M / sig)


df = det[
    [
        "name",
        "pl_index",
        "mass_c",
        "mass_err_c",
        "axis_med",
        "mass_med",
        "y",
        "sy_mass_only",
        "d_edge075",
    ]
].copy()
for h in (0.075, 0.1):
    df["p_" + str(h)] = prob(df.y, df.mass_c, df.mass_err_c, h)
out(df, "mass_perturbation")
print(
    df[abs(df.y) < 0.13][["name", "y", "sy_mass_only", "p_0.075", "p_0.1"]]
    .round(4)
    .to_string(index=False)
)
print("Expected at fixed membership", df["p_0.075"].sum(), df["p_0.1"].sum())
# Nonparametric paired star bootstrap for host-group difference of contrasts
# would be degenerate for the low-mass zero cell. Do not interpret as evidence.

# Gaia and Zhang crosschecks. These two possible cuts are examples, not claimed matches.
a448 = inp("gaia_448.csv")
cells = inp("gaia_cells.csv")
z = inp("zhang_hosts.csv")
zz = z[z.wide15].copy()
zz["in_rv_alt"] = zz.host.isin(full.host)
zz["alt_N"] = zz.host.map(full.host.value_counts()).fillna(0).astype(int)
out(zz, "zhang15")
assert len(zz) == 15 and zz.in_parent.sum() == 8 and zz.in_OO448.sum() == 1
assert (zz.census_status == "missing_plx").sum() == 6 and zz.extra_if_filled.sum() == 5
rows = []
for label, sub in (
    ("base", cells),
    ("M<=1.2", cells[cells.in_mass]),
    ("|dcolor|<=.1", cells[cells.in_color]),
    ("both", cells[cells.in_mass & cells.in_color]),
):
    rows.append(dict(selection=label, stars=sub.N.sum(), OO=sub[sub.candidate].N.sum()))
out(rows, "gaia_rule_summary")
assert [r["OO"] for r in rows] == [448, 403, 403, 367]
assert [r["stars"] for r in rows] == [339385, 318764, 298337, 281343]
print(
    "Zhang wide 15 in RV alternative",
    zz.in_rv_alt.sum(),
    zz.alt_N.sum(),
    full[full.host.isin(zz.host) & full.inner].pl.tolist(),
)
print("Gaia", rows)

# Analytic harness for the idealized fraction limit.
# Artificial ideal case: one orbit per host, full detection outside the peak,
# untruncated Gaussian peak, uniform relative efficiency eta, no leakage from background.
from math import erf, sqrt

cases = []
for N, K in [(100, 15), (44, 6), (44, 10)]:
    h = 0.095 if K == 10 else 0.075
    for scatter, eff in [(0.0, 1.0), (0.05, 1.0), (0.10, 1.0), (0.0, 0.75)]:
        Q = erf(h / sqrt(2 * (0.075 ** 2 + scatter ** 2)))

        def trans(t):
            return np.minimum(1, t / (Q * eff + t * (1 - eff)))

        t = beta.ppf(0.95, K + 1, N - K)
        assert abs(binom.cdf(K, N, t) - 0.05) < 1e-10
        k = np.arange(N + 1)
        u = beta.ppf(0.95, k[:-1] + 1, N - k[:-1])
        lim = trans(np.r_[u, 1.0])
        for F in [0, 0.3, 0.45, 0.5, 0.7, 1.0]:
            p = Q * eff * F / (1 - F + eff * F)
            cover = binom.pmf(k, N, p)[lim >= F - 1e-12].sum()
            assert cover >= 0.95 - 1e-10
            cases.append(
                dict(
                    N_toy=N,
                    K_toy=K,
                    h=h,
                    s=scatter,
                    eta=eff,
                    Q=Q,
                    p95=t,
                    F95_toy=trans(t),
                    F_truth=F,
                    coverage=cover,
                )
            )
out(cases, "toy_upper_tests")
print("Idealized toy only", cases[0])

# Dynamical dimensional sanity check, not rigorous 3-body Jacobi energy bounds.
H = inp("hd156279.csv").sort_values("a_au")
mass = zz[zz.host == "HD156279"].Mstar_A1.iloc[0]
J = mass * 1047.35
r0 = mass * 2.7
v = 29.78469 / np.sqrt(2.7)
Bf = (H.m_jup * r0 / H.a_au).sum()
scenarios = []
for esc in (5.0, 10.0, 13.0, 20.0):
    mu = esc * (J + H.m_jup.sum()) / (J + H.m_jup.sum() + esc)
    for spacing in (0, 3):

        def init(seq):
            t = 1.0
            energy = seq[0]
            for u, w in zip(seq[:-1], seq[1:]):
                phi = 0.5 * spacing * ((u + w) / (3 * J)) ** (1 / 3)
                t *= (1 + phi) / (1 - phi)
                energy += w / t
            return energy

        Bi, order = max((init(o), o) for o in itertools.permutations([*H.m_jup, esc]))
        vel = v * np.sqrt(max(Bf - Bi, 0) / mu)
        scenarios.append(
            dict(
                esc_mj=esc,
                spacing_RH=spacing,
                R_au=r0,
                vk=v,
                mu=mu,
                Bf=Bf,
                Bi=Bi,
                order=n3(order),
                v_proxy=vel,
            )
        )
out(scenarios, "energy_sanity")
print("Keplerian dimensional check", scenarios[5])
out(
    [dict(selected=k, exceedances=0, iid_cp95=1 - 0.05 ** (1 / k)) for k in (48, 56)], "zero_hits"
)
print("OK; proof-of-method checks only. No full refit of the three-survey F statistic.")
